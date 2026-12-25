#include "vkm_physics/detail/islands.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <numeric>
#include <utility>
#include <vector>

#include <glm/glm.hpp>
#include <glm/gtc/quaternion.hpp>

#include "vkm_log/assert.h"

#include "vkm_physics/body.h"
#include "vkm_physics/detail/body_frame.h"
#include "vkm_physics/detail/profile.h"
#include "vkm_physics/detail/solver.h"

namespace Vkm::Physics {

namespace {

struct IslandJob {
    Tick* tick         = nullptr;
    int   subSteps     = 1;
    int   bouncePasses = 0;
    float dt           = 0.0f;
};

bool solveMoves(const Tick& tick, uint32_t body) {
    return tick.solverBodies[body].invMass > 0.0f;
}

// Copy one island in, solve it, and write back its own bodies, contacts and joints. Other islands share only the bodies the solve does not move, of which each takes a copy and writes nothing back.
void solveIsland(const void* state, size_t index) {
    VKM_PHYSICS_ZONE("Physics/Solve/Island");
    const IslandJob& job = *static_cast<const IslandJob*>(state);
    Tick& tick = *job.tick;
    IslandWork& work = tick.islandWork[tick.islandOrder[index]];

    std::vector<uint32_t>& bodies = work.bodies;
    bodies.resize(work.own);
    const auto addGuest = [&](uint32_t body) {
        if (!solveMoves(tick, body)) bodies.push_back(body);
    };
    for (const uint32_t m : work.manifolds) {
        addGuest(tick.contacts.manifolds[m].bodyA);
        addGuest(tick.contacts.manifolds[m].bodyB);
    }
    for (const uint32_t j : work.joints) {
        addGuest(tick.joints[j].bodyA);
        addGuest(tick.joints[j].bodyB);
    }
    const auto guests = bodies.begin() + work.own;
    std::sort(guests, bodies.end());
    bodies.erase(std::unique(guests, bodies.end()), bodies.end());

    const auto local = [&](uint32_t body) {
        if (solveMoves(tick, body)) return tick.placeOf[body];
        const auto first = bodies.begin() + work.own;
        return static_cast<uint32_t>(std::lower_bound(first, bodies.end(), body) - bodies.begin());
    };

    work.solverBodies.resize(bodies.size());
    for (size_t i = 0; i < bodies.size(); ++i) work.solverBodies[i] = tick.solverBodies[bodies[i]];
    work.contacts.resize(work.manifolds.size());
    work.held.resize(work.manifolds.size());
    for (size_t i = 0; i < work.manifolds.size(); ++i) {
        const uint32_t m = work.manifolds[i];
        work.contacts[i] = tick.contacts.manifolds[m];
        work.contacts[i].bodyA = local(work.contacts[i].bodyA);
        work.contacts[i].bodyB = local(work.contacts[i].bodyB);
        work.held[i] = tick.contacts.held[m];
    }
    work.constraints.resize(work.joints.size());
    for (size_t i = 0; i < work.joints.size(); ++i) {
        work.constraints[i] = tick.joints[work.joints[i]];
        work.constraints[i].bodyA = local(work.constraints[i].bodyA);
        work.constraints[i].bodyB = local(work.constraints[i].bodyB);
    }

    solveStep(
        work.solverBodies, work.contacts, work.held, work.constraints, work.scratch,
        job.subSteps, job.bouncePasses, job.dt
    );

    for (uint32_t i = 0; i < work.own; ++i) tick.solverBodies[bodies[i]] = work.solverBodies[i];
    for (size_t i = 0; i < work.manifolds.size(); ++i) {
        ContactManifold& manifold = tick.contacts.manifolds[work.manifolds[i]];
        const uint32_t a = manifold.bodyA;
        const uint32_t b = manifold.bodyB;
        manifold       = work.contacts[i];
        manifold.bodyA = a;
        manifold.bodyB = b;
        tick.contacts.held[work.manifolds[i]] = work.held[i];
    }
    for (size_t i = 0; i < work.joints.size(); ++i) {
        JointConstraint& joint = tick.joints[work.joints[i]];
        const uint32_t a = joint.bodyA;
        const uint32_t b = joint.bodyB;
        joint       = work.constraints[i];
        joint.bodyA = a;
        joint.bodyB = b;
    }
}

// Whether no point of @p body moves faster than SLEEP_SPEED, with @p velocity at its center of mass and @p spin, both in the world.
bool atRest(const Body& body, const Part* parts, const BodyFrame& frame, const glm::vec3& velocity, const glm::vec3& spin) {
    // The reach bounds how fast a point moves, and a ball meets the bound. A long, thin body rolling about its length moves far slower than that, so where the bound fails, the corners of its parts are asked. The fastest of them is no slower than its center of mass, which is all a body without parts has.
    const float center = glm::length(velocity);
    if (center + frame.reach * glm::length(spin) < SLEEP_SPEED) return true;
    if (center >= SLEEP_SPEED) return false;
    const glm::quat toLocal = glm::conjugate(body.rotation);
    const glm::vec3 spun    = toLocal * spin;
    // fastestPoint takes the velocity of the body's origin.
    const glm::vec3 atOrigin = toLocal * velocity - glm::cross(spun, frame.model.center);
    return fastestPoint(parts + body.firstPart, body.partCount, atOrigin, spun) < SLEEP_SPEED;
}

} // namespace

bool isIslandMember(const Tick& tick, uint32_t body) {
    if (body >= tick.ids.size()) return false;
    return tick.bodyFrames[body].invMass > 0.0f && tick.bodies[body].simulated;
}

void buildIslands(Tick& tick) {
    VKM_PHYSICS_ZONE("Physics/Islands");

    const uint32_t count = static_cast<uint32_t>(tick.ids.size());

    // A static body belongs to no island, or the floor would join the whole level into one.
    tick.islands.reset(count);
    const auto join = [&](uint32_t a, uint32_t b) {
        if (isIslandMember(tick, a) && isIslandMember(tick, b)) tick.islands.join(a, b);
    };
    for (const StepPair& pair : tick.contacts.pairs) {
        if (pair.manifoldCount > 0) join(pair.bodyA, pair.bodyB);
    }
    for (const JointConstraint& joint : tick.joints) join(joint.bodyA, joint.bodyB);

    // An island is held when a contact or a joint connects it to something outside, and disturbed when that something pushes: an awake body that is simulated elsewhere, or a kinematic one that moves.
    const auto pushes = [&](uint32_t body) {
        if (body >= count) return false;
        if (tick.bodies[body].sleeping) return false;
        if (tick.bodyFrames[body].invMass > 0.0f) return true;
        if (tick.bodies[body].motion != Motion::Kinematic) return false;
        const SolverBody& moving = tick.solverBodies[body];
        return glm::dot(moving.linearVelocity, moving.linearVelocity) > 0.0f
            || glm::dot(moving.angularVelocity, moving.angularVelocity) > 0.0f;
    };
    tick.islandHeld.assign(count, 0);
    tick.islandDisturbed.assign(count, 0);
    tick.islandReady.assign(count, 1);
    const auto touch = [&](uint32_t member, uint32_t other) {
        if (!isIslandMember(tick, member) || isIslandMember(tick, other)) return;
        const uint32_t root = tick.islands.find(member);
        tick.islandHeld[root] = 1;
        if (pushes(other)) tick.islandDisturbed[root] = 1;
    };
    // Two surfaces that run unlike move what they hold, as a belt carries what lies on it: such a contact wakes its islands and keeps them awake.
    const auto surfaceOf = [&](uint32_t body) { return body < count ? tick.bodies[body].surfaceVelocity : glm::vec3(0.0f); };
    const auto rub = [&](uint32_t body) {
        if (!isIslandMember(tick, body)) return;
        const uint32_t root = tick.islands.find(body);
        tick.islandDisturbed[root] = 1;
        tick.islandReady[root]     = 0;
    };
    for (const StepPair& pair : tick.contacts.pairs) {
        if (pair.manifoldCount == 0) continue;
        touch(pair.bodyA, pair.bodyB);
        touch(pair.bodyB, pair.bodyA);
        if (surfaceOf(pair.bodyA) != surfaceOf(pair.bodyB)) {
            rub(pair.bodyA);
            rub(pair.bodyB);
        }
    }
    for (const JointConstraint& joint : tick.joints) {
        touch(joint.bodyA, joint.bodyB);
        touch(joint.bodyB, joint.bodyA);
    }

    // A body that its caller moved is collided where it started, but its bound covers its whole move. It wakes what that bound meets, because the fast-body hold cannot stop a sleeping body at it.
    for (const auto& [p, q] : tick.pairs) {
        if (tick.proxies[p].trigger || tick.proxies[q].trigger) continue;
        const uint32_t a = tick.proxies[p].body;
        const uint32_t b = tick.proxies[q].body;
        for (const auto& [member, other] : {std::pair(a, b), std::pair(b, a)}) {
            if (!isIslandMember(tick, member) || isIslandMember(tick, other) || !pushes(other)) continue;
            const BodyFrame& began = tick.bodyFrames[other];
            const Body& now = tick.bodies[other];
            const bool carried = began.position != now.position || began.rotation != now.rotation;
            if (carried) tick.islandDisturbed[tick.islands.find(member)] = 1;
        }
    }

    // One awake body wakes its whole island, and so does a stirred one. That one rests anew even when it is awake, or it would fall asleep on ground that moves, or under gravity that turns, too slowly to keep it awake.
    for (uint32_t k = 0; k < count; ++k) {
        if (!isIslandMember(tick, k)) continue;
        if (tick.stirred[k]) tick.bodies[k].sleepTimer = 0.0f;
        if (tick.stirred[k] || !tick.bodies[k].sleeping) tick.islandDisturbed[tick.islands.find(k)] = 1;
    }

    for (uint32_t k = 0; k < count; ++k) {
        if (!isIslandMember(tick, k)) continue;
        Body& body = tick.bodies[k];
        if (!body.sleeping) continue;

        // An island that nothing holds wakes: what it lay on is gone.
        const uint32_t root = tick.islands.find(k);
        if (!tick.islandDisturbed[root] && tick.islandHeld[root]) continue;

        const BodyFrame& frame = tick.bodyFrames[k];
        SolverBody& woken = tick.solverBodies[k];
        body.sleeping   = false;
        body.sleepTimer = 0.0f;
        woken.invMass   = frame.invMass;
        woken.invInertiaLocal = inverseInertiaLocal(body, frame.model);
        woken.axes            = glm::mat3_cast(woken.rotation);
    }
}

void sleepIslands(Tick& tick, float dt, bool replaying) {
    VKM_PHYSICS_ZONE("Physics/Sleep");

    if (replaying) return;

    // An island is either all asleep or all awake, so one body that is not ready keeps the rest awake.
    const uint32_t count = static_cast<uint32_t>(tick.ids.size());
    for (uint32_t k = 0; k < count; ++k) {
        if (!isIslandMember(tick, k)) continue;
        Body& body = tick.bodies[k];
        if (body.sleeping) continue;
        if (body.canSleep) {
            // A body lifted out of what it sank into shows it in its move alone, because the relax pass takes the lift back out of its velocity. The move is measured between its poses, so one too small to change a position far from the origin counts as none.
            const SolverBody& solved = tick.solverBodies[k];
            const BodyFrame& frame = tick.bodyFrames[k];
            const glm::vec3 center = frame.model.center;
            const glm::vec3 turned = body.rotation * center - frame.rotation * center;
            const glm::vec3 shift  = (body.position - frame.position) + turned;
            const bool still = atRest(body, tick.parts, frame, solved.linearVelocity, solved.angularVelocity)
                && atRest(body, tick.parts, frame, shift / dt, solved.turn / dt);
            body.sleepTimer = still ? body.sleepTimer + dt : 0.0f;
        }
        if (!body.canSleep || body.sleepTimer < SLEEP_DELAY) tick.islandReady[tick.islands.find(k)] = 0;
    }

    for (uint32_t k = 0; k < count; ++k) {
        if (!isIslandMember(tick, k)) continue;
        Body& body = tick.bodies[k];
        const uint32_t root = tick.islands.find(k);
        if (body.sleeping || !tick.islandHeld[root] || !tick.islandReady[root]) continue;

        body.sleeping        = true;
        body.linearVelocity  = glm::vec3(0.0f);
        body.angularVelocity = glm::vec3(0.0f);
    }
}

void solveIslands(Tick& tick, int subSteps, int bouncePasses, float dt, Workers& workers) {
    // Each island in the order of its lowest body, with its own bodies in order.
    tick.islandOf.assign(tick.solverBodies.size(), NO_ISLAND);
    tick.placeOf.resize(tick.solverBodies.size());
    uint32_t islands = 0;
    for (uint32_t k = 0; k < tick.ids.size(); ++k) {
        if (!solveMoves(tick, k)) continue;
        const uint32_t root = tick.islands.find(k);
        VKM_ASSERT(solveMoves(tick, root), "island %u is half asleep", root);
        if (tick.islandOf[root] == NO_ISLAND) {
            if (tick.islandWork.size() == islands) tick.islandWork.emplace_back();
            IslandWork& work = tick.islandWork[islands];
            work.bodies.clear();
            work.manifolds.clear();
            work.joints.clear();
            work.size = 0;
            tick.islandOf[root] = islands++;
        }
        tick.islandOf[k] = tick.islandOf[root];
        IslandWork& work = tick.islandWork[tick.islandOf[k]];
        tick.placeOf[k] = static_cast<uint32_t>(work.bodies.size());
        work.bodies.push_back(k);
        ++work.size;
    }

    // A contact or a joint belongs to the island of a body it joins that the solve moves. Those between two that it does not move are left as they came.
    const auto islandFor = [&](uint32_t a, uint32_t b) {
        const uint32_t island = tick.islandOf[solveMoves(tick, a) ? a : b];
        VKM_ASSERT(!solveMoves(tick, a) || !solveMoves(tick, b) || tick.islandOf[a] == tick.islandOf[b], "a contact or joint joins two islands");
        return island;
    };
    for (uint32_t m = 0; m < tick.contacts.manifolds.size(); ++m) {
        const ContactManifold& manifold = tick.contacts.manifolds[m];
        const uint32_t island = islandFor(manifold.bodyA, manifold.bodyB);
        if (island == NO_ISLAND) continue;
        tick.islandWork[island].manifolds.push_back(m);
        tick.islandWork[island].size += static_cast<uint32_t>(manifold.count);
    }
    for (uint32_t j = 0; j < tick.joints.size(); ++j) {
        const uint32_t island = islandFor(tick.joints[j].bodyA, tick.joints[j].bodyB);
        if (island == NO_ISLAND) continue;
        tick.islandWork[island].joints.push_back(j);
        ++tick.islandWork[island].size;
    }

    // An island with no contact and no joint only moves its bodies, each alone, so all of them are solved as one unit: a world of lone bodies costs one job, not one for each.
    uint32_t units = 0;
    uint32_t loose = NO_ISLAND;
    for (uint32_t i = 0; i < islands; ++i) {
        IslandWork& work = tick.islandWork[i];
        const bool alone = work.manifolds.empty() && work.joints.empty();
        if (alone && loose != NO_ISLAND) {
            IslandWork& into = tick.islandWork[loose];
            for (const uint32_t body : work.bodies) {
                tick.placeOf[body] = static_cast<uint32_t>(into.bodies.size());
                into.bodies.push_back(body);
            }
            into.size += work.size;
            continue;
        }
        if (units != i) std::swap(tick.islandWork[units], work);
        if (alone) loose = units;
        ++units;
    }
    for (uint32_t i = 0; i < units; ++i) tick.islandWork[i].own = static_cast<uint32_t>(tick.islandWork[i].bodies.size());

    // The largest first, so that the last to finish is a small one.
    tick.islandOrder.resize(units);
    std::iota(tick.islandOrder.begin(), tick.islandOrder.end(), 0u);
    std::sort(tick.islandOrder.begin(), tick.islandOrder.end(), [&](uint32_t a, uint32_t b) {
        const uint32_t sizeA = tick.islandWork[a].size;
        const uint32_t sizeB = tick.islandWork[b].size;
        return sizeA != sizeB ? sizeA > sizeB : a < b;
    });
    VKM_PHYSICS_PLOT("Physics/Islands", static_cast<int64_t>(islands));
    VKM_PHYSICS_PLOT("Physics/Largest island", static_cast<int64_t>(units > 0 ? tick.islandWork[tick.islandOrder[0]].size : 0));

    const IslandJob job{&tick, subSteps, bouncePasses, dt};
    workers.forEach(units, Job{solveIsland, &job});
}

} // namespace Vkm::Physics
