#include "vkm_physics/detail/islands.h"

#include <algorithm>
#include <cstdint>
#include <utility>

#include <glm/glm.hpp>
#include <glm/gtc/quaternion.hpp>

#include "vkm_physics/body.h"
#include "vkm_physics/detail/body_frame.h"
#include "vkm_physics/detail/profile.h"

namespace Vkm::Physics {

bool isIslandMember(const Tick& tick, uint32_t body) {
    if (body >= tick.ids.size()) return false;
    return tick.bodyFrames[body].invMass > 0.0f && tick.bodies[body].simulated;
}

void buildIslands(Tick& tick) {
    VKM_PHYSICS_ZONE("Physics/Islands");

    const uint32_t count = static_cast<uint32_t>(tick.ids.size());

    // Statics never join, or the floor would put the whole level in one island. Joints join as contacts do, since a jointed pair makes no manifold.
    tick.islands.reset(count);
    const auto join = [&](uint32_t a, uint32_t b) {
        if (isIslandMember(tick, a) && isIslandMember(tick, b)) tick.islands.join(a, b);
    };
    for (const ContactManifold& manifold : tick.manifolds) join(manifold.bodyA, manifold.bodyB);
    for (const JointConstraint& joint : tick.joints) join(joint.bodyA, joint.bodyB);

    // Held: a contact or joint to a non-member (a lamp's chain holds it to its post). Pushed: by an awake undecided body or a driven kinematic one, never a static, or the floor would wake everything.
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
    const auto touch = [&](uint32_t member, uint32_t other) {
        if (!isIslandMember(tick, member) || isIslandMember(tick, other)) return;
        const uint32_t root = tick.islands.find(member);
        tick.islandHeld[root] = 1;
        if (pushes(other)) tick.islandDisturbed[root] = 1;
    };
    for (const ContactManifold& manifold : tick.manifolds) {
        touch(manifold.bodyA, manifold.bodyB);
        touch(manifold.bodyB, manifold.bodyA);
    }
    for (const JointConstraint& joint : tick.joints) {
        touch(joint.bodyA, joint.bodyB);
        touch(joint.bodyB, joint.bodyA);
    }

    // Reached: a body its caller carried this step is found where it began, and its bound runs over its whole move, so a sleeper that bound meets wakes and the fast-body hold meets it; asleep, a wall to the solve, it would be passed into. A trigger pushes nothing.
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

    // And from inside: one member awake moves the rest.
    for (uint32_t k = 0; k < count; ++k) {
        if (!isIslandMember(tick, k)) continue;
        if (!tick.bodies[k].sleeping) tick.islandDisturbed[tick.islands.find(k)] = 1;
    }

    for (uint32_t k = 0; k < count; ++k) {
        if (!isIslandMember(tick, k)) continue;
        Body& body = tick.bodies[k];
        if (!body.sleeping) continue;

        // Held by nothing: what it slept on is gone, and frozen it would hang in the air.
        const uint32_t root = tick.islands.find(k);
        if (!tick.islandDisturbed[root] && tick.islandHeld[root]) continue;

        const BodyFrame& frame = tick.bodyFrames[k];
        SolverBody& woken = tick.solverBodies[k];
        body.sleeping   = false;
        body.sleepTimer = 0.0f;
        woken.invMass   = frame.invMass;
        // Its world rotation as the step began, which the solve has not moved yet.
        woken.invInertiaLocal = inverseInertiaLocal(body, frame.invMass, frame.model);
        woken.axes            = glm::mat3_cast(woken.rotation);
    }
}

void sleepIslands(Tick& tick, float dt, bool replaying) {
    VKM_PHYSICS_ZONE("Physics/Sleep");

    if (replaying) return;

    // Islands are wholly asleep or awake. One unready member keeps its island awake: a crate asleep on a settling stack is immovable, and the stack slides out. canSleep false never rests, so it is never ready.
    const uint32_t count = static_cast<uint32_t>(tick.ids.size());
    tick.islandReady.assign(count, 1);
    for (uint32_t k = 0; k < count; ++k) {
        if (!isIslandMember(tick, k)) continue;
        Body& body = tick.bodies[k];
        if (body.sleeping) continue;
        if (body.canSleep) {
            // As fast as it moves now or moved this step: the relax pass takes the recovery's lift back out of its velocity, so a body still being lifted out of what it sank into shows it only in its move. Its center's move as its pose took it, not the solve's travel: far out, a push under half a float's spacing rounds away and moves nothing; its turn the solve's, which no distance rounds.
            const SolverBody& solved = tick.solverBodies[k];
            const BodyFrame& frame = tick.bodyFrames[k];
            const glm::vec3 center = frame.model.center;
            const glm::vec3 turned = body.rotation * center - frame.rotation * center;
            const glm::vec3 shift  = (body.position - frame.position) + turned;
            const float reach  = frame.reach;
            const float moving = glm::length(solved.linearVelocity)
                + reach * glm::length(solved.angularVelocity);
            const float moved = (glm::length(shift) + reach * glm::length(solved.turn)) / dt;
            body.sleepTimer = std::max(moving, moved) < SLEEP_SPEED ? body.sleepTimer + dt : 0.0f;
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

} // namespace Vkm::Physics
