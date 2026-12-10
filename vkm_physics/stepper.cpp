#include "vkm_physics/stepper.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <initializer_list>
#include <memory>
#include <tuple>
#include <vector>

#include <glm/glm.hpp>
#include <glm/gtc/quaternion.hpp>

#include "vkm_log/assert.h"

#include "vkm_physics/detail/body_frame.h"
#include "vkm_physics/detail/contact_cache.h"
#include "vkm_physics/detail/fast_bodies.h"
#include "vkm_physics/detail/islands.h"
#include "vkm_physics/detail/joint_cache.h"
#include "vkm_physics/detail/mass_model.h"
#include "vkm_physics/detail/pairs.h"
#include "vkm_physics/detail/profile.h"
#include "vkm_physics/detail/solver.h"
#include "vkm_physics/detail/tick.h"
#include "vkm_physics/geometry/bounds.h"
#include "vkm_physics/geometry/rotation.h"
#include "vkm_physics/tolerance.h"

namespace Vkm::Physics {

namespace {

void placeParts(ColliderProxy& proxy, const glm::vec3& position, const glm::quat& rotation, Tick& tick) {
    proxy.boxFirst     = static_cast<uint32_t>(tick.shapeBoxes.size());
    proxy.capsuleFirst = static_cast<uint32_t>(tick.shapeCapsules.size());
    proxy.bounds       = proxy.partCount == 0 ? AABB{position, position} : AABB::empty();
    const auto enclose = [&](const AABB& part) { proxy.bounds.expand(part); };

    const glm::mat3 r = glm::mat3_cast(rotation);

    for (uint32_t i = proxy.firstPart; i < proxy.firstPart + proxy.partCount; ++i) {
        const Part& part = tick.parts[i];
        const glm::vec3 center = position + r * part.center;

        switch (part.shape) {
            case Shape::Capsule: {
                // The capsule's segment runs along the body's local +Y.
                const glm::vec3 axis = r[1] * part.halfHeight;
                const glm::vec3 a    = center - axis;
                const glm::vec3 b    = center + axis;
                tick.shapeCapsules.push_back({a, b, part.radius});
                const glm::vec3 grow(part.radius);
                tick.shapeCapsuleBounds.push_back({glm::min(a, b) - grow, glm::max(a, b) + grow});
                enclose(tick.shapeCapsuleBounds.back());
                break;
            }
            case Shape::Triangles:
            case Shape::HeightGrid:
                // See ColliderProxy: only its bound, placed like a box, joins the proxy's.
                proxy.hasTriangles = true;
                enclose(transform(r, center, partBounds(part)));
                break;
            case Shape::Box: {
                tick.shapeBoxes.push_back({center, {r[0], r[1], r[2]}, part.halfExtents});
                const AABB local{-part.halfExtents, part.halfExtents};
                tick.shapeBoxBounds.push_back(transform(r, center, local));
                enclose(tick.shapeBoxBounds.back());
                break;
            }
        }
    }

    proxy.boxCount     = static_cast<uint32_t>(tick.shapeBoxes.size())    - proxy.boxFirst;
    proxy.capsuleCount = static_cast<uint32_t>(tick.shapeCapsules.size()) - proxy.capsuleFirst;
}

template <typename Vector>
bool componentsFinite(const Vector& value) {
    for (int i = 0; i < value.length(); ++i) {
        if (!std::isfinite(value[i])) return false;
    }
    return true;
}

bool allFinite(std::initializer_list<float> values) {
    for (const float value : values) {
        if (!std::isfinite(value)) return false;
    }
    return true;
}

bool finite(const Body& body, const Part* parts) {
    // A NaN breaks the broadphase's sort, and elsewhere surfaces far from its cause: a NaN damping as a NaN pose a step later.
    if (!componentsFinite(body.position) || !componentsFinite(body.rotation)) return false;
    // A Static body's velocities are not read, nor a mass but a Dynamic body's.
    const bool moves = body.motion != Motion::Static;
    if (moves && !componentsFinite(body.linearVelocity)) return false;
    if (moves && !componentsFinite(body.angularVelocity)) return false;
    const float mass = body.motion == Motion::Dynamic ? body.mass : 0.0f;
    const std::initializer_list<float> scalars = {
        mass,
        body.gravityScale,
        body.linearDamping,
        body.angularDamping,
        body.restitution,
        body.friction,
        body.sleepTimer
    };
    if (!allFinite(scalars)) return false;
    for (uint32_t i = 0; i < body.partCount; ++i) {
        const Part& part = parts[i];
        if (!componentsFinite(part.center) || !componentsFinite(part.halfExtents)) return false;
        if (!allFinite({part.radius, part.halfHeight})) return false;
    }
    return true;
}

bool finite(const Joint& joint) {
    // Every number, read or not: a NaN in one would go unsaid, or come out far from its cause.
    if (!componentsFinite(joint.anchor) || !componentsFinite(joint.connectedAnchor)) return false;
    if (!componentsFinite(joint.fixedPosition) || !componentsFinite(joint.fixedRotation)) return false;
    if (!componentsFinite(joint.heldRotation)) return false;
    return allFinite({joint.distance, joint.stiffness, joint.holdTorque, joint.resolvedDistance});
}

bool unitLength(const glm::quat& rotation) {
    return std::fabs(glm::dot(rotation, rotation) - 1.0f) <= UNIT_SLACK;
}

// Past MAX_EXTENT the part's own size would put it outside the world from any place, and a size this large cannot overflow a bound.
bool sized(float size) {
    return size >= MIN_SIZE && size <= MAX_EXTENT;
}

bool inWorld(const glm::vec3& point) {
    return glm::all(glm::lessThanEqual(glm::abs(point), glm::vec3(MAX_EXTENT)));
}

// The fastest a point of @p parts moves at @p velocity and @p spin, in their body's frame about its origin, or the origin itself: a box's or a bound's at a corner, where a length of an affine map peaks; a capsule's at most at an end's, plus its spin times its radius.
float fastestPoint(const Part* parts, uint32_t count, const glm::vec3& velocity, const glm::vec3& spin) {
    float fastest = glm::length(velocity);
    for (uint32_t i = 0; i < count; ++i) {
        const Part& part   = parts[i];
        const bool capsule = part.shape == Shape::Capsule;
        const glm::vec3 end(0.0f, part.halfHeight, 0.0f);
        const AABB bound  = capsule ? AABB{-end, end} : partBounds(part);
        const float round = capsule ? glm::length(spin) * part.radius : 0.0f;
        for (int corner = 0; corner < 8; ++corner) {
            const glm::vec3 point(
                corner & 1 ? bound.max.x : bound.min.x,
                corner & 2 ? bound.max.y : bound.min.y,
                corner & 4 ? bound.max.z : bound.min.z
            );
            fastest = std::max(
                fastest,
                glm::length(velocity + glm::cross(spin, part.center + point)) + round
            );
        }
    }
    return fastest;
}

// The farthest two points of the world are apart.
constexpr float WORLD_DIAGONAL = 2.0f * 1.7320508f * MAX_EXTENT;

Unfit unfit(const Part& part, Motion motion) {
    // Two parts of triangles never collide, so a Dynamic one would fall through a triangle floor.
    const bool dynamic = motion == Motion::Dynamic;
    const Unfit fallsThrough = dynamic ? Unfit::DynamicTriangles : Unfit::None;
    switch (part.shape) {
        case Shape::Box:
            if (!sized(part.halfExtents.x) || !sized(part.halfExtents.y) || !sized(part.halfExtents.z)) {
                return Unfit::BoxSize;
            }
            return Unfit::None;
        case Shape::Capsule:
            if (!sized(part.radius)) return Unfit::CapsuleRadius;
            if (part.halfHeight < 0.0f || part.halfHeight > MAX_EXTENT) {
                return Unfit::CapsuleHalfHeight;
            }
            return Unfit::None;
        case Shape::Triangles:
            if (!part.mesh) return Unfit::NoMesh;
            return fallsThrough;
        case Shape::HeightGrid:
            if (!part.grid) return Unfit::NoGrid;
            return fallsThrough;
    }
    // Only a value cast from past the enum's end gets here.
    return Unfit::NoShape;
}

// How much more readily a push at @p anchor, in @p body's frame, turns the body than moves it, summed over the two ways across the arm; zero for a body the solve does not turn.
float anchorSpread(const Body& body, const std::vector<Part>& parts, const glm::vec3& anchor) {
    if (body.motion != Motion::Dynamic) return 0.0f;
    const Part* own = parts.data() + body.firstPart;
    const MassModel model = MassModel::of(own, body.partCount, bodyBounds(own, body.partCount));
    const glm::vec3 turn = inverseInertiaLocal(body, 1.0f / body.mass, model);
    if (turn == glm::vec3(0.0f)) return 0.0f;
    // Each axis turns by the arm's share square to it: a sum of terms of one sign, which neither cancels nor makes a NaN of an arm past a float.
    const glm::vec3 arm = anchor - model.center;
    const glm::vec3 sq  = arm * arm;
    return body.mass * (turn.x * (sq.y + sq.z) + turn.y * (sq.x + sq.z) + turn.z * (sq.x + sq.y));
}

[[maybe_unused]] bool unique(
    const std::vector<uint32_t>& ids,
    std::vector<uint32_t>& scratch,
    uint32_t& shared
) {
    // Sorted in scratch, which keeps its buffer from step to step.
    scratch.assign(ids.begin(), ids.end());
    std::sort(scratch.begin(), scratch.end());
    const auto twice = std::adjacent_find(scratch.begin(), scratch.end());
    if (twice == scratch.end()) return true;
    shared = *twice;
    return false;
}

[[maybe_unused]] bool namedApart(const std::vector<JointConstraint>& joints, const JointConstraint*& first) {
    // The joints come sorted by their bodies' ids and then their own: two alike are neighbors.
    const auto alike = [](const JointConstraint& a, const JointConstraint& b) {
        return a.pair == b.pair && a.id == b.id;
    };
    const auto twice = std::adjacent_find(joints.begin(), joints.end(), alike);
    if (twice == joints.end()) return true;
    first = &*twice;
    return false;
}

// What turns it this step: a static body has no velocities to give a contact, and a rotation-frozen one sheds residual spin, so its orientation stays its caller's.
glm::vec3 spinHeld(const Body& body) {
    return body.motion == Motion::Static || body.freezeRotation ? glm::vec3(0.0f) : body.angularVelocity;
}

// A sleeper's velocities are zeroed as it sleeps, so one set since is a launch: it wakes rather than lose it.
void wakeLaunched(Body& body) {
    const glm::vec3 still(0.0f);
    const bool moving = body.linearVelocity != still || body.angularVelocity != still;
    if (!body.sleeping || body.motion == Motion::Static || !moving) return;
    body.sleeping   = false;
    body.sleepTimer = 0.0f;
}

// How its mass lies, from its parts and their bound, and where it begins the step.
BodyFrame frameOf(const Body& body, const Part* own, const AABB& bounds, const StepParams& params) {
    BodyFrame frame;
    frame.model   = MassModel::of(own, body.partCount, bounds);
    frame.invMass = body.motion == Motion::Dynamic ? 1.0f / body.mass : 0.0f;
    {
        // The bound's farthest corner from the point it turns about.
        const glm::vec3 low  = glm::abs(bounds.min - frame.model.center);
        const glm::vec3 high = glm::abs(bounds.max - frame.model.center);
        frame.reach = glm::length(glm::max(low, high));
    }

    // A body its caller moves, kinematic or another end's, is handed where this step's move ends, with the velocities that carry it there: it began the step that move back, where what it meets is found.
    frame.position = body.position;
    frame.rotation = body.rotation;
    const bool fixed   = body.motion == Motion::Static;
    const bool carried = !fixed && (body.motion == Motion::Kinematic || !body.simulated);
    if (carried) {
        frame.position = body.position - body.linearVelocity * params.dt;
        // Turned back as the sub-steps turn a carried body on, about its spin; a still one keeps its rotation to the bit.
        frame.rotation = turned(body.rotation, spinHeld(body), -params.dt);
    }
    return frame;
}

// The body the solve moves, begun at @p frame: held at the point it turns about, its caller's velocity the origin's.
SolverBody solverBodyOf(const Body& body, const BodyFrame& frame, const StepParams& params) {
    const glm::vec3 spin   = spinHeld(body);
    const glm::vec3 offset = frame.rotation * frame.model.center;
    SolverBody solverBody;
    solverBody.position = frame.position + offset;
    solverBody.rotation = frame.rotation;
    if (body.motion != Motion::Static) {
        solverBody.angularVelocity = spin;
        solverBody.linearVelocity  = body.linearVelocity + glm::cross(spin, offset);
        solverBody.beganVelocity   = solverBody.linearVelocity;
    }
    // Asleep, immovable, or another end's to move.
    const bool frozen = body.sleeping || frame.invMass == 0.0f || !body.simulated;
    solverBody.invMass = frozen ? 0.0f : frame.invMass;
    if (!frozen) {
        solverBody.invInertiaLocal = inverseInertiaLocal(body, frame.invMass, frame.model);
        solverBody.axes            = glm::mat3_cast(body.rotation);
    }
    solverBody.began          = frame.rotation;
    solverBody.pull           = params.gravity * body.gravityScale;
    solverBody.linearDamping  = body.linearDamping;
    solverBody.angularDamping = body.angularDamping;
    solverBody.restitution    = body.restitution;
    solverBody.friction       = body.friction;
    // What turns without moving its surface: a lone capsule about its axis, a lone ball every way.
    if (frame.model.capsule) {
        solverBody.freeAxis = frame.rotation * glm::vec3(0.0f, 1.0f, 0.0f);
        solverBody.spine    = frame.model.halfHeight;
    }
    return solverBody;
}

// Its pose and velocities where the solve left it: the solve integrated the pose about the mass's @p center, and this only maps it and its velocity home.
void placeHome(Body& body, const SolverBody& solverBody, const glm::vec3& center) {
    const glm::vec3 offset = solverBody.rotation * center;
    body.linearVelocity  = solverBody.linearVelocity - glm::cross(solverBody.angularVelocity, offset);
    body.angularVelocity = solverBody.angularVelocity;
    body.position        = solverBody.position - offset;
    body.rotation        = solverBody.rotation;
}

void prepare(
    Tick& tick,
    std::vector<Body>& bodies,
    const std::vector<Part>& parts,
    const StepParams& params
) {
    VKM_PHYSICS_ZONE("Physics/Prepare");

    tick.bodies = bodies.data();
    tick.parts  = parts.data();
    tick.ids.clear();
    tick.solverBodies.clear();
    tick.proxies.clear();
    tick.proxyOf.clear();
    tick.barriers.clear();
    tick.shapeBoxes.clear();
    tick.shapeBoxBounds.clear();
    tick.shapeCapsules.clear();
    tick.shapeCapsuleBounds.clear();
    tick.bodyFrames.clear();

    for (uint32_t k = 0; k < bodies.size(); ++k) {
        Body& body = bodies[k];
        VKM_ASSERT(
            unfit(body, parts, params) == Unfit::None,
            "body %u: %s",
            body.id,
            said(unfit(body, parts, params))
        );
        const Part* own = parts.data() + body.firstPart;

        wakeLaunched(body);

        // Re-derived every step, so edits to mass or parts need no "apply".
        const AABB bounds     = bodyBounds(own, body.partCount);
        const BodyFrame frame = frameOf(body, own, bounds, params);

        tick.ids.push_back(body.id);
        tick.bodyFrames.push_back(frame);
        tick.proxyOf.push_back(NO_PROXY);
        tick.solverBodies.push_back(solverBodyOf(body, frame, params));

        if (body.collides) {
            ColliderProxy proxy;
            proxy.body      = k;
            proxy.firstPart = body.firstPart;
            proxy.partCount = body.partCount;
            proxy.trigger   = body.trigger;
            // In a replay only bodies this end decides can move.
            proxy.immovable    = frame.invMass == 0.0f || (params.replaying && !body.simulated);
            proxy.fixed        = body.motion == Motion::Static;
            proxy.layer        = body.layer;
            proxy.collidesWith = body.collidesWith;
            placeParts(proxy, frame.position, frame.rotation, tick);
            // Its bound covers where it ends too, where a fast body's hold meets it, and how far its turn, the short way, bows a point off the line between: its reach times one less the half turn's cosine.
            if (frame.position != body.position || frame.rotation != body.rotation) {
                proxy.bounds.expand(transform(glm::mat3_cast(body.rotation), body.position, bounds));
                const glm::quat carry = body.rotation * glm::conjugate(frame.rotation);
                const float reach     = glm::length(glm::max(glm::abs(bounds.min), glm::abs(bounds.max)));
                const glm::vec3 bow(reach * (1.0f - std::min(1.0f, std::fabs(carry.w))));
                proxy.bounds = AABB{proxy.bounds.min - bow, proxy.bounds.max + bow};
            }
            tick.proxyOf[k] = static_cast<uint32_t>(tick.proxies.size());
            // What no contact pushes: static, kinematic, or another end's to move.
            if ((frame.invMass == 0.0f || !body.simulated) && !proxy.trigger) {
                tick.barriers.push_back(tick.proxyOf[k]);
            }
            tick.proxies.push_back(proxy);
        }
    }

    // Every tie goes by id, and the carry-over is kept by it: two bodies under one would mix.
    [[maybe_unused]] uint32_t shared = 0;
    VKM_ASSERT(unique(tick.ids, tick.idsSorted, shared), "two bodies share the id %u", shared);
}

void gatherJoints(
    Tick& tick,
    const std::vector<Body>& bodies,
    const std::vector<Part>& parts,
    std::vector<Joint>& joints
) {
    VKM_PHYSICS_ZONE("Physics/GatherJoints");

    tick.joints.clear();
    tick.jointedPairs.clear();

    // A fixed frame's synthetic body has no id, and its origin is its center.
    const auto idOf = [&](uint32_t body) {
        const std::vector<uint32_t>& ids = tick.ids;
        return body < ids.size() ? ids[body] : NO_BODY;
    };
    const auto centerOf = [&](uint32_t body) {
        const std::vector<BodyFrame>& frames = tick.bodyFrames;
        return body < frames.size() ? frames[body].model.center : glm::vec3(0.0f);
    };

    for (uint32_t j = 0; j < joints.size(); ++j) {
        Joint& joint = joints[j];
        VKM_ASSERT(
            unfit(joint, bodies, parts) == Unfit::None,
            "joint %u: %s",
            j,
            said(unfit(joint, bodies, parts))
        );

        const uint32_t bodyA = joint.bodyA;
        uint32_t bodyB = 0;
        glm::mat3 rotB(1.0f);
        if (joint.bodyB != NO_BODY) {
            bodyB = joint.bodyB;
            rotB  = glm::mat3_cast(tick.solverBodies[bodyB].rotation);
        } else {
            // No body: the joint holds to a fixed frame, a solver body past the real ones.
            SolverBody anchor;
            anchor.position = joint.fixedPosition;
            anchor.rotation = joint.fixedRotation;
            bodyB           = static_cast<uint32_t>(tick.solverBodies.size());
            tick.solverBodies.push_back(anchor);
            rotB = glm::mat3_cast(anchor.rotation);
        }

        const glm::mat3 rotA = glm::mat3_cast(tick.solverBodies[bodyA].rotation);

        JointConstraint constraint;
        constraint.joint = j;
        constraint.bodyA = bodyA;
        constraint.bodyB = bodyB;
        constraint.pair  = pairKey(idOf(bodyA), idOf(bodyB));
        constraint.id    = joint.id;
        // From each body's center of mass, which its solver position is; an anchor is authored from the origin.
        constraint.anchorA    = rotA * (joint.anchor - centerOf(bodyA));
        constraint.anchorB    = rotB * (joint.connectedAnchor - centerOf(bodyB));
        constraint.stiffness  = joint.stiffness;
        constraint.holdTorque = joint.holdTorque;

        if (joint.type == JointType::Distance) {
            // Unset: whatever the two were apart when the joint first ran.
            if (joint.distance >= 0.0f) {
                joint.resolvedDistance = joint.distance;
            } else if (joint.resolvedDistance < 0.0f) {
                const glm::vec3 worldA = tick.solverBodies[bodyA].position + constraint.anchorA;
                const glm::vec3 worldB = tick.solverBodies[bodyB].position + constraint.anchorB;
                joint.resolvedDistance = glm::length(worldB - worldA);
            }
            constraint.distance = joint.resolvedDistance;
        }

        if (!joint.collideConnected) {
            tick.jointedPairs.push_back(jointKey(constraint.bodyA, constraint.bodyB));
        }

        tick.joints.push_back(constraint);
    }

    // Sorted for the pairs' binary search (collides).
    std::sort(tick.jointedPairs.begin(), tick.jointedPairs.end());

    // Gauss-Seidel makes order part of the answer: by the bodies' ids and then the joint's, not the order joints came in.
    std::sort(tick.joints.begin(), tick.joints.end(), [](const JointConstraint& a, const JointConstraint& b) {
        return std::tie(a.pair, a.id, a.joint) < std::tie(b.pair, b.id, b.joint);
    });
    [[maybe_unused]] const JointConstraint* alike = nullptr;
    VKM_ASSERT(
        namedApart(tick.joints, alike),
        "joints %u and %u, from one body to one other, share the id %u: their order would decide the answer",
        alike->joint,
        alike[1].joint,
        alike->id
    );
}

void solve(
    Tick& tick,
    ContactCache& cache,
    JointCache& held,
    const std::vector<Body>& bodies,
    std::vector<Joint>& joints,
    const StepParams& params
) {
    VKM_PHYSICS_ZONE("Physics/Solve");
    VKM_PHYSICS_PLOT("Physics/Bodies",    static_cast<int64_t>(tick.ids.size()));
    VKM_PHYSICS_PLOT("Physics/Manifolds", static_cast<int64_t>(tick.manifolds.size()));
    {
        int64_t contacts = 0;
        for (const ContactManifold& manifold : tick.manifolds) contacts += manifold.count;
        VKM_PHYSICS_PLOT("Physics/Contacts", contacts);
    }

    // The angle a hold keeps is the pair's when this end began to step it, so a ragdoll an animation posed keeps the pose it was let go in.
    for (JointConstraint& constraint : tick.joints) {
        Joint& joint = joints[constraint.joint];
        if (!isIslandMember(tick, constraint.bodyA) && !isIslandMember(tick, constraint.bodyB)) {
            joint.heldResolved = false;
        } else if (!joint.heldResolved) {
            const glm::quat& a = tick.solverBodies[constraint.bodyA].rotation;
            joint.heldRotation = glm::conjugate(a) * tick.solverBodies[constraint.bodyB].rotation;
            joint.heldResolved = true;
        }
        constraint.heldRotation = joint.heldRotation;
    }

    // What a pair or a joint needed last step is what it needs now.
    tick.contactRows.resize(tick.manifolds.size());
    cache.seed(tick.manifolds, tick.contactRows, bodies);
    held.seed(tick.joints);
    solveStep(
        tick.solverBodies,
        tick.manifolds,
        tick.contactRows,
        tick.joints,
        tick.islands,
        tick.solveScratch,
        params.subSteps,
        params.dt
    );
    cache.record(tick.manifolds, tick.contactRows, bodies);
    held.record(tick.joints);
}

void publish(Tick& tick, std::vector<Body>& bodies, const StepParams& params) {
    VKM_PHYSICS_ZONE("Physics/Publish");

    for (size_t k = 0; k < bodies.size(); ++k) {
        Body& body = bodies[k];
        const SolverBody& solverBody = tick.solverBodies[k];
        const BodyFrame& frame = tick.bodyFrames[k];

        body.moved = false;

        if (!body.simulated) continue;

        // The solver did not move a body with no inverse mass: nothing to write back.
        if (frame.invMass == 0.0f) continue;
        if (body.sleeping) {
            // Whether its support is still there is its island's question.
            body.linearVelocity  = glm::vec3(0.0f);
            body.angularVelocity = glm::vec3(0.0f);
            continue;
        }

        placeHome(body, solverBody, frame.model.center);
        body.moved = true;
    }

    sleepIslands(tick, params.dt, params.replaying);
}

// A body's own fitness, whatever the step's gravity: the joint's unfit asks it of a joint's bodies.
Unfit unfitAlone(const Body& body, const std::vector<Part>& parts) {
    // A joint to the fixed frame is keyed by it in the body's place.
    if (body.id == NO_BODY) return Unfit::NoId;
    if (body.motion >= Motion::Count) return Unfit::NoMotion;
    // Not firstPart + partCount, which can wrap past the end into range.
    if (body.firstPart > parts.size() || body.partCount > parts.size() - body.firstPart) {
        return Unfit::PartsPastEnd;
    }
    const Part* own = parts.data() + body.firstPart;
    if (!finite(body, own)) return Unfit::NotFinite;
    if (!unitLength(body.rotation)) return Unfit::RotationNotUnit;
    if (body.motion == Motion::Dynamic && (body.mass < MIN_MASS || body.mass > MAX_MASS)) {
        return Unfit::MassRange;
    }
    if (body.linearDamping < 0.0f || body.angularDamping < 0.0f) return Unfit::DampingBelowZero;
    if (body.restitution < 0.0f || body.restitution > 1.0f) return Unfit::RestitutionRange;
    if (body.friction < 0.0f) return Unfit::FrictionBelowZero;
    for (uint32_t i = 0; i < body.partCount; ++i) {
        const Unfit why = unfit(own[i], body.motion);
        if (why != Unfit::None) return why;
    }
    // Where it lies, how fast its fastest point moves and how it turns, now that each part's numbers are sound.
    const AABB local  = bodyBounds(own, body.partCount);
    const AABB placed = transform(glm::mat3_cast(body.rotation), body.position, local);
    const bool inside = inWorld(body.position) && inWorld(placed.min) && inWorld(placed.max);
    if (!inside) return Unfit::PastExtent;
    if (body.motion != Motion::Static) {
        // A frozen body's spin is dropped as the step takes it.
        const bool spins = body.motion != Motion::Dynamic || !body.freezeRotation;
        const glm::quat toLocal = glm::conjugate(body.rotation);
        const glm::vec3 spin = spins ? toLocal * body.angularVelocity : glm::vec3(0.0f);
        if (fastestPoint(own, body.partCount, toLocal * body.linearVelocity, spin) > MAX_SPEED) {
            return Unfit::TooFast;
        }
    }
    if (body.motion == Motion::Dynamic && !body.freezeRotation && body.partCount > 0) {
        // Its mass scales every axis alike.
        const glm::vec3 inertia = MassModel::of(own, body.partCount, local).inertia(1.0f);
        const float hardest     = std::max({inertia.x, inertia.y, inertia.z});
        const float easiest     = std::min({inertia.x, inertia.y, inertia.z});
        if (hardest > easiest * MAX_INERTIA_SPREAD) {
            return Unfit::InertiaSpread;
        }
    }
    return Unfit::None;
}

} // namespace

const char* said(Unfit reason) {
    switch (reason) {
        case Unfit::None:                return "nothing";
        case Unfit::DtRange:             return "its dt is not past zero and at most MAX_DT";
        case Unfit::NoSubStep:           return "it asks no sub-step";
        case Unfit::GravityNotFinite:    return "its gravity is not of a finite length";
        case Unfit::NoId:                return "its id is NO_BODY";
        case Unfit::NoMotion:            return "its motion is none of Motion's";
        case Unfit::PartsPastEnd:        return "its parts run past the step's parts";
        case Unfit::NotFinite:           return "a NaN or an infinity among its numbers or its parts'";
        case Unfit::RotationNotUnit:     return "a rotation not of unit length";
        case Unfit::MassRange:           return "it is Dynamic with a mass outside MIN_MASS to MAX_MASS";
        case Unfit::DampingBelowZero:    return "a damping below zero";
        case Unfit::RestitutionRange:    return "a restitution outside 0 to 1";
        case Unfit::FrictionBelowZero:   return "a friction below zero";
        case Unfit::BoxSize:             return "a Box part's half-size is outside MIN_SIZE to MAX_EXTENT";
        case Unfit::CapsuleRadius:       return "a Capsule part's radius is outside MIN_SIZE to MAX_EXTENT";
        case Unfit::CapsuleHalfHeight:   return "a Capsule part's halfHeight is outside zero to MAX_EXTENT";
        case Unfit::NoMesh:              return "a Triangles part names no mesh";
        case Unfit::NoGrid:              return "a HeightGrid part names no grid";
        case Unfit::DynamicTriangles:    return "it is Dynamic with a part of triangles";
        case Unfit::NoShape:             return "its shape is none of Shape's";
        case Unfit::PastExtent:          return "it lies past MAX_EXTENT";
        case Unfit::TooFast:             return "a point of it moves faster than MAX_SPEED";
        case Unfit::InertiaSpread:
            return "it is Dynamic and turns about one axis past MAX_INERTIA_SPREAD times as readily as about another";
        case Unfit::PulledTooHard:
            return "it is Dynamic and the step's gravity at its gravityScale pulls it past MAX_ACCELERATION";
        case Unfit::NoSuchBody:          return "it names a body past the step's bodies";
        case Unfit::SelfHeld:            return "it holds a body to itself";
        case Unfit::NoJointType:         return "its type is none of JointType's";
        case Unfit::StiffnessRange:      return "a stiffness outside 0 to 1";
        case Unfit::HoldTorqueBelowZero: return "a holdTorque below zero";
        case Unfit::TooLong:             return "a distance longer than the world's diagonal";
        case Unfit::AnchorPastExtent:    return "an anchor or the fixed frame past MAX_EXTENT";
        case Unfit::AnchorSpread:        return "an anchor past MAX_ANCHOR_SPREAD off its body";
        case Unfit::RodOffBody:          return "a Distance joint fastened outside its Dynamic body's bound";
        case Unfit::Count:               break;
    }
    return "none of Unfit's";
}

Unfit unfit(const StepParams& params) {
    if (!(params.dt > 0.0f && params.dt <= MAX_DT)) return Unfit::DtRange;
    if (params.subSteps < 1) return Unfit::NoSubStep;
    // Its length, which each Dynamic body's pull is measured by: finite components can still overflow it.
    if (!std::isfinite(glm::length(params.gravity))) return Unfit::GravityNotFinite;
    return Unfit::None;
}

Unfit unfit(const Body& body, const std::vector<Part>& parts, const StepParams& params) {
    const Unfit why = unfitAlone(body, parts);
    if (why != Unfit::None) return why;
    // A pull sinks a body into what holds it (MAX_ACCELERATION); only a Dynamic body falls.
    const float pull = glm::length(params.gravity) * std::fabs(body.gravityScale);
    if (body.motion == Motion::Dynamic && !(pull <= MAX_ACCELERATION)) {
        return Unfit::PulledTooHard;
    }
    return Unfit::None;
}

Unfit unfit(const Joint& joint, const std::vector<Body>& bodies, const std::vector<Part>& parts) {
    if (joint.bodyA >= bodies.size() || (joint.bodyB != NO_BODY && joint.bodyB >= bodies.size())) {
        return Unfit::NoSuchBody;
    }
    if (joint.bodyA == joint.bodyB) return Unfit::SelfHeld;
    if (joint.type >= JointType::Count) return Unfit::NoJointType;
    if (!finite(joint)) return Unfit::NotFinite;
    if (!unitLength(joint.fixedRotation) || !unitLength(joint.heldRotation)) {
        return Unfit::RotationNotUnit;
    }
    if (joint.stiffness < 0.0f || joint.stiffness > 1.0f) return Unfit::StiffnessRange;
    if (joint.holdTorque < 0.0f) return Unfit::HoldTorqueBelowZero;
    if (joint.distance > WORLD_DIAGONAL || joint.resolvedDistance > WORLD_DIAGONAL) {
        return Unfit::TooLong;
    }
    // Each anchor where its body, or the fixed frame, places it.
    const auto placed = [&](uint32_t body, const glm::vec3& anchor) {
        if (body == NO_BODY) return joint.fixedPosition + joint.fixedRotation * anchor;
        return bodies[body].position + bodies[body].rotation * anchor;
    };
    const bool fixedOut = joint.bodyB == NO_BODY && !inWorld(joint.fixedPosition);
    const bool outA     = !inWorld(placed(joint.bodyA, joint.anchor));
    const bool outB     = !inWorld(placed(joint.bodyB, joint.connectedAnchor));
    if (fixedOut || outA || outB) {
        return Unfit::AnchorPastExtent;
    }
    // Of a body fit itself: one that is not is reported as itself.
    const auto tooFar = [&](uint32_t body, const glm::vec3& anchor) {
        if (body == NO_BODY || unfitAlone(bodies[body], parts) != Unfit::None) return false;
        return anchorSpread(bodies[body], parts, anchor) > MAX_ANCHOR_SPREAD;
    };
    if (tooFar(joint.bodyA, joint.anchor) || tooFar(joint.bodyB, joint.connectedAnchor)) {
        return Unfit::AnchorSpread;
    }
    // A rod fastened off a body that turns: its anchor, swung about the body's center, leaves the rod's line further a step than the rod's solve follows (docs/how-it-works.md, "The solver").
    const auto offBody = [&](uint32_t body, const glm::vec3& anchor) {
        if (body == NO_BODY || unfitAlone(bodies[body], parts) != Unfit::None) return false;
        const Body& held = bodies[body];
        // A body with no parts has no inverse inertia: nothing turns it.
        if (held.motion != Motion::Dynamic || held.freezeRotation || held.partCount == 0) return false;
        const AABB bounds = bodyBounds(parts.data() + held.firstPart, held.partCount);
        const glm::vec3 outside = glm::max(bounds.min - anchor, anchor - bounds.max);
        return std::max({outside.x, outside.y, outside.z}) > CONTACT_TOLERANCE;
    };
    const bool rod = joint.type == JointType::Distance;
    if (rod && (offBody(joint.bodyA, joint.anchor) || offBody(joint.bodyB, joint.connectedAnchor))) {
        return Unfit::RodOffBody;
    }
    return Unfit::None;
}

Body coasted(const Body& body, const std::vector<Part>& parts, const StepParams& params, float share) {
    VKM_ASSERT(unfit(params) == Unfit::None, "the step's params: %s", said(unfit(params)));
    VKM_ASSERT(
        unfit(body, parts, params) == Unfit::None,
        "body %u: %s",
        body.id,
        said(unfit(body, parts, params))
    );
    VKM_ASSERT(
        share >= 0.0f && share <= 1.0f,
        "a share of a step of %g, not 0 to 1",
        static_cast<double>(share)
    );

    Body ahead = body;
    wakeLaunched(ahead);
    // Only what the step moves; nothing at all through no time, not even rounded through its center.
    const bool moves = ahead.motion == Motion::Dynamic && ahead.simulated && !ahead.sleeping;
    if (!moves || share == 0.0f) return body;

    const Part* own = parts.data() + body.firstPart;
    const BodyFrame frame = frameOf(ahead, own, bodyBounds(own, body.partCount), params);
    SolverBody solverBody = solverBodyOf(ahead, frame, params);
    // No pull: what holds a body against it is its contacts, which a coast has none of.
    solverBody.pull = glm::vec3(0.0f);
    coast(solverBody, params.subSteps, params.dt, share);
    placeHome(ahead, solverBody, frame.model.center);
    return ahead;
}

struct Stepper::State {
    Tick         tick;          ///< This step's working state, and what it found, read until the next
    RestingPairs resting;       ///< What held still through the last step, for the narrowphase
    ContactCache contactCache;  ///< What held each pair last step, to start this one from
    JointCache   jointCache;    ///< What held each joint last step, alike
};

Stepper::Stepper() : m_state(std::make_unique<State>()) {}

Stepper::~Stepper() = default;

void Stepper::step(
    std::vector<Body>& bodies,
    const std::vector<Part>& parts,
    std::vector<Joint>& joints,
    const StepParams& params,
    Workers& workers
) {
    VKM_PHYSICS_ZONE("Physics/Step");
    VKM_ASSERT(unfit(params) == Unfit::None, "the step's params: %s", said(unfit(params)));

    Tick& tick = m_state->tick;

    prepare(tick, bodies, parts, params);

    // Before the broadphase, which skips pairs a joint holds.
    gatherJoints(tick, bodies, parts, joints);

    broadphase(tick);

    narrowphase(tick, m_state->resting, params.replaying, workers);

    buildIslands(tick);

    solve(tick, m_state->contactCache, m_state->jointCache, bodies, joints, params);

    holdFastBodies(tick, params.dt);

    publish(tick, bodies, params);
}

void Stepper::forget() {
    m_state->contactCache.clear();
    m_state->jointCache.clear();
    m_state->resting.pairs.clear();
    m_state->resting.manifolds.clear();
}

const std::vector<ContactManifold>& Stepper::manifolds() const {
    return m_state->tick.manifolds;
}

const std::vector<Touch>& Stepper::touching() const {
    return m_state->tick.touching;
}

} // namespace Vkm::Physics
