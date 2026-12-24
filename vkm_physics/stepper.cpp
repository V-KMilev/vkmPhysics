#include "vkm_physics/stepper.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <initializer_list>
#include <limits>
#include <memory>
#include <tuple>
#include <utility>
#include <vector>

#include <glm/glm.hpp>
#include <glm/gtc/quaternion.hpp>

#include "vkm_log/assert.h"

#include "vkm_physics/detail/body_frame.h"
#include "vkm_physics/detail/fast_bodies.h"
#include "vkm_physics/detail/islands.h"
#include "vkm_physics/detail/joint_cache.h"
#include "vkm_physics/detail/mass_model.h"
#include "vkm_physics/detail/pairs.h"
#include "vkm_physics/detail/profile.h"
#include "vkm_physics/detail/shapes.h"
#include "vkm_physics/detail/solver.h"
#include "vkm_physics/detail/step_contacts.h"
#include "vkm_physics/detail/tick.h"
#include "vkm_physics/geometry/bounds.h"
#include "vkm_physics/geometry/rotation.h"
#include "vkm_physics/tolerance.h"

namespace Vkm::Physics {

namespace {

constexpr float ROD_END = 4.0f;  ///< A body's mass over the mass at the end of a thin rod, 1 + 3: the check holds that end. A body that stands on one corner sinks up to 7 times a ball's sink (docs/how-it-works.md, "Why these limits")

constexpr float spacingAt(float x) {
    // Right for an x of 1 or more.
    float spacing = std::numeric_limits<float>::epsilon();
    for (float top = 2.0f; top <= x; top *= 2.0f) spacing *= 2.0f;
    return spacing;
}

static_assert(ROD_END * DEEPEST_SINK < MAX_SINK, "the end of a resting rod sinks past MAX_SINK");
static_assert(MAX_ACCELERATION * MAX_DT * MAX_DT < CORE_SIZE * MIN_SIZE, "a body let go while it touches another counts as a fast one");
static_assert(spacingAt(MAX_EXTENT) < CONTACT_TOLERANCE, "at the world's edge rounding moves a point by more than CONTACT_TOLERANCE");
static_assert(2.0f * MAX_ACCELERATION * MAX_DT * MAX_DT < RESTITUTION_THRESHOLD * MAX_DT, "an approach fast enough to bounce leaves a gap that a pair keeps open past the step");

AABB sweptBy(const AABB& bounds, const glm::vec3& sweep) {
    return AABB{bounds.min + glm::min(sweep, glm::vec3(0.0f)), bounds.max + glm::max(sweep, glm::vec3(0.0f))};
}

// The bounds of a box or a capsule reach along @p sweep, as far as the body's own pull carries it in the step.
void placeParts(
    ColliderProxy& proxy,
    const glm::vec3& position,
    const glm::quat& rotation,
    const glm::vec3& sweep,
    Tick& tick
) {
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
                // A capsule's segment runs along its body's own Y axis.
                const glm::vec3 axis = r[1] * part.halfHeight;
                const glm::vec3 a    = center - axis;
                const glm::vec3 b    = center + axis;
                tick.shapeCapsules.push_back({a, b, part.radius});
                const glm::vec3 grow(part.radius);
                tick.shapeCapsuleBounds.push_back(sweptBy({glm::min(a, b) - grow, glm::max(a, b) + grow}, sweep));
                enclose(tick.shapeCapsuleBounds.back());
                break;
            }
            case Shape::Triangles:
            case Shape::HeightGrid:
                proxy.hasTriangles = true;
                enclose(transform(r, center, partBounds(part)));
                break;
            case Shape::Box: {
                tick.shapeBoxes.push_back({center, {r[0], r[1], r[2]}, part.halfExtents});
                const AABB local{-part.halfExtents, part.halfExtents};
                tick.shapeBoxBounds.push_back(sweptBy(transform(r, center, local), sweep));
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

// What speeds a body up in a step: gravity at its gravityScale, and its own acceleration.
glm::vec3 pullOf(const Body& body, const StepParams& params) {
    return params.gravity * body.gravityScale + body.acceleration;
}

bool finite(const Body& body, const Part* parts) {
    // A NaN would break the broadphase's sort, or show only later and far from its cause.
    if (!componentsFinite(body.position) || !componentsFinite(body.rotation)) return false;
    if (body.motion != Motion::Static && !componentsFinite(body.linearVelocity)) return false;
    if (!componentsFinite(body.surfaceVelocity) || !componentsFinite(body.acceleration)) return false;
    if (!componentsFinite(spinHeld(body))) return false;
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
    // Even a number this type of joint does not read, so that a NaN is always reported where it stands.
    if (!componentsFinite(joint.anchor) || !componentsFinite(joint.connectedAnchor)) return false;
    if (!componentsFinite(joint.fixedPosition) || !componentsFinite(joint.fixedRotation)) return false;
    if (!componentsFinite(joint.heldRotation)) return false;
    return allFinite({joint.distance, joint.stiffness, joint.holdTorque, joint.holdHertz, joint.resolvedDistance});
}

bool unitLength(const glm::quat& rotation) {
    return std::fabs(glm::dot(rotation, rotation) - 1.0f) <= UNIT_SLACK;
}

bool sized(float size) {
    return size >= MIN_SIZE && size <= MAX_EXTENT;
}

bool inWorld(const glm::vec3& point) {
    return glm::all(glm::lessThanEqual(glm::abs(point), glm::vec3(MAX_EXTENT)));
}

constexpr float SQRT_3 = 1.7320508075688772f;  ///< The diagonal of a unit cube

constexpr float WORLD_DIAGONAL = 2.0f * SQRT_3 * MAX_EXTENT;

Unfit unfit(const Part& part, Motion motion) {
    // Two parts made of triangles never collide, so a Dynamic one would fall through a floor of triangles.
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
    // Only a value outside the enum gets here.
    return Unfit::NoShape;
}

// How much more easily a push at @p anchor, in @p body's frame, turns the body than moves it, summed over the two directions across the lever arm.
float anchorSpread(const Body& body, const std::vector<Part>& parts, const glm::vec3& anchor) {
    if (!canBeTurned(body)) return 0.0f;
    const Part* own = parts.data() + body.firstPart;
    const MassModel model = MassModel::of(own, body.partCount, bodyBounds(own, body.partCount));
    const glm::vec3 turn = inverseInertiaLocal(body, model);
    // All terms have the same sign: they cannot make a NaN of an arm too long for a float.
    const glm::vec3 arm = anchor - model.center;
    const glm::vec3 sq  = arm * arm;
    return body.mass * (turn.x * (sq.y + sq.z) + turn.y * (sq.x + sq.z) + turn.z * (sq.x + sq.y));
}

[[maybe_unused]] bool unique(
    const std::vector<uint32_t>& ids,
    std::vector<uint32_t>& scratch,
    uint32_t& shared
) {
    scratch.assign(ids.begin(), ids.end());
    std::sort(scratch.begin(), scratch.end());
    const auto twice = std::adjacent_find(scratch.begin(), scratch.end());
    if (twice == scratch.end()) return true;
    shared = *twice;
    return false;
}

[[maybe_unused]] bool namedApart(const std::vector<JointConstraint>& joints, const JointConstraint*& first) {
    // The joints are sorted by pair and id, so two alike are neighbors.
    const auto alike = [](const JointConstraint& a, const JointConstraint& b) {
        return a.pair == b.pair && a.id == b.id;
    };
    const auto twice = std::adjacent_find(joints.begin(), joints.end(), alike);
    if (twice == joints.end()) return true;
    first = &*twice;
    return false;
}

// A body's velocities are zeroed as it falls asleep, so a sleeping body with one was launched by its caller. A spin that the step drops wakes nothing.
void wakeLaunched(Body& body) {
    const glm::vec3 still(0.0f);
    const bool moving = body.linearVelocity != still || spinHeld(body) != still;
    if (!body.sleeping || body.motion == Motion::Static || !moving) return;
    body.sleeping   = false;
    body.sleepTimer = 0.0f;
}

void placeStart(BodyFrame& frame, const Body& body, const StepParams& params) {
    // A body that its caller moves is handed in where this step's move ends. The step takes the move back, so that contacts are found where it starts.
    frame.position = body.position;
    frame.rotation = body.rotation;
    const bool fixed   = body.motion == Motion::Static;
    const bool carried = !fixed && (body.motion == Motion::Kinematic || !body.simulated);
    if (carried) {
        frame.position = body.position - body.linearVelocity * params.dt;
        // Turned back just as the sub-steps turn it forward. Without a spin it keeps its rotation to the bit.
        frame.rotation = turned(body.rotation, spinHeld(body), -params.dt);
    }
}

BodyFrame frameOf(const Body& body, const Part* own, const AABB& bounds, const StepParams& params) {
    BodyFrame frame;
    frame.model   = MassModel::of(own, body.partCount, bounds);
    frame.invMass = body.motion == Motion::Dynamic ? 1.0f / body.mass : 0.0f;
    {
        // The furthest corner of the bound from the center of mass.
        const glm::vec3 low  = glm::abs(bounds.min - frame.model.center);
        const glm::vec3 high = glm::abs(bounds.max - frame.model.center);
        frame.reach = glm::length(glm::max(low, high));
    }
    placeStart(frame, body, params);
    return frame;
}

// The solver's body stands at the center of mass and has that point's velocity; the caller's are those of the origin.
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
    const bool frozen = body.sleeping || frame.invMass == 0.0f || !body.simulated;
    solverBody.invMass = frozen ? 0.0f : frame.invMass;
    if (!frozen) {
        solverBody.invInertiaLocal = inverseInertiaLocal(body, frame.model);
        solverBody.axes            = glm::mat3_cast(body.rotation);
    }
    solverBody.began          = frame.rotation;
    solverBody.pull           = pullOf(body, params);
    solverBody.linearDamping  = body.linearDamping;
    solverBody.angularDamping = body.angularDamping;
    solverBody.restitution    = body.restitution;
    solverBody.friction       = body.friction;
    solverBody.surface        = body.surfaceVelocity;
    // The spins that leave its surface where it is: of a single capsule, the one about its axis; of a single ball, every one.
    if (frame.model.capsule) {
        solverBody.freeAxis = frame.rotation * glm::vec3(0.0f, 1.0f, 0.0f);
        solverBody.spine    = frame.model.halfHeight;
    }
    return solverBody;
}

// The inverse of solverBodyOf.
void placeHome(Body& body, const SolverBody& solverBody, const glm::vec3& center) {
    const glm::vec3 offset = solverBody.rotation * center;
    body.linearVelocity  = solverBody.linearVelocity - glm::cross(solverBody.angularVelocity, offset);
    body.angularVelocity = solverBody.angularVelocity;
    body.position        = solverBody.position - offset;
    body.rotation        = solverBody.rotation;
}

// Carry @p body on by @p share of a step, as a step moves a body that nothing touches. It writes the start pose of @p frame.
void coastStep(Body& body, BodyFrame& frame, const StepParams& params, float share) {
    placeStart(frame, body, params);
    SolverBody solverBody = solverBodyOf(body, frame, params);
    // What held it in the last step still does.
    if (body.held) solverBody.pull = glm::vec3(0.0f);
    coast(solverBody, params.subSteps, params.dt, share);
    placeHome(body, solverBody, frame.model.center);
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
    tick.sweeps.clear();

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

        const AABB bounds     = bodyBounds(own, body.partCount);
        const BodyFrame frame = frameOf(body, own, bounds, params);

        tick.ids.push_back(body.id);
        tick.bodyFrames.push_back(frame);
        tick.proxyOf.push_back(NO_PROXY);
        tick.solverBodies.push_back(solverBodyOf(body, frame, params));
        const SolverBody& made = tick.solverBodies.back();
        tick.sweeps.push_back(made.invMass > 0.0f ? made.pull * (params.dt * params.dt) : glm::vec3(0.0f));

        if (body.collides) {
            ColliderProxy proxy;
            proxy.body      = k;
            proxy.firstPart = body.firstPart;
            proxy.partCount = body.partCount;
            proxy.trigger   = body.trigger;
            // In a replay only the bodies that this program simulates can move.
            proxy.immovable    = frame.invMass == 0.0f || (params.replaying && !body.simulated);
            proxy.fixed        = body.motion == Motion::Static;
            proxy.layer        = body.layer;
            proxy.collidesWith = body.collidesWith;
            placeParts(proxy, frame.position, frame.rotation, tick.sweeps[k], tick);
            // The bound covers the end of the move too, and how far a turning point bows out of the line between: at most the reach times 1 - cos(half the turn).
            if (frame.position != body.position || frame.rotation != body.rotation) {
                proxy.bounds.expand(transform(glm::mat3_cast(body.rotation), body.position, bounds));
                const glm::quat carry = body.rotation * glm::conjugate(frame.rotation);
                const float reach     = glm::length(glm::max(glm::abs(bounds.min), glm::abs(bounds.max)));
                const glm::vec3 bow(reach * (1.0f - std::min(1.0f, std::fabs(carry.w))));
                proxy.bounds = AABB{proxy.bounds.min - bow, proxy.bounds.max + bow};
            }
            tick.proxyOf[k] = static_cast<uint32_t>(tick.proxies.size());
            // What no contact pushes is a barrier to a fast body.
            if ((frame.invMass == 0.0f || !body.simulated) && !proxy.trigger) {
                tick.barriers.push_back(tick.proxyOf[k]);
            }
            tick.proxies.push_back(proxy);
        }
    }

    tick.stirred.assign(bodies.size(), 0);
    tick.contacts.gravity = params.gravity;

    // Every tie is broken by id, and what a step hands the next is found by it.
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

    // A fixed frame's solver body has no id, and its origin is its center.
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
            // A fixed frame gets a solver body after the real ones.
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
        // From the center of mass; the caller gives it from the body's origin.
        constraint.anchorA    = rotA * (joint.anchor - centerOf(bodyA));
        constraint.anchorB    = rotB * (joint.connectedAnchor - centerOf(bodyB));
        constraint.stiffness  = joint.stiffness;
        constraint.holdTorque = joint.holdTorque;
        constraint.holdHertz  = joint.holdHertz;

        if (joint.type == JointType::Distance) {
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

    // Sorted for collides' search.
    std::sort(tick.jointedPairs.begin(), tick.jointedPairs.end());

    // The joints are solved one after another, so their order changes the result. It must never depend on the order they came in.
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
    JointCache& held,
    std::vector<Joint>& joints,
    const StepParams& params,
    Workers& workers
) {
    VKM_PHYSICS_ZONE("Physics/Solve");
    VKM_PHYSICS_PLOT("Physics/Bodies",    static_cast<int64_t>(tick.ids.size()));
    VKM_PHYSICS_PLOT("Physics/Manifolds", static_cast<int64_t>(tick.contacts.manifolds.size()));
    {
        int64_t contacts = 0;
        for (const ContactManifold& manifold : tick.contacts.manifolds) contacts += manifold.count;
        VKM_PHYSICS_PLOT("Physics/Contacts", contacts);
    }

    // A hold keeps the angle the two bodies had when this program first stepped them.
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

    held.seed(tick.joints);
    solveIslands(tick, params.subSteps, params.bouncePasses, params.dt, workers);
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

        if (frame.invMass == 0.0f) continue;
        if (body.sleeping) {
            // buildIslands checks for its whole island that what it lies on is still there.
            body.linearVelocity  = glm::vec3(0.0f);
            body.angularVelocity = glm::vec3(0.0f);
            continue;
        }

        placeHome(body, solverBody, frame.model.center);
        body.moved = true;
    }

    // Held against gravity by a contact that touched or a joint. An index past the real bodies is a fixed frame.
    for (Body& body : bodies) body.held = false;
    for (const StepPair& pair : tick.contacts.pairs) {
        if (!pair.touched || pair.manifoldCount == 0) continue;
        bodies[pair.bodyA].held = true;
        bodies[pair.bodyB].held = true;
    }
    for (const JointConstraint& joint : tick.joints) {
        bodies[joint.bodyA].held = true;
        if (joint.bodyB < bodies.size()) bodies[joint.bodyB].held = true;
    }

    sleepIslands(tick, params.dt, params.replaying);
}

// PastExtent or TooFast when a step carried the body out of the domain, else None. The body's numbers must be sound; @p local is the bound of its parts.
Unfit carriedOut(const Body& body, const Part* own, const AABB& local) {
    const AABB placed = transform(glm::mat3_cast(body.rotation), body.position, local);
    const bool inside = inWorld(body.position) && inWorld(placed.min) && inWorld(placed.max);
    if (!inside) return Unfit::PastExtent;
    if (body.motion != Motion::Static) {
        const glm::quat toLocal  = glm::conjugate(body.rotation);
        const glm::vec3 velocity = toLocal * body.linearVelocity;
        const glm::vec3 spin     = toLocal * spinHeld(body);
        if (std::max(glm::length(velocity), fastestPoint(own, body.partCount, velocity, spin)) > MAX_SPEED) {
            return Unfit::TooFast;
        }
    }
    return Unfit::None;
}

// A quick and safe test before carriedOut, by one sphere around the body's origin, which holds the body's bound. Only rounding can make the two disagree: each rounding moves a number by at most half a float's epsilon, and the two round a speed at most 50 times between them, 10 here and 40 where carriedOut turns the velocities and adds the spin at each corner, and a place fewer.
bool surelyInside(const Body& body, const BodyFrame& frame) {
    const float slack   = 1.0f - 50.0f * 0.5f * std::numeric_limits<float>::epsilon();
    const float around  = glm::length(frame.model.center) + frame.reach;
    const glm::vec3 far = glm::abs(body.position) + around;
    const float fastest = glm::length(body.linearVelocity) + glm::length(body.angularVelocity) * around;
    return std::max({far.x, far.y, far.z}) <= MAX_EXTENT * slack && fastest <= MAX_SPEED * slack;
}

// Whether a body is fit by itself, whatever the step's gravity.
Unfit unfitAlone(const Body& body, const std::vector<Part>& parts) {
    if (body.id == NO_BODY) return Unfit::NoId;
    if (body.motion >= Motion::Count) return Unfit::NoMotion;
    // firstPart + partCount could overflow and come out in range.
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
    if (glm::length(body.surfaceVelocity) > MAX_SPEED) return Unfit::SurfaceTooFast;
    for (uint32_t i = 0; i < body.partCount; ++i) {
        const Unfit why = unfit(own[i], body.motion);
        if (why != Unfit::None) return why;
    }
    // Only now are the numbers of each part known to be sound.
    const AABB local = bodyBounds(own, body.partCount);
    const Unfit out  = carriedOut(body, own, local);
    if (out != Unfit::None) return out;
    if (canBeTurned(body)) {
        // The mass scales all three moments alike.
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
        case Unfit::TooFewSubSteps:      return "its sub-steps are fewer than MIN_SUB_STEPS";
        case Unfit::TooFewBouncePasses:  return "its bounce passes are fewer than one";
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
        case Unfit::SurfaceTooFast:      return "its surface runs faster than MAX_SPEED";
        case Unfit::InertiaSpread:
            return "it is Dynamic and turns about one axis past MAX_INERTIA_SPREAD times as readily as about another";
        case Unfit::PulledTooHard:
            return "it is Dynamic and its pull, the step's gravity at its gravityScale and its acceleration, is past MAX_ACCELERATION";
        case Unfit::NoSuchBody:          return "it names a body past the step's bodies";
        case Unfit::SelfHeld:            return "it holds a body to itself";
        case Unfit::NoJointType:         return "its type is none of JointType's";
        case Unfit::StiffnessRange:      return "a stiffness outside 0 to 1";
        case Unfit::HoldTorqueBelowZero: return "a holdTorque below zero";
        case Unfit::HoldHertzRange:      return "a holdHertz not above zero";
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
    if (params.subSteps < MIN_SUB_STEPS) return Unfit::TooFewSubSteps;
    if (params.bouncePasses < 1) return Unfit::TooFewBouncePasses;
    // The length of gravity can overflow even when each component is finite.
    if (!std::isfinite(glm::length(params.gravity))) return Unfit::GravityNotFinite;
    return Unfit::None;
}

Unfit unfit(const Body& body, const std::vector<Part>& parts, const StepParams& params) {
    const Unfit why = unfitAlone(body, parts);
    if (why != Unfit::None) return why;
    if (body.motion == Motion::Dynamic && !(glm::length(pullOf(body, params)) <= MAX_ACCELERATION)) {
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
    if (!(joint.holdHertz > 0.0f)) return Unfit::HoldHertzRange;
    if (joint.distance > WORLD_DIAGONAL || joint.resolvedDistance > WORLD_DIAGONAL) {
        return Unfit::TooLong;
    }
    VKM_ASSERT(
        unfitAlone(bodies[joint.bodyA], parts) == Unfit::None
            && (joint.bodyB == NO_BODY || unfitAlone(bodies[joint.bodyB], parts) == Unfit::None),
        "a joint of body %u is asked about before its bodies pass unfit",
        bodies[joint.bodyA].id
    );
    // In the world.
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
    const auto tooFar = [&](uint32_t body, const glm::vec3& anchor) {
        return body != NO_BODY && anchorSpread(bodies[body], parts, anchor) > MAX_ANCHOR_SPREAD;
    };
    if (tooFar(joint.bodyA, joint.anchor) || tooFar(joint.bodyB, joint.connectedAnchor)) {
        return Unfit::AnchorSpread;
    }
    // Whether a rod is fastened outside a body that can turn: such an anchor swings off the rod's line faster than the solve follows (docs/how-it-works.md, "The solver").
    const auto offBody = [&](uint32_t body, const glm::vec3& anchor) {
        if (body == NO_BODY || !canBeTurned(bodies[body])) return false;
        const Body& held = bodies[body];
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

Body coasted(const Body& body, const std::vector<Part>& parts, const StepParams& params, float steps) {
    VKM_ASSERT(unfit(params) == Unfit::None, "the step's params: %s", said(unfit(params)));
    VKM_ASSERT(
        unfit(body, parts, params) == Unfit::None,
        "body %u: %s",
        body.id,
        said(unfit(body, parts, params))
    );
    // From 2^23 on, a float holds whole numbers only, and the share of a step would be lost.
    VKM_ASSERT(
        steps >= 0.0f && steps < 0x1p23f,
        "a coast of %g steps, not 0 to 2^23",
        static_cast<double>(steps)
    );

    Body ahead = body;
    wakeLaunched(ahead);
    // Even a move of zero would round the body.
    const bool moves = ahead.motion == Motion::Dynamic && ahead.simulated && !ahead.sleeping;
    if (!moves || steps == 0.0f) return body;

    const Part* own   = parts.data() + body.firstPart;
    const AABB bounds = bodyBounds(own, body.partCount);
    BodyFrame frame   = frameOf(ahead, own, bounds, params);
    // Stop when a whole step carries the body out of the domain, as a step leaves such a body to its caller.
    const int whole = static_cast<int>(steps);
    for (int step = 0; step < whole; ++step) {
        coastStep(ahead, frame, params, 1.0f);
        if (!surelyInside(ahead, frame) && carriedOut(ahead, own, bounds) != Unfit::None) return ahead;
    }
    const float share = steps - static_cast<float>(whole);
    if (share > 0.0f) coastStep(ahead, frame, params, share);
    return ahead;
}

struct Stepper::State {
    Tick         tick;
    StepContacts last;              ///< The last step's, for this one to start from
    StepContacts live;              ///< While replayed is set: those of the last step before the replay
    bool         replayed = false;  ///< Whether the last step was a replay's
    JointCache   jointCache;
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

    // Before the broadphase, which leaves out the pairs that a joint keeps from colliding.
    gatherJoints(tick, bodies, parts, joints);

    broadphase(tick);

    narrowphase(tick, m_state->last, workers);

    // A replay wakes nothing: the next step that is none asks what changed since the last one before the replay.
    if (!params.replaying) findStirred(tick, joints, m_state->replayed ? m_state->live : m_state->last, m_state->replayed);

    buildIslands(tick);

    solve(tick, m_state->jointCache, joints, params, workers);

    holdFastBodies(tick, params.dt);

    listTouches(tick, params.replaying);

    publish(tick, bodies, params);

    if (params.replaying && !m_state->replayed) std::swap(m_state->live, m_state->last);
    m_state->replayed = params.replaying;
    std::swap(tick.contacts, m_state->last);
}

void Stepper::forget() {
    // With no pairs left nothing finds the manifolds.
    m_state->last.pairs.clear();
    m_state->last.serial = 0;
    m_state->live.serial = 0;
    m_state->jointCache.clear();
    m_state->tick.touching.clear();
    m_state->tick.touchingContacts.clear();
}

const std::vector<ContactManifold>& Stepper::manifolds() const {
    return m_state->tick.touchingContacts;
}

const std::vector<Touch>& Stepper::touching() const {
    return m_state->tick.touching;
}

} // namespace Vkm::Physics
