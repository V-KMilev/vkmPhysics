#pragma once

#include <cstdint>
#include <vector>

#include <glm/glm.hpp>
#include <glm/gtc/quaternion.hpp>

#include "vkm_physics/collision/contact.h"

namespace Vkm::Physics {

struct JointConstraint;

inline constexpr float RESTITUTION_THRESHOLD = 1.0f;  ///< Below this approach speed, m/s, as the bodies came into the step before its pull, a manifold's contacts do not bounce, however elastic they are; past it the manifold is struck (ManifoldRows::struck): the fastest of its points decides for all of them.

inline constexpr int COMPRESSION_PASSES = 45;  ///< The passes that find what stops a bounce's approach over its island, its points a manifold at once, pushing the bodies' velocities in double: the middle, by ratio, of the counts run whose struck sweep makes no energy, 32, 45 and 64, over 4,096 seeds of the domain and 4,096 inside the engine's needs (at 16 three made up to 1.1e-3 of what came in, at 24 one 1.8e-4, at 128 one 5.5e-5). In double the sweep's rounding stays inside its grant at those counts (in float a stack's grew with the count, past the grant at every one); a joint in the island still solves in float. A stack's passes reach the answer slowly, from below: a ball bounced off six crates at restitution 1 leaves at 4.71 m/s of 5.

inline constexpr float MAX_RECOVERY_SPEED = 3.0f;  ///< Ceiling on the separation speed, m/s, penetration recovery may ask for. Recovery scales with depth, so a deep overlap (a body made inside another) would launch. Box2D's: the domain's sweeps hold it from 0.75 to 3 (1,024 seeds of each kind) and at 6 two fast bodies made energy; lower, a landing only lifts out slower, which their window at depth follows (liftTime), so no lower edge shows.

/**
 * @brief Per-tick dynamic state the solver reads and writes, by index.
 *
 * invMass == 0 marks a body this solve must not move (static, kinematic, asleep, or another end's): infinite mass to contacts, never pushed.
 */
struct SolverBody {
    glm::vec3 position = {0.0f, 0.0f, 0.0f};  ///< Its mass's center (MassModel), world space: where the step began it, and once the solve ends, where it moved it.

    glm::quat rotation = {1.0f, 0.0f, 0.0f, 0.0f};  ///< World orientation, as handed in and then as each sub-step leaves it: began turned by turnSoFar.

    glm::vec3 linearVelocity  = {0.0f, 0.0f, 0.0f};
    glm::vec3 angularVelocity = {0.0f, 0.0f, 0.0f};
    glm::vec3 beganVelocity   = {0.0f, 0.0f, 0.0f};  ///< linearVelocity as the step began, against which the fast-body hold reads how much of the step's pull the body kept

    glm::vec3 pull           = {0.0f, 0.0f, 0.0f};  ///< What gravity adds to its velocity a second, at its gravityScale
    float     linearDamping  = 0.0f;                ///< Its velocity's bleed a second, copied by prepare
    float     angularDamping = 0.0f;                ///< Its spin's, alike

    glm::vec3 travel    = {0.0f, 0.0f, 0.0f};        ///< How far the solve has moved its center this step: kept apart from position, so a sub-step's move is not rounded to a far world's spacing
    glm::quat began     = {1.0f, 0.0f, 0.0f, 0.0f};  ///< Its rotation as the step began
    glm::quat turnSoFar = {1.0f, 0.0f, 0.0f, 0.0f};  ///< What the step has turned it by so far: kept apart from rotation, so a sub-step's small turn is not rounded to rotation's spacing, which an anchor far off would carry
    glm::mat3 turnedBy  = glm::mat3(1.0f);           ///< turnSoFar as a matrix: a joint's anchor, and a contact's point on what is not round, turn with it

    glm::vec3 freeAxis = {0.0f, 0.0f, 0.0f};  ///< A lone capsule's or ball's axis, world space, as the step began: a spin about it moves no point of its surface. Zero for none
    float     spine    = 0.0f;                ///< A lone capsule's halfHeight, zero for a ball: its surface is round about the segment of its axis this long either way, so a contact on it lies opposite its normal from that segment, whichever way it turns
    glm::vec3 turn     = {0.0f, 0.0f, 0.0f};  ///< The turn the step gave it, an axis times its angle, however far: its sub-steps' spins summed as they go, then their turns composed and as many whole turns past as that sum, for the fast-body hold, which follows the body to where the solve left it

    glm::vec3 invInertiaLocal = {0.0f, 0.0f, 0.0f};  ///< Its inverse moments of inertia about its own axes, where its tensor is diagonal (MassModel)
    glm::mat3 axes            = glm::mat3(1.0f);     ///< Its own axes in the world, at its rotation as each sub-step leaves it, which its inverse inertia is taken in (spinOf)
    float     invMass         = 0.0f;                ///< 0 == not moved by this solve

    float restitution = 0.0f;  ///< The body's restitution, copied by prepare
    float friction    = 0.0f;  ///< The body's friction, copied by prepare
};

/// What the solve works one contact with, beside the Contact the narrowphase found: its axes built once a step, its arms, masses and turns again as each sub-step turns its bodies, read by every pass.
struct ContactRow {
    glm::vec3 rA              = {0.0f, 0.0f, 0.0f};  ///< Lever arm from A's center of mass to its surface at the point, as A's surface has turned this step
    glm::vec3 rB              = {0.0f, 0.0f, 0.0f};  ///< And from B's to its own
    glm::vec3 beganA          = {0.0f, 0.0f, 0.0f};  ///< rA as the step began
    glm::vec3 beganB          = {0.0f, 0.0f, 0.0f};  ///< rB as the step began
    glm::vec3 spineA          = {0.0f, 0.0f, 0.0f};  ///< The share of beganA that turns with A: all of it on a surface that is not round, the point of its spine under the contact on a lone capsule, none on a lone ball
    glm::vec3 spineB          = {0.0f, 0.0f, 0.0f};  ///< And of beganB with B
    glm::vec3 tangent1        = {0.0f, 0.0f, 0.0f};  ///< Friction's first axis, fixed for the step (docs/how-it-works.md, "The solver")
    glm::vec3 tangent2        = {0.0f, 0.0f, 0.0f};  ///< Its second
    glm::vec3 warmFriction    = {0.0f, 0.0f, 0.0f};  ///< Last step's friction, a world vector, until this step's axes take it (ContactCache::seed)
    float     tangentImpulse1 = 0.0f;                ///< Accumulated along tangent1: a sub-step's while the solve runs, the step's after
    float     tangentImpulse2 = 0.0f;                ///< And along tangent2
    glm::vec3 stepImpulse     = {0.0f, 0.0f, 0.0f};  ///< The step's impulses so far, its sub-steps' summed: along the normal, tangent1 and tangent2
    float     normalMass      = 0.0f;
    glm::vec3 tangentMass     = {0.0f, 0.0f, 0.0f};  ///< Friction's mass across both axes at once, its symmetric 2x2's entries (tangent1's, both's, tangent2's): solved one axis at a time, a long body's spin about its length, which a push along either axis turns, would take both pushes and overshoot
    float     slideMass       = 0.0f;                ///< One mass for both axes, their mean's, which a slide past the cone is taken by, so it rubs against the slip whichever way it runs
    glm::vec3 turnA[3]        = {};                  ///< A's spin per unit push at rA along the normal, tangent1 and tangent2 (spinOf): taken once a sub-step, so a pass applies a push in three products
    glm::vec3 turnB[3]        = {};                  ///< And B's at rB
    float     leastImpulse    = 0.0f;                ///< A bounce's floor, held with the first sub-step's warm start and in its passes: in a bounce's island, the impulse that stopped its approach, restitution's share of it again, and what stops the approach that share leaves
    float     bound           = 0.0f;                ///< What a bounce's second phase holds leastImpulse to at least: the impulse that stopped its approach and restitution's share of it again
};

/// One manifold's normal rows as one system, in double, as a bounce and each pass stop them together (solver.cpp): its geometry and response hold for every pass at one pose, its approach is each pass's.
struct ContactBlock {
    /// Its points, as many as its manifold's.
    int count = 0;
    /// Each point's normal.
    glm::dvec3 normal[MAX_CONTACTS_PER_MANIFOLD] = {};
    /// Each point's lever on A across its normal.
    glm::dvec3 armA[MAX_CONTACTS_PER_MANIFOLD] = {};
    /// And on B.
    glm::dvec3 armB[MAX_CONTACTS_PER_MANIFOLD] = {};
    /// Approach per unit push: a column per point pushed, a row per point whose approach it moves.
    double response[MAX_CONTACTS_PER_MANIFOLD][MAX_CONTACTS_PER_MANIFOLD] = {};
    /// Approach with none of its own impulse past its bound.
    double unpushed[MAX_CONTACTS_PER_MANIFOLD] = {};
    /// The largest approach, against which rounding is told.
    double scale = 0.0;
};

/// A manifold's contacts as the solve works them, by the same index.
struct ManifoldRows {
    ContactRow contacts[MAX_CONTACTS_PER_MANIFOLD];
    float      restitution = 0.0f;   ///< What its points bounce by this step: its two bodies' where it was struck, else zero
    bool       struck      = false;  ///< Whether its points came in faster than RESTITUTION_THRESHOLD, the fastest deciding: it starts from its floor alone, bouncing or not
};

class BodyIslands;

/// A body's velocities in double, as a bounce's passes push them: in float, a pass's change under a velocity's spacing rounds away while its impulse is kept.
struct BounceVelocity {
    glm::dvec3 linear  = {0.0, 0.0, 0.0};
    glm::dvec3 angular = {0.0, 0.0, 0.0};
};

/// What the solve works in beside its bodies and contacts, kept from step to step so a warm step allocates nothing.
struct SolveScratch {
    std::vector<uint32_t>       moving;           ///< The manifolds with a body the solve moves
    std::vector<uint32_t>       bouncing;         ///< The islands a bounce is in, by their roots, sorted, each once
    std::vector<uint32_t>       bounceManifolds;  ///< The manifolds of those islands, by their place in moving
    std::vector<uint32_t>       bounceJoints;     ///< The joints of those islands, by index
    std::vector<glm::vec3>      carried;          ///< Their impulses and holds' as the step carried them in, by twos
    std::vector<SolverBody>     approach;         ///< The bodies as they came in, for the bounce's joints to solve in float; copied only when it has any
    std::vector<BounceVelocity> bounce;           ///< Their velocities in double, as the bounce pushes them
    std::vector<uint32_t>       jointBodies;      ///< The bodies of the bounce's joints, sorted, each once
    std::vector<ContactBlock>   faces;            ///< Each moving manifold's of more than one point, by its place in moving, at its bodies' pose now, which each pass stops at once; and a lone point's of a bounce's island, built for the bounce alone
};

/**
 * @brief Solve one tick: every contact and joint, and the poses they move.
 *
 * Catto's soft step: sub-steps, each its pull, one biased pass, the poses integrated and one relax pass, in that order (docs/how-it-works.md, "The solver"), a contact's separation followed from its bodies' motion, not collided again. A bounce is Poisson's: where a pair came in fast enough, the impulse that stops the approach is found first, over its island, from the velocities the bodies came in at, then restitution's share of it again on each of the pair's contacts and what stops the approach that leaves; held as each contact's floor in the first sub-step. A pair that came in that fast starts from its floor alone, not from what it carried.
 *
 * Run after ContactCache::seed and with joint impulses from last tick, each the step's. A body with no inverse mass is never pushed.
 *
 * @param bodies Solver bodies, world space, mutated by the indices on each manifold and joint.
 * @param manifolds Contacts, seeded; left holding the step's normal impulses.
 * @param rows Each manifold's rows, seeded; left holding the step's tangents and friction for ContactCache::record.
 * @param joints Joints, prepared here; left holding the step's impulse.
 * @param islands The step's islands, by which a bounce's approach is stopped where it reaches.
 * @param scratch What the solve works in.
 * @param subSteps The sub-steps.
 * @param dt Fixed timestep, seconds.
 */
void solveStep(
    std::vector<SolverBody>& bodies,
    std::vector<ContactManifold>& manifolds,
    std::vector<ManifoldRows>& rows,
    std::vector<JointConstraint>& joints,
    BodyIslands& islands,
    SolveScratch& scratch,
    int subSteps,
    float dt
);

/**
 * @brief Move @p body @p share of the way through a step as solveStep moves a body nothing touches: its whole sub-steps, each its pull, if it has one, and damping then its move, the share of the next left over by the same rule, then its travel into its position.
 *
 * @param body     As the step prepares it.
 * @param subSteps The step's sub-steps.
 * @param dt       The step, seconds, whose own sub-steps and MAX_TURN a step hold here too.
 * @param share    How far through the step, 0 to 1.
 */
void coast(SolverBody& body, int subSteps, float dt, float share);

} // namespace Vkm::Physics
