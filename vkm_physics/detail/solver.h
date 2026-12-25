#pragma once

#include <cstdint>
#include <vector>

#include <glm/glm.hpp>
#include <glm/gtc/quaternion.hpp>

#include "vkm_physics/collision/contact.h"
#include "vkm_physics/detail/step_contacts.h"
#include "vkm_physics/stepper.h"

namespace Vkm::Physics {

struct JointConstraint;

inline constexpr float CONTACT_HERTZ = 30.0f;  ///< Frequency of a contact's spring, hertz, Catto's. softness() limits it to half the rate of the sub-steps (docs/how-it-works.md, "Where the constants come from")

inline constexpr float CONTACT_DAMPING = 10.0f;  ///< Damping ratio of that spring, Catto's; above 1 a contact does not swing

/**
 * @brief How deep the hardest pull sinks a body that rests evenly on a face, as a box lies flat, meters: the pull over the square of the spring's angular frequency, with (2 pi)^2 as 39.478418.
 *
 * A contact off the body's center sinks deeper, at most 7 times (docs/how-it-works.md, "How deep a body sinks").
 */
inline constexpr float DEEPEST_SINK = MAX_ACCELERATION / (39.478418f * CONTACT_HERTZ * CONTACT_HERTZ);

/**
 * @brief One body as the solver reads and moves it, at the body's index.
 */
struct SolverBody {
    glm::vec3 position = {0.0f, 0.0f, 0.0f};  ///< Center of mass, world space: where the step began it, and after the solve where the step leaves it

    glm::quat rotation = {1.0f, 0.0f, 0.0f, 0.0f};  ///< Rotation in the world, as the step began and then as each sub-step leaves it

    glm::vec3 linearVelocity  = {0.0f, 0.0f, 0.0f};
    glm::vec3 angularVelocity = {0.0f, 0.0f, 0.0f};
    glm::vec3 beganVelocity   = {0.0f, 0.0f, 0.0f};  ///< linearVelocity as the step began

    glm::vec3 pull           = {0.0f, 0.0f, 0.0f};  ///< What speeds it up: gravity at its gravityScale, and its own acceleration, m/s^2
    float     linearDamping  = 0.0f;                ///< How fast its velocity fades, per second
    float     angularDamping = 0.0f;                ///< How fast its spin fades, per second

    glm::vec3 travel    = {0.0f, 0.0f, 0.0f};        ///< How far the solve has moved its center in this step. Apart from position, where far from the origin a sub-step's small move would be rounded
    glm::quat began     = {1.0f, 0.0f, 0.0f, 0.0f};  ///< Its rotation as the step began
    glm::quat turnSoFar = {1.0f, 0.0f, 0.0f, 0.0f};  ///< How far the step has turned it so far. Apart from rotation, where a sub-step's small turn would be rounded
    glm::mat3 turnedBy  = glm::mat3(1.0f);           ///< turnSoFar as a matrix

    glm::vec3 freeAxis = {0.0f, 0.0f, 0.0f};  ///< Axis of a single capsule or ball, world space, as the step began; zero for any other body. A spin about it moves no point of the surface
    float     spine    = 0.0f;                ///< halfHeight of a single capsule, zero for a ball. A contact within this much of the axis either way stays opposite its normal as the body turns
    glm::vec3 turn     = {0.0f, 0.0f, 0.0f};  ///< How far the step turned it, an axis times an angle, whole turns included

    glm::vec3 invInertiaLocal = {0.0f, 0.0f, 0.0f};  ///< One over each of its moments of inertia, about its own axes
    glm::mat3 axes            = glm::mat3(1.0f);     ///< Its own axes in the world, at the rotation each sub-step leaves
    float     invMass         = 0.0f;                ///< One over its mass; 0 when this solve does not move it: static, kinematic, asleep or moved by another program

    float     restitution = 0.0f;
    float     friction    = 0.0f;
    glm::vec3 surface     = {0.0f, 0.0f, 0.0f};  ///< Body::surfaceVelocity
};

/**
 * @brief What the solver works out for one contact.
 *
 * Its directions are fixed for the step. Its lever arms, masses and turns are worked out again at the pose each sub-step leaves.
 */
struct ContactRow {
    glm::vec3 rA              = {0.0f, 0.0f, 0.0f};  ///< Lever arm from A's center of mass to A's surface at the contact, turned as A turns
    glm::vec3 rB              = {0.0f, 0.0f, 0.0f};  ///< The same for B
    glm::vec3 beganA          = {0.0f, 0.0f, 0.0f};  ///< rA as the step began
    glm::vec3 beganB          = {0.0f, 0.0f, 0.0f};  ///< rB as the step began
    glm::vec3 spineA          = {0.0f, 0.0f, 0.0f};  ///< The part of beganA that turns with A: all of it on most bodies, the point of its axis under the contact on a single capsule, and none on a single ball
    glm::vec3 spineB          = {0.0f, 0.0f, 0.0f};  ///< The same for B
    glm::vec3 tangent1        = {0.0f, 0.0f, 0.0f};  ///< First direction of friction, across the normal
    glm::vec3 tangent2        = {0.0f, 0.0f, 0.0f};  ///< Second direction of friction, across both
    float     tangentImpulse1 = 0.0f;                ///< Collected in this sub-step, N s
    float     tangentImpulse2 = 0.0f;                ///< The same along tangent2
    float     drift1          = 0.0f;                ///< How fast B's surface runs past A's along tangent1, m/s: friction holds the slip of the bodies at minus this
    float     drift2          = 0.0f;                ///< The same along tangent2
    glm::vec3 stepImpulse     = {0.0f, 0.0f, 0.0f};  ///< Sum of the sub-steps' impulses so far: along the normal, tangent1 and tangent2
    float     normalMass      = 0.0f;
    glm::vec3 tangentMass     = {0.0f, 0.0f, 0.0f};  ///< Effective mass of friction in both directions at once, a symmetric 2x2 matrix as its entries 11, 12 and 22. One direction at a time, a long body that spins easily about its length would overshoot
    float     slideMass       = 0.0f;                ///< One effective mass for both directions, used while the contact slides, so that friction acts straight against the slip
    glm::vec3 turnA[3]        = {};                  ///< Change of A's spin for a unit push along the normal, tangent1 and tangent2
    glm::vec3 turnB[3]        = {};                  ///< The same for B
    float     leastImpulse    = 0.0f;                ///< The least push the contact keeps in the first sub-step: what stopped a bounce's approach, the share restitution returns, and what then stops the bodies that share pushes on; zero where nothing bounces
    float     bound           = 0.0f;                ///< The first two parts of leastImpulse, which it may not go below while the third is worked out
    float     lift            = 0.0f;                ///< Speed at which the contact's spring was lifting its bodies apart, m/s. The relax pass takes it out, and the next biased pass starts the spring from it
};

/**
 * @brief The points of one manifold as one system of equations, in double.
 *
 * All but unpushed and scale hold for every pass at one pose.
 */
struct ContactBlock {
    int count = 0;
    glm::dvec3 normal[MAX_CONTACTS_PER_MANIFOLD] = {};
    /// The lever arm on A of each point, crossed with its normal.
    glm::dvec3 armA[MAX_CONTACTS_PER_MANIFOLD] = {};
    /// The same on B.
    glm::dvec3 armB[MAX_CONTACTS_PER_MANIFOLD] = {};
    /// How much a unit push at one point (the column) changes the speed along the normal at another (the row).
    double response[MAX_CONTACTS_PER_MANIFOLD][MAX_CONTACTS_PER_MANIFOLD] = {};
    /// The speed along the normal at each point when every push of the block is at its least.
    double unpushed[MAX_CONTACTS_PER_MANIFOLD] = {};
    /// The largest of those speeds, against which rounding is judged.
    double scale = 0.0;
};

/// The contacts of one manifold, in its order.
struct ManifoldRows {
    ContactRow contacts[MAX_CONTACTS_PER_MANIFOLD];
    float      restitution = 0.0f;   ///< How much its points bounce in this step; zero unless struck
    bool       struck      = false;  ///< Whether the fastest of its points came in faster than RESTITUTION_THRESHOLD. It then starts from its bounce alone, not from what the last step held
};

/**
 * @brief The velocities of a body in double: in float, a change smaller than the spacing of the velocity would round away while its impulse is still counted.
 */
struct BounceVelocity {
    glm::dvec3 linear  = {0.0, 0.0, 0.0};
    glm::dvec3 angular = {0.0, 0.0, 0.0};
};

/// Working memory of the solve.
struct SolveScratch {
    std::vector<ManifoldRows>   rows;      ///< One for each manifold, by its index
    std::vector<glm::vec3>      held;      ///< For each joint, the impulse that held its anchors through a bounce
    std::vector<SolverBody>     approach;  ///< A copy of the bodies in which the joints of a bounce are solved in float
    std::vector<BounceVelocity> came;      ///< The velocities every body comes to a bounce with
    std::vector<BounceVelocity> bounce;    ///< The same as the bounce changes them
    std::vector<ContactBlock>   faces;     ///< One for each manifold with more than one point, by its index, at the pose its bodies have now. A single point's is built only for a bounce
};

/**
 * @brief Solve one island for one step: its contacts and joints together, and the poses they move (docs/how-it-works.md, "The solver").
 *
 * Each contact and joint comes in with the impulse of the last step and leaves with this step's. A body that the solve does not move must be the caller's copy, private to this call: a kinematic one is moved through the sub-steps in it, so that contacts see it come nearer.
 *
 * @param bodies       The island's bodies, in world space, and a copy of each body that its contacts and joints touch and the solve does not move. Changed in place.
 * @param manifolds    The island's contacts, each with a body the solve moves. They are left with the step's normal impulses.
 * @param held         What the contacts of each manifold start from, by the same index. It is left with what they hand the next step.
 * @param joints       The island's joints, prepared here, and left with the step's impulses.
 * @param scratch      What it held before does not matter.
 * @param subSteps     How many sub-steps.
 * @param bouncePasses The most passes each half of a bounce takes.
 * @param dt           Length of the step, seconds.
 */
void solveStep(
    std::vector<SolverBody>& bodies,
    std::vector<ContactManifold>& manifolds,
    std::vector<HeldManifold>& held,
    std::vector<JointConstraint>& joints,
    SolveScratch& scratch,
    int subSteps,
    int bouncePasses,
    float dt
);

/**
 * @brief Move @p body through @p share of a step, as solveStep moves a body that nothing touches.
 *
 * @param body     As the step prepares it.
 * @param subSteps The step's sub-steps.
 * @param dt       Length of the whole step, seconds.
 * @param share    How much of the step to take, 0 to 1.
 */
void coast(SolverBody& body, int subSteps, float dt, float share);

} // namespace Vkm::Physics
