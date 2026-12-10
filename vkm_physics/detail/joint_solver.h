#pragma once

#include <cstdint>
#include <vector>

#include <glm/glm.hpp>

#include "vkm_physics/detail/solver.h"
#include "vkm_physics/detail/solver_math.h"

namespace Vkm::Physics {

inline constexpr float JOINT_HERTZ = 60.0f;  ///< How stiff a joint is, as a spring frequency in hertz: the middle, by ratio, of what the domain's sweeps hold, 30 to 120 (1,024 seeds of each kind: at 15 three hung bodies ended past their joint's bound, at 240 a chain made energy, at 480 five). Below a 120 Hz sub-step, a 30 Hz step of four, softness() clamps it to half the sub-steps' rate.

inline constexpr float JOINT_DAMPING = 2.0f;  ///< Damping ratio of that spring: 2, the middle of the points the domain's hung and chain sweeps hold all 4,096 seeds each at, 0.5, 1, 2, 3 and 4, and the one every other sweep is measured at. What holds is those points, not the range between them: at 1.4 one hung body makes energy (hung 3119: a 1 cm ball swung at 10 m/s on a point joint 1.41 m off, its energy made between the joints' warm start and their biased pass), at 8 three do. At a 240 Hz sub-step a joint asks to close about 0.28 of its drift a sub-step and closes 0.25, against an overlap's 0.04, so a limb does not sag off, and contacts still get the last word in each pass.

/**
 * @brief One joint, resolved to the two solver bodies it constrains.
 *
 * The step's view of a Joint, as ContactManifold is of an overlap: bodies and anchors are already solver-body indices and lever arms. What aimJoints builds at each sub-step's pose, all but the impulses, is constant across that pose's passes.
 */
struct JointConstraint {
    uint32_t joint = 0;  ///< The Joint it was made from, by its index in the step's joints
    uint64_t pair  = 0;  ///< Its bodies' ids, as pairKey packs them; a fixed frame's is NO_BODY
    uint32_t id    = 0;  ///< The Joint's id
    uint32_t bodyA = 0;
    uint32_t bodyB = 0;

    glm::vec3 anchorA = {0.0f, 0.0f, 0.0f};  ///< World, relative to A's center of mass: as the step began, then as A has turned
    glm::vec3 anchorB = {0.0f, 0.0f, 0.0f};  ///< World, relative to B's center of mass, alike
    glm::vec3 beganA  = {0.0f, 0.0f, 0.0f};  ///< anchorA as the step began
    glm::vec3 beganB  = {0.0f, 0.0f, 0.0f};  ///< anchorB as the step began
    glm::vec3 gap     = {0.0f, 0.0f, 0.0f};  ///< B's center less A's as the step began; with their travel, how far apart they are, not rounded to a far world's spacing

    float distance = -1.0f;  ///< Distance the anchors are held at; negative for a point joint. A point joint removes all three degrees of freedom between the anchors; a distance joint the one along their line.

    float stiffness = 1.0f;

    bool      active   = false;               ///< Whether the step solves it at all: false when neither end can move, its impulses kept as they came
    bool      solvable = false;               ///< False when nothing can move, or there is no line to hold
    glm::mat3 mass     = glm::mat3(0.0f);     ///< Impulse per unit of relative anchor velocity: a point joint's inverse effective mass; a distance joint's scalar mass along the line times the projector onto it, leaving every direction across it free
    glm::vec3 bias     = {0.0f, 0.0f, 0.0f};  ///< Relative velocity that closes the drift, stiffness applied
    glm::vec3 axis     = {0.0f, 0.0f, 0.0f};  ///< A distance joint's line, as last aimed

    glm::vec3 impulse     = {0.0f, 0.0f, 0.0f};  ///< Accumulated over a sub-step's passes from the one before's, world space: the step's as it comes in and as the solve leaves it
    glm::vec3 stepImpulse = {0.0f, 0.0f, 0.0f};  ///< The step's so far, its sub-steps' summed

    float     holdTorque   = 0.0f;                      ///< The joint's hold torque; 0 leaves the rotation free
    glm::quat heldRotation = {1.0f, 0.0f, 0.0f, 0.0f};  ///< B's rotation in A's frame that the hold keeps
    float     holdLimit    = 0.0f;                      ///< Most angular impulse it carries: over the step, then a sub-step's share

    bool      holdSolvable = false;               ///< False when free, or nothing can turn
    glm::mat3 holdMass     = glm::mat3(0.0f);     ///< Angular impulse per unit of relative spin
    glm::vec3 holdBias     = {0.0f, 0.0f, 0.0f};  ///< Relative spin that turns the pair back
    glm::vec3 holdImpulse  = {0.0f, 0.0f, 0.0f};  ///< Accumulated like impulse, world space, within holdLimit
    glm::vec3 stepHold     = {0.0f, 0.0f, 0.0f};  ///< The step's so far, alike
};

/// The two springs a joint solves with: the anchors', and the softer hold on the angle.
struct JointSprings {
    SoftConstraint anchor;
    SoftConstraint hold;
};

/**
 * @brief Build every joint's working state for the tick, and the joint springs at a sub-step's length.
 *
 * From the poses as handed in. A joint that cannot move, has no invertible mass, or (distance) has coincident anchors is unsolvable and skipped.
 *
 * Last tick's impulse is kept for a point joint, flattened onto the line for a distance joint, kept untouched for an immovable one (so a sleeping chain wakes loaded), and dropped only where the geometry leaves nothing to hold it along. A hold's impulse is kept within the step's limit.
 *
 * @param bodies Solver bodies, a fixed frame's among them, as they stand before the solve.
 * @param joints Joints to prepare, in place.
 * @param dt Fixed timestep, seconds.
 * @param subStep A sub-step's length, seconds, which the springs are made for.
 * @return The springs' coefficients at a sub-step, for solveJointPass.
 */
JointSprings prepareJoints(
    const std::vector<SolverBody>& bodies,
    std::vector<JointConstraint>& joints,
    float dt,
    float subStep
);

/**
 * @brief Aim every joint at its bodies' pose now: its anchors turned as they turned, its mass, a distance joint's line and the impulse along it, a hold's mass and the drift each spring closes.
 *
 * As the step begins, a joint whose mass a float loses, or a rod with no line, is let go for the step, and says why once; aimed again after a move, one keeps what it had.
 *
 * @param bodies Solver bodies as a sub-step has left them.
 * @param joints Joints prepared for this tick.
 * @param springs The joint springs, for the rate drift is closed at.
 * @param first Whether the step is beginning: prepareJoints aims each joint first.
 */
void aimJoints(
    const std::vector<SolverBody>& bodies,
    std::vector<JointConstraint>& joints,
    const JointSprings& springs,
    bool first = false
);

/**
 * @brief Apply what each joint held last tick before the first pass asks anything.
 *
 * From zero, the passes never quite arrive at a chain's load and it hangs stretched. Run at each sub-step, after prepareJoints, which makes the carried impulse applicable.
 *
 * @param bodies Solver bodies, mutated in place.
 * @param joints Joints prepared for this tick.
 */
void warmStartJoints(std::vector<SolverBody>& bodies, const std::vector<JointConstraint>& joints);

/**
 * @brief One joint's share of a Gauss-Seidel pass, as solveJointPass solves each.
 *
 * @param bodies Solver bodies, mutated in place.
 * @param joint A joint prepared for this tick.
 * @param springs The joint springs; read only when biased.
 * @param useBias Whether to close drift; unbiased only stops relative motion.
 */
void solveJoint(
    std::vector<SolverBody>& bodies,
    JointConstraint& joint,
    const JointSprings& springs,
    bool useBias
);

/**
 * @brief One Gauss-Seidel pass over every joint.
 *
 * Removes the relative motion each joint forbids and, when biased, closes drift softly; a held joint also turns its pair back toward the held angle, within its limit. The impulses accumulate across passes and both halves of the solve, so later passes correct rather than add.
 *
 * @param bodies Solver bodies, mutated in place.
 * @param joints Joints prepared for this tick.
 * @param springs The joint springs; read only when biased.
 * @param useBias Whether to close drift; unbiased only stops relative motion.
 */
void solveJointPass(
    std::vector<SolverBody>& bodies,
    std::vector<JointConstraint>& joints,
    const JointSprings& springs,
    bool useBias
);

} // namespace Vkm::Physics
