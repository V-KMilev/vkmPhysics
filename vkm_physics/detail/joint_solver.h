#pragma once

#include <cstdint>
#include <vector>

#include <glm/glm.hpp>

#include "vkm_physics/detail/solver.h"
#include "vkm_physics/detail/solver_math.h"

namespace Vkm::Physics {

inline constexpr float JOINT_HERTZ = 60.0f;  ///< Frequency of a joint's spring, hertz, Catto's. softness() limits it to half the rate of the sub-steps (docs/how-it-works.md, "Where the constants come from")

inline constexpr float JOINT_DAMPING = 2.0f;  ///< Damping ratio of that spring, Catto's; above 1 a joint does not swing

/**
 * @brief One joint as the solver works it, between two solver bodies.
 */
struct JointConstraint {
    uint32_t joint = 0;  ///< Index of its Joint in the step's joints
    uint64_t pair  = 0;  ///< Ids of its bodies, packed by pairKey; a fixed frame's is NO_BODY
    uint32_t id    = 0;  ///< Id of its Joint
    uint32_t bodyA = 0;
    uint32_t bodyB = 0;

    glm::vec3 anchorA = {0.0f, 0.0f, 0.0f};  ///< Lever arm from A's center of mass to its anchor, world space, turned as A turns through the step
    glm::vec3 anchorB = {0.0f, 0.0f, 0.0f};  ///< The same for B
    glm::vec3 beganA  = {0.0f, 0.0f, 0.0f};  ///< anchorA as the step began
    glm::vec3 beganB  = {0.0f, 0.0f, 0.0f};  ///< anchorB as the step began
    glm::vec3 gap     = {0.0f, 0.0f, 0.0f};  ///< From A's center to B's as the step began. The bodies' travel is added to it: the difference of two positions far from the origin would be rounded

    float distance = -1.0f;  ///< Length a Distance joint keeps, meters; negative for a Point joint

    float stiffness = 1.0f;

    bool      active   = false;               ///< False when neither body can move; its impulses then stay as they came
    bool      solvable = false;               ///< False when there is nothing to hold its anchors by: no body moves, or the line of a rod has no length
    glm::dmat3 mass    = glm::dmat3(0.0);     ///< Impulse for each m/s between the anchors; a Distance joint's only along its line
    glm::vec3 bias     = {0.0f, 0.0f, 0.0f};  ///< Velocity that closes the drift, m/s, with the joint's stiffness in it
    glm::vec3 axis     = {0.0f, 0.0f, 0.0f};  ///< Direction of a Distance joint's line, when last aimed

    glm::vec3 impulse     = {0.0f, 0.0f, 0.0f};  ///< Impulse collected so far, world space: the whole step's before and after the solve, a sub-step's during it
    glm::vec3 stepImpulse = {0.0f, 0.0f, 0.0f};  ///< Sum of the sub-steps' impulses so far

    float     holdTorque   = 0.0f;                      ///< The Joint's holdTorque; 0 leaves the rotation free
    float     holdHertz    = 0.0f;                      ///< The Joint's holdHertz
    glm::quat heldRotation = {1.0f, 0.0f, 0.0f, 0.0f};  ///< Rotation of B in A's frame that the hold keeps
    float     holdLimit    = 0.0f;                      ///< The most angular impulse the hold may use, N m s: over the step, then over one sub-step

    bool      holdSolvable = false;               ///< False when the rotation is free or nothing can turn
    SoftConstraint holdSpring;                    ///< The hold's spring for a sub-step, critically damped
    glm::dmat3 holdMass    = glm::dmat3(0.0);     ///< Angular impulse for each rad/s between the bodies
    glm::vec3 holdBias     = {0.0f, 0.0f, 0.0f};  ///< Spin that turns the pair back to its angle, rad/s
    glm::vec3 holdImpulse  = {0.0f, 0.0f, 0.0f};  ///< The hold's impulse, collected as impulse is, at most holdLimit long
    glm::vec3 stepHold     = {0.0f, 0.0f, 0.0f};  ///< Sum of the sub-steps' hold impulses so far
};

/**
 * @brief Set up every joint at the poses the step began in, and fit the impulses of the last step to it.
 *
 * A joint that cannot move keeps its impulse untouched, so that a sleeping chain wakes with its load.
 *
 * @param bodies  The solver bodies before the solve, fixed frames among them.
 * @param joints  Set up in place.
 * @param dt      Length of the step, seconds.
 * @param subStep Length of a sub-step, seconds.
 * @return The spring of the anchors for a sub-step, for solveJointPass.
 */
SoftConstraint prepareJoints(
    const std::vector<SolverBody>& bodies,
    std::vector<JointConstraint>& joints,
    float dt,
    float subStep
);

/**
 * @brief Work out all of every joint but its impulses again, at the pose its bodies have now.
 *
 * As the step begins, a joint whose mass rounding loses is let go for the step, which VKM_GUARD reports; a rod whose anchors lie at one point is let go without a report. Later in the step, a joint that fails either way keeps the values it had.
 *
 * @param bodies  The solver bodies as the last sub-step left them.
 * @param joints  Set up by prepareJoints.
 * @param spring  From prepareJoints, for how fast drift is closed.
 * @param first   True only in the call prepareJoints makes as the step begins.
 */
void aimJoints(
    const std::vector<SolverBody>& bodies,
    std::vector<JointConstraint>& joints,
    const SoftConstraint& spring,
    bool first = false
);

/**
 * @brief Apply to the bodies the impulses each joint starts a sub-step from, before the first pass of every sub-step.
 *
 * @param bodies Changed in place.
 * @param joints Set up by prepareJoints.
 */
void warmStartJoints(std::vector<SolverBody>& bodies, const std::vector<JointConstraint>& joints);

/**
 * @brief How fast the two anchors of a joint move against what it holds.
 *
 * @param bodies The solver bodies.
 * @param joint  Set up by prepareJoints.
 * @return Their speed from each other, m/s, zero or more; of a Distance joint only along its line.
 */
float slipOf(const std::vector<SolverBody>& bodies, const JointConstraint& joint);

/**
 * @brief Solve one joint's anchors once, as solveJointPass does for each, without its hold.
 *
 * @param bodies  Changed in place.
 * @param joint   Set up by prepareJoints.
 * @param soft    The anchors' spring, read only when @p useBias is true.
 * @param useBias True to close drift too; false only stops the motion the joint forbids.
 */
void solveAnchors(
    std::vector<SolverBody>& bodies,
    JointConstraint& joint,
    const SoftConstraint& soft,
    bool useBias
);

/**
 * @brief Solve every joint once, in order: one Gauss-Seidel pass, in which each joint sees the velocities the one before it left.
 *
 * The impulses are collected across the passes, so each pass corrects the ones before it.
 *
 * @param bodies  Changed in place.
 * @param joints  Set up by prepareJoints.
 * @param spring  From prepareJoints, read only when @p useBias is true.
 * @param useBias True to close drift too; false only stops the motion the joints forbid.
 */
void solveJointPass(
    std::vector<SolverBody>& bodies,
    std::vector<JointConstraint>& joints,
    const SoftConstraint& spring,
    bool useBias
);

} // namespace Vkm::Physics
