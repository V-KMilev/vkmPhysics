#include "vkm_physics/detail/joint_solver.h"

#include <algorithm>
#include <cmath>

#include <glm/gtc/constants.hpp>

#include "vkm_log/assert.h"

#include "vkm_physics/geometry/rotation.h"
#include "vkm_physics/tolerance.h"

namespace Vkm::Physics {

namespace {

// How an impulse between two points changes their relative velocity, in every direction at once: the inverse of their effective mass. One number for all directions would overshoot. In double: on an anchor far off its body the entries are up to MAX_ANCHOR_SPREAD times what is left along the arm, where the load pulls.
glm::dmat3 effectiveMassMatrix(
    const SolverBody& a,
    const SolverBody& b,
    const glm::vec3& rA,
    const glm::vec3& rB
) {
    glm::dmat3 k(static_cast<double>(a.invMass) + static_cast<double>(b.invMass));
    // In each body's own axes, as in spinOf.
    for (int i = 0; i < 3; ++i) {
        const glm::dvec3 movedA = glm::cross(glm::dvec3(a.axes[i]), glm::dvec3(rA));
        const glm::dvec3 movedB = glm::cross(glm::dvec3(b.axes[i]), glm::dvec3(rB));
        k += static_cast<double>(a.invInertiaLocal[i]) * glm::outerProduct(movedA, movedA);
        k += static_cast<double>(b.invInertiaLocal[i]) * glm::outerProduct(movedB, movedB);
    }
    return k;
}

// Invert a symmetric, positive definite k through its Cholesky factor. It fails only where a pivot is no larger than the rounding of the trace in a float, as the velocities are: the determinant of a long thin body is lost to rounding while k still inverts well.
bool invert(const glm::dmat3& k, glm::dmat3& inverse) {
    const double floor = (k[0][0] + k[1][1] + k[2][2]) * static_cast<double>(glm::epsilon<float>());
    if (!(floor > 0.0)) return false;

    // k = l * l^T, where l is lower triangular and stored as l[row][column].
    double l[3][3] = {};
    for (int j = 0; j < 3; ++j) {
        double pivot = k[j][j];
        for (int p = 0; p < j; ++p) pivot -= l[j][p] * l[j][p];
        if (pivot <= floor) return false;
        l[j][j] = std::sqrt(pivot);
        for (int i = j + 1; i < 3; ++i) {
            double sum = k[j][i];
            for (int p = 0; p < j; ++p) sum -= l[i][p] * l[j][p];
            l[i][j] = sum / l[j][j];
        }
    }

    // m = l^-1 is lower triangular too, and k^-1 = m^T * m.
    double m[3][3] = {};
    for (int j = 0; j < 3; ++j) {
        m[j][j] = 1.0 / l[j][j];
        for (int i = j + 1; i < 3; ++i) {
            double sum = 0.0;
            for (int p = j; p < i; ++p) sum += l[i][p] * m[p][j];
            m[i][j] = -sum / l[i][i];
        }
    }
    for (int r = 0; r < 3; ++r) {
        for (int c = 0; c < 3; ++c) {
            double sum = 0.0;
            for (int p = std::max(r, c); p < 3; ++p) sum += m[p][r] * m[p][c];
            inverse[c][r] = sum;
        }
    }
    return true;
}

// Cut an impulse to the hold's limit. Its length is taken relative to the largest component, because the square of a very large or very small one does not fit a float.
glm::vec3 withinLimit(const glm::vec3& impulse, float limit) {
    const float largest = std::max({std::fabs(impulse.x), std::fabs(impulse.y), std::fabs(impulse.z)});
    if (largest == 0.0f) return impulse;
    const float length = largest * glm::length(impulse / largest);
    return length > limit ? impulse * (limit / length) : impulse;
}

// A body's inverse inertia in world space, in double for the same reason.
glm::dmat3 worldInverse(const SolverBody& body) {
    const glm::dmat3 axes(body.axes);
    glm::dmat3 scaled = axes;
    for (int i = 0; i < 3; ++i) scaled[i] *= static_cast<double>(body.invInertiaLocal[i]);
    return scaled * glm::transpose(axes);
}

// Work out the hold's mass and the spin that turns the pair back to its angle, at the pose the bodies have now. False when neither body can turn, or when rounding loses the mass: that is reported as the step begins, and later the hold keeps the mass it had.
bool aimHold(const SolverBody& a, const SolverBody& b, JointConstraint& joint, float biasRate, bool first) {
    const glm::dmat3 turn = worldInverse(a) + worldInverse(b);
    if (turn == glm::dmat3(0.0)) return false;
    const bool inverted = invert(turn, joint.holdMass);
    if (first ? !VKM_GUARD(inverted, "a hold's mass lost to rounding") : !inverted) return false;

    // How far B has turned past the angle the hold keeps.
    const glm::quat target = a.rotation * joint.heldRotation;
    joint.holdBias = rotationBetween(target, b.rotation) * biasRate;
    return true;
}

// Work out the anchors, their mass, a rod's line and the drift to close, at the pose the bodies have now. False when rounding loses the mass, which is reported as the step begins; later the joint keeps the mass it had.
bool aimAnchors(const SolverBody& a, const SolverBody& b, JointConstraint& joint, float rate, bool first) {
    joint.anchorA = a.turnedBy * joint.beganA;
    joint.anchorB = b.turnedBy * joint.beganB;
    const glm::vec3 separation = joint.gap + (b.travel - a.travel) + (joint.anchorB - joint.anchorA);

    if (joint.distance < 0.0f) {
        const bool inverted = invert(effectiveMassMatrix(a, b, joint.anchorA, joint.anchorB), joint.mass);
        if (first ? !VKM_GUARD(inverted, "a joint's mass lost to rounding") : !inverted) return false;
        joint.bias = separation * rate;
        return true;
    }

    const float length = glm::length(separation);
    if (length <= CONTACT_TOLERANCE) return false;

    const glm::vec3 axis = separation / length;
    const float axial    = effectiveMass(a, b, joint.anchorA, joint.anchorB, axis);
    if (first ? !VKM_GUARD(axial > 0.0f, "a joint's mass lost to rounding") : !(axial > 0.0f)) return false;

    joint.mass = glm::dmat3(axial * glm::outerProduct(axis, axis));
    joint.bias = axis * ((length - joint.distance) * rate);
    // Turn the impulse the rod carries onto its line as the line lies now.
    joint.impulse = axis * glm::dot(joint.axis, joint.impulse);
    joint.axis    = axis;
    return true;
}

// Solve a joint's hold on its angle once.
void solveHold(std::vector<SolverBody>& bodies, JointConstraint& joint, bool useBias) {
    if (!joint.holdSolvable) return;
    SolverBody& a = bodies[joint.bodyA];
    SolverBody& b = bodies[joint.bodyB];

    const glm::vec3 spin     = b.angularVelocity - a.angularVelocity;
    const glm::vec3 target   = useBias ? spin + joint.holdBias : spin;
    const float massScale    = useBias ? joint.holdSpring.massScale    : 1.0f;
    const float impulseScale = useBias ? joint.holdSpring.impulseScale : 0.0f;

    const glm::vec3 previous = joint.holdImpulse;
    joint.holdImpulse = withinLimit(
        previous - massScale * glm::vec3(joint.holdMass * glm::dvec3(target)) - impulseScale * previous,
        joint.holdLimit
    );
    const glm::vec3 applied = joint.holdImpulse - previous;
    a.angularVelocity -= spinOf(a, applied);
    b.angularVelocity += spinOf(b, applied);
}

} // namespace

SoftConstraint prepareJoints(
    const std::vector<SolverBody>& bodies,
    std::vector<JointConstraint>& joints,
    float dt,
    float subStep
) {
    const SoftConstraint spring = softness(JOINT_HERTZ, JOINT_DAMPING, subStep);

    for (JointConstraint& joint : joints) {
        joint.active       = false;
        joint.solvable     = false;
        joint.holdSolvable = false;

        VKM_ASSERT(joint.bodyA < bodies.size() && joint.bodyB < bodies.size(), "joint names no body");

        // It keeps its impulse for when its bodies wake.
        const SolverBody& a = bodies[joint.bodyA];
        const SolverBody& b = bodies[joint.bodyB];
        if (a.invMass + b.invMass <= 0.0f) continue;

        joint.active      = true;
        joint.stepImpulse = glm::vec3(0.0f);
        joint.stepHold    = glm::vec3(0.0f);
        joint.beganA      = joint.anchorA;
        joint.beganB      = joint.anchorB;
        joint.gap         = b.position - a.position;
        joint.holdLimit   = joint.holdTorque * dt;
        joint.holdSpring  = softness(joint.holdHertz, 1.0f, subStep);
        joint.holdImpulse = withinLimit(joint.holdImpulse, joint.holdLimit);

        // The line that the impulse the rod starts from acts along.
        const glm::vec3 separation = joint.gap + (joint.anchorB - joint.anchorA);
        const float length = glm::length(separation);
        joint.axis = length > 0.0f ? separation / length : glm::vec3(0.0f);
    }
    aimJoints(bodies, joints, spring, true);
    return spring;
}

void aimJoints(
    const std::vector<SolverBody>& bodies,
    std::vector<JointConstraint>& joints,
    const SoftConstraint& spring,
    bool first
) {
    for (JointConstraint& joint : joints) {
        if (!joint.active) continue;
        const SolverBody& a = bodies[joint.bodyA];
        const SolverBody& b = bodies[joint.bodyB];
        // On the rate and not on the impulse of each pass, where it would add up over the passes.
        const float rate = spring.biasRate * joint.stiffness;
        if (!first) {
            // What was let go as the step began stays let go for the whole step.
            if (joint.holdSolvable) aimHold(a, b, joint, joint.holdSpring.biasRate, false);
            if (joint.solvable) aimAnchors(a, b, joint, rate, false);
            continue;
        }

        joint.holdSolvable = joint.holdLimit > 0.0f && aimHold(a, b, joint, joint.holdSpring.biasRate, true);
        if (!joint.holdSolvable) joint.holdImpulse = glm::vec3(0.0f);

        joint.solvable = aimAnchors(a, b, joint, rate, true);
        if (!joint.solvable) joint.impulse = glm::vec3(0.0f);
    }
}

void warmStartJoints(std::vector<SolverBody>& bodies, const std::vector<JointConstraint>& joints) {
    for (const JointConstraint& joint : joints) {
        if (!joint.solvable && !joint.holdSolvable) continue;

        SolverBody& a = bodies[joint.bodyA];
        SolverBody& b = bodies[joint.bodyB];
        if (joint.solvable) {
            applyImpulse(a, joint.impulse, joint.anchorA, -1.0f);
            applyImpulse(b, joint.impulse, joint.anchorB, +1.0f);
        }
        if (joint.holdSolvable) {
            a.angularVelocity -= spinOf(a, joint.holdImpulse);
            b.angularVelocity += spinOf(b, joint.holdImpulse);
        }
    }
}

float slipOf(const std::vector<SolverBody>& bodies, const JointConstraint& joint) {
    const glm::vec3 apart = velocityAt(bodies[joint.bodyB], joint.anchorB) - velocityAt(bodies[joint.bodyA], joint.anchorA);
    return joint.distance < 0.0f ? glm::length(apart) : std::fabs(glm::dot(apart, joint.axis));
}

void solveAnchors(
    std::vector<SolverBody>& bodies,
    JointConstraint& joint,
    const SoftConstraint& soft,
    bool useBias
) {
    if (!joint.solvable) return;
    SolverBody& a = bodies[joint.bodyA];
    SolverBody& b = bodies[joint.bodyB];

    const glm::vec3 relative = velocityAt(b, joint.anchorB) - velocityAt(a, joint.anchorA);
    const glm::vec3 target   = useBias ? relative + joint.bias : relative;
    const float massScale    = useBias ? soft.massScale    : 1.0f;
    const float impulseScale = useBias ? soft.impulseScale : 0.0f;

    const glm::vec3 impulse = -massScale * glm::vec3(joint.mass * glm::dvec3(target)) - impulseScale * joint.impulse;
    joint.impulse += impulse;

    applyImpulse(a, impulse, joint.anchorA, -1.0f);
    applyImpulse(b, impulse, joint.anchorB, +1.0f);
}

void solveJointPass(
    std::vector<SolverBody>& bodies,
    std::vector<JointConstraint>& joints,
    const SoftConstraint& spring,
    bool useBias
) {
    for (JointConstraint& joint : joints) {
        // The anchors go last, so that they decide where the two bodies end up.
        solveHold(bodies, joint, useBias);
        solveAnchors(bodies, joint, spring, useBias);
    }
}

} // namespace Vkm::Physics
