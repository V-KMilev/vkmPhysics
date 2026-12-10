#include "vkm_physics/detail/joint_solver.h"

#include <algorithm>
#include <cmath>

#include <glm/gtc/constants.hpp>

#include "vkm_log/assert.h"

#include "vkm_physics/geometry/rotation.h"
#include "vkm_physics/tolerance.h"

namespace Vkm::Physics {

namespace {

constexpr float HOLD_HERTZ = 8.0f;  ///< The hold's spring, in hertz: a muscle's pull, well below a joint's own, as stiff as the pair's own inertia makes it. Its torque cap bounds how hard it pulls; a pair carrying more than itself sags before the cap. Chosen: the domain's sweeps draw no hold, so none measures it; joints.cpp's held limbs pin what it does.

constexpr float HOLD_DAMPING = 1.0f;  ///< Critically damped, so a held limb settles rather than wobbles.

// What an impulse at these lever arms moves, in every direction at once. With rotational inertia the mass differs per direction, and a scalar used off its axis overshoots - an error that grows per pass.
glm::mat3 effectiveMassMatrix(
    const SolverBody& a,
    const SolverBody& b,
    const glm::vec3& rA,
    const glm::vec3& rB
) {
    glm::mat3 k(a.invMass + b.invMass);
    // Each body's turn in its own axes, as spinOf takes it: what a turn about each axis moves the point, by that axis's inverse inertia.
    for (int i = 0; i < 3; ++i) {
        const glm::vec3 movedA = glm::cross(a.axes[i], rA);
        const glm::vec3 movedB = glm::cross(b.axes[i], rB);
        k += a.invInertiaLocal[i] * glm::outerProduct(movedA, movedA);
        k += b.invInertiaLocal[i] * glm::outerProduct(movedB, movedB);
    }
    return k;
}

// k is a sum of inverse masses and inertias, symmetric and positive definite: inverted through its Cholesky factor, and refused only where a pivot is the trace's rounding. Its determinant cannot tell: a long, thin body's is lost to rounding while k inverts well, and across the masses and sizes unfit takes, a product of three entries leaves a float.
bool invert(const glm::mat3& k, glm::mat3& inverse) {
    const float floor = (k[0][0] + k[1][1] + k[2][2]) * glm::epsilon<float>();
    if (!(floor > 0.0f)) return false;

    // k = l * l^T, with l lower triangular, l[row][column].
    float l[3][3] = {};
    for (int j = 0; j < 3; ++j) {
        float pivot = k[j][j];
        for (int p = 0; p < j; ++p) pivot -= l[j][p] * l[j][p];
        if (pivot <= floor) return false;
        l[j][j] = std::sqrt(pivot);
        for (int i = j + 1; i < 3; ++i) {
            float sum = k[j][i];
            for (int p = 0; p < j; ++p) sum -= l[i][p] * l[j][p];
            l[i][j] = sum / l[j][j];
        }
    }

    // m = l^-1, lower triangular too; k^-1 = m^T * m.
    float m[3][3] = {};
    for (int j = 0; j < 3; ++j) {
        m[j][j] = 1.0f / l[j][j];
        for (int i = j + 1; i < 3; ++i) {
            float sum = 0.0f;
            for (int p = j; p < i; ++p) sum += l[i][p] * m[p][j];
            m[i][j] = -sum / l[i][i];
        }
    }
    for (int r = 0; r < 3; ++r) {
        for (int c = 0; c < 3; ++c) {
            float sum = 0.0f;
            for (int p = std::max(r, c); p < 3; ++p) sum += m[p][r] * m[p][c];
            inverse[c][r] = sum;
        }
    }
    return true;
}

// Clamped to the hold's limit, so a load past it turns the joint rather than storing up. Its length is taken over its largest component: a heavy, large body's impulse squared passes a float's range, a light, small one's falls below it.
glm::vec3 withinLimit(const glm::vec3& impulse, float limit) {
    const float largest = std::max({std::fabs(impulse.x), std::fabs(impulse.y), std::fabs(impulse.z)});
    if (largest == 0.0f) return impulse;
    const float length = largest * glm::length(impulse / largest);
    return length > limit ? impulse * (limit / length) : impulse;
}

// A body's inverse inertia turned into the world as one tensor: its axes, each scaled by its inverse moment, against their transpose.
glm::mat3 worldInverse(const SolverBody& body) {
    glm::mat3 scaled = body.axes;
    for (int i = 0; i < 3; ++i) scaled[i] *= body.invInertiaLocal[i];
    return scaled * glm::transpose(body.axes);
}

// The hold's mass and the turn back it asks at the pair's pose now. A mass lost as the step begins says why; one lost after keeps the last.
bool aimHold(const SolverBody& a, const SolverBody& b, JointConstraint& joint, float biasRate, bool first) {
    // Neither turns, rotation-frozen or not moved here: nothing to hold. Otherwise unfit's MAX_INERTIA_SPREAD keeps its mass within a float.
    const glm::mat3 turn = worldInverse(a) + worldInverse(b);
    if (turn == glm::mat3(0.0f)) return false;
    const bool inverted = invert(turn, joint.holdMass);
    if (first ? !VKM_GUARD(inverted, "a hold's mass lost to rounding") : !inverted) return false;

    // Error is how far B has turned past where the hold keeps it; the bias spins it back.
    const glm::quat target = a.rotation * joint.heldRotation;
    joint.holdBias = rotationBetween(target, b.rotation) * biasRate;
    return true;
}

// The anchors as their bodies have turned them, their mass, a rod's line, and the drift to close at the pair's pose now. As the hold's, a mass lost as the step begins says why, one lost after keeps the last.
bool aimAnchors(const SolverBody& a, const SolverBody& b, JointConstraint& joint, float rate, bool first) {
    joint.anchorA = a.turnedBy * joint.beganA;
    joint.anchorB = b.turnedBy * joint.beganB;
    const glm::vec3 separation = joint.gap + (b.travel - a.travel) + (joint.anchorB - joint.anchorA);

    if (joint.distance < 0.0f) {
        // MAX_ANCHOR_SPREAD keeps k within a float.
        const bool inverted = invert(effectiveMassMatrix(a, b, joint.anchorA, joint.anchorB), joint.mass);
        if (first ? !VKM_GUARD(inverted, "a joint's mass lost to rounding") : !inverted) return false;
        joint.bias = separation * rate;
        return true;
    }

    const float length = glm::length(separation);
    if (length <= CONTACT_TOLERANCE) return false;

    // As the point joint's, MAX_ANCHOR_SPREAD keeps it within a float.
    const glm::vec3 axis = separation / length;
    const float axial    = effectiveMass(a, b, joint.anchorA, joint.anchorB, axis);
    if (first ? !VKM_GUARD(axial > 0.0f, "a joint's mass lost to rounding") : !(axial > 0.0f)) return false;

    joint.mass = axial * glm::outerProduct(axis, axis);
    joint.bias = axis * ((length - joint.distance) * rate);
    // What it carries along its line, turned onto the line as it lies now.
    joint.impulse = axis * glm::dot(joint.axis, joint.impulse);
    joint.axis    = axis;
    return true;
}

} // namespace

JointSprings prepareJoints(
    const std::vector<SolverBody>& bodies,
    std::vector<JointConstraint>& joints,
    float dt,
    float subStep
) {
    const JointSprings springs{
        softness(JOINT_HERTZ, JOINT_DAMPING, subStep),
        softness(HOLD_HERTZ, HOLD_DAMPING, subStep)
    };

    for (JointConstraint& joint : joints) {
        joint.active       = false;
        joint.solvable     = false;
        joint.holdSolvable = false;

        VKM_ASSERT(joint.bodyA < bodies.size() && joint.bodyB < bodies.size(), "joint names no body");

        // Neither end can move (a sleeping chain): skipped, its impulse kept until it wakes.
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
        joint.holdImpulse = withinLimit(joint.holdImpulse, joint.holdLimit);

        // A rod's carried impulse is taken along its line as the step begins.
        const glm::vec3 separation = joint.gap + (joint.anchorB - joint.anchorA);
        const float length = glm::length(separation);
        joint.axis = length > 0.0f ? separation / length : glm::vec3(0.0f);
    }
    aimJoints(bodies, joints, springs, true);
    return springs;
}

void aimJoints(
    const std::vector<SolverBody>& bodies,
    std::vector<JointConstraint>& joints,
    const JointSprings& springs,
    bool first
) {
    for (JointConstraint& joint : joints) {
        if (!joint.active) continue;
        const SolverBody& a = bodies[joint.bodyA];
        const SolverBody& b = bodies[joint.bodyB];
        // Scales the drift closed, not each pass's impulse, which would compound over the passes.
        const float rate = springs.anchor.biasRate * joint.stiffness;
        if (!first) {
            // What the step began without stays let go for the step.
            if (joint.holdSolvable) aimHold(a, b, joint, springs.hold.biasRate, false);
            if (joint.solvable) aimAnchors(a, b, joint, rate, false);
            continue;
        }

        joint.holdSolvable = joint.holdLimit > 0.0f && aimHold(a, b, joint, springs.hold.biasRate, true);
        if (!joint.holdSolvable) joint.holdImpulse = glm::vec3(0.0f);

        // Where the geometry leaves nothing to hold along, what it carried is dropped.
        joint.solvable = aimAnchors(a, b, joint, rate, true);
        if (!joint.solvable) joint.impulse = glm::vec3(0.0f);
    }
}

void warmStartJoints(std::vector<SolverBody>& bodies, const std::vector<JointConstraint>& joints) {
    for (const JointConstraint& joint : joints) {
        if (!joint.solvable && !joint.holdSolvable) continue;

        // By reference: no joint holds a body to itself.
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

void solveJoint(
    std::vector<SolverBody>& bodies,
    JointConstraint& joint,
    const JointSprings& springs,
    bool useBias
) {
    if (!joint.solvable && !joint.holdSolvable) return;

    SolverBody& a = bodies[joint.bodyA];
    SolverBody& b = bodies[joint.bodyB];

    // The hold before the anchors, so the anchors have the last word on where the pair is.
    if (joint.holdSolvable) {
        const glm::vec3 spin     = b.angularVelocity - a.angularVelocity;
        const glm::vec3 target   = useBias ? spin + joint.holdBias : spin;
        const float massScale    = useBias ? springs.hold.massScale    : 1.0f;
        const float impulseScale = useBias ? springs.hold.impulseScale : 0.0f;

        const glm::vec3 previous = joint.holdImpulse;
        joint.holdImpulse = withinLimit(
            previous - massScale * (joint.holdMass * target) - impulseScale * previous,
            joint.holdLimit
        );
        const glm::vec3 applied = joint.holdImpulse - previous;
        a.angularVelocity -= spinOf(a, applied);
        b.angularVelocity += spinOf(b, applied);
    }

    if (!joint.solvable) return;

    const SoftConstraint& soft = springs.anchor;

    // The leak is what keeps the spring from storing energy across passes.
    const glm::vec3 relative = velocityAt(b, joint.anchorB) - velocityAt(a, joint.anchorA);
    const glm::vec3 target   = useBias ? relative + joint.bias : relative;
    const float massScale    = useBias ? soft.massScale    : 1.0f;
    const float impulseScale = useBias ? soft.impulseScale : 0.0f;

    const glm::vec3 impulse = -massScale * (joint.mass * target) - impulseScale * joint.impulse;
    joint.impulse += impulse;

    applyImpulse(a, impulse, joint.anchorA, -1.0f);
    applyImpulse(b, impulse, joint.anchorB, +1.0f);
}

void solveJointPass(
    std::vector<SolverBody>& bodies,
    std::vector<JointConstraint>& joints,
    const JointSprings& springs,
    bool useBias
) {
    for (JointConstraint& joint : joints) solveJoint(bodies, joint, springs, useBias);
}

} // namespace Vkm::Physics
