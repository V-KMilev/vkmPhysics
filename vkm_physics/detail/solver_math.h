#pragma once

#include <algorithm>

#include <glm/glm.hpp>
#include <glm/gtc/constants.hpp>

#include "vkm_physics/detail/solver.h"

namespace Vkm::Physics {

/**
 * @brief Velocity of the point of @p body at lever arm @p r.
 *
 * @param body The body the point moves with.
 * @param r    From the body's center of mass to the point, world space.
 * @return Velocity of that point, m/s.
 */
inline glm::vec3 velocityAt(const SolverBody& body, const glm::vec3& r) {
    return body.linearVelocity + glm::cross(body.angularVelocity, r);
}

/// Whether a push can turn @p body.
inline bool turnable(const SolverBody& body) {
    return body.invInertiaLocal != glm::vec3(0.0f);
}

/// @p world, a lever arm or an angular impulse, in @p body's own axes.
inline glm::vec3 ownOf(const SolverBody& body, const glm::vec3& world) {
    return glm::transpose(body.axes) * world;
}

/// The change of spin, in world space, that an angular impulse in @p body's own axes makes.
inline glm::vec3 spinOfOwn(const SolverBody& body, const glm::vec3& own) {
    return body.axes * (body.invInertiaLocal * own);
}

/**
 * @brief @p x times @p body's inverse inertia times @p y, both in its own axes.
 *
 * When both are the same lever arm, every term of the sum has the same sign, so none cancels another.
 */
inline float ownDot(const SolverBody& body, const glm::vec3& x, const glm::vec3& y) {
    return glm::dot(x, body.invInertiaLocal * y);
}

/**
 * @brief The change of spin that an angular impulse gives @p body.
 *
 * It is worked out in the body's own axes: one inertia matrix in world space would round away the axes a long thin body turns about least easily.
 *
 * @param body    The body to turn.
 * @param angular Angular impulse, N m s, world space.
 * @return Its change of spin, rad/s, world space.
 */
inline glm::vec3 spinOf(const SolverBody& body, const glm::vec3& angular) {
    return spinOfOwn(body, ownOf(body, angular));
}

/// @p x times @p body's inverse inertia times @p y, both in world space.
inline float inertiaDot(const SolverBody& body, const glm::vec3& x, const glm::vec3& y) {
    return ownDot(body, ownOf(body, x), ownOf(body, y));
}

/**
 * @brief Push @p body with @p impulse at lever arm @p r.
 *
 * @param body    Body to push.
 * @param impulse N s, world space.
 * @param r       From the body's center of mass to the point that is pushed.
 * @param sign    +1 to apply the impulse, -1 to apply its opposite, as the other body of a pair takes.
 */
inline void applyImpulse(SolverBody& body, const glm::vec3& impulse, const glm::vec3& r, float sign) {
    body.linearVelocity  += impulse * (body.invMass * sign);
    body.angularVelocity += spinOf(body, glm::cross(r, impulse * sign));
}

/**
 * @brief The effective mass of two bodies along one direction: the impulse that changes the speed between a point of each by 1 m/s.
 *
 * k is tested against zero and not against an epsilon, which the inverse mass of a very heavy body lies below.
 *
 * @param a         First body.
 * @param b         Second body.
 * @param rA        Lever arm on @p a.
 * @param rB        Lever arm on @p b.
 * @param direction Unit direction the mass is measured along.
 * @return 1 / k, or zero when the solve moves neither body.
 */
inline float effectiveMass(
    const SolverBody& a,
    const SolverBody& b,
    const glm::vec3& rA,
    const glm::vec3& rB,
    const glm::vec3& direction
) {
    const glm::vec3 crossA = glm::cross(rA, direction);
    const glm::vec3 crossB = glm::cross(rB, direction);
    const float k = a.invMass + b.invMass
        + inertiaDot(a, crossA, crossA)
        + inertiaDot(b, crossB, crossB);
    return k > 0.0f ? 1.0f / k : 0.0f;
}

/**
 * @brief Catto's soft-constraint coefficients, which make a correction act as a stiff, damped spring.
 *
 * The defaults make no spring.
 *
 * biasRate turns an error of position into a speed that closes it, massScale weakens the impulse that asks for it, and impulseScale lets go of a share of the impulse collected so far.
 */
struct SoftConstraint {
    float biasRate     = 0.0f;
    float massScale    = 1.0f;
    float impulseScale = 0.0f;
};

/**
 * @brief The coefficients of a spring with a given frequency and damping, for steps of @p dt.
 *
 * @param hertz   Cut to half the rate of the steps, the most a spring can follow.
 * @param damping Damping ratio; at 1 and above the spring does not swing.
 * @param dt      Length of a step, seconds, more than zero.
 * @return The coefficients.
 */
inline SoftConstraint softness(float hertz, float damping, float dt) {
    const float clamped = std::min(hertz, 0.5f / dt);
    const float omega   = 2.0f * glm::pi<float>() * clamped;
    const float a1      = 2.0f * damping + dt * omega;
    const float a2      = dt * omega * a1;
    const float a3      = 1.0f / (1.0f + a2);
    return SoftConstraint{omega / a1, a2 * a3, a3};
}

} // namespace Vkm::Physics
