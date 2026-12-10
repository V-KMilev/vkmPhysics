#pragma once

#include <algorithm>

#include <glm/glm.hpp>
#include <glm/gtc/constants.hpp>

#include "vkm_physics/detail/solver.h"

namespace Vkm::Physics {

/**
 * @brief Velocity of the point at lever arm @p r on @p body.
 *
 * @param body Body the point rides on.
 * @param r Lever arm from the body's center of mass to the point, world space.
 * @return Linear velocity of that point.
 */
inline glm::vec3 velocityAt(const SolverBody& body, const glm::vec3& r) {
    return body.linearVelocity + glm::cross(body.angularVelocity, r);
}

/// Whether a push turns @p body: not static, kinematic, asleep, frozen or of no parts, whose inverse inertia is none.
inline bool turnable(const SolverBody& body) {
    return body.invInertiaLocal != glm::vec3(0.0f);
}

/// @p world, a lever or an angular impulse, in @p body's own axes, where its inverse inertia is diagonal.
inline glm::vec3 ownOf(const SolverBody& body, const glm::vec3& world) {
    return glm::transpose(body.axes) * world;
}

/// The spin an angular impulse held in @p body's own axes (ownOf) gives it, world space.
inline glm::vec3 spinOfOwn(const SolverBody& body, const glm::vec3& own) {
    return body.axes * (body.invInertiaLocal * own);
}

/// @p x times @p body's inverse inertia times @p y, both held in its own axes (ownOf): a sum of terms of one sign where they are one lever.
inline float ownDot(const SolverBody& body, const glm::vec3& x, const glm::vec3& y) {
    return glm::dot(x, body.invInertiaLocal * y);
}

/**
 * @brief The spin an angular impulse gives @p body.
 *
 * Taken into the body's own axes, met there by its inverse inertia's diagonal and turned back. Turned into the world as one tensor, the inverse inertia's entries keep a hard axis's share only to a float's spacing of an easy one's: a capsule near MAX_INERTIA_SPREAD, struck on an end, moved 0.17 % off what its response there said, and its bounces at restitution 1 made 0.76 % in three seconds (tests/solver.cpp).
 *
 * @param body Body turned.
 * @param angular Angular impulse, world space.
 * @return Its change of spin, world space.
 */
inline glm::vec3 spinOf(const SolverBody& body, const glm::vec3& angular) {
    return spinOfOwn(body, ownOf(body, angular));
}

/// @p x times @p body's inverse inertia times @p y, taken in its own axes as spinOf takes it.
inline float inertiaDot(const SolverBody& body, const glm::vec3& x, const glm::vec3& y) {
    return ownDot(body, ownOf(body, x), ownOf(body, y));
}

/**
 * @brief Apply @p impulse at lever arm @p r, signed.
 *
 * @param body Body to push.
 * @param impulse Impulse vector, world space.
 * @param r Lever arm from the body's center of mass to the application point.
 * @param sign +1 to apply, -1 for the equal-and-opposite half of a pair.
 */
inline void applyImpulse(SolverBody& body, const glm::vec3& impulse, const glm::vec3& r, float sign) {
    body.linearVelocity  += impulse * (body.invMass * sign);
    body.angularVelocity += spinOf(body, glm::cross(r, impulse * sign));
}

/**
 * @brief The mass a pair presents along one direction at one pair of lever arms.
 *
 * k is tested against zero, not an epsilon: a twenty-thousand-tonne body's inverse mass is below it.
 *
 * @param a First body.
 * @param b Second body.
 * @param rA Lever arm on @p a.
 * @param rB Lever arm on @p b.
 * @param direction Unit direction the mass is asked along.
 * @return 1 / k; zero where k is not past zero, for two bodies the solve does not move.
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
 * @brief The three numbers that make a correction a stiff, damped spring.
 *
 * Catto's soft-constraint coefficients. `biasRate` turns position error into closing velocity, `massScale` softens its impulse, `impulseScale` leaks the accumulated impulse, so the correction settles where rigid Baumgarte rings. The default is no spring, as an unbiased pass solves.
 */
struct SoftConstraint {
    float biasRate     = 0.0f;
    float massScale    = 1.0f;
    float impulseScale = 0.0f;
};

/**
 * @brief The spring coefficients for a frequency and a damping ratio at a step.
 *
 * @param hertz Spring frequency; clamped to half the rate of steps of @p dt.
 * @param damping Damping ratio; above 1 does not ring.
 * @param dt Fixed timestep, seconds; more than zero, as a step asserts.
 * @return The coefficients.
 */
inline SoftConstraint softness(float hertz, float damping, float dt) {
    // Half the rate of its steps is what a spring can carry; without damping and relax passes it would ring.
    const float clamped = std::min(hertz, 0.5f / dt);
    const float omega   = 2.0f * glm::pi<float>() * clamped;
    const float a1      = 2.0f * damping + dt * omega;
    const float a2      = dt * omega * a1;
    const float a3      = 1.0f / (1.0f + a2);
    return SoftConstraint{omega / a1, a2 * a3, a3};
}

} // namespace Vkm::Physics
