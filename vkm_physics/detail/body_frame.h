#pragma once

#include <algorithm>
#include <cstdint>

#include <glm/glm.hpp>
#include <glm/gtc/quaternion.hpp>

#include "vkm_physics/body.h"
#include "vkm_physics/detail/mass_model.h"

namespace Vkm::Physics {

/**
 * @brief How a body's mass is spread, and the pose it began the step in.
 */
struct BodyFrame {
    float     invMass  = 0.0f;                     ///< One over its mass; 0 for a body that is not Dynamic
    float     reach    = 0.0f;                     ///< From its center of mass to the furthest corner of its bound, meters
    MassModel model;
    glm::vec3 position = {0.0f, 0.0f, 0.0f};       ///< Where its origin was as the step began. For a body its caller moves, its velocities are taken back off its pose (docs/how-it-works.md, "A step")
    glm::quat rotation = {1.0f, 0.0f, 0.0f, 0.0f}; ///< The same for its rotation
};

/**
 * @brief Whether a push can turn @p body.
 *
 * One that cannot be turned may still have a spin, as a Kinematic body does.
 */
inline bool canBeTurned(const Body& body) {
    return body.motion == Motion::Dynamic && !body.freezeRotation && body.partCount > 0;
}

/**
 * @brief The spin @p body has in a step: none for a Static one, nor for one with freezeRotation, which keeps the orientation its caller gave it.
 */
inline glm::vec3 spinHeld(const Body& body) {
    return body.motion == Motion::Static || body.freezeRotation ? glm::vec3(0.0f) : body.angularVelocity;
}

/**
 * @brief How easily a body turns about its center of mass.
 *
 * @param body  For its mass and for whether it can be turned.
 * @param model How its mass lies.
 * @return One over each of its moments of inertia, about its own axes; zero for a body that cannot be turned.
 */
inline glm::vec3 inverseInertiaLocal(const Body& body, const MassModel& model) {
    if (!canBeTurned(body)) return glm::vec3(0.0f);
    // unfit keeps the three within MAX_INERTIA_SPREAD of each other, so that a joint's hold loses none of them to rounding.
    return 1.0f / model.inertia(body.mass);
}

/**
 * @brief The fastest that any point of @p parts moves.
 *
 * A capsule is at most as fast as the faster of its ends plus the spin times its radius.
 *
 * @param parts    In the body's frame.
 * @param count    How many there are.
 * @param velocity The body's origin's, in the body's frame.
 * @param spin     In the body's frame.
 * @return The speed; zero for no parts.
 */
inline float fastestPoint(const Part* parts, uint32_t count, const glm::vec3& velocity, const glm::vec3& spin) {
    float fastest = 0.0f;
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

} // namespace Vkm::Physics
