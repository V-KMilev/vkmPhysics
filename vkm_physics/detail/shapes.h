#pragma once

#include <glm/glm.hpp>

#include "vkm_physics/part.h"

namespace Vkm::Physics {

/**
 * @brief A box in world space: its center, its three unit axes and its half-sizes.
 */
struct BoxShape {
    glm::vec3 center      = {0.0f, 0.0f, 0.0f};
    glm::vec3 axes[3]     = {{1.0f, 0.0f, 0.0f}, {0.0f, 1.0f, 0.0f}, {0.0f, 0.0f, 1.0f}};
    glm::vec3 halfExtents = {0.5f, 0.5f, 0.5f};
};

/**
 * @brief A capsule in world space: the ends of a segment and the radius around it.
 *
 * Where a equals b, it is a sphere.
 */
struct CapsuleShape {
    glm::vec3 a      = {0.0f, -0.5f, 0.0f};
    glm::vec3 b      = {0.0f,  0.5f, 0.0f};
    float     radius = 0.5f;
};

} // namespace Vkm::Physics
