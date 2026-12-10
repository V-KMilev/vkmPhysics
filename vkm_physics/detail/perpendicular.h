#pragma once

#include <cmath>

#include <glm/glm.hpp>

namespace Vkm::Physics {

/**
 * @brief A unit direction square to @p v that depends on @p v alone.
 *
 * @p v is crossed with the world axis it is furthest from, so the product is never shorter than the square root of two thirds of @p v's length (Hughes, Moller 1999).
 *
 * @param v Not zero.
 * @return Of unit length.
 */
inline glm::vec3 perpendicularTo(const glm::vec3& v) {
    const glm::vec3 ref = std::fabs(v.x) < std::fabs(v.y) && std::fabs(v.x) < std::fabs(v.z)
        ? glm::vec3(1.0f, 0.0f, 0.0f)
        : (std::fabs(v.y) < std::fabs(v.z) ? glm::vec3(0.0f, 1.0f, 0.0f) : glm::vec3(0.0f, 0.0f, 1.0f));
    return glm::normalize(glm::cross(v, ref));
}

} // namespace Vkm::Physics
