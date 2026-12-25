#pragma once

#include <glm/glm.hpp>

namespace Vkm::Physics {

/**
 * @brief Where a line crosses a triangle, by the Moller-Trumbore method.
 *
 * @param origin A point on the line.
 * @param dir    Direction of the line. With a unit direction, @p t is a distance.
 * @param v0     First corner.
 * @param v1     Second corner.
 * @param v2     Third corner.
 * @param[out] t Where the line crosses, in multiples of @p dir; negative behind @p origin. Written only when it does.
 * @return True when the line passes through the triangle. False when it is parallel to the triangle's plane.
 */
bool rayTriangle(
    const glm::vec3& origin,
    const glm::vec3& dir,
    const glm::vec3& v0,
    const glm::vec3& v1,
    const glm::vec3& v2,
    float& t
);

} // namespace Vkm::Physics
