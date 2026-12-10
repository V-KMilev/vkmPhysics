#pragma once

#include <glm/glm.hpp>

#include "vkm_physics/detail/support.h"

namespace Vkm::Physics {

/**
 * @brief The nearest points of two convex shapes that lie apart, by the GJK algorithm.
 *
 * Both shapes must be placed relative to a point near them, where a float keeps the most digits.
 *
 * @param a        First shape.
 * @param b        Second shape.
 * @param[out] onA The point of @p a nearest to @p b. Written only on true.
 * @param[out] onB The point of @p b nearest to @p a. Written only on true. onA - onB is square to a flat face that it ends on.
 * @return True when the two lie apart; false when they overlap or come within the tolerance of touching, a share of their size.
 */
bool gjkNearest(const SupportShape& a, const SupportShape& b, glm::vec3& onA, glm::vec3& onB);

/**
 * @brief How much each corner of a triangle weighs in its point nearest to the origin.
 *
 * A triangle whose corners lie on a line counts as its nearest edge.
 *
 * @param a           First corner.
 * @param b           Second corner.
 * @param c           Third corner.
 * @param[out] weight Three weights, each zero or more, which add up to one.
 */
void triangleWeights(const glm::vec3& a, const glm::vec3& b, const glm::vec3& c, float* weight);

} // namespace Vkm::Physics
