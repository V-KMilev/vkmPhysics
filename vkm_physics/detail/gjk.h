#pragma once

#include <glm/glm.hpp>

#include "vkm_physics/detail/support.h"

namespace Vkm::Physics {

/**
 * @brief The nearest points of two convex shapes that lie apart, by GJK.
 *
 * Knows nothing of either shape but its support point in a direction. Its tolerance is a share of the shapes' size, so a shape of centimeters is judged as finely as one of meters, and a caller places both about a point near them, where a float keeps their digits.
 *
 * @param a First shape.
 * @param b Second shape.
 * @param[out] onA The point of @p a nearest @p b; written only on true.
 * @param[out] onB The point of @p b nearest @p a, so onA - onB is the shortest way between them, square to each where it is flat; written only on true.
 * @return True when the two lie apart; false when they overlap or come within the tolerance of touching.
 */
bool gjkNearest(const SupportShape& a, const SupportShape& b, glm::vec3& onA, glm::vec3& onB);

} // namespace Vkm::Physics
