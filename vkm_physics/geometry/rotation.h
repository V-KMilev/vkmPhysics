#pragma once

#include <glm/glm.hpp>
#include <glm/gtc/quaternion.hpp>

namespace Vkm::Physics {

/**
 * @brief The rotation that turns @p from into @p to the shorter way round.
 *
 * It uses a polynomial and not the C library's atan2, so that every build returns the same bits.
 *
 * @param from The orientation to turn from.
 * @param to   The orientation to turn to.
 * @return An axis times an angle in radians, world space. Divided by a time, it is the spin that makes this turn in that time.
 */
glm::vec3 rotationBetween(const glm::quat& from, const glm::quat& to);

/**
 * @brief Turn @p rotation by @p spin for @p seconds, by the whole angle, up to 3200 radians.
 *
 * It uses polynomials and not the C library's sine, so that every build returns the same bits.
 *
 * @param rotation Of unit length.
 * @param spin     Radians per second, world space.
 * @param seconds  A negative time turns it back.
 * @return The orientation after the turn, of unit length; @p rotation to the bit with no spin or no time.
 */
glm::quat turned(const glm::quat& rotation, const glm::vec3& spin, float seconds);

} // namespace Vkm::Physics
