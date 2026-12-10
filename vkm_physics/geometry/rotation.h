#pragma once

#include <glm/glm.hpp>
#include <glm/gtc/quaternion.hpp>

namespace Vkm::Physics {

/**
 * @brief The rotation that carries @p from onto @p to, the shorter way round, as an axis scaled by its angle in radians (world space).
 *
 * Its angle comes from a fixed polynomial, not the C library's atan2, so every build of one source returns the same bits.
 *
 * @param from Orientation turned from.
 * @param to   Orientation turned to.
 * @return Axis times angle; divided by a time, the spin that turns one into the other in it.
 */
glm::vec3 rotationBetween(const glm::quat& from, const glm::quat& to);

/**
 * @brief @p rotation turned by @p spin for @p seconds: about the spin's axis by its length times the time, however far, as a step turns a body, a Dynamic body's spin that moves its surface first cut to MAX_TURN a step (body.h).
 *
 * Its sine and cosine come from fixed polynomials, not the C library's, so every build of one source returns the same bits; no spin, or no time, returns @p rotation as it is.
 *
 * @param rotation Orientation turned from, of unit length.
 * @param spin     Angular velocity, radians per second, world space.
 * @param seconds  How long it turns; negative turns it back.
 * @return The orientation turned to, of unit length.
 */
glm::quat turned(const glm::quat& rotation, const glm::vec3& spin, float seconds);

} // namespace Vkm::Physics
