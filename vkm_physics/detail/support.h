#pragma once

#include <cstdint>

#include <glm/glm.hpp>

#include "vkm_physics/detail/shapes.h"

namespace Vkm::Physics {

/**
 * @brief A convex shape as GJK sees it: only its furthest point along a direction is ever asked for.
 */
struct SupportShape {
    /// Which member holds the shape.
    enum class Kind : uint8_t {
        Box,      ///< Reads box
        Capsule,  ///< Reads capsule; a sphere where its a equals its b
        Points    ///< Reads points and count
    };

    Kind         kind = Kind::Box;
    BoxShape     box;
    CapsuleShape capsule;

    const glm::vec3* points = nullptr;
    uint32_t         count  = 0;
};

/**
 * @brief Wrap a box for GJK.
 *
 * @param box World space.
 * @return The box, as GJK reads it.
 */
SupportShape supportOf(const BoxShape& box);

/**
 * @brief Wrap a capsule for GJK.
 *
 * @param capsule World space.
 * @return The capsule, as GJK reads it.
 */
SupportShape supportOf(const CapsuleShape& capsule);

/**
 * @brief Wrap a set of points for GJK, which sees their convex hull.
 *
 * @param points They must outlive the shape.
 * @param count  How many there are, at least one.
 * @return The set, as GJK reads it.
 */
SupportShape supportOfPoints(const glm::vec3* points, uint32_t count);

/**
 * @brief The furthest point of @p shape along @p direction.
 *
 * @param shape     The shape.
 * @param direction Not zero; it need not be of unit length.
 * @return That point, in the space the shape is given in.
 */
glm::vec3 support(const SupportShape& shape, const glm::vec3& direction);

/// A point inside @p shape: the center of a box or a capsule, the mean of a set of points.
glm::vec3 middleOf(const SupportShape& shape);

} // namespace Vkm::Physics
