#pragma once

#include <cstdint>

#include <glm/glm.hpp>

#include "vkm_physics/detail/shapes.h"

namespace Vkm::Physics {

/**
 * @brief A convex shape reduced to the one question GJK asks: its furthest point along a direction.
 *
 * The primitives keep their hand-written pair routines, which return up to four contact points (a box resting on a box needs them); GJK answers overlap alone.
 */
struct SupportShape {
    /// Which member below holds the shape.
    enum class Kind : uint8_t {
        Box,      ///< Reads box
        Capsule,  ///< Reads capsule; a == b is a sphere
        Points    ///< Reads points + count, already in world space
    };

    Kind         kind = Kind::Box;
    BoxShape     box;
    CapsuleShape capsule;

    const glm::vec3* points = nullptr;
    uint32_t         count  = 0;
};

/**
 * @brief Build a support view of an oriented box.
 *
 * @param box Box in world space.
 * @return The box, as GJK reads it.
 */
SupportShape supportOf(const BoxShape& box);

/**
 * @brief Build a support view of a capsule.
 *
 * @param capsule Capsule in world space.
 * @return The capsule, as GJK reads it.
 */
SupportShape supportOf(const CapsuleShape& capsule);

/**
 * @brief Build a support view of a point cloud, which is its convex hull.
 *
 * No hull need be computed: every extreme point of a set is a vertex of its hull.
 *
 * @param points World-space points; must outlive the shape.
 * @param count  How many; at least one.
 * @return The point set, as GJK reads it.
 */
SupportShape supportOfPoints(const glm::vec3* points, uint32_t count);

/**
 * @brief The furthest point of @p shape along @p direction.
 *
 * @param shape Shape to query.
 * @param direction Need not be normalized, but not zero.
 * @return The extreme point, world space.
 */
glm::vec3 support(const SupportShape& shape, const glm::vec3& direction);

/**
 * @brief The point of a triangle nearest @p p.
 *
 * @param p The point.
 * @param a First corner.
 * @param b Second corner.
 * @param c Third corner.
 * @return The nearest point: on the face, an edge or a corner.
 */
glm::vec3 closestPointOnTriangle(
    const glm::vec3& p,
    const glm::vec3& a,
    const glm::vec3& b,
    const glm::vec3& c
);

} // namespace Vkm::Physics
