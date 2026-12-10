#pragma once

#include <algorithm>
#include <cmath>
#include <limits>

#include <glm/glm.hpp>

namespace Vkm::Physics {

/// An axis-aligned box.
struct AABB {
    glm::vec3 min{0.0f};
    glm::vec3 max{0.0f};

    glm::vec3 center() const noexcept { return (min + max) * 0.5f; }

    glm::vec3 halfExtent() const noexcept { return (max - min) * 0.5f; }

    /// A box that holds nothing; the first expand() makes it the box of what it is given.
    static AABB empty() noexcept {
        const float most = std::numeric_limits<float>::max();
        return {glm::vec3(most), glm::vec3(-most)};
    }

    /// Grow to hold @p point.
    void expand(const glm::vec3& point) noexcept {
        min = glm::min(min, point);
        max = glm::max(max, point);
    }

    /// Grow to hold @p other.
    void expand(const AABB& other) noexcept {
        min = glm::min(min, other.min);
        max = glm::max(max, other.max);
    }

    /// Whether the two share a point; faces that only touch count.
    bool overlaps(const AABB& other) const noexcept {
        return glm::all(glm::lessThanEqual(min, other.max))
            && glm::all(glm::greaterThanEqual(max, other.min));
    }
};

/**
 * @brief The bound of a box after a rotation and a move, by Arvo's method.
 *
 * @param linear The rotation; its columns are the box's axes in the new space.
 * @param offset Where the box's origin lands in the new space.
 * @param local  The box in its own space.
 * @return The axis-aligned box around it in the new space.
 */
inline AABB transform(const glm::mat3& linear, const glm::vec3& offset, const AABB& local) {
    AABB moved{offset, offset};
    for (int j = 0; j < 3; ++j) {
        const glm::vec3 a = linear[j] * local.min[j];
        const glm::vec3 b = linear[j] * local.max[j];
        moved.min += glm::min(a, b);
        moved.max += glm::max(a, b);
    }
    return moved;
}

/**
 * @brief Whether a ray meets a box within @p limit, by the slab test.
 *
 * @param origin  Where the ray starts.
 * @param inverse One over each component of the ray's unit direction; infinity where that is zero.
 * @param low     The box's lowest corner.
 * @param high    Its highest corner.
 * @param limit   How far along the ray to look.
 * @return True when the ray may meet the box within @p limit. A ray in the plane of a face counts.
 */
inline bool rayMeetsBox(
    const glm::vec3& origin,
    const glm::vec3& inverse,
    const glm::vec3& low,
    const glm::vec3& high,
    float limit
) {
    const glm::vec3 a = (low - origin) * inverse;
    const glm::vec3 b = (high - origin) * inverse;
    glm::vec3 enters  = glm::min(a, b);
    glm::vec3 leaves  = glm::max(a, b);
    // A ray along an axis and in the plane of a face gives 0 times infinity, a NaN: it must bound nothing on that axis, which min and max alone do for only one of the two faces.
    for (int i = 0; i < 3; ++i) {
        if (std::isnan(a[i]) || std::isnan(b[i])) {
            enters[i] = -std::numeric_limits<float>::infinity();
            leaves[i] = std::numeric_limits<float>::infinity();
        }
    }
    const float enter = std::max(std::max(enters.x, enters.y), std::max(enters.z, 0.0f));
    const float leave = std::min(std::min(leaves.x, leaves.y), std::min(leaves.z, limit));
    return !(enter > leave);
}

} // namespace Vkm::Physics
