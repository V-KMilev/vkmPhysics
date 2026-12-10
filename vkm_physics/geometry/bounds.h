#pragma once

#include <algorithm>
#include <cmath>
#include <limits>

#include <glm/glm.hpp>

namespace Vkm::Physics {

/// An axis-aligned box: a part's, a body's, or what a sweep runs through.
struct AABB {
    glm::vec3 min{0.0f};
    glm::vec3 max{0.0f};

    glm::vec3 center() const noexcept { return (min + max) * 0.5f; }

    glm::vec3 halfExtent() const noexcept { return (max - min) * 0.5f; }

    /// A box holding nothing, which the first expand() makes the thing it holds.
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

    /// Whether it shares any point with @p other, faces included.
    bool overlaps(const AABB& other) const noexcept {
        return glm::all(glm::lessThanEqual(min, other.max))
            && glm::all(glm::greaterThanEqual(max, other.min));
    }
};

/**
 * @brief A box turned and placed - a rotation and a position, as a body's pose is held - by Arvo's method, not eight corners.
 *
 * @param linear The rotation, its columns the box's axes in the new space.
 * @param offset Where the box's origin lands.
 * @param local  Box in its own space.
 * @return Box in the new space.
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
 * @brief Whether a ray meets a world box before @p limit: the slab test, with the divisions made once a ray.
 *
 * A ray square to an axis is inside that axis's slab all along or never: the infinities in @p inverse say which, and a NaN from one lying in a face's plane rejects nothing.
 *
 * @param origin  Ray origin.
 * @param inverse One over each of the ray's unit direction's components.
 * @param low     The box's least corner.
 * @param high    Its greatest.
 * @param limit   Furthest distance of interest.
 * @return True when the ray may meet the box within @p limit.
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
    // Along an axis and in one of its faces' planes, a bound is 0 times infinity: it bounds nothing. As min and max take it, it would close the slab in the top face's plane and not in the bottom's.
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
