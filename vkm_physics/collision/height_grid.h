#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

#include <glm/glm.hpp>

#include "vkm_physics/geometry/bounds.h"

namespace Vkm::Physics {

/**
 * @brief Ground a HeightGrid part is made of: heights on a square grid, centered on the part, X and Z across and Y up; built once, never changed.
 *
 * Each square is two triangles split along its diagonal from (i, j) to (i + 1, j + 1), front up, which a step and a cast meet as a mesh's. Numbered as it is built, as a TriangleMesh is, from the same count.
 */
class HeightGrid {
    public:
        /// No ground: a part made of it meets nothing.
        HeightGrid();

        /**
         * @brief Ground of @p heights, row by row: heights[j * resolution + i] stands at x = i * spacing - half, z = j * spacing - half, half being (resolution - 1) * spacing / 2.
         *
         * @param heights    resolution * resolution finite heights, as asserted.
         * @param resolution Points a side, at least two.
         * @param spacing    Meters between neighbors, more than zero.
         */
        HeightGrid(std::vector<float> heights, uint32_t resolution, float spacing);

        ~HeightGrid();

        HeightGrid(const HeightGrid& other) = delete;
        HeightGrid& operator=(const HeightGrid& other) = delete;

        /// Leaves @p other with no ground.
        HeightGrid(HeightGrid && other) noexcept;
        /// Leaves @p other with no ground.
        HeightGrid& operator=(HeightGrid && other) noexcept;

    public:
        /**
         * @brief Append every triangle of a square whose block of the grid overlaps @p box, in the grid's frame.
         *
         * @param box      The box, faces included.
         * @param[out] out Triangle indices, appended; not cleared.
         */
        void trianglesIn(const AABB& box, std::vector<uint32_t>& out) const;

        /**
         * @brief Append every triangle of a square a segment passes within @p grow of, in the grid's frame.
         *
         * @param origin   Segment start.
         * @param dir      Unit direction.
         * @param length   Segment length.
         * @param grow     How far from the segment still counts: a swept sphere's radius.
         * @param[out] out Triangle indices, appended; not cleared.
         */
        void trianglesAlong(
            const glm::vec3& origin,
            const glm::vec3& dir,
            float length,
            float grow,
            std::vector<uint32_t>& out
        ) const;

        /**
         * @brief Triangle @p triangle's corners, in the grid's frame, counter-clockwise about its front: square (i, j)'s two are 2 * (j * (resolution - 1) + i) and the next.
         *
         * @param triangle An index below triangleCount().
         * @param[out] out Its three corners.
         */
        void corners(uint32_t triangle, glm::vec3* out) const;

        uint32_t triangleCount() const;

        /// The whole grid's bound; a point at the origin with no ground.
        const AABB& bounds() const { return m_bounds; }

        /// The number it was built under, which no other grid or mesh has had; 0 for one with no ground.
        uint64_t serial() const { return m_serial; }

        /// The memory it holds beside itself, bytes: its heights and each block's lowest and highest.
        size_t bytes() const;

    private:
        /// Append both triangles of each square under @p reach, in X and Z, whose bound @p meets takes, its block's first.
        template <typename Meets>
        void forEachSquare(const AABB& reach, const Meets& meets, std::vector<uint32_t>& out) const;

    private:
        std::vector<float>     m_heights;
        std::vector<glm::vec2> m_blocks;              ///< Each block of squares, row by row: its lowest and highest height
        uint32_t               m_resolution   = 0;
        uint32_t               m_blocksAcross = 0;
        float                  m_spacing      = 0.0f;
        float                  m_half         = 0.0f;  ///< Half the grid's width
        AABB                   m_bounds;
        uint64_t               m_serial       = 0;
};

} // namespace Vkm::Physics
