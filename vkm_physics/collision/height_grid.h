#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

#include <glm/glm.hpp>

#include "vkm_physics/geometry/bounds.h"

namespace Vkm::Physics {

/**
 * @brief The ground of a HeightGrid part: a square grid of heights centered on the part, with X and Z across and Y up.
 *
 * Each square is two triangles, split along the diagonal from point (i, j) to point (i + 1, j + 1), their fronts up.
 */
class HeightGrid {
    public:
        /// A grid with no ground, which nothing collides with.
        HeightGrid();

        /**
         * @brief Build the ground from @p heights, row by row.
         *
         * heights[j * resolution + i] stands at x = i * spacing - half and z = j * spacing - half, where half is (resolution - 1) * spacing / 2.
         *
         * @param heights    resolution * resolution heights, all finite, as asserted.
         * @param resolution Points along each side, at least two.
         * @param spacing    Distance between neighboring points, meters, more than zero.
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
        /// The points from first to last, (i, j) both, inside the grid and last not below first on either side.
        struct Region {
            glm::uvec2 first = {0u, 0u};
            glm::uvec2 last  = {0u, 0u};
        };

        /**
         * @brief Copy the heights of @p regions out of @p heights, as if the grid had been built with them.
         *
         * All the regions of one call are one change, with one number (serialUnder). Hand every region changed since the last step to one call, or a body asleep beside them may wake as well.
         *
         * Nothing may read the grid during the call, neither a step nor a cast. A body asleep on changed ground wakes in the next step.
         *
         * @param heights Every height of the grid, laid out as for the constructor. Only the points written are read, and they must be finite, as asserted.
         * @param regions The points to write, as asserted. They may overlap.
         */
        void write(const std::vector<float>& heights, const std::vector<Region>& regions);

        /**
         * @brief Append both triangles of every square whose bound overlaps @p box.
         *
         * @param box      In the grid's frame. A square that only touches one of its faces counts.
         * @param[out] out Indices of the triangles, added to what it holds.
         */
        void trianglesIn(const AABB& box, std::vector<uint32_t>& out) const;

        /**
         * @brief Append both triangles of every square whose bound a segment passes within @p grow of.
         *
         * @param origin   Where the segment starts, in the grid's frame.
         * @param dir      Its unit direction.
         * @param length   Its length, meters.
         * @param grow     The radius of a swept sphere, meters.
         * @param[out] out Indices of the triangles, added to what it holds.
         */
        void trianglesAlong(
            const glm::vec3& origin,
            const glm::vec3& dir,
            float length,
            float grow,
            std::vector<uint32_t>& out
        ) const;

        /**
         * @brief The corners of one triangle in the grid's frame, counter-clockwise seen from its front.
         *
         * The triangles of square (i, j) are number 2 * (j * (resolution - 1) + i) and the next.
         *
         * @param triangle An index below triangleCount().
         * @param[out] out Its three corners.
         */
        void corners(uint32_t triangle, glm::vec3* out) const;

        uint32_t triangleCount() const;

        /// A point at the origin when the grid has no ground.
        const AABB& bounds() const { return m_bounds; }

        /// The number of its last build or change, which no other grid or mesh has had; 0 when it has no ground.
        uint64_t serial() const { return m_serial; }

        /// The number it was built under, which no write changes; 0 when it has no ground.
        uint64_t built() const { return m_built; }

        /**
         * @brief A number that grows with each change to the squares under @p box, seen from above, in the grid's frame; 0 when none lies under it.
         *
         * It is the number of the last change under @p box, or of a later change near it: never older. A change that misses @p box leaves it no newer than serial() was before that change. While it stays the same, trianglesIn finds the same triangles in @p box.
         */
        uint64_t serialUnder(const AABB& box) const;

        /// The memory its heights and blocks take.
        size_t bytes() const;

    private:
        /**
         * @brief A square group of the grid's squares.
         *
         * It holds the points along all four of its sides, so neighbors share those between them.
         */
        struct Block {
            float    low     = 0.0f;  ///< Its lowest height, meters
            float    high    = 0.0f;  ///< Its highest height, meters
            uint64_t serial  = 0;     ///< The grid's number when a point of it last changed
            uint64_t before  = 0;     ///< Its serial before that change
            uint64_t changed = 0;     ///< The squares that change moved, a bit each: bit j * BLOCK + i for square (i, j) of the block
        };

    private:
        /// Bound the blocks that have the grid's current number, then the grid.
        void boundWritten();

        /// The first and last square under @p reach, seen from above; false when there is none.
        bool squaresUnder(const AABB& reach, glm::uvec2& first, glm::uvec2& last) const;

        /// Append both triangles of each square under @p reach, seen from above, whose block and own bound @p meets accepts.
        template <typename Meets>
        void forEachSquare(const AABB& reach, const Meets& meets, std::vector<uint32_t>& out) const;

    private:
        std::vector<float> m_heights;
        std::vector<Block> m_blocks;               ///< Row by row
        uint32_t           m_resolution   = 0;
        uint32_t           m_blocksAcross = 0;
        float              m_spacing      = 0.0f;
        float              m_half         = 0.0f;  ///< Half the grid's width, meters
        AABB               m_bounds;
        uint64_t           m_serial       = 0;
        uint64_t           m_built        = 0;
};

} // namespace Vkm::Physics
