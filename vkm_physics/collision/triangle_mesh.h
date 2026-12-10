#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

#include <glm/glm.hpp>

#include "vkm_physics/geometry/bounds.h"

namespace Vkm::Physics {

struct MeshNode;

/**
 * @brief The triangles of a Triangles part, in the part's own frame.
 *
 * It never changes once it is built.
 */
class TriangleMesh {
    public:
        /// A mesh with no triangles, which nothing collides with.
        TriangleMesh();

        /**
         * @brief Build the tree that steps and casts search.
         *
         * @param points Three corners for each triangle, counter-clockwise seen from its front, all finite, as asserted. The mesh reorders the triangles. Triangles that meet hold the corners they share to the bit; an edge whose corners differ acts as a free edge.
         */
        explicit TriangleMesh(std::vector<glm::vec3> points);

        ~TriangleMesh();

        TriangleMesh(const TriangleMesh& other) = delete;
        TriangleMesh& operator=(const TriangleMesh& other) = delete;

        /// Leaves @p other with no triangles.
        TriangleMesh(TriangleMesh && other) noexcept;
        /// Leaves @p other with no triangles.
        TriangleMesh& operator=(TriangleMesh && other) noexcept;

    public:
        /**
         * @brief Append the triangles of every leaf of the tree that overlaps @p box, a few outside the box among them.
         *
         * @param box      In the mesh's frame. A leaf that only touches one of its faces counts.
         * @param[out] out Indices of the triangles, added to what it holds.
         */
        void trianglesIn(const AABB& box, std::vector<uint32_t>& out) const;

        /**
         * @brief Append the triangles of every leaf of the tree that a segment passes within @p grow of.
         *
         * @param origin   Where the segment starts, in the mesh's frame.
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
         * @brief The corners of one triangle in the mesh's frame, counter-clockwise seen from its front.
         *
         * @param triangle An index below triangleCount().
         * @param[out] out Its three corners.
         */
        void corners(uint32_t triangle, glm::vec3* out) const;

        uint32_t triangleCount() const { return static_cast<uint32_t>(m_points.size() / 3); }

        /// A point at the origin when the mesh has no triangles.
        const AABB& bounds() const { return m_bounds; }

        /// The number it was built under, which no other mesh or grid has had, even one that stood in the same memory; 0 when it has no triangles.
        uint64_t serial() const { return m_serial; }

        /// The memory its corners and its tree take.
        size_t bytes() const;

    private:
        std::vector<glm::vec3> m_points;      ///< Three corners for each triangle, in the tree's order
        std::vector<MeshNode>  m_nodes;       ///< Root first
        AABB                   m_bounds;
        uint64_t               m_serial = 0;
};

} // namespace Vkm::Physics
