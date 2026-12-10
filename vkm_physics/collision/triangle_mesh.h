#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

#include <glm/glm.hpp>

#include "vkm_physics/geometry/bounds.h"

namespace Vkm::Physics {

struct MeshNode;

/**
 * @brief The triangles a Triangles part is made of, in the part's frame, and the tree a step and a cast find them by: built once, never changed.
 *
 * Each is numbered as it is built, a number no other mesh or grid has had: a step knows the triangles under a body at rest by it, so a mesh built where a freed one was is told from it.
 */
class TriangleMesh {
    public:
        /// No triangles: a part made of it meets nothing.
        TriangleMesh();

        /**
         * @brief Build the tree over @p points, three corners a triangle, counter-clockwise about the front.
         *
         * @param points The corners, finite and three a triangle, as asserted; reordered so each node's triangles lie together.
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
         * @brief Append every triangle whose tree node overlaps @p box, in the mesh's frame.
         *
         * @param box      The box, faces included.
         * @param[out] out Triangle indices, appended; not cleared.
         */
        void trianglesIn(const AABB& box, std::vector<uint32_t>& out) const;

        /**
         * @brief Append every triangle whose tree node a segment passes within @p grow of, in the mesh's frame: a long cast opens only the nodes along it.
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
         * @brief Triangle @p triangle's corners, in the mesh's frame, counter-clockwise about its front.
         *
         * @param triangle An index below triangleCount().
         * @param[out] out Its three corners.
         */
        void corners(uint32_t triangle, glm::vec3* out) const;

        uint32_t triangleCount() const { return static_cast<uint32_t>(m_points.size() / 3); }

        /// Every triangle's bound together; a point at the origin with none.
        const AABB& bounds() const { return m_bounds; }

        /// The number it was built under, which no other mesh or grid has had; 0 for one with no triangles.
        uint64_t serial() const { return m_serial; }

        /// The memory it holds beside itself, bytes: its corners and its tree.
        size_t bytes() const;

    private:
        std::vector<glm::vec3> m_points;      ///< Three corners a triangle, in the tree's order
        std::vector<MeshNode>  m_nodes;       ///< The tree, root first
        AABB                   m_bounds;
        uint64_t               m_serial = 0;
};

} // namespace Vkm::Physics
