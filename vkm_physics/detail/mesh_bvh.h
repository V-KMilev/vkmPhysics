#pragma once

#include <cstdint>
#include <vector>

#include <glm/glm.hpp>

#include "vkm_physics/geometry/bounds.h"

namespace Vkm::Physics {

inline constexpr uint32_t MAX_MESH_DEPTH = 63;  ///< The most levels a mesh tree has below its root, which a walk's stack holds: twice the 31 buildMeshBvh's median split makes at most for any count, so no tree outgrows it.

/**
 * @brief One node of a triangle mesh's bounding hierarchy.
 *
 * A leaf names a run of triangles; an interior node names its right child, its left is next.
 */
struct MeshNode {
    AABB bounds;  ///< Its triangles' bound

    uint32_t firstTriangle = 0;  ///< Leaf: first triangle; interior: unused
    uint32_t triangleCount = 0;  ///< 0 marks an interior node
    uint32_t rightChild    = 0;  ///< Interior: the far child; left is this + 1
};

/**
 * @brief Build a hierarchy over @p triangles, reordering them to match.
 *
 * @param[in,out] triangles Points, three per triangle; reordered so a node's are contiguous.
 * @return The nodes, root first. Empty when @p triangles holds no whole one.
 */
std::vector<MeshNode> buildMeshBvh(std::vector<glm::vec3>& triangles);

/**
 * @brief Collect the triangles whose node overlaps @p box.
 *
 * @param nodes    Hierarchy from buildMeshBvh.
 * @param box      The box, in the tree's own space: the raw points, before the part's center and the body's pose place them.
 * @param[out] out Triangle indices, appended; not cleared.
 */
void queryMeshBvh(const std::vector<MeshNode>& nodes, const AABB& box, std::vector<uint32_t>& out);

/**
 * @brief Collect the triangles whose node a segment passes within @p grow of.
 *
 * For casts: a long ray's bounding box covers a slab of floor, while testing each node against the segment opens only the nodes along the way.
 *
 * @param nodes Hierarchy from buildMeshBvh.
 * @param origin Segment start, in the tree's space.
 * @param dir Unit direction, in the tree's space.
 * @param length Segment length.
 * @param grow How far from the segment still counts: a swept sphere's radius.
 * @param[out] out Triangle indices, appended; not cleared.
 */
void queryMeshBvhSegment(
    const std::vector<MeshNode>& nodes,
    const glm::vec3& origin,
    const glm::vec3& dir,
    float length,
    float grow,
    std::vector<uint32_t>& out
);

} // namespace Vkm::Physics
