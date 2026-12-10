#pragma once

#include <cstdint>
#include <limits>
#include <vector>

#include <glm/glm.hpp>

#include "vkm_physics/geometry/bounds.h"

namespace Vkm::Physics {

inline constexpr uint32_t MAX_MESH_DEPTH = std::numeric_limits<uint32_t>::digits;  ///< The most levels a tree may have below its root, which sizes the stack of a walk. Each level halves a count of triangles kept in a uint32_t

/**
 * @brief One node of the tree over a mesh's triangles, a bounding volume hierarchy.
 *
 * The left child of an inner node is the next node in the array.
 */
struct MeshNode {
    AABB bounds;  ///< The bound of its triangles

    uint32_t firstTriangle = 0;  ///< Leaf: its first triangle
    uint32_t triangleCount = 0;  ///< Leaf: how many triangles it has; 0 marks an inner node
    uint32_t rightChild    = 0;  ///< Inner node: index of its right child
};

/**
 * @brief Build the tree over @p triangles.
 *
 * @param[in,out] triangles Points, three for each triangle. They are reordered, so that those of each node lie together.
 * @return The nodes, root first; empty when there is no whole triangle.
 */
std::vector<MeshNode> buildMeshBvh(std::vector<glm::vec3>& triangles);

/**
 * @brief Collect the triangles of every leaf whose bound overlaps @p box.
 *
 * @param nodes    From buildMeshBvh.
 * @param box      In the space of the mesh's own points.
 * @param[out] out Indices of the triangles, added to what it holds.
 */
void queryMeshBvh(const std::vector<MeshNode>& nodes, const AABB& box, std::vector<uint32_t>& out);

/**
 * @brief Collect the triangles of every leaf that a segment passes within @p grow of.
 *
 * @param nodes    From buildMeshBvh.
 * @param origin   Where the segment starts, in the space of the mesh's own points.
 * @param dir      Its unit direction.
 * @param length   Its length, meters.
 * @param grow     The radius of a swept sphere, meters.
 * @param[out] out Indices of the triangles, added to what it holds.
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
