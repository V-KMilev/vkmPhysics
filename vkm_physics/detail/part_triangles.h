#pragma once

#include <cstdint>
#include <vector>

#include <glm/glm.hpp>

#include "vkm_physics/geometry/bounds.h"
#include "vkm_physics/part.h"

namespace Vkm::Physics {

/**
 * @brief Whether @p shape is made of triangles: a mesh or a height grid.
 */
inline bool madeOfTriangles(Shape shape) {
    return shape == Shape::Triangles || shape == Shape::HeightGrid;
}

/// TriangleMesh::trianglesIn or HeightGrid::trianglesIn, whichever @p part is made of.
inline void trianglesIn(const Part& part, const AABB& box, std::vector<uint32_t>& out) {
    if (part.shape == Shape::Triangles) part.mesh->trianglesIn(box, out);
    else part.grid->trianglesIn(box, out);
}

/// TriangleMesh::trianglesAlong or HeightGrid::trianglesAlong, whichever @p part is made of.
inline void trianglesAlong(
    const Part& part,
    const glm::vec3& origin,
    const glm::vec3& dir,
    float length,
    float grow,
    std::vector<uint32_t>& out
) {
    if (part.shape == Shape::Triangles) part.mesh->trianglesAlong(origin, dir, length, grow, out);
    else part.grid->trianglesAlong(origin, dir, length, grow, out);
}

/// TriangleMesh::corners or HeightGrid::corners, whichever @p part is made of.
inline void corners(const Part& part, uint32_t triangle, glm::vec3* out) {
    if (part.shape == Shape::Triangles) part.mesh->corners(triangle, out);
    else part.grid->corners(triangle, out);
}

/**
 * @brief TriangleMesh::serial or HeightGrid::serialUnder, whichever @p part is made of.
 *
 * While it stays the same, trianglesIn finds the same triangles in @p box, in the part's frame.
 */
inline uint64_t serialUnder(const Part& part, const AABB& box) {
    return part.shape == Shape::Triangles ? part.mesh->serial() : part.grid->serialUnder(box);
}

/// The number that the mesh or the grid of @p part was built under, which no other has.
inline uint64_t builtUnder(const Part& part) {
    return part.shape == Shape::Triangles ? part.mesh->serial() : part.grid->built();
}

} // namespace Vkm::Physics
