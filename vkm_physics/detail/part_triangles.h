#pragma once

#include <cstdint>
#include <vector>

#include <glm/glm.hpp>

#include "vkm_physics/geometry/bounds.h"
#include "vkm_physics/part.h"

namespace Vkm::Physics {

/// Whether @p shape is made of triangles: a Triangles part's mesh or a HeightGrid part's ground, whose triangles the functions below find in the part's frame.
inline bool madeOfTriangles(Shape shape) {
    return shape == Shape::Triangles || shape == Shape::HeightGrid;
}

/// TriangleMesh::trianglesIn or HeightGrid::trianglesIn, by @p part's shape.
inline void trianglesIn(const Part& part, const AABB& box, std::vector<uint32_t>& out) {
    if (part.shape == Shape::Triangles) part.mesh->trianglesIn(box, out);
    else part.grid->trianglesIn(box, out);
}

/// TriangleMesh::trianglesAlong or HeightGrid::trianglesAlong, by @p part's shape.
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

/// TriangleMesh::corners or HeightGrid::corners, by @p part's shape.
inline void corners(const Part& part, uint32_t triangle, glm::vec3* out) {
    if (part.shape == Shape::Triangles) part.mesh->corners(triangle, out);
    else part.grid->corners(triangle, out);
}

/// The serial of what @p part is made of, by its shape.
inline uint64_t serialOf(const Part& part) {
    return part.shape == Shape::Triangles ? part.mesh->serial() : part.grid->serial();
}

} // namespace Vkm::Physics
