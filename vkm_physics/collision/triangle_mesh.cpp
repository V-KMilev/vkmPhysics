#include "vkm_physics/collision/triangle_mesh.h"

#include <cmath>
#include <utility>

#include "vkm_log/assert.h"

#include "vkm_physics/detail/mesh_bvh.h"
#include "vkm_physics/detail/serial.h"

namespace Vkm::Physics {

TriangleMesh::TriangleMesh() = default;

TriangleMesh::TriangleMesh(std::vector<glm::vec3> points) : m_points(std::move(points)) {
    VKM_ASSERT(m_points.size() % 3 == 0, "a mesh's %zu corners are not three a triangle", m_points.size());
    // Held as long as the mesh, so none of the room a caller grew them in.
    m_points.shrink_to_fit();
    for ([[maybe_unused]] const glm::vec3& point : m_points) {
        VKM_ASSERT(
            std::isfinite(point.x) && std::isfinite(point.y) && std::isfinite(point.z),
            "a mesh's corner is not finite"
        );
    }
    m_nodes = buildMeshBvh(m_points);
    if (m_nodes.empty()) return;
    m_bounds = m_nodes[0].bounds;
    m_serial = nextSerial();
}

TriangleMesh::~TriangleMesh() = default;

TriangleMesh::TriangleMesh(TriangleMesh && other) noexcept
    : m_points(std::move(other.m_points))
    , m_nodes(std::move(other.m_nodes))
    , m_bounds(std::exchange(other.m_bounds, AABB{}))
    , m_serial(std::exchange(other.m_serial, 0u))
{
    other.m_points.clear();
    other.m_nodes.clear();
}

TriangleMesh& TriangleMesh::operator=(TriangleMesh && other) noexcept {
    if (this == &other) return *this;
    m_points = std::move(other.m_points);
    m_nodes  = std::move(other.m_nodes);
    m_bounds = std::exchange(other.m_bounds, AABB{});
    m_serial = std::exchange(other.m_serial, 0u);
    other.m_points.clear();
    other.m_nodes.clear();
    return *this;
}

void TriangleMesh::trianglesIn(const AABB& box, std::vector<uint32_t>& out) const {
    queryMeshBvh(m_nodes, box, out);
}

void TriangleMesh::trianglesAlong(
    const glm::vec3& origin,
    const glm::vec3& dir,
    float length,
    float grow,
    std::vector<uint32_t>& out
) const {
    queryMeshBvhSegment(m_nodes, origin, dir, length, grow, out);
}

size_t TriangleMesh::bytes() const {
    return m_points.capacity() * sizeof(glm::vec3) + m_nodes.capacity() * sizeof(MeshNode);
}

void TriangleMesh::corners(uint32_t triangle, glm::vec3* out) const {
    for (uint32_t c = 0; c < 3; ++c) out[c] = m_points[triangle * 3 + c];
}

} // namespace Vkm::Physics
