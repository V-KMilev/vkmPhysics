#include "vkm_physics/detail/mesh_bvh.h"

#include <algorithm>
#include <array>
#include <utility>

#include "vkm_log/assert.h"

#include "vkm_physics/geometry/bounds.h"

namespace Vkm::Physics {

namespace {

constexpr uint32_t LEAF_TRIANGLES = 4;  ///< At or below this many triangles a node is a leaf; splitting further costs more than the tests saved.

AABB boundsOf(const std::vector<glm::vec3>& triangles, uint32_t first, uint32_t count) {
    AABB bounds = AABB::empty();
    for (uint32_t t = first; t < first + count; ++t) {
        for (uint32_t c = 0; c < 3; ++c) bounds.expand(triangles[t * 3 + c]);
    }
    return bounds;
}

glm::vec3 centroidOf(const std::vector<glm::vec3>& triangles, uint32_t triangle) {
    return (triangles[triangle * 3 + 0] + triangles[triangle * 3 + 1] + triangles[triangle * 3 + 2]) / 3.0f;
}

void swapTriangles(std::vector<glm::vec3>& triangles, uint32_t a, uint32_t b) {
    if (a == b) return;
    for (uint32_t c = 0; c < 3; ++c) {
        std::swap(triangles[a * 3 + c], triangles[b * 3 + c]);
    }
}

uint32_t buildNode(
    std::vector<glm::vec3>& triangles,
    std::vector<MeshNode>& nodes,
    uint32_t first,
    uint32_t count
) {
    const uint32_t self = static_cast<uint32_t>(nodes.size());
    nodes.push_back({});

    const AABB bounds = boundsOf(triangles, first, count);
    nodes[self].bounds = bounds;

    if (count <= LEAF_TRIANGLES) {
        nodes[self].firstTriangle = first;
        nodes[self].triangleCount = count;
        return self;
    }

    // Widest axis, median split.
    const glm::vec3 extent = bounds.max - bounds.min;
    int axis = 0;
    if (extent.y > extent[axis]) axis = 1;
    if (extent.z > extent[axis]) axis = 2;

    // Stable, not nth_element: the order within each half is contact order, and nth_element's differs between libstdc++ and MSVC, so one world would simulate differently.
    std::vector<std::pair<float, uint32_t>> order(count);
    for (uint32_t i = 0; i < count; ++i) {
        order[i] = {centroidOf(triangles, first + i)[axis], first + i};
    }
    const auto byCentroid = [](const std::pair<float, uint32_t>& a, const std::pair<float, uint32_t>& b) {
        return a.first < b.first;
    };
    std::stable_sort(order.begin(), order.end(), byCentroid);

    // Every swap puts at least one triangle where it belongs, so this terminates.
    std::vector<uint32_t> slotOf(count);
    for (uint32_t i = 0; i < count; ++i) slotOf[order[i].second - first] = i;
    for (uint32_t i = 0; i < count; ++i) {
        while (slotOf[i] != i) {
            const uint32_t target = slotOf[i];
            swapTriangles(triangles, first + i, first + target);
            std::swap(slotOf[i], slotOf[target]);
        }
    }

    const uint32_t leftCount = count / 2;
    buildNode(triangles, nodes, first, leftCount);
    const uint32_t right = buildNode(triangles, nodes, first + leftCount, count - leftCount);
    nodes[self].rightChild    = right;
    nodes[self].triangleCount = 0;
    return self;
}

// The triangles of every leaf meets accepts, as it accepted each node above it, from the root down.
template <typename Meets>
void walk(const std::vector<MeshNode>& nodes, const Meets& meets, std::vector<uint32_t>& out) {
    if (nodes.empty()) return;

    std::array<uint32_t, MAX_MESH_DEPTH + 1> stack{};
    int top = 0;
    stack[top++] = 0;

    while (top > 0) {
        const MeshNode& node = nodes[stack[--top]];
        if (!meets(node.bounds)) continue;

        if (node.triangleCount > 0) {
            for (uint32_t i = 0; i < node.triangleCount; ++i) {
                out.push_back(node.firstTriangle + i);
            }
            continue;
        }

        VKM_ASSERT(top + 2 <= static_cast<int>(stack.size()), "a mesh tree deeper than MAX_MESH_DEPTH");
        stack[top++] = node.rightChild;
        stack[top++] = static_cast<uint32_t>(&node - nodes.data()) + 1;
    }
}

} // namespace

std::vector<MeshNode> buildMeshBvh(std::vector<glm::vec3>& triangles) {
    const uint32_t count = static_cast<uint32_t>(triangles.size() / 3);
    std::vector<MeshNode> nodes;
    if (count == 0) return nodes;

    buildNode(triangles, nodes, 0, count);
    // Held as long as the mesh, so none of the room it grew in.
    nodes.shrink_to_fit();
    return nodes;
}

void queryMeshBvh(const std::vector<MeshNode>& nodes, const AABB& box, std::vector<uint32_t>& out) {
    walk(nodes, [&](const AABB& bounds) { return bounds.overlaps(box); }, out);
}

void queryMeshBvhSegment(
    const std::vector<MeshNode>& nodes,
    const glm::vec3& origin,
    const glm::vec3& dir,
    float length,
    float grow,
    std::vector<uint32_t>& out
) {
    const glm::vec3 inverse = 1.0f / dir;
    const glm::vec3 reach(grow);
    const auto passes = [&](const AABB& bounds) {
        return rayMeetsBox(origin, inverse, bounds.min - reach, bounds.max + reach, length);
    };
    walk(nodes, passes, out);
}

} // namespace Vkm::Physics
