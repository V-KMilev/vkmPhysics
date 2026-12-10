#pragma once

#include <cstdint>

#include <glm/glm.hpp>

#include "vkm_physics/collision/height_grid.h"
#include "vkm_physics/collision/triangle_mesh.h"
#include "vkm_physics/geometry/bounds.h"

namespace Vkm::Physics {

// The reasons for both limits are in docs/how-it-works.md, "The domain".

inline constexpr float MIN_SIZE   = 1e-2f;  ///< Least half-size of a box and least radius of a capsule, meters
inline constexpr float MAX_EXTENT = 1e3f;   ///< How far from the world's origin any point of a body may lie along each axis, meters

inline constexpr float CORE_SIZE = 0.75f;  ///< A part's core is the part shrunk by its smallest half-size on every side (its skeleton) and grown back by this share of that half-size (docs/how-it-works.md, "Fast bodies")

/// What a part is, and which of its fields are read.
enum class Shape : uint8_t {
    Box,         ///< Reads center and halfExtents.
    Capsule,     ///< A segment along the body's Y axis with a radius around it. Reads center, radius and halfHeight.
    Triangles,   ///< Reads center and mesh.
    HeightGrid   ///< Reads center and grid.
};

/**
 * @brief One shape of a body, in the body's own frame.
 *
 * Sizes are in meters.
 *
 * The caller keeps a mesh or a grid where it is, and unchanged, while a step or a cast reads it.
 */
struct Part {
    Shape               shape       = Shape::Box;
    glm::vec3           center      = {0.0f, 0.0f, 0.0f};  ///< From the body's origin
    glm::vec3           halfExtents = {0.5f, 0.5f, 0.5f};  ///< MIN_SIZE or more
    float               radius      = 0.5f;                ///< MIN_SIZE or more
    float               halfHeight  = 0.5f;                ///< Half the length of the segment, without the round caps. With 0 the capsule is a sphere
    const TriangleMesh* mesh        = nullptr;
    const HeightGrid*   grid        = nullptr;
};

/**
 * @brief The box around one part, in the part's own frame about its center.
 *
 * @param part One made of triangles must name its mesh or grid.
 * @return The bound.
 */
inline AABB partBounds(const Part& part) {
    switch (part.shape) {
        case Shape::Box:
            return {-part.halfExtents, part.halfExtents};

        case Shape::Capsule: {
            const glm::vec3 reach(part.radius, part.halfHeight + part.radius, part.radius);
            return {-reach, reach};
        }

        case Shape::Triangles:
            return part.mesh->bounds();

        case Shape::HeightGrid:
            return part.grid->bounds();
    }
    return {-part.halfExtents, part.halfExtents};
}

/**
 * @brief The box around all the parts of a body, in the body's own frame.
 *
 * @param parts The body's parts.
 * @param count How many there are.
 * @return The bound. A point at the origin when there are no parts.
 */
inline AABB bodyBounds(const Part* parts, uint32_t count) {
    if (count == 0) return {glm::vec3(0.0f), glm::vec3(0.0f)};

    AABB out = AABB::empty();
    for (uint32_t i = 0; i < count; ++i) {
        const AABB local = partBounds(parts[i]);
        out.expand(AABB{parts[i].center + local.min, parts[i].center + local.max});
    }
    return out;
}

} // namespace Vkm::Physics
