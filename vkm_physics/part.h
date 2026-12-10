#pragma once

#include <cstdint>

#include <glm/glm.hpp>

#include "vkm_physics/collision/height_grid.h"
#include "vkm_physics/collision/triangle_mesh.h"
#include "vkm_physics/geometry/bounds.h"

namespace Vkm::Physics {

// Where a step holds what it is handed: docs/how-it-works.md, "The domain".

inline constexpr float MIN_SIZE   = 1e-2f;  ///< The least a box's half-size or a capsule's radius may be, meters: a body's weight at MAX_ACCELERATION sinks it 0.56 mm into what holds it, four times that at a rod's end (stepper.h), inside the quarter of this its fast-body core leaves out
inline constexpr float MAX_EXTENT = 1e3f;   ///< How far from the world's origin, along each axis, a body and every point of its parts may lie, meters: a float's spacing there, 61 micrometers, is under CONTACT_TOLERANCE

/// The primitive a part is made of: which of its fields collision reads.
enum class Shape : uint8_t {
    Box,         ///< Oriented box; reads center + halfExtents.
    Capsule,     ///< Swept segment along local +Y; reads center + radius + halfHeight.
    Triangles,   ///< A TriangleMesh, placed at center; reads center + mesh.
    HeightGrid   ///< A HeightGrid of ground, centered on center; reads center + grid.
};

/**
 * @brief One primitive of a body, in the body's own frame.
 *
 * Placed by the body's position and rotation plus `center`. Sizes are absolute. A capsule's segment runs along local +Y; its total height is 2*(halfHeight + radius), and halfHeight 0 is a sphere. A part of triangles, a mesh's or a grid's, names what it is made of, which its caller keeps where it is while a step or a cast reads it.
 */
struct Part {
    Shape               shape       = Shape::Box;          ///< Which fields below are live
    glm::vec3           center      = {0.0f, 0.0f, 0.0f};  ///< Offset from the body's origin
    glm::vec3           halfExtents = {0.5f, 0.5f, 0.5f};  ///< Box: half-sizes, each MIN_SIZE or more
    float               radius      = 0.5f;                ///< Capsule: sweep radius, MIN_SIZE or more
    float               halfHeight  = 0.5f;                ///< Capsule: half the segment, caps excluded; zero or more
    const TriangleMesh* mesh        = nullptr;             ///< Triangles: what it is made of
    const HeightGrid*   grid        = nullptr;             ///< HeightGrid: what it is made of
};

/**
 * @brief One part's bound in its own frame, about its center.
 *
 * @param part The part; one of triangles names what it is made of.
 * @return The bound, over the same points collision and the sweeps place about the center.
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
 * @brief Every part's bound in the body's own frame, together.
 *
 * @param parts The body's parts.
 * @param count How many.
 * @return The bound; a point at the origin with no parts.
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
