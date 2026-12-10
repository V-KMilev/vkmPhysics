#pragma once

#include <glm/glm.hpp>

#include "vkm_physics/geometry/bounds.h"
#include "vkm_physics/part.h"

namespace Vkm::Physics {

/**
 * @brief How a body's mass lies, from its parts: a lone capsule is that capsule, anything else a solid box over the parts' bound.
 *
 * Its center and its inertia both come from here, so they cannot disagree; why a capsule is its own is docs/how-it-works.md's "The solver".
 */
struct MassModel {
    glm::vec3 center{0.0f};        ///< Where the mass is centered: from the body's origin, in its frame.
    bool      capsule    = false;  ///< A capsule, not a box.
    float     radius     = 0.0f;   ///< The capsule's.
    float     halfHeight = 0.0f;   ///< The capsule's.
    glm::vec3 halfExtents{0.0f};   ///< The box's; zero with no parts.

    /**
     * @brief A body's, from its parts; a point at the origin with none.
     *
     * @param parts  Its parts, in its frame.
     * @param count  How many.
     * @param bounds Their bound together (bodyBounds), which a step needs too, so it is found once.
     * @return The model.
     */
    static MassModel of(const Part* parts, uint32_t count, const AABB& bounds) {
        MassModel model;
        if (count == 0) return model;
        const Part& first = parts[0];
        if (count == 1 && first.shape == Shape::Capsule) {
            model.center     = first.center;
            model.capsule    = true;
            model.radius     = first.radius;
            model.halfHeight = first.halfHeight;
            return model;
        }
        model.center      = (bounds.max + bounds.min) * 0.5f;
        model.halfExtents = (bounds.max - bounds.min) * 0.5f;
        return model;
    }

    /// Its moments of inertia about its center and its own axes for @p mass kilograms, past zero: a box's or a capsule's tensor is diagonal there. Zero with no parts.
    glm::vec3 inertia(float mass) const;
};

} // namespace Vkm::Physics
