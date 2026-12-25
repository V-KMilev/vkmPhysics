#pragma once

#include <glm/glm.hpp>

#include "vkm_physics/geometry/bounds.h"
#include "vkm_physics/part.h"

namespace Vkm::Physics {

/**
 * @brief How a body's mass is spread: a body whose only part is a capsule is that capsule, solid; any other is a solid box the size of the bound of its parts.
 */
struct MassModel {
    glm::vec3 center{0.0f};        ///< Center of mass in the body's frame
    bool      capsule    = false;  ///< True for a capsule, false for a box
    float     radius     = 0.0f;   ///< The capsule's
    float     halfHeight = 0.0f;   ///< The capsule's
    glm::vec3 halfExtents{0.0f};   ///< The box's half-sizes; zero for a body with no parts

    /**
     * @brief The model of a body with these parts; a point at the origin when there are none.
     *
     * @param parts  In the body's frame.
     * @param count  How many there are.
     * @param bounds The bound of them all (bodyBounds).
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

    /**
     * @brief The moments of inertia about the center and the body's own axes, kg m^2, for a mass of @p mass kilograms, more than zero; zero for a body with no parts.
     */
    glm::vec3 inertia(float mass) const;
};

} // namespace Vkm::Physics
