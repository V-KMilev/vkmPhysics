#pragma once

#include <glm/glm.hpp>

#include "vkm_physics/part.h"

namespace Vkm::Physics {

/// Where a body stands, as a cast places its parts: its origin and its rotation, in the world.
struct Pose {
    glm::vec3 position = {0.0f, 0.0f, 0.0f};
    glm::mat3 basis    = glm::mat3(1.0f);  ///< Its rotation, its columns the body's axes
};

/// A ray, or a sphere swept along one, in the world.
struct Cast {
    glm::vec3 origin = {0.0f, 0.0f, 0.0f};  ///< Where it starts
    glm::vec3 dir    = {0.0f, 0.0f, 1.0f};  ///< Unit direction, as sweepPart asserts
    float     radius = 0.0f;                ///< The sphere's; zero for a ray, never below
    float     limit  = 0.0f;                ///< Furthest distance of interest, zero or more: at zero, only what the cast starts touching is met
};

/// Where a cast first met a part.
struct Hit {
    float     t      = 0.0f;                ///< Distance along the cast; 0 when it starts inside
    glm::vec3 normal = {0.0f, 0.0f, 0.0f};  ///< Outward surface normal there; from inside, the nearest surface's, zero where no one surface is nearest, as at a ball's center
};

/**
 * @brief Cast at one part of a body.
 *
 * Exact for every shape; a part of triangles is walked along the cast, not through its box, and a triangle is met from either side, though its contacts push only out of its front.
 *
 * @param part     Part to test, in its body's frame.
 * @param body     Where its body stands.
 * @param cast     The ray or sphere.
 * @param[out] hit Where it met the part; written only on true.
 * @return True when the part is met within the cast's limit.
 */
bool sweepPart(const Part& part, const Pose& body, const Cast& cast, Hit& hit);

} // namespace Vkm::Physics
