#pragma once

#include <glm/glm.hpp>

#include "vkm_physics/part.h"

namespace Vkm::Physics {

/// Where a body stands in the world.
struct Pose {
    glm::vec3 position = {0.0f, 0.0f, 0.0f};
    glm::mat3 basis    = glm::mat3(1.0f);  ///< Its columns are the body's axes in the world
};

/// A ray, or a sphere that moves along one, in the world.
struct Cast {
    glm::vec3 origin = {0.0f, 0.0f, 0.0f};
    glm::vec3 dir    = {0.0f, 0.0f, 1.0f};  ///< Of unit length
    float     radius = 0.0f;                ///< Zero for a ray
    float     limit  = 0.0f;                ///< How far it goes. At zero it meets only what it touches where it starts
};

/// Where a cast first met a part.
struct Hit {
    float     t      = 0.0f;                ///< Distance along the cast. 0 when it starts inside the part or touching it
    glm::vec3 normal = {0.0f, 0.0f, 0.0f};  ///< Points out of the part. When the cast starts inside, that of the nearest surface, or zero where none is nearest, as at the center of a ball
};

/**
 * @brief Cast a ray or a sphere at one part of a body.
 *
 * A triangle is met from either side, although its contacts push only out of its front.
 *
 * @param part     In its body's frame.
 * @param body     Where its body stands.
 * @param cast     In the world.
 * @param[out] hit Written only when the cast met the part.
 * @return True when the cast meets the part within its limit.
 */
bool sweepPart(const Part& part, const Pose& body, const Cast& cast, Hit& hit);

} // namespace Vkm::Physics
