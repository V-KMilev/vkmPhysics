#include "vkm_physics/detail/mass_model.h"

#include <glm/glm.hpp>
#include <glm/gtc/constants.hpp>

namespace Vkm::Physics {

namespace {

glm::vec3 boxInertiaLocal(float mass, const glm::vec3& halfExtents) {
    // I_x = (1/12) m (h_y^2 + h_z^2), h the full extents.
    const glm::vec3 full = halfExtents * 2.0f;
    const float k  = mass / 12.0f;
    const float ix = k * (full.y * full.y + full.z * full.z);
    const float iy = k * (full.x * full.x + full.z * full.z);
    const float iz = k * (full.x * full.x + full.y * full.y);
    return glm::vec3(ix, iy, iz);
}

glm::vec3 capsuleInertiaLocal(float mass, float radius, float halfHeight) {
    // A cylinder plus two hemispherical caps, weighted by volume, its segment along local +Y.
    const float h              = halfHeight * 2.0f;
    const float r2             = radius * radius;
    const float cylinderVolume = glm::pi<float>() * r2 * h;
    const float capsVolume     = (4.0f / 3.0f) * glm::pi<float>() * r2 * radius;
    const float total          = cylinderVolume + capsVolume;

    const float cylinderMass = mass * (cylinderVolume / total);
    const float capsMass     = mass * (capsVolume / total);

    // The 3*h*r/8 term: hemisphere centroids sit 3r/8 past each cylinder end (parallel-axis shift).
    const float axial = cylinderMass * r2 * 0.5f + capsMass * (2.0f / 5.0f) * r2;
    const float perp  = cylinderMass * (h * h / 12.0f + r2 * 0.25f)
        + capsMass * ((2.0f / 5.0f) * r2 + h * h * 0.25f + 3.0f * h * radius / 8.0f);

    return glm::vec3(perp, axial, perp);
}

} // namespace

glm::vec3 MassModel::inertia(float mass) const {
    return capsule ? capsuleInertiaLocal(mass, radius, halfHeight) : boxInertiaLocal(mass, halfExtents);
}

} // namespace Vkm::Physics
