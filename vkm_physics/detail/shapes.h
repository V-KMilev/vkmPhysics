#pragma once

#include <glm/glm.hpp>

namespace Vkm::Physics {

inline constexpr float CORE_SIZE = 0.75f;  ///< A part's core is its skeleton, the part less its least half-size every way, grown by this share of that half-size: a quarter of it clear of what the part rests on or slides over, which a resting body sinks far less into; a shape whose core a surface reaches came through it (docs/how-it-works.md, "Fast bodies").

/**
 * @brief An oriented box in world space: center, three unit axes, half extents.
 *
 * The form the separating-axis test indexes. A caller casts its quaternion to axes once per body, not once per box pair.
 */
struct BoxShape {
    glm::vec3 center      = {0.0f, 0.0f, 0.0f};
    glm::vec3 axes[3]     = {{1.0f, 0.0f, 0.0f}, {0.0f, 1.0f, 0.0f}, {0.0f, 0.0f, 1.0f}};
    glm::vec3 halfExtents = {0.5f, 0.5f, 0.5f};
};

/**
 * @brief A capsule in world space: a segment swept by a radius.
 *
 * The endpoints are the segment's; the caps extend radius beyond each. a == b is a sphere.
 */
struct CapsuleShape {
    glm::vec3 a      = {0.0f, -0.5f, 0.0f};
    glm::vec3 b      = {0.0f,  0.5f, 0.0f};
    float     radius = 0.5f;
};

} // namespace Vkm::Physics
