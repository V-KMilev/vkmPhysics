#pragma once

#include <cstdint>

#include <glm/glm.hpp>

namespace Vkm::Physics {

inline constexpr int MAX_CONTACTS_PER_MANIFOLD = 4;  ///< Two box faces that lie on each other need four

/// One point where two bodies touch, in world space.
struct Contact {
    glm::vec3 point         = {0.0f, 0.0f, 0.0f};  ///< Halfway between the two surfaces
    glm::vec3 normal        = {0.0f, 1.0f, 0.0f};  ///< Points from A to B
    float     penetration   = 0.0f;                ///< How deep the two overlap here as the step begins, meters. Below zero, how far apart they lie
    float     normalImpulse = 0.0f;                ///< Push along the normal over the whole step, N s. A pair the solver does not move, such as two sleeping bodies, keeps its last one
};

/**
 * @brief Where one part of a body touches one part of another in one step.
 *
 * Bodies that touch with several parts, or on several faces of a mesh, have several manifolds.
 */
struct ContactManifold {
    uint32_t bodyA = 0;  ///< Index in the step's bodies
    uint32_t bodyB = 0;  ///< Index in the step's bodies
    int      count = 0;  ///< How many contacts are used
    Contact  contacts[MAX_CONTACTS_PER_MANIFOLD];
};

/// Two bodies that touched in a step.
struct Touch {
    uint32_t  a      = 0;                            ///< Index in the step's bodies, of the one with the lower id
    uint32_t  b      = 0;                            ///< Index of the other body
    glm::vec3 point  = glm::vec3(0.0f);              ///< Where the two struck hardest: of their contacts that touched, the one they approached fastest at, the first of equals. With a trigger, the first contact found. When one crossed the other within the step, where the two first met
    glm::vec3 normal = glm::vec3(0.0f, 1.0f, 0.0f);  ///< The normal there, from a to b
    float     speed  = 0.0f;                         ///< How fast the two approached there along the normal before the solve, m/s, zero or more
};

} // namespace Vkm::Physics
