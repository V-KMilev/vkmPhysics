#pragma once

#include <cstdint>

#include <glm/glm.hpp>

namespace Vkm::Physics {

inline constexpr int MAX_CONTACTS_PER_MANIFOLD = 4;  ///< Most contact points in one manifold; a box face contact needs four.

/// One point where two bodies touch, in world space: what the narrowphase found, and how hard the solve pushed there.
struct Contact {
    glm::vec3 point         = {0.0f, 0.0f, 0.0f};  ///< Midway between the two surfaces, world space
    glm::vec3 normal        = {0.0f, 1.0f, 0.0f};  ///< Unit normal, A -> B
    float     penetration   = 0.0f;                ///< Overlap depth, zero or more: zero for a box or capsule pair just touching
    float     normalImpulse = 0.0f;                ///< Along the normal, N s, over the step: begun from its share of the last step's, or none where the pair came in fast, accumulated by each sub-step's passes and their sums, a bounce's floor with them; a pair the solve does not move (two sleepers, or a sleeper on what does not move) keeps the last step's
};

/// Contacts between two bodies for a single step, from one part of each: two bodies touching with several parts, or a mesh's triangles, have one manifold each.
struct ContactManifold {
    uint32_t bodyA = 0;  ///< Index into the step's bodies
    uint32_t bodyB = 0;  ///< Index into the step's bodies
    int      count = 0;  ///< Number of valid entries in contacts[]
    Contact  contacts[MAX_CONTACTS_PER_MANIFOLD];
};

/// Two bodies touching on a live step, as the narrowphase found them, for the contact events.
struct Touch {
    uint32_t  a      = 0;                            ///< Body index; the pair's lower id
    uint32_t  b      = 0;                            ///< Body index
    glm::vec3 point  = glm::vec3(0.0f);              ///< The first contact found, the event's representative
    glm::vec3 normal = glm::vec3(0.0f, 1.0f, 0.0f);  ///< That contact's normal, a -> b
    float     speed  = 0.0f;                         ///< How fast a and b closed along it, before the solve
};

} // namespace Vkm::Physics
