#pragma once

#include <cstdint>
#include <utility>
#include <vector>

#include <glm/glm.hpp>
#include <glm/gtc/quaternion.hpp>

#include "vkm_physics/collision/contact.h"

namespace Vkm::Physics {

inline constexpr uint64_t MOVES = 2;  ///< StepPair::shapes of a pair with a body that the step may move

/// A pair of bodies the broadphase found.
struct StepPair {
    uint64_t  key           = 0;                         ///< Ids of its two bodies, packed by pairKey
    uint64_t  shapes        = MOVES;                     ///< For a pair that nothing can move, a hash of both bodies' shapes in the world and of the triangles near them. While it stays the same, so do the pair's contacts
    uint64_t  ground        = 0;                         ///< With a Static body, or a Kinematic one that stands still, a hash of that body's shapes in the world and of its friction, else 0. What was written into its grids is not in it
    uint32_t  bodyA         = 0;                         ///< Index into the step's bodies
    uint32_t  bodyB         = 0;                         ///< Index into the step's bodies
    uint32_t  manifoldFirst = 0;                         ///< The first of its manifolds in the step's list
    uint32_t  manifoldCount = 0;                         ///< None when one of the bodies is a trigger
    bool      touched       = false;                     ///< After the solve, whether a contact touched (docs/how-it-works.md, "What touches"). A trigger's pair has it from the narrowphase
    glm::vec3 point         = {0.0f, 0.0f, 0.0f};        ///< For a trigger's pair, the first contact found, world space
    glm::vec3 normal        = {0.0f, 1.0f, 0.0f};        ///< The normal there, from A to B
    glm::vec3 positionA     = {0.0f, 0.0f, 0.0f};        ///< Origin of A as the caller handed it in, from which the next step matches the pair's contacts; where the step left A would be off by its travel
    glm::vec3 positionB     = {0.0f, 0.0f, 0.0f};        ///< The same for B
    glm::quat rotationA     = {1.0f, 0.0f, 0.0f, 0.0f};  ///< Rotation of A as handed in
    glm::quat rotationB     = {1.0f, 0.0f, 0.0f, 0.0f};  ///< Rotation of B as handed in
};

/// What a contact hands the next step, besides where it lay.
struct HeldContact {
    glm::vec3 friction      = {0.0f, 0.0f, 0.0f};  ///< Its friction impulse, N s, world space
    float     normalImpulse = 0.0f;                ///< Its push, N s, without what a bounce added to it: carried on, that would push the bodies apart again
    float     lift          = 0.0f;                ///< ContactRow::lift
};

inline constexpr uint64_t NO_ROUND = ~0ull;  ///< HeldManifold::round where no capsule lies on a box or on triangles

/// What the contacts of one manifold hand the next step, in its order, and what they hold.
struct HeldManifold {
    HeldContact contacts[MAX_CONTACTS_PER_MANIFOLD];
    uint64_t    round  = NO_ROUND;  ///< The capsule that they hold on a box or on triangles: its body's id in the high half, its place among that body's capsules in the low half
    bool        onEdge = false;     ///< Whether they hold it on an edge or a corner, and not on a face
};

/**
 * @brief Every pair a step found, with its contacts and what held them, kept for the next step to start from and to see what changed.
 *
 * A replay does not bring back older contacts (docs/how-it-works.md, "A replay").
 */
struct StepContacts {
    std::vector<StepPair>        pairs;      ///< Every pair of the broadphase, in its order
    std::vector<ContactManifold> manifolds;  ///< The manifolds of those pairs, in the same order
    std::vector<HeldManifold>    held;       ///< For each manifold, by the same index: what its contacts start this step from, and after the solve what they hand the next

    std::vector<std::pair<uint64_t, uint64_t>> joints;                        ///< Each joint as the ids of its bodies, packed by pairKey, and a hash of how it holds them and of where one of them stands still, sorted; not of a replay's step
    glm::vec3                                  gravity = {0.0f, 0.0f, 0.0f};  ///< The step's
    uint64_t                                   serial  = 0;                   ///< The step's own number from the count of the meshes and the grids: what is written into a grid after the step has a higher one. 0 without a step
};

/**
 * @brief One contact of the last step: where it lay on each body, and what held it.
 */
struct HeldPoint {
    glm::vec3          offsetA = {0.0f, 0.0f, 0.0f};  ///< Where it lay from A's origin, in A's frame
    glm::vec3          offsetB = {0.0f, 0.0f, 0.0f};  ///< Where it lay from B's origin, in B's frame
    const HeldContact* held    = nullptr;             ///< In the last step's order, so the lower of two comes first
};

/// The contacts a pair had in the last step, sorted along x on each body, so that a new contact looks only at those near it.
struct HeldPoints {
    std::vector<HeldPoint> alongA;  ///< By offsetA.x
    std::vector<HeldPoint> alongB;  ///< By offsetB.x
};

/**
 * @brief Start each new contact of a pair from what the nearest contact of its last step held.
 *
 * It is enough that a contact stayed in place on one of the two bodies, so a pair riding on a moving platform and a box sliding over a floor both find their old contacts.
 *
 * @param last      What the last step found.
 * @param before    This pair in the last step.
 * @param now       This pair in this step.
 * @param manifolds Its manifolds in this step, now.manifoldCount of them.
 * @param held      One entry for each manifold. A contact with no old one near keeps what its entry came with.
 * @param points    Scratch.
 */
void startFrom(
    const StepContacts& last,
    const StepPair& before,
    const StepPair& now,
    const ContactManifold* manifolds,
    HeldManifold* held,
    HeldPoints& points
);

} // namespace Vkm::Physics
