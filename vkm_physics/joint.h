#pragma once

#include <cstdint>

#include <glm/glm.hpp>
#include <glm/gtc/quaternion.hpp>

#include "vkm_physics/body.h"

namespace Vkm::Physics {

/// What a joint holds fixed between two bodies.
enum class JointType : uint8_t {
    Point,     ///< Anchors coincide; rotation is free. A ball and socket.
    Distance,  ///< Anchors stay a set distance apart. A rod: it pushes as well as pulls. On a Dynamic body that turns, fastened within its bound.
    Count
};

inline constexpr float MAX_ANCHOR_SPREAD = 1e5f;  ///< The most a push at a joint's anchor may turn its Dynamic body more readily than move it, summed over the two ways across the arm: the joint's mass spreads by this, and past it a float loses it. About 180 half-sizes from a cube's center; a weight on a long arm hangs by a Distance joint fastened at its center.
inline constexpr float MAX_JOINT_LOAD    = 3.0f;  ///< The most a link may bear through its joints, in its own weights: lighter against its load, a link turns about its anchors faster than the joints' one pass a sub-step follows. Stated, not refused, as which body bears which is a scene's (docs/how-it-works.md, "The domain")

/**
 * @brief One joint for one step: two bodies, a point on each, and what it carries to the next step.
 *
 * Solved with the contacts, each joint just before them, so a surface has the last word; ordered by its bodies' ids and then its own, whatever order they are handed in. In fields are read; in-and-out fields are the joint's own state, which its caller keeps between steps. What it held, the next step's warm start, the Stepper keeps, by its bodies' ids and its own.
 */
struct Joint {
    uint32_t  id            = 0;                         ///< In: the caller's name for it, unique among the joints from the same bodyA to the same bodyB, as a step asserts, and the same from step to step, as a body's: two such are solved in its order, so two callers naming joints alike step alike
    uint32_t  bodyA         = 0;                         ///< In: a body index
    uint32_t  bodyB         = NO_BODY;                   ///< In: a body index, or NO_BODY for the fixed frame
    glm::vec3 fixedPosition = {0.0f, 0.0f, 0.0f};        ///< In: the fixed frame's origin, world space, within MAX_EXTENT
    glm::quat fixedRotation = {1.0f, 0.0f, 0.0f, 0.0f};  ///< In: and its rotation, of unit length

    JointType type             = JointType::Point;    ///< In
    glm::vec3 anchor           = {0.0f, 0.0f, 0.0f};  ///< In: on A, in its frame from its origin, within MAX_ANCHOR_SPREAD, and placed within MAX_EXTENT
    glm::vec3 connectedAnchor  = {0.0f, 0.0f, 0.0f};  ///< In: on B, within MAX_ANCHOR_SPREAD, or in the fixed frame; placed within MAX_EXTENT
    float     distance         = -1.0f;               ///< In: a Distance joint's length, meters, no longer than the world's diagonal (MAX_EXTENT); negative takes it from the first step it is handed
    float     stiffness        = 1.0f;                ///< In: how hard drift is pulled back, 0 to 1
    float     holdTorque       = 0.0f;                ///< In: most torque, N m, the hold pulls the pair's angle back with, zero or more; 0 leaves the rotation free. A soft spring of the pair alone, so a pair carrying more than itself sags short of it
    bool      collideConnected = false;               ///< In: whether the two bodies still collide

    float     resolvedDistance = -1.0f;                     ///< In and out: the length held, once measured
    glm::quat heldRotation     = {1.0f, 0.0f, 0.0f, 0.0f};  ///< In and out: B's rotation in A's frame the hold keeps, of unit length; taken the first step this end steps either body, and kept, asleep too
    bool      heldResolved     = false;                     ///< In and out: whether heldRotation is taken; a step clears it while it steps neither body, each kinematic, static or another end's
};

} // namespace Vkm::Physics
