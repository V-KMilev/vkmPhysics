#pragma once

#include <cstdint>

#include <glm/glm.hpp>
#include <glm/gtc/quaternion.hpp>

#include "vkm_physics/body.h"

namespace Vkm::Physics {

/// What a joint keeps fixed between two bodies.
enum class JointType : uint8_t {
    Point,     ///< The two anchors stay at one point, and the bodies turn freely about it
    Distance,  ///< The two anchors stay a set distance apart, as on a rod. On a Dynamic body that can turn, the anchor must lie within the body's bound
    Count
};

inline constexpr float MAX_ANCHOR_SPREAD = 1e5f;  ///< How many times more easily a push at a joint's anchor may turn its Dynamic body than move it (docs/how-it-works.md, "Joints")
inline constexpr float MAX_JOINT_LOAD    = 3.0f;  ///< The most weight a body may carry through its joints, in its own weights. A promise to build by: nothing checks it (docs/how-it-works.md, "Joints")

/**
 * @brief One joint for one step: two bodies, and an anchor on each that the joint holds to the other.
 *
 * "In" and "In and out" mean what they mean for a Body (body.h). The caller keeps the in-and-out fields between steps.
 */
struct Joint {
    uint32_t  id            = 0;                         ///< In: the caller's name for the joint, the same from step to step, and unique among the joints from this bodyA to this bodyB
    uint32_t  bodyA         = 0;                         ///< In: an index into the step's bodies
    uint32_t  bodyB         = NO_BODY;                   ///< In: the other body, or NO_BODY to hold bodyA to a fixed frame in the world
    glm::vec3 fixedPosition = {0.0f, 0.0f, 0.0f};        ///< In: the fixed frame's origin in the world, within MAX_EXTENT
    glm::quat fixedRotation = {1.0f, 0.0f, 0.0f, 0.0f};  ///< In: the fixed frame's rotation, of unit length

    JointType type             = JointType::Point;
    glm::vec3 anchor           = {0.0f, 0.0f, 0.0f};  ///< In: a point in bodyA's frame, within MAX_ANCHOR_SPREAD of a Dynamic body and within MAX_EXTENT in the world
    glm::vec3 connectedAnchor  = {0.0f, 0.0f, 0.0f};  ///< In: a point in bodyB's frame, under the same limits, or in the fixed frame
    float     distance         = -1.0f;               ///< In: the length of a Distance joint, meters. Negative for the length it has in its first step
    float     stiffness        = 1.0f;                ///< In: how strongly the joint corrects anchors that drift apart, 0 to 1
    float     holdTorque       = 0.0f;                ///< In: the most torque that holds the angle between the bodies, N m. 0 lets them turn freely
    float     holdHertz        = 8.0f;                ///< In: how quickly that torque brings the angle back: the frequency of its spring, above zero, hertz. A stiffer hold sags less under a load. Above half the rate of the sub-steps it acts as that
    bool      collideConnected = false;               ///< In: whether the two bodies still collide with each other

    float     resolvedDistance = -1.0f;                     ///< In and out: the length that a Distance joint keeps, negative until its first step
    glm::quat heldRotation     = {1.0f, 0.0f, 0.0f, 0.0f};  ///< In and out: the rotation of bodyB in bodyA's frame that holdTorque keeps. Another one wakes no sleeping body: set sleeping to false with it
    bool      heldResolved     = false;                     ///< In and out: whether heldRotation is recorded. Set to false, the next step records the angle anew
};

} // namespace Vkm::Physics
