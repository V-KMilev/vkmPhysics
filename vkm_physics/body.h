#pragma once

#include <cstdint>

#include <glm/glm.hpp>
#include <glm/gtc/quaternion.hpp>

namespace Vkm::Physics {

/// What moves a body.
enum class Motion : uint8_t {
    Dynamic,    ///< Moved by forces, contacts and joints
    Kinematic,  ///< Moved by its caller, who hands in the pose it ends the step with and the velocities that equal the move over dt. Nothing pushes it
    Static,     ///< Never moves. Its velocities are not read
    Count
};

inline constexpr float MIN_MASS           = 1e-12f;  ///< The least a Dynamic body's mass may be, kilograms: with a part's sizes (part.h), its inertia and their inverses stay normal floats
inline constexpr float MAX_MASS           = 1e9f;    ///< The most, kilograms
inline constexpr float MAX_INERTIA_SPREAD = 1e5f;    ///< The most a Dynamic body's hardest moment of inertia may be over its easiest, a box about 447 times as long as it is thick, a capsule 388: turned into the world as one tensor, R * I^-1 * R^T, as a joint's hold takes it, a float keeps a hard axis's share to about a ten-millionth of the easy one's, and this leaves a hundred times that, so the hold's mass stays positive (a contact and a joint's point take the inertia in the body's own axes)
inline constexpr float MAX_SPEED          = 1e3f;    ///< The fastest any point of a body may move, m/s: its origin, or a point of its parts at its origin's velocity and its spin's turn. A rifle bullet's, which a step at MAX_DT (stepper.h) carries 17 m
inline constexpr float MAX_TURN           = 1.1f;    ///< The most a step turns a Dynamic body by a spin that moves its surface, radians, 66 rad/s at MAX_DT: a faster one is cut to it at each move, which only loses energy; a lone ball spins freely, and a lone capsule about its own axis. The middle, by ratio, of the turn past which a bounce's own spin can bring a point it struck back in within the step, where the passes stop it as a contact at rest, and the turn to which cubes struck corner first keep their bounce at four sub-steps or more: 0.48 and 2.46 rad, a cube's (docs/how-it-works.md, "The solver")

inline constexpr float RESTITUTION_THRESHOLD = 1.0f;  ///< A contact bounces only when its bodies approached faster than this, m/s
inline constexpr float MAX_RECOVERY_SPEED    = 3.0f;  ///< The fastest a contact pushes a body back out of what it sank into, m/s

inline constexpr uint32_t NO_BODY = ~0u;  ///< A body index that names no body, and no body's id

/**
 * @brief One body for one step.
 *
 * "In" is a field that the step reads, "Out" one that it writes. An "In and out" field keeps its value when the step has no new one. unfit (stepper.h) checks a body.
 */
struct Body {
    uint32_t  id             = 0;                ///< In: the caller's name for the body: unique within a step, never NO_BODY, and the same from step to step. The result depends on it and not on the body's place in the array
    Motion    motion         = Motion::Dynamic;
    bool      simulated      = true;             ///< In: false when another program moves the body. The step then treats it as a wall. Read only for a Dynamic body
    float     mass           = 1.0f;             ///< In: kilograms. Read only for a Dynamic body
    float     linearDamping  = 0.01f;            ///< In: how fast its velocity fades, per second, zero or more
    float     angularDamping = 0.05f;            ///< In: how fast its spin fades, per second, zero or more
    float     restitution    = 0.2f;             ///< In: 0 for no bounce, 1 for a full one. Of two bodies, the larger value counts
    float     friction       = 0.5f;             ///< In: Coulomb's coefficient, zero or more. Two bodies use the geometric mean of theirs
    float     gravityScale   = 1.0f;             ///< In: multiplies the step's gravity
    int       layer          = 1;                ///< In: one bit each (layersCollide)
    int       collidesWith   = ~0;               ///< In: the layers it collides with, one bit each
    bool      freezeRotation = false;            ///< In: nothing turns it, and its spin is dropped
    bool      canSleep       = true;             ///< In: false keeps the body awake, and every body that contacts and joints connect to it

    uint32_t firstPart = 0;      ///< In: an index into the step's parts
    uint32_t partCount = 0;
    bool     trigger   = false;  ///< In: it senses what overlaps it, but not a Static body, and pushes nothing
    bool     collides  = true;   ///< In: false if it touches nothing. Its parts still decide how its mass lies

    glm::vec3 position        = {0.0f, 0.0f, 0.0f};        ///< In and out: its origin in the world, within MAX_EXTENT (part.h)
    glm::quat rotation        = {1.0f, 0.0f, 0.0f, 0.0f};  ///< In and out: of unit length
    glm::vec3 linearVelocity  = {0.0f, 0.0f, 0.0f};        ///< In and out: of its origin, m/s
    glm::vec3 angularVelocity = {0.0f, 0.0f, 0.0f};        ///< In and out: an axis times rad/s. The one a step hands back may be faster than MAX_TURN allows
    glm::vec3 surfaceVelocity = {0.0f, 0.0f, 0.0f};        ///< In: how fast its surface runs along itself, as a belt's does, m/s in the world, at most MAX_SPEED. Each contact takes the part across its normal. It keeps what it touches awake
    glm::vec3 acceleration    = {0.0f, 0.0f, 0.0f};        ///< In: what speeds it up besides gravity, over the whole step, m/s^2 in the world. With gravity at its gravityScale it makes the body's pull, at most MAX_ACCELERATION. It wakes no sleeping body: set sleeping to false with it. Read only for a Dynamic body
    bool      sleeping        = false;                     ///< In and out: a sleeping body stays where it is until something wakes it
    float     sleepTimer      = 0.0f;                      ///< In and out: how long it has been at rest, seconds

    bool moved = false;  ///< Out: whether the step wrote a new pose
    bool held  = true;   ///< Out: whether a contact of it touched in the step, or a joint names it. coasted reads it
};

/**
 * @brief Whether the layers of two bodies let them collide: each must be on a layer that the other collides with.
 *
 * @param layerA        The layers one body is on.
 * @param collidesWithA The layers it collides with.
 * @param layerB        The layers the other body is on.
 * @param collidesWithB The layers that one collides with.
 * @return True when the two collide.
 */
inline bool layersCollide(int layerA, int collidesWithA, int layerB, int collidesWithB) {
    return (layerA & collidesWithB) != 0 && (layerB & collidesWithA) != 0;
}

} // namespace Vkm::Physics
