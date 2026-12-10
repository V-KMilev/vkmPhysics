#pragma once

#include <cstdint>

#include <glm/glm.hpp>
#include <glm/gtc/quaternion.hpp>

namespace Vkm::Physics {

/// How the solver moves a body.
enum class Motion : uint8_t {
    Dynamic,    ///< Forces and contacts move it, by its mass
    Kinematic,  ///< Its caller moves it, handing it where a step ends with it and its velocities its move over dt; infinite mass to whatever it touches, its velocities still reach a contact
    Static,     ///< Never moves, and its velocities are not read; infinite mass
    Count
};

inline constexpr float MIN_MASS           = 1e-12f;  ///< The least a Dynamic body's mass may be, kilograms: with a part's sizes (part.h), its inertia and their inverses stay normal floats
inline constexpr float MAX_MASS           = 1e9f;    ///< The most, kilograms
inline constexpr float MAX_INERTIA_SPREAD = 1e5f;    ///< The most a Dynamic body's hardest moment of inertia may be over its easiest, a box about 447 times as long as it is thick, a capsule 388: turned into the world as one tensor, R * I^-1 * R^T, as a joint's hold takes it, a float keeps a hard axis's share to about a ten-millionth of the easy one's, and this leaves a hundred times that, so the hold's mass stays positive (a contact and a joint's point take the inertia in the body's own axes)
inline constexpr float MAX_SPEED          = 1e3f;    ///< The fastest any point of a body may move, m/s: its origin, or a point of its parts at its origin's velocity and its spin's turn. A rifle bullet's, which a step at MAX_DT (stepper.h) carries 17 m
inline constexpr float MAX_TURN           = 1.1f;    ///< The most a step turns a Dynamic body by a spin that moves its surface, radians, 66 rad/s at MAX_DT: a faster one is cut to it at each move, which only loses energy; a lone ball spins freely, and a lone capsule about its own axis. The middle, by ratio, of the turn past which a bounce's own spin can bring a point it struck back in within the step, where the passes stop it as a contact at rest, and the turn to which cubes struck corner first keep their bounce at four sub-steps or more: 0.48 and 2.46 rad, a cube's (docs/how-it-works.md, "The solver")
inline constexpr float MAX_CONTACT_LOAD   = 30.0f;   ///< The most a body may bear through what it rests on, in its own weights, at four times its sink thick: it sinks (1 + R) times as deep under R times its weight, and past this a stack squeezes its lower body out sideways. Stated, not refused, as which body bears which is a scene's (docs/how-it-works.md, "The domain")

inline constexpr uint32_t NO_BODY = ~0u;  ///< A body index that names no body, and the one id a body may not take.

/**
 * @brief One body for one step: what its caller keeps of it, copied in, and what the step says back.
 *
 * In fields are read, in-and-out fields read and written back, out fields only written. A step writes an in-and-out field only where it has something to say, so a field it leaves keeps what came in. What a step requires of it is unfit's (stepper.h).
 */
struct Body {
    uint32_t  id             = 0;                ///< In: the caller's name for it, unique in a step, never NO_BODY, and the same from step to step. Every tie goes by it, so two callers naming bodies alike step alike, whatever order they hand them in. May be reused once a body is gone.
    Motion    motion         = Motion::Dynamic;  ///< In
    bool      simulated      = true;             ///< In: this end decides where it goes. False: another's, never moved here, a wall to what touches it; in a replay it also pairs with nothing that holds still. Read only of a Dynamic body: no other is moved here
    float     mass           = 1.0f;             ///< In: kilograms, MIN_MASS to MAX_MASS, read only when Dynamic
    float     linearDamping  = 0.01f;            ///< In: per-second velocity bleed, zero or more
    float     angularDamping = 0.05f;            ///< In: per-second spin bleed, zero or more
    float     restitution    = 0.2f;             ///< In: bounciness [0,1]
    float     friction       = 0.5f;             ///< In: Coulomb coefficient, zero or more
    float     gravityScale   = 1.0f;             ///< In: multiplier on the step's gravity, which may pull it at most MAX_ACCELERATION (stepper.h)
    int       layer          = 1;                ///< In: the layers it is on, a mask (layersCollide)
    int       collidesWith   = ~0;               ///< In: the layers it collides with, a mask
    bool      freezeRotation = false;            ///< In: nothing turns it, and a spin handed in is dropped
    bool      canSleep       = true;             ///< In: false never rests, so its island stays awake

    uint32_t firstPart = 0;      ///< In: its parts, in the step's part array
    uint32_t partCount = 0;      ///< In
    bool     trigger   = false;  ///< In: senses what it overlaps but a Static body, and is never pushed
    bool     collides  = true;   ///< In: false is in no pair; its parts still say how its mass lies

    glm::vec3 position        = {0.0f, 0.0f, 0.0f};        ///< In and out: its origin, world space, within MAX_EXTENT (part.h)
    glm::quat rotation        = {1.0f, 0.0f, 0.0f, 0.0f};  ///< In and out: world space, of unit length
    glm::vec3 linearVelocity  = {0.0f, 0.0f, 0.0f};        ///< In and out: of its origin, m/s; with its spin, moving no point of it faster than MAX_SPEED
    glm::vec3 angularVelocity = {0.0f, 0.0f, 0.0f};        ///< In and out: axis times rad/s, about its origin; a step cuts a Dynamic body's spin that moves its surface to MAX_TURN a step at each move, and may hand back more, as its last pass leaves it
    bool      sleeping        = false;                     ///< In and out
    float     sleepTimer      = 0.0f;                      ///< In and out: seconds spent resting

    bool moved = false;  ///< Out: the step moved it; its pose is new
};

/**
 * @brief Whether bodies on these layers collide: one of each one's layers in the other's mask.
 *
 * @param layerA        One body's layers.
 * @param collidesWithA Its mask.
 * @param layerB        The other's layers.
 * @param collidesWithB And its mask.
 * @return True when the pair collides.
 */
inline bool layersCollide(int layerA, int collidesWithA, int layerB, int collidesWithB) {
    return (layerA & collidesWithB) != 0 && (layerB & collidesWithA) != 0;
}

} // namespace Vkm::Physics
