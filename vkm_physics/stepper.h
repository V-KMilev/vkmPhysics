#pragma once

#include <cstdint>
#include <memory>
#include <vector>

#include <glm/glm.hpp>

#include "vkm_physics/body.h"
#include "vkm_physics/collision/contact.h"
#include "vkm_physics/joint.h"
#include "vkm_physics/part.h"
#include "vkm_physics/workers.h"

namespace Vkm::Physics {

inline constexpr float MAX_DT = 1.0f / 60.0f;  ///< The longest step, seconds: a step at it carries a body let go at MAX_ACCELERATION at most 5.6 mm, under the core of a MIN_SIZE part, and one at MAX_SPEED 17 m (docs/how-it-works.md, "The domain")

inline constexpr float MAX_ACCELERATION = 20.0f;  ///< The most a step's gravity may pull a Dynamic body at its gravityScale, m/s^2, about two g's: a body's weight sinks it into what holds it by its pull over the contact's spring, 0.56 mm at this, under the quarter of MIN_SIZE (part.h) its fast-body core leaves out at a rod's ends too; and a step at MAX_DT from rest carries it at most 5.6 mm (3.5 mm at four sub-steps), under that core's radius, so a body let go touching another never falls into it as a fast body

/// What a step is told besides its bodies.
struct StepParams {
    glm::vec3 gravity   = {0.0f, -9.81f, 0.0f};  ///< m/s^2, world space: finite, and at each Dynamic body's gravityScale at most MAX_ACCELERATION (unfit)
    int       subSteps  = 4;                     ///< The solve's sub-steps, one or more: each its share of the pull, one biased pass, a move and one relax pass
    float     dt        = 0.0f;                  ///< The step, in seconds: more than zero and at most MAX_DT
    bool      replaying = false;                 ///< A step taken again: it reports no touch, counts no rest and puts nothing to sleep, and a body not simulated here pairs with nothing that holds still
};

/// Why a step cannot take what it is handed, as unfit answers: one reason, the first found, each with the sentence said gives it.
enum class Unfit : uint8_t {
    None,                 ///< Nothing: the step can take it
    DtRange,              ///< The step's dt is not past zero and at most MAX_DT
    NoSubStep,            ///< The step asks no sub-step
    GravityNotFinite,     ///< The step's gravity is not of a finite length
    NoId,                 ///< A body's id is NO_BODY
    NoMotion,             ///< A body's motion is none of Motion's
    PartsPastEnd,         ///< A body's parts run past the step's parts
    NotFinite,            ///< A NaN or an infinity among a body's numbers, its parts' or a joint's
    RotationNotUnit,      ///< A body's rotation, or a joint's, is not of unit length
    MassRange,            ///< A Dynamic body's mass is outside MIN_MASS to MAX_MASS
    DampingBelowZero,     ///< A body's damping is below zero
    RestitutionRange,     ///< A body's restitution is outside 0 to 1
    FrictionBelowZero,    ///< A body's friction is below zero
    BoxSize,              ///< A Box part's half-size is outside MIN_SIZE to MAX_EXTENT
    CapsuleRadius,        ///< A Capsule part's radius is outside MIN_SIZE to MAX_EXTENT
    CapsuleHalfHeight,    ///< A Capsule part's halfHeight is outside zero to MAX_EXTENT
    NoMesh,               ///< A Triangles part names no mesh
    NoGrid,               ///< A HeightGrid part names no grid
    DynamicTriangles,     ///< A Dynamic body has a part of triangles
    NoShape,              ///< A part's shape is none of Shape's
    PastExtent,           ///< A body lies past MAX_EXTENT: one the step carried there fell off the world
    TooFast,              ///< A point of a body moves faster than MAX_SPEED: one the step carried there was flung
    InertiaSpread,        ///< A Dynamic body turns about one axis past MAX_INERTIA_SPREAD times as readily as about another
    PulledTooHard,        ///< The step's gravity at a Dynamic body's gravityScale pulls it past MAX_ACCELERATION
    NoSuchBody,           ///< A joint names a body past the step's bodies
    SelfHeld,             ///< A joint holds a body to itself
    NoJointType,          ///< A joint's type is none of JointType's
    StiffnessRange,       ///< A joint's stiffness is outside 0 to 1
    HoldTorqueBelowZero,  ///< A joint's holdTorque is below zero
    TooLong,              ///< A joint's distance is longer than the world's diagonal
    AnchorPastExtent,     ///< A joint's anchor, or its fixed frame, lies past MAX_EXTENT
    AnchorSpread,         ///< A joint's anchor lies past MAX_ANCHOR_SPREAD off a Dynamic body fit itself
    RodOffBody,           ///< A Distance joint is fastened outside the bound of a Dynamic body fit itself that turns
    Count
};

/**
 * @brief The sentence that says @p reason, written to follow the name of what was handed in, as a log reads "body 3: " and it.
 *
 * @param reason What unfit answered.
 * @return Its sentence: "nothing" for None, "none of Unfit's" for Count or a value past it.
 */
const char* said(Unfit reason);

/**
 * @brief Why a step cannot be taken with @p params, or None when it can: the step asserts it, and a caller asks it where it sets them.
 *
 * @param params The step's gravity, sub-steps and time.
 * @return DtRange, NoSubStep or GravityNotFinite; None for nothing.
 */
Unfit unfit(const StepParams& params);

/**
 * @brief Why a step with @p params cannot take @p body, or None when it can: the step asserts it, and a caller asks it where its bodies come in, to leave out and report one that fails.
 *
 * A body the step itself carried out of its domain comes back PastExtent, fallen off the world, or TooFast, flung: its caller's to take out (docs/how-it-works.md, "The domain").
 *
 * @param body   The body, naming its span of @p parts.
 * @param parts  The step's parts.
 * @param params The step's, for the gravity a Dynamic body falls under.
 * @return The first reason found, the body's own numbers before its parts' and its parts one at a time, one of NoId to PulledTooHard: a NaN or an infinity counts only among numbers the step reads (its mass only when it is Dynamic, its velocities only when it is not Static); None for nothing.
 */
Unfit unfit(const Body& body, const std::vector<Part>& parts, const StepParams& params);

/**
 * @brief Why a step of @p bodies cannot take @p joint, or None when it can, as unfit of a body.
 *
 * @param joint  The joint.
 * @param bodies The step's bodies.
 * @param parts  The step's parts.
 * @return The first reason found, one of NoSuchBody to RodOffBody, NotFinite or RotationNotUnit; None for nothing.
 */
Unfit unfit(const Joint& joint, const std::vector<Body>& bodies, const std::vector<Part>& parts);

/**
 * @brief @p body carried @p share of the way through a step of @p params by its velocities, as the step carries a body nothing touches, with no gravity: where a frame drawn between steps draws it.
 *
 * A body the step moves - Dynamic, simulated here, awake or woken by a velocity handed it - slows as each sub-step damps it and turns about its mass's center, which carries its origin, its spin cut as the step cuts it; its pose and velocities move on, and its other fields are as the step's start leaves them. It takes no gravity: what holds a body against it is its contacts, which a coast has none of, so pulled, a body resting on a floor would be drawn sinking into it. Any other body, and any at a share of zero, comes back as handed. At a share of 1 it is where a step under no gravity leaves a body nothing reaches, to the bit (docs/how-it-works.md, "Between steps").
 *
 * @param body   The body, which unfit takes under @p params.
 * @param parts  The step's parts, @p body's a span of them.
 * @param params The step's sub-steps and time; its gravity is not applied.
 * @param share  How far through the step, 0 to 1; past it, a share of the next is one of what a share of 1 returns.
 * @return The body there.
 */
Body coasted(const Body& body, const std::vector<Part>& parts, const StepParams& params, float share);

/**
 * @brief Steps bodies its caller hands it, and keeps only what no body holds: what each touching pair and each joint held last step, and what still pairs found.
 *
 * Its buffers are cleared, not freed, so a step of a world in steady state allocates nothing.
 */
class Stepper {
    public:
        Stepper();
        ~Stepper();

        Stepper(const Stepper& other) = delete;
        Stepper& operator=(const Stepper& other) = delete;

        Stepper(Stepper && other) = delete;
        Stepper& operator=(Stepper && other) = delete;

    public:
        /**
         * @brief Move @p bodies on by one step: their contacts and joints, solved; then rest and sleep.
         *
         * @param bodies  The bodies, possibly none; their in-and-out fields are moved on, their out fields written.
         * @param parts   Every body's parts, each body's a span of them.
         * @param joints  The joints; their in-and-out fields are moved on.
         * @param params  Gravity, sub-steps, the step and whether it is a replay.
         * @param workers Whose threads the pairs are collided on.
         */
        void step(
            std::vector<Body>& bodies,
            const std::vector<Part>& parts,
            std::vector<Joint>& joints,
            const StepParams& params,
            Workers& workers
        );

        /// Drop what carried over: the world was replaced, and its ids name other bodies now.
        void forget();

        /// The last step's contacts, solved, by body index.
        const std::vector<ContactManifold>& manifolds() const;

        /// The pairs touching in the last step; none in a replay.
        const std::vector<Touch>& touching() const;

    private:
        struct State;

    private:
        std::unique_ptr<State> m_state;  ///< The step's working state and what it carries to the next
};

} // namespace Vkm::Physics
