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

inline constexpr float MAX_DT = 1.0f / 60.0f;  ///< The longest step, seconds (docs/how-it-works.md, "The domain")

inline constexpr int MIN_SUB_STEPS = 4;  ///< The fewest sub-steps in a step (docs/how-it-works.md, "Why at least four sub-steps")

inline constexpr float MAX_ACCELERATION = 30.0f;  ///< The most that a Dynamic body's pull, gravity at its gravityScale and its acceleration, may be, m/s^2 (docs/how-it-works.md, "The domain")

/// What a step is told besides its bodies, parts and joints.
struct StepParams {
    glm::vec3 gravity      = {0.0f, -9.81f, 0.0f};  ///< In the world, m/s^2
    int       subSteps     = MIN_SUB_STEPS;         ///< How many shorter steps the solver cuts the step into, MIN_SUB_STEPS or more
    int       bouncePasses = 45;                    ///< The most passes each half of a bounce takes over its island, at least 1. They end where they settle; ended unsettled, a body of restitution 0 beside one of 1 keeps some bounce (docs/how-it-works.md, "A bounce")
    float     dt           = 0.0f;                  ///< The step's length in seconds, above zero and at most MAX_DT
    bool      replaying    = false;                 ///< Whether the step repeats one from an earlier state. It then reports no touching pair and puts no body to sleep (docs/how-it-works.md, "A replay")
};

/**
 * @brief Why a step cannot take what it was handed.
 *
 * said() gives each reason as a sentence.
 */
enum class Unfit : uint8_t {
    None,
    DtRange,              ///< The step's dt is not above zero and at most MAX_DT
    TooFewSubSteps,       ///< subSteps is below MIN_SUB_STEPS
    TooFewBouncePasses,   ///< bouncePasses is below 1
    GravityNotFinite,     ///< The length of the step's gravity is not finite
    NoId,
    NoMotion,
    PartsPastEnd,         ///< A body's parts run past the end of the step's parts
    NotFinite,            ///< A number of a body, a part or a joint is a NaN or an infinity
    RotationNotUnit,      ///< The rotation of a body or a joint is not of unit length
    MassRange,            ///< A Dynamic body's mass is outside MIN_MASS to MAX_MASS
    DampingBelowZero,
    RestitutionRange,     ///< Outside 0 to 1
    FrictionBelowZero,
    BoxSize,              ///< A half-size is outside MIN_SIZE to MAX_EXTENT
    CapsuleRadius,        ///< Outside MIN_SIZE to MAX_EXTENT
    CapsuleHalfHeight,    ///< Outside zero to MAX_EXTENT
    NoMesh,
    NoGrid,
    DynamicTriangles,     ///< A Dynamic body has a part made of triangles
    NoShape,
    PastExtent,           ///< A body reaches past MAX_EXTENT
    TooFast,              ///< A point of a body moves faster than MAX_SPEED
    SurfaceTooFast,       ///< A body's surfaceVelocity is faster than MAX_SPEED
    InertiaSpread,        ///< Past MAX_INERTIA_SPREAD
    PulledTooHard,        ///< Past MAX_ACCELERATION
    NoSuchBody,           ///< A joint names a body index past the step's bodies
    SelfHeld,             ///< A joint names one body twice
    NoJointType,
    StiffnessRange,       ///< Outside 0 to 1
    HoldTorqueBelowZero,
    HoldHertzRange,       ///< Not above zero
    TooLong,              ///< A joint's distance is longer than the diagonal of the world
    AnchorPastExtent,     ///< An anchor of a joint, or its fixed frame, lies past MAX_EXTENT
    AnchorSpread,         ///< Past MAX_ANCHOR_SPREAD
    RodOffBody,           ///< A Distance joint is fastened outside the bound of a Dynamic body that can turn
    Count
};

/**
 * @brief The sentence that explains @p reason, to follow a name, as in "body 3: its id is NO_BODY".
 *
 * @param reason What unfit answered.
 * @return The sentence. "nothing" for None.
 */
const char* said(Unfit reason);

/**
 * @brief Why a step cannot run with @p params.
 *
 * A step asserts it.
 *
 * @param params The step's gravity, sub-steps, bounce passes and length.
 * @return DtRange, TooFewSubSteps, TooFewBouncePasses, GravityNotFinite or None.
 */
Unfit unfit(const StepParams& params);

/**
 * @brief Why a step with @p params cannot take @p body.
 *
 * A step asserts it.
 *
 * A step can itself carry a body past MAX_EXTENT or MAX_SPEED. Its caller then takes it out.
 *
 * @param body   Its parts are a run of @p parts.
 * @param parts  The step's parts.
 * @param params Its gravity counts for a Dynamic body.
 * @return The first reason found, from NoId to PulledTooHard, or None. A Static body's linearVelocity and angularVelocity, a spin that freezeRotation drops and the mass of a body that is not Dynamic are not read, and not checked.
 */
Unfit unfit(const Body& body, const std::vector<Part>& parts, const StepParams& params);

/**
 * @brief Why a step of @p bodies cannot take @p joint.
 *
 * A step asserts it.
 *
 * A step can itself carry an anchor past MAX_EXTENT with its body. Its caller then takes the joint out.
 *
 * @param joint  The joint.
 * @param bodies The step's bodies, which pass unfit themselves, as asserted.
 * @param parts  The step's parts.
 * @return The first reason found, or None.
 */
Unfit unfit(const Joint& joint, const std::vector<Body>& bodies, const std::vector<Part>& parts);

/**
 * @brief Where @p body is @p steps steps from now if nothing touches it, so that a frame can draw it between two steps.
 *
 * Only a Dynamic, simulated body moves, when it is awake or was just handed a velocity. Its pull acts only where the last step found nothing that holds it (Body::held). It stops at the end of a step that carries it past MAX_EXTENT or MAX_SPEED.
 *
 * After whole steps the pose is that of the steps themselves, to the bit.
 *
 * @param body   As the last step handed it back. It must pass unfit with @p params.
 * @param parts  The step's parts, which hold the body's.
 * @param params The step's gravity, sub-steps and length.
 * @param steps  Whole steps, then a share of the next, from 0 to less than 2^23.
 * @return The body with its new pose and velocities, and awake if its velocity woke it.
 */
Body coasted(const Body& body, const std::vector<Part>& parts, const StepParams& params, float steps);

/**
 * @brief @p body after a push at a point of the world, as a shot, a kick or a blast gives it.
 *
 * Off its center of mass, a push turns it as well. Only a Dynamic body takes one.
 *
 * @param body    Its mass is above zero.
 * @param parts   The step's parts, which hold the body's.
 * @param impulse The push, a force times the time it acts, kg m/s.
 * @param at      Where it pushes, in the world.
 * @return The body with its new velocities, which wake it in the next step.
 */
Body pushed(const Body& body, const std::vector<Part>& parts, const glm::vec3& impulse, const glm::vec3& at);

/**
 * @brief Moves a caller's bodies on, one step at a time.
 *
 * Between steps it keeps only the last step's contacts, impulses, joints and gravity, from which the next step starts and sees what changed, and through a replay also those of the last step before it.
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
         * @brief Move @p bodies on by one step.
         *
         * @param bodies  The step updates their in-and-out fields and writes their out fields.
         * @param parts   The parts of every body, each body's a run of them.
         * @param joints  The step updates their in-and-out fields.
         * @param params  It must pass unfit, and so must each body and joint.
         * @param workers The threads that collide the pairs and solve the islands.
         */
        void step(
            std::vector<Body>& bodies,
            const std::vector<Part>& parts,
            std::vector<Joint>& joints,
            const StepParams& params,
            Workers& workers
        );

        /**
         * @brief Forget the last step, so that the next one starts as a new Stepper's first does.
         *
         * Until then manifolds() and touching() are empty. Call it when the ids name other bodies than before.
         */
        void forget();

        /// The contacts that touched in the last step, with the indices of their bodies (docs/how-it-works.md, "What touches").
        const std::vector<ContactManifold>& manifolds() const;

        /**
         * @brief The pairs that touched in the last step, and each trigger or `Dynamic` body that a fast one crossed within it (docs/how-it-works.md, "What a fast body crosses").
         *
         * Empty after a replay.
         */
        const std::vector<Touch>& touching() const;

    private:
        struct State;

    private:
        std::unique_ptr<State> m_state;
};

} // namespace Vkm::Physics
