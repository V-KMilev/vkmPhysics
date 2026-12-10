#pragma once

#include <glm/glm.hpp>
#include <glm/gtc/quaternion.hpp>

#include "vkm_physics/body.h"
#include "vkm_physics/detail/mass_model.h"

namespace Vkm::Physics {

/**
 * @brief A body's mass properties and the pose it began the step in, derived from it and its parts as the step begins.
 *
 * Re-derived every step, so edits need no "apply". The pose the solve moves is SolverBody's.
 */
struct BodyFrame {
    float     invMass  = 0.0f;                     ///< 1/mass this step; 0 = nothing the solver does moves it.
    float     reach    = 0.0f;                     ///< Farthest its parts extend from its mass's center, m.
    MassModel model;                               ///< How its mass lies: its center, where the solve holds it and it turns about, and its inertia once it moves (inverseInertiaLocal)
    glm::vec3 position = {0.0f, 0.0f, 0.0f};       ///< Its origin as the step began: the Body's, but for a body its caller carries, its pose less its velocities' step (docs/how-it-works.md, "A step")
    glm::quat rotation = {1.0f, 0.0f, 0.0f, 0.0f}; ///< Its rotation then, alike
};

/**
 * @brief A body's inverse inertia about its mass's center, in its own frame.
 *
 * @param body    The body, for its mass and whether contacts may turn it.
 * @param invMass Its inverse mass this step.
 * @param model   How its mass lies.
 * @return Its inverse moments about its own axes; zero for no rotational response: rotation frozen, no inverse mass, or no parts.
 */
inline glm::vec3 inverseInertiaLocal(const Body& body, float invMass, const MassModel& model) {
    if (body.freezeRotation || invMass == 0.0f) return glm::vec3(0.0f);

    // About the center of mass, where the solver measures contact arms. MassModel's zero, with no parts, stays zero.
    const glm::vec3 inertia = model.inertia(body.mass);
    if (inertia == glm::vec3(0.0f)) return glm::vec3(0.0f);
    // unfit holds their spread to MAX_INERTIA_SPREAD, past which a joint's hold, turning them into the world as one tensor, would lose the hard axes to the easy one's rounding.
    return 1.0f / inertia;
}

} // namespace Vkm::Physics
