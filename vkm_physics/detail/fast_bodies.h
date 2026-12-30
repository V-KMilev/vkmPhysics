#pragma once

#include <cstdint>
#include <vector>

#include <glm/glm.hpp>
#include <glm/gtc/quaternion.hpp>

#include "vkm_physics/detail/tick.h"
#include "vkm_physics/part.h"
#include "vkm_physics/sweep.h"

namespace Vkm::Physics {

/**
 * @brief How a body moves through one step: one point of it along a straight line, the body about an axis through that point.
 *
 * The point is its center of mass, or its origin when its caller moves it.
 */
struct Move {
    glm::vec3 from       = {0.0f, 0.0f, 0.0f};        ///< That point as the step began, world space
    glm::vec3 by         = {0.0f, 0.0f, 0.0f};        ///< How far that point moves
    glm::quat turnedFrom = {1.0f, 0.0f, 0.0f, 0.0f};  ///< Its rotation as the step began
    glm::vec3 turn       = {0.0f, 0.0f, 0.0f};        ///< How far it turns, an axis times an angle in radians
};

/**
 * @brief Find where along its move a fast part's core first meets a part that stops it (docs/how-it-works.md, "Fast bodies").
 *
 * @param part         The moving part, in its body's frame. One made of triangles has no core and meets nothing.
 * @param massCenter   Its body's center of mass, in that body's frame.
 * @param move         How its body moves, seen from the barrier.
 * @param deep         True when a contact already reached into the part's core as the step began. The part is then tested however little it moves.
 * @param barrier      A part of a body that no contact pushes, in that body's frame.
 * @param at           Where the barrier's body stands.
 * @param[in,out] hold Where the barriers tested so far stop the body; lowered when this one stops it sooner.
 * @param triangles    Scratch.
 * @return True when @p hold was lowered.
 */
bool meetCore(
    const Part& part,
    const glm::vec3& massCenter,
    const Move& move,
    bool deep,
    const Part& barrier,
    const Pose& at,
    Hold& hold,
    std::vector<uint32_t>& triangles
);

/**
 * @brief Take @p owed, energy per unit of mass, out of @p velocity: first out of its part along @p down, then out of the rest.
 *
 * Enough owed stops it.
 *
 * @param[in,out] velocity The velocity to pay from.
 * @param down             A unit vector, the way gravity pulls.
 * @param owed             Energy per unit of mass, zero or more, m^2/s^2.
 */
void payRise(glm::vec3& velocity, const glm::vec3& down, float owed);

/**
 * @brief Move each fast body back to where its core first met a surface that stops it (docs/how-it-works.md, "Fast bodies").
 *
 * It lists the fast bodies in Tick::fast.
 *
 * @param tick The step, after its solve, whose poses and velocities the hold changes.
 * @param dt   Length of the step, seconds.
 */
void holdFastBodies(Tick& tick, float dt);

/**
 * @brief Add to Tick::touching each pair of which one crossed the other within the step, touching neither as it began nor as it ends: a trigger and a body, or two that contacts push (docs/how-it-works.md, "What a fast body crosses").
 *
 * One of the two is in Tick::fast.
 *
 * @param tick The step, which is no replay, after holdFastBodies and listTouches.
 */
void listCrossings(Tick& tick);

} // namespace Vkm::Physics
