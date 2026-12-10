#pragma once

#include <cstdint>
#include <vector>

#include <glm/glm.hpp>
#include <glm/gtc/quaternion.hpp>

#include "vkm_physics/detail/tick.h"
#include "vkm_physics/part.h"
#include "vkm_physics/sweep.h"

namespace Vkm::Physics {

/// A body's move through one step as the hold follows it: its mass's center on a straight line and its rotation about one axis, from where the step began to where the solve left them.
struct Move {
    glm::vec3 from       = {0.0f, 0.0f, 0.0f};        ///< Its mass's center as the step began, world space
    glm::vec3 by         = {0.0f, 0.0f, 0.0f};        ///< How far that center moves
    glm::quat turnedFrom = {1.0f, 0.0f, 0.0f, 0.0f};  ///< Its rotation as the step began
    glm::vec3 turn       = {0.0f, 0.0f, 0.0f};        ///< How far it turns: an axis times its angle, the turn the step gave it
};

/**
 * @brief Where along a fast part's move its core first meets a part that holds it, by a time of impact (docs/how-it-works.md, "Fast bodies").
 *
 * @param part          The moving part, in its body's frame; a part of triangles has no core and meets nothing.
 * @param massCenter    Its body's mass's center, in its body's frame.
 * @param move          Its body's move, as the barrier's frame sees it.
 * @param deep          A contact with what holds it reached past its core's quarter as the step began: met however little it moves.
 * @param barrier       A part of what holds it, in its own body's frame.
 * @param at            Where that body stands.
 * @param[in,out] hold Where the barriers met so far hold it; lowered where this one holds the core sooner.
 * @param triangles     Scratch for the triangles of @p barrier its move passes, kept by the caller so a step allocates nothing once warm.
 * @return True when it lowered @p hold.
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
 * @brief Hold back each body a part of which went further than its core's radius this step, to where its core first meets a surface that holds it (docs/how-it-works.md, "Fast bodies").
 *
 * @param tick The step after its solve: each body's pose as the step began, and where the solve left it, which this moves.
 * @param dt   The step's length, whose pull a body held short of its move's end has not yet taken.
 */
void holdFastBodies(Tick& tick, float dt);

} // namespace Vkm::Physics
