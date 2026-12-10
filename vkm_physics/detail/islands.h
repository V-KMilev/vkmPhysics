#pragma once

#include "vkm_physics/detail/tick.h"

namespace Vkm::Physics {

inline constexpr float SLEEP_SPEED = 0.05f;  ///< Fastest any point of a body may move and still count as resting, m/s, as it leaves the step and through the step, the recovery's lift included. Center speed plus spin times reach, since a toppling tall box turns slowly while its top moves fast. Box2D's: the domain's sweeps hold it from 0.025 to 0.1 (1,024 seeds of each kind) and at 0.2 one body slept deeper than its bound; lower, a body only sleeps later, which they do not judge, so no lower edge shows.
inline constexpr float SLEEP_DELAY = 0.5f;   ///< Seconds a body rests before its island may sleep: Box2D's. The sweeps' window at depth rests on it, so they measure no range of its own (at 1 none failed).

/// Whether the tick's body at @p body is one an island holds: a dynamic body this end decides, asleep or not, and not a joint's world anchor past the bodies.
bool isIslandMember(const Tick& tick, uint32_t body);

/**
 * @brief Group the tick's dynamic bodies into islands, and wake every disturbed sleeping island.
 *
 * Members are the dynamic bodies this end decides, asleep or not, joined by contacts and joints; when one wakes is docs/how-it-works.md's "Sleeping". sleepIslands reuses these islands, as the solve changes no contact or joint.
 *
 * @param tick The tick, after the narrowphase and the joints' gather.
 */
void buildIslands(Tick& tick);

/**
 * @brief Count each awake member's rest, and put whole islands to sleep, or none of their members.
 *
 * Uses the islands buildIslands made.
 *
 * @param tick      The tick, after the solve.
 * @param dt        The step, seconds, which a resting member's timer gains.
 * @param replaying True during a replay, where nothing rests or sleeps: that is a live-timeline decision, counted when the step was lived.
 */
void sleepIslands(Tick& tick, float dt, bool replaying);

} // namespace Vkm::Physics
