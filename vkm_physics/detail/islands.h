#pragma once

#include "vkm_physics/detail/tick.h"
#include "vkm_physics/workers.h"

namespace Vkm::Physics {

inline constexpr float SLEEP_SPEED = 0.05f;  ///< A body rests while no point of it moves faster than this, m/s, both at the end of the step and over its move (docs/how-it-works.md, "Sleeping")
inline constexpr float SLEEP_DELAY = 0.5f;   ///< How long a body must rest before its island may sleep, seconds (docs/how-it-works.md, "Where the constants come from")

/**
 * @brief Whether the body at index @p body is Dynamic and simulated, asleep or not.
 *
 * An index past the real bodies, a joint's fixed frame, is in no island.
 */
bool isIslandMember(const Tick& tick, uint32_t body);

/**
 * @brief Group the bodies that contacts and joints connect into islands, and wake every sleeping island that something disturbs (docs/how-it-works.md, "Sleeping").
 *
 * @param tick The step, after its pairs were collided and its joints gathered.
 */
void buildIslands(Tick& tick);

/**
 * @brief Solve each island that has a body the solve moves, each on a thread of @p workers in a copy of its own, and write back what is its own (docs/how-it-works.md, "Islands on threads").
 *
 * The result does not depend on the workers' order or count. A body that no island holds, static, kinematic or asleep, is left as the step prepared it.
 *
 * @param tick         The step, after buildIslands and with its joints seeded.
 * @param subSteps     How many sub-steps.
 * @param bouncePasses The most passes each half of a bounce takes.
 * @param dt           Length of the step, seconds.
 * @param workers      The threads that share the islands.
 */
void solveIslands(Tick& tick, int subSteps, int bouncePasses, float dt, Workers& workers);

/**
 * @brief Count how long each awake body has rested, and put to sleep each island of buildIslands whose bodies have all rested long enough.
 *
 * @param tick      The step, after the solve.
 * @param dt        Length of the step, seconds.
 * @param replaying True in a replay, which counts no rest and puts nothing to sleep: that was decided when the step first ran.
 */
void sleepIslands(Tick& tick, float dt, bool replaying);

} // namespace Vkm::Physics
