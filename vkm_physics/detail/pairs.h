#pragma once

#include "vkm_physics/detail/step_contacts.h"
#include "vkm_physics/detail/tick.h"
#include "vkm_physics/workers.h"

namespace Vkm::Physics {

/**
 * @brief Whether two bodies collide, by the one rule that the broadphase and the fast-body hold both ask.
 *
 * A trigger and a Static body do not, nor two bodies whose layers ignore each other, nor two that a joint connects, unless the joint lets them (Joint::collideConnected).
 *
 * @param tick The step, for its joints.
 * @param a    One body's proxy.
 * @param b    The other body's.
 * @return True when the two collide.
 */
bool collides(const Tick& tick, const ColliderProxy& a, const ColliderProxy& b);

/**
 * @brief Find the pairs of bodies whose bounds overlap and that may collide, by sort-and-sweep, into Tick::pairs.
 *
 * @param tick The step, after prepare placed its bodies.
 */
void broadphase(Tick& tick);

/**
 * @brief Find the contacts of those pairs, and what each contact starts the solve from, into Tick::contacts (docs/how-it-works.md, "The narrowphase").
 *
 * The pairs are collided in chunks and merged in their order, so the result is that of one thread, bit for bit.
 *
 * @param tick    The step, after the broadphase.
 * @param last    What the last step found.
 * @param workers The threads that run the chunks.
 */
void narrowphase(Tick& tick, const StepContacts& last, Workers& workers);

/**
 * @brief Mark each body whose support changed since the last step that was no replay, and every body when the gravity did, into Tick::stirred (docs/how-it-works.md, "Sleeping").
 *
 * @param tick     The step, which is no replay, after the narrowphase.
 * @param joints   The step's joints.
 * @param live     What that step found.
 * @param replayed Whether a replay came between the two.
 */
void findStirred(Tick& tick, const std::vector<Joint>& joints, const StepContacts& live, bool replayed);

/**
 * @brief How fast two bodies came together before the solve, which tells how hard they struck.
 *
 * @param tick   The step, with its caller's bodies as they were handed in.
 * @param a      Index of one body.
 * @param b      Index of the other.
 * @param onA    Where the two touch, world space, with @p a where it stood as the step began.
 * @param onB    The same with @p b where it stood.
 * @param normal The normal there, from @p a to @p b.
 * @return Their speed toward each other along the normal, m/s, zero or more.
 */
float closingSpeed(
    const Tick& tick,
    uint32_t a,
    uint32_t b,
    const glm::vec3& onA,
    const glm::vec3& onB,
    const glm::vec3& normal
);

/**
 * @brief After the solve, mark the pairs that touched, and list them and their contacts that touched (docs/how-it-works.md, "What touches").
 *
 * @param tick      The step, solved, with its caller's bodies as they were handed in.
 * @param replaying True in a replay, which lists no touching pair.
 */
void listTouches(Tick& tick, bool replaying);

} // namespace Vkm::Physics
