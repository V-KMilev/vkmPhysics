#pragma once

#include <cstdint>
#include <vector>

#include "vkm_physics/collision/contact.h"
#include "vkm_physics/detail/tick.h"
#include "vkm_physics/geometry/bounds.h"
#include "vkm_physics/workers.h"

namespace Vkm::Physics {

/**
 * @brief A pair of colliders that both held still through a tick, and what the narrowphase found of them.
 *
 * The next tick takes it in place of colliding them again while both stand exactly as they did: a pair at rest - something asleep on the level - costs no collision.
 */
struct RestingPair {
    uint64_t     pair          = 0;  ///< Its A's and B's ids, as pairKey packs them
    uint64_t     shapes        = 0;  ///< Both colliders' world shapes, hashed, as they stood
    bool         touched       = false;
    TouchingPair touch;              ///< When touched; its manifolds begin at manifoldFirst in the kept list
    uint32_t     manifoldFirst = 0;
};

/// The pairs that held still through the last tick, and what each found: all the pair stage carries from one tick to the next.
struct RestingPairs {
    std::vector<RestingPair>     pairs;          ///< Last tick's, by pair
    std::vector<ContactManifold> manifolds;      ///< Their manifolds, end to end
    std::vector<RestingPair>     next;           ///< This tick's, swapped in at its end
    std::vector<ContactManifold> nextManifolds;  ///< Their manifolds
};

/**
 * @brief Which pairs collide: the one rule the broadphase and the fast-body sweep both ask.
 *
 * Not a trigger against the level, or it would report the floor under it every tick; not across layers that ignore each other; not two bodies a joint holds apart from colliding.
 *
 * @param tick The tick, for its joints.
 * @param a    One proxy.
 * @param b    The other.
 * @return True when the pair is to be collided.
 */
bool collides(const Tick& tick, const ColliderProxy& a, const ColliderProxy& b);

/**
 * @brief Sort-and-sweep the tick's proxies into candidate collision pairs, Tick::pairs.
 *
 * @param tick The tick, with its proxies placed by prepare.
 */
void broadphase(Tick& tick);

/**
 * @brief Run sub-shape collision tests on the candidate pairs.
 *
 * Chunks run on the caller's workers, then merge in pair order into the tick's manifolds and touching pairs, bit-identical to one thread. A pair whose bodies both held still since the tick that collided them takes what that tick found, from @p resting.
 *
 * @param tick      The tick, after the broadphase.
 * @param resting   The pairs held still last tick; left holding this tick's.
 * @param replaying True for a step taken again (StepParams::replaying); touching pairs are then not tracked.
 * @param workers   Whose threads the chunks run on.
 */
void narrowphase(Tick& tick, RestingPairs& resting, bool replaying, Workers& workers);

} // namespace Vkm::Physics
