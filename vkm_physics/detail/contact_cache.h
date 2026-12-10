#pragma once

#include <cstdint>
#include <utility>
#include <vector>

#include <glm/glm.hpp>

#include "vkm_physics/body.h"
#include "vkm_physics/collision/contact.h"
#include "vkm_physics/detail/solver.h"

namespace Vkm::Physics {

/**
 * @brief What held each contacting pair when the last tick finished.
 *
 * The answer barely changes between ticks, so it seeds sequential impulses. Contacts match by position, since the narrowphase names no features, kept in both bodies' frames and matched in either, so a pair on a moving platform or a box sliding over the floor matches itself. A replay does not roll it back (docs/how-it-works.md, "A replay").
 */
class ContactCache {
    public:
        ContactCache() = default;
        ~ContactCache() = default;

        ContactCache(const ContactCache& other) = delete;
        ContactCache& operator=(const ContactCache& other) = delete;

        ContactCache(ContactCache && other) = delete;
        ContactCache& operator=(ContactCache && other) = delete;

    public:
        /**
         * @brief Give every contact the impulse its pair carried last tick, or none.
         *
         * @param manifolds This tick's manifolds, their normal impulses seeded in place.
         * @param rows Their rows, whose carried friction is seeded.
         * @param bodies The step's bodies, by the manifolds' indices: their ids name a pair, and their poses as handed in are the frames a point is kept in.
         */
        void seed(
            std::vector<ContactManifold>& manifolds,
            std::vector<ManifoldRows>& rows,
            const std::vector<Body>& bodies
        ) const;

        /**
         * @brief Replace the store with what the solve just settled on.
         *
         * Stores each contact point in each body's frame as handed in (from its origin), before the tick moved it, as seed measures.
         *
         * @param manifolds The solved manifolds, with final impulses.
         * @param rows Their rows, with the friction each ended on.
         * @param bodies The step's bodies, by the manifolds' indices, posed as handed in, not as the step will leave them.
         */
        void record(
            const std::vector<ContactManifold>& manifolds,
            const std::vector<ManifoldRows>& rows,
            const std::vector<Body>& bodies
        );

        /// Forget everything, for a world that is being replaced.
        void clear();

    private:
        /// One contact's share of the load, and where it was on each body.
        struct Held {
            uint64_t  pair          = 0;                   ///< The two body ids, A in the high half.
            glm::vec3 offsetA       = {0.0f, 0.0f, 0.0f};  ///< Contact point relative to body A, in A's frame.
            glm::vec3 offsetB       = {0.0f, 0.0f, 0.0f};  ///< Contact point relative to body B, in B's frame.
            glm::vec3 friction      = {0.0f, 0.0f, 0.0f};  ///< Friction impulse in world space.
            float     normalImpulse = 0.0f;                ///< What the next tick's solve starts from.
        };

    private:
        std::vector<Held>                          m_held;   ///< Sorted by pair, so a pair is a binary search; within one, in record order
        std::vector<std::pair<uint64_t, uint32_t>> m_order;  ///< record's scratch: each manifold's pair and place
};

} // namespace Vkm::Physics
