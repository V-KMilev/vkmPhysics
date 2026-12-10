#pragma once

#include <cstdint>
#include <vector>

#include <glm/glm.hpp>

#include "vkm_physics/detail/joint_solver.h"

namespace Vkm::Physics {

/**
 * @brief What held each joint when the last step finished, kept by its bodies' ids and its own.
 *
 * As ContactCache is a pair's: a chain solved from nothing each step hangs stretched. A joint a step is not handed is let go, so one handed again starts from nothing. A replay does not roll it back (docs/how-it-works.md, "A replay").
 */
class JointCache {
    public:
        JointCache() = default;
        ~JointCache() = default;

        JointCache(const JointCache& other) = delete;
        JointCache& operator=(const JointCache& other) = delete;

        JointCache(JointCache && other) = delete;
        JointCache& operator=(JointCache && other) = delete;

    public:
        /**
         * @brief Give every joint what it held last step; one not handed last step keeps the nothing it starts from.
         *
         * @param joints This step's joints, sorted by their bodies' ids and then their own, their impulses seeded in place.
         */
        void seed(std::vector<JointConstraint>& joints) const;

        /**
         * @brief Replace the store with what the solve just settled on.
         *
         * @param joints The solved joints, in the order seed was given them.
         */
        void record(const std::vector<JointConstraint>& joints);

        /// Forget everything, for a world that is being replaced.
        void clear();

    private:
        /// One joint's name and what it held.
        struct Held {
            uint64_t  pair        = 0;                   ///< Its bodies' ids, as JointConstraint::pair.
            uint32_t  id          = 0;                   ///< Its own, as JointConstraint::id.
            glm::vec3 impulse     = {0.0f, 0.0f, 0.0f};  ///< What the anchors held, world space.
            glm::vec3 holdImpulse = {0.0f, 0.0f, 0.0f};  ///< What the hold held, alike.
        };

    private:
        std::vector<Held> m_held;  ///< In the joints' order, by pair and then id, so seed walks both at once
};

} // namespace Vkm::Physics
