#pragma once

#include <cstdint>
#include <vector>

#include <glm/glm.hpp>

#include "vkm_physics/detail/joint_solver.h"

namespace Vkm::Physics {

/**
 * @brief The impulses that held each joint when the last step ended, for the next solve to start from.
 *
 * A joint that a step is not handed is forgotten. A replay does not bring back older values (docs/how-it-works.md, "A replay").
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
         * @brief Give each joint the impulses it ended the last step with; one it did not have keeps its zeros.
         *
         * @param joints This step's joints, sorted by pair and then id, changed in place.
         */
        void seed(std::vector<JointConstraint>& joints) const;

        /**
         * @brief Replace what is kept with the impulses the solve just ended on.
         *
         * @param joints The solved joints, in the order seed was given them.
         */
        void record(const std::vector<JointConstraint>& joints);

        /// Forget every joint.
        void clear();

    private:
        struct Held {
            uint64_t  pair        = 0;                   ///< Packed as JointConstraint::pair
            uint32_t  id          = 0;                   ///< The joint's own id
            glm::vec3 impulse     = {0.0f, 0.0f, 0.0f};  ///< What held the anchors, N s, world space
            glm::vec3 holdImpulse = {0.0f, 0.0f, 0.0f};  ///< What held the angle, N m s, world space
        };

    private:
        std::vector<Held> m_held;  ///< Sorted by pair and then id, as the joints are
};

} // namespace Vkm::Physics
