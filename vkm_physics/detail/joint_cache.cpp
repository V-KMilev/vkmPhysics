#include "vkm_physics/detail/joint_cache.h"

#include <tuple>

namespace Vkm::Physics {

void JointCache::seed(std::vector<JointConstraint>& joints) const {
    // Both lists are in the same order, so one walk down the two finds every match.
    size_t held = 0;
    for (JointConstraint& joint : joints) {
        const auto name = std::tie(joint.pair, joint.id);
        while (held < m_held.size() && std::tie(m_held[held].pair, m_held[held].id) < name) ++held;
        if (held == m_held.size() || std::tie(m_held[held].pair, m_held[held].id) != name) continue;
        joint.impulse     = m_held[held].impulse;
        joint.holdImpulse = m_held[held].holdImpulse;
        ++held;
    }
}

void JointCache::record(const std::vector<JointConstraint>& joints) {
    m_held.resize(joints.size());
    for (size_t j = 0; j < joints.size(); ++j) {
        m_held[j] = {joints[j].pair, joints[j].id, joints[j].impulse, joints[j].holdImpulse};
    }
}

void JointCache::clear() {
    m_held.clear();
}

} // namespace Vkm::Physics
