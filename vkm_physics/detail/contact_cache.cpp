#include "vkm_physics/detail/contact_cache.h"

#include <algorithm>

#include "vkm_log/assert.h"

#include "vkm_physics/detail/tick.h"
#include "vkm_physics/part.h"

namespace Vkm::Physics {

namespace {

constexpr float MATCH_RADIUS_SQ = MIN_SIZE * MIN_SIZE;  ///< How far a contact point may have moved and still be the same contact, squared: half the least gap between two corners of a box's face, 2 MIN_SIZE, so no point of a face takes another's impulse, while a settling body's points, which move far less a tick, keep theirs. The sweeps hold it (1,024 seeds of each kind) and fail a scene at half it and two at twice. A point moving farther per tick on both bodies (a fast-rolling ball) gets no seed.

} // namespace

void ContactCache::seed(
    std::vector<ContactManifold>& manifolds,
    std::vector<ManifoldRows>& rows,
    const std::vector<Body>& bodies
) const {
    for (size_t m = 0; m < manifolds.size(); ++m) {
        ContactManifold& manifold = manifolds[m];
        VKM_ASSERT(manifold.bodyA < bodies.size() && manifold.bodyB < bodies.size(), "no such body");

        const uint64_t key = pairKey(bodies[manifold.bodyA].id, bodies[manifold.bodyB].id);
        const auto first   = std::lower_bound(
            m_held.begin(),
            m_held.end(),
            key,
            [](const Held& held, uint64_t k) { return held.pair < k; }
        );

        const Body& a = bodies[manifold.bodyA];
        const Body& b = bodies[manifold.bodyB];
        const glm::quat toA = glm::conjugate(a.rotation);
        const glm::quat toB = glm::conjugate(b.rotation);
        for (int c = 0; c < manifold.count; ++c) {
            Contact&    contact = manifold.contacts[c];
            ContactRow& row     = rows[m].contacts[c];
            row.warmFriction = glm::vec3(0.0f);
            const glm::vec3 offsetA = toA * (contact.point - a.position);
            const glm::vec3 offsetB = toB * (contact.point - b.position);

            // Nearest on either body: a sliding box's corner stays put on the box, a riding one on the floor. Not by report order, which can hand a corner the impulse of the one across the face.
            float best = MATCH_RADIUS_SQ;
            for (auto it = first; it != m_held.end() && it->pair == key; ++it) {
                const glm::vec3 deltaA = it->offsetA - offsetA;
                const glm::vec3 deltaB = it->offsetB - offsetB;
                const float distanceSq = std::min(glm::dot(deltaA, deltaA), glm::dot(deltaB, deltaB));
                if (distanceSq >= best) continue;

                best                  = distanceSq;
                contact.normalImpulse = it->normalImpulse;

                row.warmFriction = it->friction;
            }
        }
    }
}

void ContactCache::record(
    const std::vector<ContactManifold>& manifolds,
    const std::vector<ManifoldRows>& rows,
    const std::vector<Body>& bodies
) {
    // A pair is a range; within it, record order, since seed keeps the first of two equally near points. The manifolds sorted by pair and place hold their contacts in that order.
    m_order.clear();
    for (uint32_t m = 0; m < manifolds.size(); ++m) {
        const ContactManifold& manifold = manifolds[m];
        VKM_ASSERT(manifold.bodyA < bodies.size() && manifold.bodyB < bodies.size(), "no such body");
        m_order.emplace_back(pairKey(bodies[manifold.bodyA].id, bodies[manifold.bodyB].id), m);
    }
    std::sort(m_order.begin(), m_order.end());

    m_held.clear();
    for (const auto& [key, m] : m_order) {
        const ContactManifold& manifold = manifolds[m];
        const Body& a = bodies[manifold.bodyA];
        const Body& b = bodies[manifold.bodyB];
        const glm::quat toA = glm::conjugate(a.rotation);
        const glm::quat toB = glm::conjugate(b.rotation);
        for (int c = 0; c < manifold.count; ++c) {
            const Contact& contact   = manifold.contacts[c];
            const ContactRow& row    = rows[m].contacts[c];
            const glm::vec3 friction = row.tangentImpulse1 * row.tangent1
                + row.tangentImpulse2 * row.tangent2;
            // From the origin as handed in, as seed measures: not the solver's arms, which run from the center of mass, nor the integrated pose, off by the tick's travel. The push held past a bounce's floor only: the bounce is this step's, and carried on it would push the bodies apart again.
            m_held.push_back(Held{
                key,
                toA * (contact.point - a.position),
                toB * (contact.point - b.position),
                friction,
                contact.normalImpulse - row.leastImpulse
            });
        }
    }
}

void ContactCache::clear() {
    m_held.clear();
}

} // namespace Vkm::Physics
