#include "vkm_physics/detail/step_contacts.h"

#include <algorithm>

#include "vkm_physics/part.h"

namespace Vkm::Physics {

namespace {

constexpr float MATCH_RADIUS_SQ = MIN_SIZE * MIN_SIZE;  ///< How far a contact may have moved since the last step and still count as the same one, squared: half the least gap between two corners of a box's face, so that no corner takes another's impulse

// A point in the world as its place on each body of a pair, where the caller handed them in.
struct PairFrames {
    const StepPair& pair;
    glm::quat       toA = glm::conjugate(pair.rotationA);
    glm::quat       toB = glm::conjugate(pair.rotationB);

    glm::vec3 onA(const glm::vec3& point) const { return toA * (point - pair.positionA); }
    glm::vec3 onB(const glm::vec3& point) const { return toB * (point - pair.positionB); }
};

} // namespace

void startFrom(
    const StepContacts& last,
    const StepPair& before,
    const StepPair& now,
    const ContactManifold* manifolds,
    HeldManifold* held,
    HeldPoints& points
) {
    std::vector<HeldPoint>& alongA = points.alongA;
    std::vector<HeldPoint>& alongB = points.alongB;
    alongA.clear();
    const PairFrames were{before};
    for (uint32_t m = before.manifoldFirst; m < before.manifoldFirst + before.manifoldCount; ++m) {
        const ContactManifold& manifold = last.manifolds[m];
        for (int c = 0; c < manifold.count; ++c) {
            const glm::vec3& point = manifold.contacts[c].point;
            alongA.push_back({were.onA(point), were.onB(point), &last.held[m].contacts[c]});
        }
    }
    alongB = alongA;
    std::sort(alongA.begin(), alongA.end(), [](const HeldPoint& a, const HeldPoint& b) { return a.offsetA.x < b.offsetA.x; });
    std::sort(alongB.begin(), alongB.end(), [](const HeldPoint& a, const HeldPoint& b) { return a.offsetB.x < b.offsetB.x; });

    const PairFrames are{now};
    for (uint32_t m = 0; m < now.manifoldCount; ++m) {
        for (int c = 0; c < manifolds[m].count; ++c) {
            const glm::vec3 offsetA = are.onA(manifolds[m].contacts[c].point);
            const glm::vec3 offsetB = are.onB(manifolds[m].contacts[c].point);

            // The nearest old contact counts, measured on whichever body it moved less: a sliding box keeps its corner on the box, and a riding one on the floor. Of two equally near, the first counts.
            float best = MATCH_RADIUS_SQ;
            const HeldPoint* nearest = nullptr;
            const auto offer = [&](const HeldPoint& point) {
                const glm::vec3 deltaA = point.offsetA - offsetA;
                const glm::vec3 deltaB = point.offsetB - offsetB;
                const float distanceSq = std::min(glm::dot(deltaA, deltaA), glm::dot(deltaB, deltaB));
                const bool first = distanceSq == best && nearest && point.held < nearest->held;
                if (distanceSq >= best && !first) return;
                best    = distanceSq;
                nearest = &point;
            };
            // A point near on a body is as near along x on it at least, and the distance along x only grows each way from where the new one sorts.
            const auto offerNear = [&](const std::vector<HeldPoint>& sorted, glm::vec3 HeldPoint::*offset, float x) {
                const auto below = [&](const HeldPoint& point, float value) { return (point.*offset).x < value; };
                const auto at    = std::lower_bound(sorted.begin(), sorted.end(), x, below);
                for (auto it = at; it != sorted.end(); ++it) {
                    const float apart = ((*it).*offset).x - x;
                    if (apart * apart >= MATCH_RADIUS_SQ) break;
                    offer(*it);
                }
                for (auto it = at; it != sorted.begin();) {
                    --it;
                    const float apart = ((*it).*offset).x - x;
                    if (apart * apart >= MATCH_RADIUS_SQ) break;
                    offer(*it);
                }
            };
            offerNear(alongA, &HeldPoint::offsetA, offsetA.x);
            offerNear(alongB, &HeldPoint::offsetB, offsetB.x);
            if (nearest) held[m].contacts[c] = *nearest->held;
        }
    }
}

} // namespace Vkm::Physics
