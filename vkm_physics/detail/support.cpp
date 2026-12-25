#include "vkm_physics/detail/support.h"

#include "vkm_log/assert.h"

namespace Vkm::Physics {

SupportShape supportOf(const BoxShape& box) {
    SupportShape shape;
    shape.kind = SupportShape::Kind::Box;
    shape.box  = box;
    return shape;
}

SupportShape supportOf(const CapsuleShape& capsule) {
    SupportShape shape;
    shape.kind    = SupportShape::Kind::Capsule;
    shape.capsule = capsule;
    return shape;
}

SupportShape supportOfPoints(const glm::vec3* points, uint32_t count) {
    SupportShape shape;
    shape.kind   = SupportShape::Kind::Points;
    shape.points = points;
    shape.count  = count;
    return shape;
}

glm::vec3 support(const SupportShape& shape, const glm::vec3& direction) {
    VKM_ASSERT(glm::dot(direction, direction) > 0.0f, "a support point needs a direction");
    switch (shape.kind) {
        case SupportShape::Kind::Box: {
            // The corner on the direction's side along every axis.
            const BoxShape& box = shape.box;
            glm::vec3 point     = box.center;
            for (int i = 0; i < 3; ++i) {
                const float side = glm::dot(box.axes[i], direction);
                const float sign = side >= 0.0f ? 1.0f : -1.0f;
                point += box.axes[i] * (box.halfExtents[i] * sign);
            }
            return point;
        }

        case SupportShape::Kind::Capsule: {
            // On the ball around its further end.
            const CapsuleShape& capsule = shape.capsule;
            const bool towardB = glm::dot(direction, capsule.b - capsule.a) >= 0.0f;
            const glm::vec3 end = towardB ? capsule.b : capsule.a;
            return end + direction * (capsule.radius / glm::length(direction));
        }

        case SupportShape::Kind::Points: {
            VKM_ASSERT(shape.points != nullptr && shape.count > 0, "a point set needs a point");

            uint32_t best = 0;
            float bestDot = glm::dot(shape.points[0], direction);
            for (uint32_t i = 1; i < shape.count; ++i) {
                const float d = glm::dot(shape.points[i], direction);
                if (d > bestDot) {
                    bestDot = d;
                    best    = i;
                }
            }

            return shape.points[best];
        }
    }
    return glm::vec3(0.0f);
}

glm::vec3 middleOf(const SupportShape& shape) {
    switch (shape.kind) {
        case SupportShape::Kind::Box:     return shape.box.center;
        case SupportShape::Kind::Capsule: return (shape.capsule.a + shape.capsule.b) * 0.5f;
        case SupportShape::Kind::Points:  break;
    }
    glm::vec3 sum(0.0f);
    for (uint32_t i = 0; i < shape.count; ++i) sum += shape.points[i];
    return shape.count > 0 ? sum / static_cast<float>(shape.count) : sum;
}

} // namespace Vkm::Physics
