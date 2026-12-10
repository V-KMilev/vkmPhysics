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
            // The extreme corner agrees in sign with the direction on every axis.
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
            // The further end, pushed out by the radius: exact, as a capsule is a swept sphere.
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

glm::vec3 closestPointOnTriangle(
    const glm::vec3& p,
    const glm::vec3& a,
    const glm::vec3& b,
    const glm::vec3& c
) {
    // By Voronoi region: on a face, an edge or a corner.
    const glm::vec3 ab = b - a;
    const glm::vec3 ac = c - a;
    const glm::vec3 ap = p - a;

    const float d1 = glm::dot(ab, ap);
    const float d2 = glm::dot(ac, ap);
    if (d1 <= 0.0f && d2 <= 0.0f) return a;

    const glm::vec3 bp = p - b;
    const float d3     = glm::dot(ab, bp);
    const float d4     = glm::dot(ac, bp);
    if (d3 >= 0.0f && d4 <= d3) return b;

    const float vc = d1 * d4 - d3 * d2;
    if (vc <= 0.0f && d1 >= 0.0f && d3 <= 0.0f) {
        return a + ab * (d1 / (d1 - d3));
    }

    const glm::vec3 cp = p - c;
    const float d5     = glm::dot(ab, cp);
    const float d6     = glm::dot(ac, cp);
    if (d6 >= 0.0f && d5 <= d6) return c;

    const float vb = d5 * d2 - d1 * d6;
    if (vb <= 0.0f && d2 >= 0.0f && d6 <= 0.0f) {
        return a + ac * (d2 / (d2 - d6));
    }

    const float va = d3 * d6 - d5 * d4;
    if (va <= 0.0f && (d4 - d3) >= 0.0f && (d5 - d6) >= 0.0f) {
        return b + (c - b) * ((d4 - d3) / ((d4 - d3) + (d5 - d6)));
    }

    const float denom = 1.0f / (va + vb + vc);
    return a + ab * (vb * denom) + ac * (vc * denom);
}

} // namespace Vkm::Physics
