#include "vkm_physics/detail/gjk.h"

#include <algorithm>
#include <limits>

namespace Vkm::Physics {

namespace {

constexpr float GJK_TOLERANCE = 8.0f * std::numeric_limits<float>::epsilon();  ///< The share of the furthest support point's length below which a distance counts as none: a corner of the difference of two boxes is rounded seven times, and the length of a vector once more

// A corner of the Minkowski difference of the two shapes, with the support point of each that makes it.
struct Corner {
    glm::vec3 w;
    glm::vec3 a;
    glm::vec3 b;
};

// A point inside the shape.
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

Corner cornerAlong(const SupportShape& a, const SupportShape& b, const glm::vec3& dir) {
    const glm::vec3 onA = support(a, dir);
    const glm::vec3 onB = support(b, -dir);
    return {onA - onB, onA, onB};
}

// How much each end of a segment weighs in its point nearest to the origin; the first end all when it has no length.
void segmentWeights(const glm::vec3& a, const glm::vec3& b, float& wa, float& wb) {
    const glm::vec3 ab = b - a;
    const float length = glm::dot(ab, ab);
    wb = length > 0.0f ? glm::clamp(-glm::dot(a, ab) / length, 0.0f, 1.0f) : 0.0f;
    wa = 1.0f - wb;
}

// The point nearest to the origin on the plane through @p corner with the normal @p face, which is not zero. Unlike a weighted sum of the face's corners, it is square to the plane even when they lie far from the origin.
glm::vec3 footOn(const glm::vec3& corner, const glm::vec3& face) {
    return face * (glm::dot(corner, face) / glm::dot(face, face));
}

// Reduce the simplex, the corners found so far, to those its point nearest to the origin lies between, and give their weights. False when it contains the origin. A tetrahedron's is that of its nearest face among those the origin lies outside of (Ericson, 5.1.6), or among all four when it is flat.
bool nearestOnSimplex(Corner* corners, int& count, float* weight) {
    if (count == 1) {
        weight[0] = 1.0f;
        return true;
    }
    if (count == 2) {
        segmentWeights(corners[0].w, corners[1].w, weight[0], weight[1]);
    } else if (count == 3) {
        triangleWeights(corners[0].w, corners[1].w, corners[2].w, weight);
    } else {
        static constexpr int FACES[4][4] = {{0, 1, 2, 3}, {0, 2, 3, 1}, {0, 3, 1, 2}, {1, 3, 2, 0}};
        float best = -1.0f;
        float tried[3];
        for (const auto& face : FACES) {
            const glm::vec3& a     = corners[face[0]].w;
            const glm::vec3& b     = corners[face[1]].w;
            const glm::vec3& c     = corners[face[2]].w;
            const glm::vec3 normal = glm::cross(b - a, c - a);
            const float origin     = -glm::dot(normal, a);
            const float opposite   = glm::dot(normal, corners[face[3]].w - a);
            if (origin * opposite > 0.0f) continue;
            triangleWeights(a, b, c, tried);
            const glm::vec3 point = a * tried[0] + b * tried[1] + c * tried[2];
            const float distance  = glm::dot(point, point);
            if (best >= 0.0f && distance >= best) continue;
            best = distance;
            for (int i = 0; i < 4; ++i) weight[i] = 0.0f;
            for (int i = 0; i < 3; ++i) weight[face[i]] = tried[i];
        }
        if (best < 0.0f) return false;
    }
    int kept = 0;
    for (int i = 0; i < count; ++i) {
        if (weight[i] <= 0.0f) continue;
        corners[kept] = corners[i];
        weight[kept]  = weight[i];
        ++kept;
    }
    count = kept;
    return true;
}

constexpr int MAX_GJK_ITERATIONS = 64;  ///< Guards only against a cycle that rounding could make. A search cut short returns the nearest point it found, which is never nearer than the true one

} // namespace

void triangleWeights(const glm::vec3& a, const glm::vec3& b, const glm::vec3& c, float* weight) {
    // By the region the origin lies in: a corner's, an edge's or the face's (Ericson, Real-Time Collision Detection, 5.1.5).
    const glm::vec3 ab   = b - a;
    const glm::vec3 ac   = c - a;
    const glm::vec3 face = glm::cross(ab, ac);
    if (glm::dot(face, face) <= 0.0f) {
        const glm::vec3 corners[3] = {a, b, c};
        float best = -1.0f;
        for (int i = 0; i < 3; ++i) {
            const int j = (i + 1) % 3;
            float wi    = 0.0f;
            float wj    = 0.0f;
            segmentWeights(corners[i], corners[j], wi, wj);
            const glm::vec3 point = corners[i] * wi + corners[j] * wj;
            const float distance  = glm::dot(point, point);
            if (best >= 0.0f && distance >= best) continue;
            best      = distance;
            weight[0] = weight[1] = weight[2] = 0.0f;
            weight[i] = wi;
            weight[j] = wj;
        }
        return;
    }
    const float d1 = -glm::dot(ab, a);
    const float d2 = -glm::dot(ac, a);
    weight[0] = 1.0f;
    weight[1] = 0.0f;
    weight[2] = 0.0f;
    if (d1 <= 0.0f && d2 <= 0.0f) return;
    const float d3 = -glm::dot(ab, b);
    const float d4 = -glm::dot(ac, b);
    if (d3 >= 0.0f && d4 <= d3) {
        weight[0] = 0.0f;
        weight[1] = 1.0f;
        return;
    }
    const float vc = d1 * d4 - d3 * d2;
    if (vc <= 0.0f && d1 >= 0.0f && d3 <= 0.0f) {
        segmentWeights(a, b, weight[0], weight[1]);
        return;
    }
    const float d5 = -glm::dot(ab, c);
    const float d6 = -glm::dot(ac, c);
    if (d6 >= 0.0f && d5 <= d6) {
        weight[0] = 0.0f;
        weight[2] = 1.0f;
        return;
    }
    const float vb = d5 * d2 - d1 * d6;
    if (vb <= 0.0f && d2 >= 0.0f && d6 <= 0.0f) {
        segmentWeights(a, c, weight[0], weight[2]);
        return;
    }
    const float va = d3 * d6 - d5 * d4;
    if (va <= 0.0f && d4 - d3 >= 0.0f && d5 - d6 >= 0.0f) {
        weight[0] = 0.0f;
        segmentWeights(b, c, weight[1], weight[2]);
        return;
    }
    // Inside the face, a corner weighs as the area between the nearest point and the opposite edge, measured from that point: the numbers that found the region lose the digits of a long thin face.
    const glm::vec3 foot = footOn(a, face);
    const float area = glm::dot(face, face);
    float sum = 0.0f;
    for (int i = 0; i < 3; ++i) {
        const glm::vec3 corners[3] = {a, b, c};
        weight[i] = std::max(
            0.0f,
            glm::dot(face, glm::cross(corners[(i + 1) % 3] - foot, corners[(i + 2) % 3] - foot)) / area
        );
        sum += weight[i];
    }
    for (int i = 0; i < 3; ++i) weight[i] /= sum;
}

bool gjkNearest(const SupportShape& a, const SupportShape& b, glm::vec3& onA, glm::vec3& onB) {
    Corner corners[4];
    float weight[4] = {1.0f, 0.0f, 0.0f, 0.0f};
    int count = 1;
    // From the point of each shape that faces the other's middle, the search ends sooner.
    const glm::vec3 between = middleOf(b) - middleOf(a);
    corners[0] = cornerAlong(a, b, between == glm::vec3(0.0f) ? glm::vec3(1.0f, 0.0f, 0.0f) : between);
    glm::vec3 nearest = corners[0].w;
    float size = glm::length(nearest);
    for (int i = 0; i < MAX_GJK_ITERATIONS; ++i) {
        // Nearer to the origin than the tolerance, the shapes touch. When the next corner brings the search no nearer by more than it, the point found is the nearest.
        const float distance = glm::length(nearest);
        if (distance <= GJK_TOLERANCE * size) return false;
        const Corner next = cornerAlong(a, b, -nearest);
        size = std::max(size, glm::length(next.w));
        if (distance - glm::dot(next.w, nearest) / distance <= GJK_TOLERANCE * size) break;

        Corner keptCorners[4];
        float keptWeight[4];
        std::copy(corners, corners + 4, keptCorners);
        std::copy(weight, weight + 4, keptWeight);
        const int keptCount    = count;
        const glm::vec3 keptAt = nearest;

        corners[count++] = next;
        if (!nearestOnSimplex(corners, count, weight)) return false;
        nearest = glm::vec3(0.0f);
        if (count == 3) {
            nearest = footOn(
                corners[0].w,
                glm::cross(corners[1].w - corners[0].w, corners[2].w - corners[0].w)
            );
        } else {
            for (int k = 0; k < count; ++k) nearest += corners[k].w * weight[k];
        }
        // No nearer than the last: rounding has reached its limit and the last point is the answer. The new one can be much further off, because a corner taken twice can cut the simplex down to a distant edge.
        if (glm::length(nearest) >= distance) {
            std::copy(keptCorners, keptCorners + 4, corners);
            std::copy(keptWeight, keptWeight + 4, weight);
            count   = keptCount;
            nearest = keptAt;
            break;
        }
    }
    // onB from onA and the way between the shapes, which is square to both; a weighted sum for each shape would let that way lean.
    onA = glm::vec3(0.0f);
    for (int k = 0; k < count; ++k) onA += corners[k].a * weight[k];
    onB = onA - nearest;
    return true;
}

} // namespace Vkm::Physics
