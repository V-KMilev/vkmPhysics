#include "vkm_physics/sweep.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

#include <glm/glm.hpp>

#include "vkm_log/assert.h"

#include "vkm_physics/detail/gjk.h"
#include "vkm_physics/detail/part_triangles.h"
#include "vkm_physics/geometry/triangle.h"
#include "vkm_physics/tolerance.h"

namespace Vkm::Physics {

namespace {

// In the functions below, a direction has unit length, and a t is a distance along it from the origin.

bool rayBox(
    const glm::vec3& origin,
    const glm::vec3& dir,
    const glm::vec3& halfExtents,
    float maxDistance,
    float& tHit,
    glm::vec3& localNormal
) {
    // In the box's own frame. When the ray starts inside, tHit is 0.
    float tMin = 0.0f;
    float tMax = maxDistance;
    int   axis = -1;
    float sign = -1.0f;

    for (int i = 0; i < 3; ++i) {
        // Parallel. Below the least normal float, 1 / dir[i] need not be finite.
        if (std::abs(dir[i]) < std::numeric_limits<float>::min()) {
            if (origin[i] < -halfExtents[i]) return false;
            if (origin[i] >  halfExtents[i]) return false;
            continue;
        }

        const float inv = 1.0f / dir[i];
        float enter = (-halfExtents[i] - origin[i]) * inv;
        float exit  = ( halfExtents[i] - origin[i]) * inv;

        // The ray runs toward the negative end of this axis and enters through the positive face.
        float entrySign = -1.0f;
        if (enter > exit) {
            std::swap(enter, exit);
            entrySign = 1.0f;
        }

        if (enter > tMin) {
            tMin = enter;
            axis = i;
            sign = entrySign;
        }
        tMax = std::min(tMax, exit);
        if (tMin > tMax) return false;
    }

    tHit        = tMin;
    localNormal = glm::vec3(0.0f);

    // The ray starts inside: the normal of the nearest face, or zero where no single one is nearest.
    if (axis < 0) {
        const glm::vec3 depth = halfExtents - glm::abs(origin);
        const float nearest = std::min({depth.x, depth.y, depth.z});
        int faces = 0;
        for (int i = 0; i < 3; ++i) {
            if (depth[i] == nearest) {
                axis = i;
                ++faces;
            }
        }
        if (faces > 1 || origin[axis] == 0.0f) return true;
        sign = origin[axis] > 0.0f ? 1.0f : -1.0f;
    }

    localNormal[axis] = sign;
    return true;
}

bool rayBall(
    const glm::vec3& origin,
    const glm::vec3& dir,
    const glm::vec3& center,
    float radius,
    float& tHit,
    glm::vec3& normal
) {
    const glm::vec3 m = origin - center;
    const float b     = glm::dot(m, dir);
    const float c     = glm::dot(m, m) - radius * radius;

    if (c <= 0.0f) {
        tHit = 0.0f;
    } else {
        // The radius against the ray's nearest point to the center: the usual b * b - c loses the digits of a small radius (Haines et al., Ray Tracing Gems, 7).
        const glm::vec3 nearest = m - dir * b;
        const float disc = radius * radius - glm::dot(nearest, nearest);
        if (b > 0.0f || disc < 0.0f) return false;
        // A ray that starts on the surface may round to a little behind its start.
        tHit = std::max(0.0f, -b - std::sqrt(disc));
    }

    // Zero at the center, where no direction points outward.
    const glm::vec3 out = origin + dir * tHit - center;
    const float outSq      = glm::dot(out, out);
    const float coincident = radius * COINCIDENT_SHARE;
    normal = outSq > coincident * coincident ? out / std::sqrt(outSq) : glm::vec3(0.0f);
    return true;
}

bool rayCapsuleNear(
    const glm::vec3& origin,
    const glm::vec3& dir,
    const glm::vec3& a,
    const glm::vec3& b,
    float radius,
    float& tHit,
    glm::vec3& normal
) {
    // The endless cylinder around the axis first, then the ball at the end the hit ran past. The ray must start no further before the capsule than rayCapsule moves it.
    const glm::vec3 axis  = b - a;
    const float axisLenSq = glm::dot(axis, axis);

    if (axisLenSq <= 0.0f) {
        return rayBall(origin, dir, a, radius, tHit, normal);
    }

    const glm::vec3 m = origin - a;
    const float md    = glm::dot(m, axis);
    const float nd    = glm::dot(dir, axis);
    // The parts across the axis. The start is measured from the nearest point of the axis: along a long one, the squares would lose digits.
    const glm::vec3 across    = m - axis * (md / axisLenSq);
    const glm::vec3 dirAcross = dir - axis * (nd / axisLenSq);

    const float A = glm::dot(dirAcross, dirAcross);
    const float B = glm::dot(across, dirAcross);
    const float C = glm::dot(across, across) - radius * radius;

    float t = 0.0f;
    // The squared sine of the angle between the ray and the axis. Only exactly zero is parallel: a ray that leans in by very little still crosses the wall of a long capsule.
    if (A <= 0.0f) {
        if (C > 0.0f) return false;
        t = 0.0f;
    } else {
        // From the ray's nearest point to the axis, as in rayBall.
        const float nearestT = -B / A;
        const glm::vec3 nearest = across + dirAcross * nearestT;
        const float disc = radius * radius - glm::dot(nearest, nearest);
        if (disc < 0.0f) return false;
        t = nearestT - std::sqrt(disc / A);

        // The wall was crossed behind the start: a miss when the ray leaves from outside the cylinder. Inside, the round ends decide from t = 0.
        if (t < 0.0f) {
            if (C > 0.0f && nearestT <= 0.0f) return false;
            t = 0.0f;
        }
    }

    const float projection = md + t * nd;
    if (projection < 0.0f) {
        return rayBall(origin, dir, a, radius, tHit, normal);
    }
    if (projection > axisLenSq) {
        return rayBall(origin, dir, b, radius, tHit, normal);
    }

    tHit = t;
    // Made square to the axis again: far along a long one, the part along it is only rounding.
    const glm::vec3 off     = across + dirAcross * t;
    const glm::vec3 offAxis = off - axis * (glm::dot(off, axis) / axisLenSq);
    const float offLenSq    = glm::dot(offAxis, offAxis);

    // The ray starts inside and on the axis, where no direction points outward.
    const float coincident = radius * COINCIDENT_SHARE;
    if (offLenSq <= coincident * coincident) {
        normal = glm::vec3(0.0f);
        return true;
    }

    normal = offAxis / std::sqrt(offLenSq);
    return true;
}

bool rayCapsule(
    const glm::vec3& origin,
    const glm::vec3& dir,
    const glm::vec3& a,
    const glm::vec3& b,
    float radius,
    float& tHit,
    glm::vec3& normal
) {
    // Start just before the sphere around the capsule, because the rounding of the solve grows with the distance.
    const glm::vec3 middle = (a + b) * 0.5f;
    const float reach = 0.5f * glm::length(b - a) + radius;
    const float ahead = std::max(0.0f, glm::dot(middle - origin, dir) - reach);
    if (!rayCapsuleNear(origin + dir * ahead, dir, a, b, radius, tHit, normal)) return false;
    tHit += ahead;
    return true;
}

bool sphereBox(
    const glm::vec3& origin,
    const glm::vec3& dir,
    float radius,
    const glm::vec3& halfExtents,
    float maxDistance,
    float& tHit,
    glm::vec3& localNormal
) {
    // A ray against the box grown by the radius, with round edges and corners: where it enters past two faces of the original, the capsule around their edge is tested; past three, those around the corner's three edges (Ericson, Real-Time Collision Detection, 5.5.7).
    float t = 0.0f;
    glm::vec3 faceNormal(0.0f);
    if (!rayBox(origin, dir, halfExtents + glm::vec3(radius), maxDistance, t, faceNormal)) {
        return false;
    }

    // Which faces of the original box the entry lies past, one bit for each axis.
    const glm::vec3 entry = origin + dir * t;
    int below = 0;
    int above = 0;
    for (int i = 0; i < 3; ++i) {
        if (entry[i] < -halfExtents[i]) below |= 1 << i;
        if (entry[i] >  halfExtents[i]) above |= 1 << i;
    }
    const int beyond = below | above;

    if ((beyond & (beyond - 1)) == 0) {
        tHit        = t;
        localNormal = faceNormal;
        return true;
    }

    // A bit set for each axis on whose positive side the corner lies.
    const auto corner = [&](int positive) {
        return glm::vec3(
            (positive & 1) ? halfExtents.x : -halfExtents.x,
            (positive & 2) ? halfExtents.y : -halfExtents.y,
            (positive & 4) ? halfExtents.z : -halfExtents.z
        );
    };

    bool found = false;
    float best = maxDistance;
    const auto tryEdge = [&](int from, int to) {
        float edgeT = 0.0f;
        glm::vec3 edgeNormal(0.0f);
        if (!rayCapsule(origin, dir, corner(from), corner(to), radius, edgeT, edgeNormal)) return;
        if (edgeT > best) return;
        best        = edgeT;
        localNormal = edgeNormal;
        found       = true;
    };

    if (beyond == 7) {
        for (int i = 0; i < 3; ++i) tryEdge(above, above ^ (1 << i));
    } else {
        // The edge along the one axis on which the entry lies between the two faces.
        tryEdge(above, below ^ 7);
    }
    if (found) tHit = best;
    return found;
}

bool sweepTriangle(
    const glm::vec3& a,
    const glm::vec3& b,
    const glm::vec3& c,
    const glm::vec3& origin,
    const glm::vec3& dir,
    float radius,
    float maxDistance,
    float& tHit,
    glm::vec3& normal
) {
    // The nearest of the face lifted by the radius, on the side the sweep starts from, and the capsules around the three edges. The normal is zero when the center starts on the triangle.
    const glm::vec3 face  = glm::cross(b - a, c - a);
    const float faceLenSq = glm::dot(face, face);
    const glm::vec3 unit  = faceLenSq > 0.0f ? face / std::sqrt(faceLenSq) : glm::vec3(0.0f);
    const glm::vec3 front = glm::dot(origin - a, unit) >= 0.0f ? unit : -unit;

    float t = 0.0f;
    if (radius <= 0.0f) {
        if (!rayTriangle(origin, dir, a, b, c, t) || t < 0.0f || t > maxDistance) return false;
        tHit   = t;
        normal = front;
        return true;
    }

    // It touches the triangle where it starts.
    const glm::vec3 from[3] = {a - origin, b - origin, c - origin};
    float weight[3];
    triangleWeights(from[0], from[1], from[2], weight);
    const glm::vec3 away  = -(from[0] * weight[0] + from[1] * weight[1] + from[2] * weight[2]);
    const float awayLenSq = glm::dot(away, away);
    if (awayLenSq <= radius * radius) {
        const float coincident = radius * COINCIDENT_SHARE;
        tHit   = 0.0f;
        normal = awayLenSq > coincident * coincident ? away / std::sqrt(awayLenSq) : glm::vec3(0.0f);
        return true;
    }

    bool found = false;
    float best = maxDistance;
    const glm::vec3 lift = front * radius;
    if (rayTriangle(origin, dir, a + lift, b + lift, c + lift, t) && t >= 0.0f && t <= best) {
        best   = t;
        normal = front;
        found  = true;
    }

    // Where the face and an edge are met at once, the face's normal counts.
    const glm::vec3 corners[3] = {a, b, c};
    for (int i = 0; i < 3; ++i) {
        glm::vec3 edgeNormal(0.0f);
        if (!rayCapsule(origin, dir, corners[i], corners[(i + 1) % 3], radius, t, edgeNormal)) {
            continue;
        }
        if (t > best || (found && t == best)) continue;
        best   = t;
        normal = edgeNormal;
        found  = true;
    }
    if (found) tHit = best;
    return found;
}

constexpr size_t RAY_TRIANGLES = 32;  ///< How many triangles a cast makes room for before it looks. A ray seldom passes near more, and a list that grows costs time

bool nearestTriangle(
    const Part& part,
    const glm::vec3& center,
    const glm::mat3& basis,
    const glm::vec3& origin,
    const glm::vec3& dir,
    float radius,
    float limit,
    float& t,
    glm::vec3& normal
) {
    // Into the part's frame.
    const glm::mat3 toLocal     = glm::transpose(basis);
    const glm::vec3 localOrigin = toLocal * (origin - center);
    const glm::vec3 localDir    = toLocal * dir;

    std::vector<uint32_t> triangles;
    triangles.reserve(RAY_TRIANGLES);
    trianglesAlong(part, localOrigin, localDir, limit, radius + CONTACT_TOLERANCE, triangles);

    bool found    = false;
    float nearest = limit;
    for (uint32_t triangle : triangles) {
        glm::vec3 face[3];
        corners(part, triangle, face);
        for (glm::vec3& corner : face) corner = center + basis * corner;

        float hitT = 0.0f;
        glm::vec3 hitNormal(0.0f);
        const bool met = sweepTriangle(
            face[0],
            face[1],
            face[2],
            origin,
            dir,
            radius,
            nearest,
            hitT,
            hitNormal
        );
        if (!met) continue;
        if (found && hitT >= nearest) continue;
        nearest = hitT;
        t       = hitT;
        normal  = hitNormal;
        found   = true;
    }
    return found;
}

bool castAt(
    const Part& part,
    const glm::vec3& center,
    const glm::mat3& basis,
    const glm::vec3& origin,
    const glm::vec3& dir,
    float radius,
    float limit,
    float& t,
    glm::vec3& normal
) {
    switch (part.shape) {
        case Shape::Box: {
            const glm::mat3 toLocal     = glm::transpose(basis);
            const glm::vec3 localOrigin = toLocal * (origin - center);
            const glm::vec3 localDir    = toLocal * dir;
            glm::vec3 localNormal(0.0f);

            const bool hit = radius > 0.0f
                ? sphereBox(localOrigin, localDir, radius, part.halfExtents, limit, t, localNormal)
                : rayBox(localOrigin, localDir, part.halfExtents, limit, t, localNormal);
            if (!hit) return false;
            normal = basis * localNormal;
            return true;
        }

        case Shape::Capsule: {
            // A ray against the capsule grown by the sphere's radius.
            const glm::vec3 up = basis[1] * part.halfHeight;
            const float reach  = part.radius + radius;
            const bool hit     = rayCapsule(origin, dir, center - up, center + up, reach, t, normal);
            return hit && t <= limit;
        }

        case Shape::Triangles:
        case Shape::HeightGrid:
            return nearestTriangle(part, center, basis, origin, dir, radius, limit, t, normal);
    }
    return false;
}

} // namespace

bool sweepPart(const Part& part, const Pose& body, const Cast& cast, Hit& hit) {
    VKM_ASSERT(
        std::fabs(glm::dot(cast.dir, cast.dir) - 1.0f) <= UNIT_SLACK && cast.radius >= 0.0f
            && cast.limit >= 0.0f,
        "a cast is a unit direction, a radius and a limit of zero or more"
    );
    const glm::vec3 center = body.position + body.basis * part.center;
    Hit met;
    if (!castAt(
        part,
        center,
        body.basis,
        cast.origin,
        cast.dir,
        cast.radius,
        cast.limit,
        met.t,
        met.normal
    )) return false;
    hit = met;
    return true;
}

} // namespace Vkm::Physics
