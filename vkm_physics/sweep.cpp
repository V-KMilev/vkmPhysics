#include "vkm_physics/sweep.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

#include <glm/glm.hpp>
#include <glm/gtc/constants.hpp>

#include "vkm_log/assert.h"

#include "vkm_physics/detail/part_triangles.h"
#include "vkm_physics/detail/support.h"
#include "vkm_physics/geometry/triangle.h"
#include "vkm_physics/tolerance.h"

namespace Vkm::Physics {

namespace {

// A ray's or a sweep's direction below is of unit length, and a t is the distance along it from its origin.

// Reused so a sweep does not allocate per shape; a sweep runs on one thread.
thread_local std::vector<uint32_t> t_scratchTriangles;

bool rayBox(
    const glm::vec3& origin,
    const glm::vec3& dir,
    const glm::vec3& halfExtents,
    float maxDistance,
    float& tHit,
    glm::vec3& localNormal
) {
    // In the box's own frame, where the caller turns the ray; tHit is 0 from inside.
    float tMin = 0.0f;
    float tMax = maxDistance;
    int   axis = -1;
    float sign = -1.0f;

    for (int i = 0; i < 3; ++i) {
        if (std::abs(dir[i]) < glm::epsilon<float>()) {
            // Parallel: a miss unless the origin lies between the planes, where the axis constrains nothing.
            if (origin[i] < -halfExtents[i]) return false;
            if (origin[i] >  halfExtents[i]) return false;
            continue;
        }

        const float inv = 1.0f / dir[i];
        float enter = (-halfExtents[i] - origin[i]) * inv;
        float exit  = ( halfExtents[i] - origin[i]) * inv;

        // Swapped means the ray runs down this axis, entering by the positive face.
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

    // From inside: the nearest face, as a ball's or a triangle's nearest surface is named; zero where no one face is nearest.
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

    // Origin inside: already touching the caster. Otherwise a miss pointing away, or past the sphere.
    if (c <= 0.0f) {
        tHit = 0.0f;
    } else {
        // How far within the radius the ray passes the center, from its nearest point as a vector: b * b - c, a difference of the distance's squares, loses the digits a small radius is in (Haines et al., Ray Tracing Gems, 7).
        const glm::vec3 nearest = m - dir * b;
        const float disc = radius * radius - glm::dot(nearest, nearest);
        if (b > 0.0f || disc < 0.0f) return false;
        // Outside and closing, it enters ahead of its origin: from on the surface, rounding can put that a hair behind.
        tHit = std::max(0.0f, -b - std::sqrt(disc));
    }

    // The normal is zero at the center, where no direction is outward.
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
    // From an origin no further along the ray than the reach of the sphere about the capsule's middle that holds it (rayCapsule). The infinite cylinder first, then the cap sphere at whichever end the hit ran past; missing the cylinder misses the capsule, as both caps lie within radius of the axis.
    const glm::vec3 axis  = b - a;
    const float axisLenSq = glm::dot(axis, axis);

    // A zero-length segment is a sphere.
    if (axisLenSq <= 0.0f) {
        return rayBall(origin, dir, a, radius, tHit, normal);
    }

    const glm::vec3 m = origin - a;
    const float md    = glm::dot(m, axis);
    const float nd    = glm::dot(dir, axis);
    // The origin and the ray across the axis, from the axis point nearest the origin: measured along it, a long edge's squares lose the digits a ray nearly along it needs.
    const glm::vec3 across    = m - axis * (md / axisLenSq);
    const glm::vec3 dirAcross = dir - axis * (nd / axisLenSq);

    const float A = glm::dot(dirAcross, dirAcross);
    const float B = glm::dot(across, dirAcross);
    const float C = glm::dot(across, across) - radius * radius;

    float t = 0.0f;
    // A is the sine squared of the angle between the ray and the axis: exactly parallel only at zero, as a ray leaning in by less than glm's epsilon still crosses a long capsule's wall.
    if (A <= 0.0f) {
        // Parallel to the axis: only a cap can be met, and only from within the radius.
        if (C > 0.0f) return false;
        t = 0.0f;
    } else {
        // From where the ray passes nearest the axis's line, as rayBall does from the center.
        const float nearestT = -B / A;
        const glm::vec3 nearest = across + dirAcross * nearestT;
        const float disc = radius * radius - glm::dot(nearest, nearest);
        if (disc < 0.0f) return false;
        t = nearestT - std::sqrt(disc / A);

        // The wall is behind the origin: a miss, unless the origin is inside the cylinder (C <= 0), where the caps decide from t = 0, or outside closing on it, where it enters ahead and rounding on the surface put it a hair behind.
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
    // The hit off the axis, kept square to it as a wall's normal is: far along a long axis, the part along it is rounding.
    const glm::vec3 off     = across + dirAcross * t;
    const glm::vec3 offAxis = off - axis * (glm::dot(off, axis) / axisLenSq);
    const float offLenSq    = glm::dot(offAxis, offAxis);

    // Dead on the axis, from inside: no direction is outward.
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
    // Solved from just short of the sphere about the capsule's middle that holds it: the nearest point the solve measures is a difference of vectors as long as the distance, whose rounding grows with it.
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
    // Exact, in the box's own frame: a ray against the box grown by the radius with rounded edges and corners. Where it enters the grown box decides: beyond one face, that face; two, that edge's capsule; three, the nearest of the corner's three edge capsules (Ericson, Real-Time Collision Detection, 5.5.7).
    float t = 0.0f;
    glm::vec3 faceNormal(0.0f);
    if (!rayBox(origin, dir, halfExtents + glm::vec3(radius), maxDistance, t, faceNormal)) {
        return false;
    }

    // Which faces of the original box the entry lies beyond, a bit per axis.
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

    // A corner of the box, a bit per axis set for its positive side.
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
        // The one axis inside its slab is the edge's own direction.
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
    // Exact, a ray at radius zero. A sphere's center stops on the face lifted a radius toward the sweep, or a capsule along an edge (whose ends cover the corners): the nearest of the four. The normal is on the side the sweep came from; zero when the center starts on the triangle. The side the sweep starts on is the side it can meet.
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

    // Already touching: the sweep stops where it starts.
    const glm::vec3 away  = origin - closestPointOnTriangle(origin, a, b, c);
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

    // An edge wins only strictly nearer: where they meet, the face's normal says which way it faces.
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

    t_scratchTriangles.clear();
    // Walked along the sweep, not through the part's box.
    trianglesAlong(part, localOrigin, localDir, limit, radius + CONTACT_TOLERANCE, t_scratchTriangles);

    bool found    = false;
    float nearest = limit;
    for (uint32_t triangle : t_scratchTriangles) {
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
            // A swept sphere is a ray against the capsule grown by its radius.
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
    // A direction not of unit length gives distances in its own lengths, or a miss.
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
