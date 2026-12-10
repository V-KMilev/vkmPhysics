#include "vkm_physics/detail/narrowphase.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <utility>

#include <glm/glm.hpp>
#include <glm/gtc/constants.hpp>

#include "vkm_log/assert.h"

#include "vkm_physics/detail/gjk.h"
#include "vkm_physics/detail/support.h"
#include "vkm_physics/tolerance.h"

namespace Vkm::Physics {

namespace {

constexpr float PARALLEL_SINE_SQ = 1e-6f;  ///< Squared sine of the angle between two directions below which they count as parallel: a thousandth of a radian.
constexpr float ALONG_SINE_SQ    = 0.5f;    ///< Squared sine of the angle below which a capsule runs along another or along a box's edge rather than across it, forty-five degrees: where it does, each end of where it runs beside it that it reaches touches too, which a fixed small angle would leave to one point for a short body turned a hair past it, rocking end to end

float projectRadius(const BoxShape& box, const glm::vec3& axis) {
    return box.halfExtents.x * std::fabs(glm::dot(box.axes[0], axis))
        + box.halfExtents.y * std::fabs(glm::dot(box.axes[1], axis))
        + box.halfExtents.z * std::fabs(glm::dot(box.axes[2], axis));
}

float overlapOnAxis(const BoxShape& a, const BoxShape& b, const glm::vec3& axis, const glm::vec3& toCenter) {
    return projectRadius(a, axis) + projectRadius(b, axis) - std::fabs(glm::dot(toCenter, axis));
}

std::array<glm::vec3, 4> faceVertices(const BoxShape& box, int axis, float sign) {
    const int a = (axis + 1) % 3;
    const int b = (axis + 2) % 3;
    const glm::vec3 center = box.center + box.axes[axis] * (box.halfExtents[axis] * sign);
    const glm::vec3 ua     = box.axes[a] * box.halfExtents[a];
    const glm::vec3 ub     = box.axes[b] * box.halfExtents[b];
    return {center + ua + ub, center + ua - ub, center - ua - ub, center - ua + ub};
}

constexpr int MAX_CLIP_VERTS = 8;  ///< A convex contact polygon, inline so the narrowphase stays off the heap: a face's four corners clipped by four planes, each adding at most one.

struct ClipPoly {
    glm::vec3 v[MAX_CLIP_VERTS];
    int       n = 0;
    void push(const glm::vec3& p) {
        VKM_ASSERT(n < MAX_CLIP_VERTS, "a face clipped by four planes has at most eight corners");
        v[n++] = p;
    }
};

void clipToPlane(ClipPoly& poly, const glm::vec3& planePoint, const glm::vec3& planeNormal) {
    // Sutherland-Hodgman, kept where dot(v - planePoint, planeNormal) <= 0.
    ClipPoly result;
    for (int i = 0; i < poly.n; ++i) {
        const glm::vec3& cur = poly.v[i];
        const glm::vec3& nxt = poly.v[(i + 1) % poly.n];
        const float dc = glm::dot(cur - planePoint, planeNormal);
        const float dn = glm::dot(nxt - planePoint, planeNormal);
        if (dc <= 0.0f) result.push(cur);

        // Only a strict crossing emits one: a vertex exactly on the plane is already kept, and boxes resting square put all four incident vertices there.
        if ((dc < 0.0f && dn > 0.0f) || (dc > 0.0f && dn < 0.0f)) {
            const float t = dc / (dc - dn);
            result.push(cur + t * (nxt - cur));
        }
    }
    poly = result;
}

int reduceToManifold(const glm::vec3* pts, const float* depth, int n, const glm::vec3& normal, int* keep) {
    // Four consecutive vertices of a clipped octagon (equal boxes at 45 degrees) would put the centroid near a corner, so: the deepest point, the one furthest from it, and the furthest to either side of that line. Degenerate polygons fill the rest in order: always min(n, 4) points, never a repeat.
    int k = 0;
    const auto add = [&](int idx) {
        if (idx < 0) return;
        for (int j = 0; j < k; ++j) {
            if (keep[j] == idx) return;
        }
        if (k < MAX_CONTACTS_PER_MANIFOLD) keep[k++] = idx;
    };

    if (n <= MAX_CONTACTS_PER_MANIFOLD) {
        for (int i = 0; i < n; ++i) add(i);
        return k;
    }

    int deepest = 0;
    for (int i = 1; i < n; ++i) {
        if (depth[i] > depth[deepest]) deepest = i;
    }

    int furthest = -1;
    float bestDistanceSq = -1.0f;
    for (int i = 0; i < n; ++i) {
        const glm::vec3 delta  = pts[i] - pts[deepest];
        const float distanceSq = glm::dot(delta, delta);
        if (distanceSq > bestDistanceSq) {
            bestDistanceSq = distanceSq;
            furthest       = i;
        }
    }

    // Signed area against their line, so the extremes are one to each side.
    const glm::vec3 spine = pts[furthest] - pts[deepest];
    int leftMost  = -1;
    int rightMost = -1;
    float bestLeft  = 0.0f;
    float bestRight = 0.0f;
    for (int i = 0; i < n; ++i) {
        const float area = glm::dot(normal, glm::cross(spine, pts[i] - pts[deepest]));
        if (area > bestLeft) {
            bestLeft  = area;
            leftMost  = i;
        }
        if (area < bestRight) {
            bestRight = area;
            rightMost = i;
        }
    }

    add(deepest);
    add(furthest);
    add(leftMost);
    add(rightMost);
    for (int i = 0; i < n && k < MAX_CONTACTS_PER_MANIFOLD; ++i) add(i);
    return k;
}

glm::vec3 closestOnSegment(const glm::vec3& p, const glm::vec3& q, const glm::vec3& point) {
    const glm::vec3 d    = q - p;
    const float lengthSq = glm::dot(d, d);
    if (lengthSq <= 0.0f) return p;
    return p + d * glm::clamp(glm::dot(point - p, d) / lengthSq, 0.0f, 1.0f);
}

// Ericson's clamped parametric method (Real-Time Collision Detection), point segments included, in double. Near parallel, the nearest points are a ratio of two small differences: a float rounds them anywhere along the pair, and its parallel case, an end of one, can lie off the nearest by the pair's angle times its length, 4 cm on a 40 m log at a thousandth of a radian.
void closestSegmentSegment(
    const glm::vec3& p1,
    const glm::vec3& q1,
    const glm::vec3& p2,
    const glm::vec3& q2,
    glm::vec3& c1,
    glm::vec3& c2
) {
    const glm::dvec3 d1 = glm::dvec3(q1) - glm::dvec3(p1);
    const glm::dvec3 d2 = glm::dvec3(q2) - glm::dvec3(p2);
    const glm::dvec3 r  = glm::dvec3(p1) - glm::dvec3(p2);
    const double a = glm::dot(d1, d1);
    const double e = glm::dot(d2, d2);
    const double f = glm::dot(d2, r);

    double s = 0.0;
    double t = 0.0;
    if (a <= 0.0 && e <= 0.0) {
        c1 = p1;
        c2 = p2;
        return;
    }
    if (a <= 0.0) {
        t = glm::clamp(f / e, 0.0, 1.0);
    } else {
        const double c = glm::dot(d1, r);
        if (e <= 0.0) {
            s = glm::clamp(-c / a, 0.0, 1.0);
        } else {
            const double b = glm::dot(d1, d2);
            // denom is a*e*sin^2(angle). Rounding moves s by about a double's spacing times the gap between the segments' starts over the length and sin^2, which moves the point that gap times a double's spacing over sin; parallel, any s is off the nearest by at most the length times sin. At sin^2 = 2^-52 both are under 6e-5 m for lengths and gaps as long as the world's diagonal, under CONTACT_TOLERANCE.
            const double denom = a * e - b * b;
            if (denom > 0x1p-52 * a * e) {
                s = glm::clamp((b * f - c * e) / denom, 0.0, 1.0);
            }
            t = (b * s + f) / e;
            if (t < 0.0) {
                t = 0.0;
                s = glm::clamp(-c / a, 0.0, 1.0);
            } else if (t > 1.0) {
                t = 1.0;
                s = glm::clamp((b - c) / a, 0.0, 1.0);
            }
        }
    }
    c1 = glm::vec3(glm::dvec3(p1) + d1 * s);
    c2 = glm::vec3(glm::dvec3(p2) + d2 * t);
}

int edgeEdgeContact(
    const BoxShape& a,
    const BoxShape& b,
    int caseIndex,
    const glm::vec3& axis,
    float overlap,
    Contact* out
) {
    const int ia = (caseIndex - 6) / 3;
    const int jb = (caseIndex - 6) % 3;

    // The two non-edge axes pick the extreme corner along the normal; the edge axis spans the edge.
    glm::vec3 pA = a.center;
    for (int k = 0; k < 3; ++k)
        if (k != ia)
            pA += a.axes[k] * (glm::dot(a.axes[k], axis) > 0.0f ? a.halfExtents[k] : -a.halfExtents[k]);
    glm::vec3 pB = b.center;
    for (int k = 0; k < 3; ++k)
        if (k != jb)
            pB += b.axes[k] * (glm::dot(b.axes[k], axis) > 0.0f ? -b.halfExtents[k] : b.halfExtents[k]);

    glm::vec3 c1;
    glm::vec3 c2;
    closestSegmentSegment(
        pA - a.axes[ia] * a.halfExtents[ia],
        pA + a.axes[ia] * a.halfExtents[ia],
        pB - b.axes[jb] * b.halfExtents[jb],
        pB + b.axes[jb] * b.halfExtents[jb],
        c1,
        c2
    );

    out[0].point       = (c1 + c2) * 0.5f;
    out[0].normal      = axis;
    out[0].penetration = overlap;
    return 1;
}

int faceContact(const BoxShape& a, const BoxShape& b, int caseIndex, const glm::vec3& axis, Contact* out) {
    const bool refIsA = caseIndex < 3;
    const BoxShape& ref = refIsA ? a : b;
    const BoxShape& inc = refIsA ? b : a;
    const int refAxis = refIsA ? caseIndex : caseIndex - 3;
    const glm::vec3 refNormal = refIsA ? axis : -axis;  // outward from ref toward inc
    const float refSign = glm::dot(ref.axes[refAxis], refNormal) >= 0.0f ? 1.0f : -1.0f;

    // Incident face: the face of inc whose outward normal most opposes refNormal.
    int incAxis     = 0;
    float maxAbsDot = glm::dot(inc.axes[0], refNormal);
    for (int i = 1; i < 3; ++i) {
        const float d = glm::dot(inc.axes[i], refNormal);
        if (std::fabs(d) > std::fabs(maxAbsDot)) {
            maxAbsDot = d;
            incAxis   = i;
        }
    }
    const float incSign = maxAbsDot > 0.0f ? -1.0f : 1.0f;

    const auto incFace = faceVertices(inc, incAxis, incSign);
    ClipPoly poly;
    for (const glm::vec3& vtx : incFace) poly.push(vtx);

    const glm::vec3 refCenter = ref.center + ref.axes[refAxis] * (ref.halfExtents[refAxis] * refSign);
    const int tangents[2]     = {(refAxis + 1) % 3, (refAxis + 2) % 3};
    for (int t : tangents) {
        clipToPlane(poly, refCenter + ref.axes[t] * ref.halfExtents[t],  ref.axes[t]);
        clipToPlane(poly, refCenter - ref.axes[t] * ref.halfExtents[t], -ref.axes[t]);
    }

    glm::vec3 pts[MAX_CLIP_VERTS];
    float     depth[MAX_CLIP_VERTS];
    int n = 0;
    for (int i = 0; i < poly.n; ++i) {
        const glm::vec3& v = poly.v[i];
        const float dist   = glm::dot(v - refCenter, refNormal);
        if (dist > 0.0f) continue;  // not penetrating the reference face
        pts[n]   = v;
        depth[n] = -dist;
        ++n;
    }

    int       keep[MAX_CONTACTS_PER_MANIFOLD];
    const int count = reduceToManifold(pts, depth, n, refNormal, keep);
    for (int i = 0; i < count; ++i) {
        out[i].point       = pts[keep[i]] + refNormal * (depth[keep[i]] * 0.5f);
        out[i].normal      = axis;  // A -> B regardless of which box is reference
        out[i].penetration = depth[keep[i]];
    }
    return count;
}

glm::vec3 closestOnSegmentToBox(const glm::vec3& pa, const glm::vec3& pb, const glm::vec3& h) {
    // Exact: the squared distance is one parabola per stretch between slab crossings (at most six), each solved in closed form.
    const glm::vec3 dir = pb - pa;

    float cuts[8] = {0.0f, 1.0f};
    int cutCount  = 2;
    for (int i = 0; i < 3; ++i) {
        if (std::fabs(dir[i]) <= glm::epsilon<float>()) continue;
        for (const float bound : {-h[i], h[i]}) {
            const float t = (bound - pa[i]) / dir[i];
            if (t > 0.0f && t < 1.0f && cutCount < 8) cuts[cutCount++] = t;
        }
    }
    // Not std::sort: at most eight values, and the optimizer cannot prove a bound on std::sort's path.
    for (int i = 1; i < cutCount; ++i) {
        const float key = cuts[i];
        int j = i - 1;
        while (j >= 0 && cuts[j] > key) {
            cuts[j + 1] = cuts[j];
            --j;
        }
        cuts[j + 1] = key;
    }

    float bestT     = 0.0f;
    float bestDist2 = std::numeric_limits<float>::max();
    for (int c = 0; c + 1 < cutCount; ++c) {
        const float t0 = cuts[c];
        const float t1 = cuts[c + 1];
        if (t1 - t0 <= glm::epsilon<float>()) continue;

        // Fixed across the stretch, so read once in the middle, away from any boundary.
        const glm::vec3 middle = pa + dir * ((t0 + t1) * 0.5f);
        float a = 0.0f;
        float b = 0.0f;
        for (int i = 0; i < 3; ++i) {
            float offset = 0.0f;
            if (middle[i] >  h[i]) offset =  h[i];
            else if (middle[i] < -h[i]) offset = -h[i];
            else continue;  // inside the slab: contributes nothing
            const float k = pa[i] - offset;
            a += dir[i] * dir[i];
            b += 2.0f * dir[i] * k;
        }

        // The parabola's vertex, held inside the stretch it was derived for, and measured from the point it gives: the parabola's own terms, as long as the segment squared, cancel to millimeters on a long one. A stretch inside the box is taken at its middle: its ends are slab crossings, which a segment reaching from far rounds to either side.
        float t = 0.5f * (t0 + t1);
        if (a > 0.0f) t = glm::clamp(-b / (2.0f * a), t0, t1);
        const glm::vec3 at  = pa + dir * t;
        const glm::vec3 off = at - glm::clamp(at, -h, h);
        const float dist2   = glm::dot(off, off);
        if (dist2 < bestDist2) {
            bestDist2 = dist2;
            bestT     = t;
        }
    }
    return pa + dir * bestT;
}

glm::vec3 perpendicularTo(const glm::vec3& v) {
    // Across the world axis v leans on least, so it never degenerates for a v not zero.
    const glm::vec3 ref = std::fabs(v.x) < std::fabs(v.y) && std::fabs(v.x) < std::fabs(v.z)
        ? glm::vec3(1.0f, 0.0f, 0.0f)
        : (std::fabs(v.y) < std::fabs(v.z) ? glm::vec3(0.0f, 1.0f, 0.0f) : glm::vec3(0.0f, 0.0f, 1.0f));
    return glm::normalize(glm::cross(v, ref));
}

int capsuleFaceContact(
    const BoxShape& box,
    const glm::vec3& pa,
    const glm::vec3& pb,
    const glm::vec3& normal,
    float radius,
    bool deep,
    const glm::vec3& nearest,
    float nearestDepth,
    Contact* out
) {
    // The face that faces the segment, seen along its normal: a point at each end of where the segment runs over it, and each of its corners, that reaches into the capsule, so a capsule lying on a face, or a face lying on a log, rests on both ends rather than rocking from end to end down into the other; and the nearest point too where it lies deeper than them all. A log far wider than the face can hold the whole face while its segment runs over none of it: seen along a face leaning across the log, the segment lies off where the log touches by the log's radius times the lean. Each point's depth is the face point's own in the capsule; a segment inside the box (deep) reads it along the face from the segment, only through a face its push-out names, and the stretch alone. The segment, the pair's normal, capsule to box, and the nearest point are box-local; the contacts are world space and take the pair's normal. Fewer than two leave the caller's single point to stand in, but for one the face keeps where the segment lies inside the box (deep).
    int face = 0;
    for (int i = 1; i < 3; ++i) {
        if (std::fabs(normal[i]) > std::fabs(normal[face])) face = i;
    }
    const glm::vec3 dir = pb - pa;
    if (dir == glm::vec3(0.0f) || (deep && std::fabs(normal[face]) != 1.0f)) return 0;

    const glm::vec3& h  = box.halfExtents;
    const float outward = normal[face] < 0.0f ? 1.0f : -1.0f;
    // The stretch's two ends, the face's four corners, the nearest point.
    constexpr int CANDIDATES = 2 + 4 + 1;
    glm::vec3 points[CANDIDATES];
    float depths[CANDIDATES];
    int n = 0;
    const auto addReaching = [&](const glm::vec3& onFace, float depth) {
        if (depth <= 0.0f) return;
        points[n] = onFace;
        depths[n] = depth;
        ++n;
    };
    const auto depthOf = [&](const glm::vec3& onFace) {
        return radius - glm::length(onFace - closestOnSegment(pa, pb, onFace));
    };

    float t0    = 0.0f;
    float t1    = 1.0f;
    bool inside = true;
    for (int k = 1; k <= 2 && inside; ++k) {
        const int u = (face + k) % 3;
        if (std::fabs(dir[u]) <= glm::epsilon<float>()) {
            inside = std::fabs(pa[u]) <= h[u];
            continue;
        }
        float lo = (-h[u] - pa[u]) / dir[u];
        float hi = ( h[u] - pa[u]) / dir[u];
        if (lo > hi) std::swap(lo, hi);
        t0     = std::max(t0, lo);
        t1     = std::min(t1, hi);
        inside = t0 <= t1;
    }
    // A capsule standing on the face leaves a stretch no longer than CONTACT_TOLERANCE across it, however long.
    glm::vec3 across = dir;
    across[face] = 0.0f;
    if (inside && (t1 - t0) * glm::length(across) > CONTACT_TOLERANCE) {
        for (const float t : {t0, t1}) {
            const glm::vec3 s = pa + dir * t;
            glm::vec3 onFace  = s;
            onFace[face] = outward * h[face];
            addReaching(onFace, deep ? radius - (outward * s[face] - h[face]) : depthOf(onFace));
        }
    }
    if (!deep) {
        const int u = (face + 1) % 3;
        const int v = (face + 2) % 3;
        for (int c = 0; c < 4; ++c) {
            glm::vec3 corner(0.0f);
            corner[face] = outward * h[face];
            corner[u]    = c & 1 ? h[u] : -h[u];
            corner[v]    = c & 2 ? h[v] : -h[v];
            addReaching(corner, depthOf(corner));
        }
        if (n >= 2) {
            const float deepest = *std::max_element(depths, depths + n);
            if (nearestDepth > deepest + CONTACT_TOLERANCE) addReaching(nearest, nearestDepth);
        }
    }

    int keep[MAX_CONTACTS_PER_MANIFOLD];
    const int count = reduceToManifold(points, depths, n, normal, keep);
    const glm::mat3 rot(box.axes[0], box.axes[1], box.axes[2]);
    for (int i = 0; i < count; ++i) {
        out[i].point       = box.center + rot * (points[keep[i]] + normal * (depths[keep[i]] * 0.5f));
        out[i].normal      = rot * normal;
        out[i].penetration = depths[keep[i]];
    }
    return count;
}

constexpr float EDGE_PREFERENCE_REL = 0.98f;   ///< How far an edge-edge axis must beat the best face axis, as a factor: a real edge crossing wins by millimeters, a degenerate cross product shadowing a face normal never does.
constexpr float EDGE_PREFERENCE_ABS = 0.001f;  ///< And in meters.

void deepestFeature(const SupportShape& shape, const glm::vec3& direction, ClipPoly& poly) {
    // The box face nearest direction, a capsule's two ends each reaching its radius along it, else the support point. A support point alone would balance a flat box on one corner, and rock a capsule that falls over from end to end down through a thin floor; the caller drops an end left above the face.
    poly.n = 0;
    switch (shape.kind) {
        case SupportShape::Kind::Box: {
            int axis     = 0;
            float facing = glm::dot(shape.box.axes[0], direction);
            for (int i = 1; i < 3; ++i) {
                const float d = glm::dot(shape.box.axes[i], direction);
                if (std::fabs(d) > std::fabs(facing)) {
                    facing = d;
                    axis   = i;
                }
            }
            for (const glm::vec3& corner : faceVertices(shape.box, axis, facing >= 0.0f ? 1.0f : -1.0f)) {
                poly.push(corner);
            }
            return;
        }

        case SupportShape::Kind::Capsule: {
            const CapsuleShape& capsule = shape.capsule;
            if (capsule.a == capsule.b) break;
            poly.push(capsule.a + direction * capsule.radius);
            poly.push(capsule.b + direction * capsule.radius);
            return;
        }

        case SupportShape::Kind::Points:
            break;
    }
    poly.push(support(shape, direction));
}

void clipFeature(ClipPoly& poly, const glm::vec3& planePoint, const glm::vec3& planeNormal) {
    // A polygon clips as clipToPlane does. A segment's outside end moves to the crossing, since walked as a loop it would emit it twice; a point is kept or dropped.
    if (poly.n > 2) {
        clipToPlane(poly, planePoint, planeNormal);
        return;
    }

    ClipPoly kept;
    for (int i = 0; i < poly.n; ++i) {
        const float d = glm::dot(poly.v[i] - planePoint, planeNormal);
        if (d <= 0.0f) {
            kept.push(poly.v[i]);
            continue;
        }
        if (poly.n < 2) continue;

        // The other end on or past the plane: kept already, or outside too.
        const glm::vec3& other = poly.v[1 - i];
        const float otherD     = glm::dot(other - planePoint, planeNormal);
        if (otherD >= 0.0f) continue;
        kept.push(poly.v[i] + (other - poly.v[i]) * (d / (d - otherD)));
    }
    poly = kept;
}

} // namespace

int contactBoxes(const BoxShape& a, const BoxShape& b, Contact* out) {
    // SAT over 15 axes (3 face normals per box, 9 edge crosses); the least overlap picks the builder.
    const glm::vec3 toCenter = b.center - a.center;

    float bestOverlap = std::numeric_limits<float>::max();
    int bestCase = -1;  // 0..2 face A, 3..5 face B, 6..14 edge-edge
    glm::vec3 bestAxis(0.0f);

    auto tryAxis = [&](glm::vec3 axis, int caseIndex) {
        const float len2 = glm::dot(axis, axis);
        // Parallel edges: no axis.
        if (len2 < PARALLEL_SINE_SQ) return true;
        axis /= std::sqrt(len2);
        const float overlap = overlapOnAxis(a, b, axis, toCenter);
        if (overlap < 0.0f) return false;  // separating axis found
        if (overlap < bestOverlap) {
            bestOverlap = overlap;
            bestCase    = caseIndex;
            bestAxis    = glm::dot(axis, toCenter) < 0.0f ? -axis : axis;  // orient A -> B
        }
        return true;
    };

    for (int i = 0; i < 3; ++i) if (!tryAxis(a.axes[i], i)) return 0;
    for (int i = 0; i < 3; ++i) if (!tryAxis(b.axes[i], 3 + i)) return 0;
    const float faceOverlap = bestOverlap;
    const int faceCase = bestCase;
    const glm::vec3 faceAxis = bestAxis;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            if (!tryAxis(glm::cross(a.axes[i], b.axes[j]), 6 + i * 3 + j)) return 0;

    if (bestCase < 0) return 0;
    if (bestCase < 6) return faceContact(a, b, bestCase, bestAxis, out);

    // An edge only by a clear margin: an edge cross can duplicate a face normal, turning a face manifold into a corner the solver rocks on. A face that keeps no point leaves it to the edge after all.
    if (faceCase >= 0 && bestOverlap >= faceOverlap * EDGE_PREFERENCE_REL - EDGE_PREFERENCE_ABS) {
        const int count = faceContact(a, b, faceCase, faceAxis, out);
        if (count > 0) return count;
    }
    return edgeEdgeContact(a, b, bestCase, bestAxis, bestOverlap, out);
}

int contactCapsuleBox(const CapsuleShape& a, const BoxShape& b, Contact* out) {
    // In the box's frame the closest point is a clamp and face clipping is two intervals. Orthonormal axes, so the inverse is a transpose.
    const glm::mat3 rot(b.axes[0], b.axes[1], b.axes[2]);
    const glm::mat3 inv = glm::transpose(rot);
    const glm::vec3& h  = b.halfExtents;
    const glm::vec3 pa  = inv * (a.a - b.center);
    const glm::vec3 pb  = inv * (a.b - b.center);

    const glm::vec3 p       = closestOnSegmentToBox(pa, pb, h);
    const glm::vec3 surface = glm::clamp(p, -h, h);
    const glm::vec3 delta   = p - surface;
    const float dist2 = glm::dot(delta, delta);

    glm::vec3 normal(0.0f);   // capsule -> box
    glm::vec3 point(0.0f);
    float penetration = 0.0f;
    const float coincident = a.radius * COINCIDENT_SHARE;
    if (dist2 > coincident * coincident) {
        const float dist = std::sqrt(dist2);
        if (dist > a.radius) return 0;
        normal      = -delta / dist;
        point       = surface;
        penetration = a.radius - dist;
    } else {
        // The segment reaches inside the box, or all but touches it: push out the way that frees the whole segment soonest (the minimum translation), not through the face nearest one point, however deep the rest is. That way is a face's, or square to an edge and the segment both: a log crossing under a box's length, turned about it, leaves across the edge, where through a face it would be shoved out along the whole length.
        int axis    = 0;
        float sign  = 1.0f;
        float depth = std::numeric_limits<float>::max();
        for (int i = 0; i < 3; ++i) {
            const float up   = h[i] - std::min(pa[i], pb[i]);   // out through +i
            const float down = h[i] + std::max(pa[i], pb[i]);   // out through -i
            if (up < depth) {
                depth = up;
                axis  = i;
                sign  = 1.0f;
            }
            if (down < depth) {
                depth = down;
                axis  = i;
                sign  = -1.0f;
            }
        }
        // Across each edge the segment lies at one place, which the box spans to either side; along an edge, its faces decide.
        const glm::vec3 dir = pb - pa;
        int edge = -1;
        glm::vec3 leave(0.0f);
        for (int i = 0; i < 3; ++i) {
            glm::vec3 unit(0.0f);
            unit[i] = 1.0f;
            const glm::vec3 square = glm::cross(dir, unit);
            const float squareSq   = glm::dot(square, square);
            if (squareSq <= PARALLEL_SINE_SQ * glm::dot(dir, dir)) continue;
            const glm::vec3 way = square / std::sqrt(squareSq);
            const float spans = glm::dot(h, glm::abs(way));
            const float at    = glm::dot(pa, way);
            if (spans - at < depth) {
                depth = spans - at;
                edge  = i;
                leave = way;
            }
            if (spans + at < depth) {
                depth = spans + at;
                edge  = i;
                leave = -way;
            }
        }
        if (edge >= 0) {
            // Held at the edge on the side it leaves by, where the segment passes nearest it.
            glm::vec3 corner = glm::sign(leave) * h;
            corner[edge] = 0.0f;
            glm::vec3 along(0.0f);
            along[edge] = h[edge];
            glm::vec3 onSegment;
            closestSegmentSegment(pa, pb, corner - along, corner + along, onSegment, point);
            normal = -leave;
        } else {
            // The end that leaves last, held under the face it leaves through.
            const bool aDeeper = sign > 0.0f ? pa[axis] <= pb[axis] : pa[axis] >= pb[axis];
            normal[axis] = -sign;
            point        = glm::clamp(aDeeper ? pa : pb, -h, h);
            point[axis]  = sign * h[axis];
        }
        penetration = a.radius + depth;
    }

    // What of the face reaches into it, and where it comes nearest, the deepest, as along an edge below; one point alone is the nearest point's, but where the segment lies inside the box.
    const bool deep  = dist2 <= coincident * coincident;
    const int onFace = capsuleFaceContact(b, pa, pb, normal, a.radius, deep, point, penetration, out);
    if (onFace >= 2 || (deep && onFace > 0)) return onFace;

    // Midway between the box's surface point and the capsule's deepest, along the pair's normal, box-local.
    const auto touch = [&](Contact& contact, const glm::vec3& onBox, float depth) {
        contact.point       = b.center + rot * (onBox + normal * (depth * 0.5f));
        contact.normal      = rot * normal;
        contact.penetration = depth;
    };

    // Running along an edge (ALONG_SINE_SQ), it touches along a stretch, as two capsules do: a point at each end of where it runs beside the edge, when both are within reach, and the nearest between them, all along the pair's normal, each as deep as it lies. Beside the edge it runs along is its nearest point outside the box across both other axes, wherever along it: turned a hair, that point slips past the edge's end to a corner.
    const glm::vec3 dir = pb - pa;
    const float lengthSq = glm::dot(dir, dir);
    int edge = -1;
    for (int i = 0; i < 3; ++i) {
        const bool along  = lengthSq > 0.0f && lengthSq - dir[i] * dir[i] <= ALONG_SINE_SQ * lengthSq;
        const bool beside = normal[(i + 1) % 3] != 0.0f && normal[(i + 2) % 3] != 0.0f;
        if (along && beside) edge = i;
    }
    if (edge >= 0) {
        const float length  = std::sqrt(lengthSq);
        const float lo      = (-h[edge] - pa[edge]) / dir[edge];
        const float hi      = ( h[edge] - pa[edge]) / dir[edge];
        const float ends[2] = {std::max(0.0f, std::min(lo, hi)), std::min(1.0f, std::max(lo, hi))};
        if ((ends[1] - ends[0]) * length > CONTACT_TOLERANCE) {
            int count = 0;
            for (const float end : ends) {
                const glm::vec3 onSegment = pa + dir * end;
                const glm::vec3 onBox     = glm::clamp(onSegment, -h, h);
                const float apart = glm::length(onBox - onSegment);
                if (apart >= a.radius) break;
                touch(out[count], onBox, a.radius - apart);
                ++count;
            }
            if (count == 2) {
                const float nearest = glm::dot(p - pa, dir) / lengthSq;
                const bool  between = (nearest - ends[0]) * length > CONTACT_TOLERANCE
                    && (ends[1] - nearest) * length > CONTACT_TOLERANCE;
                if (between) touch(out[count++], point, penetration);
                return count;
            }
        }
    }

    out[0].point       = b.center + rot * (point + normal * (penetration * 0.5f));
    out[0].normal      = rot * normal;
    out[0].penetration = penetration;
    return 1;
}

int contactTriangle(const glm::vec3* triangle, const SupportShape& shape, Contact* out) {
    const glm::vec3 e1    = triangle[1] - triangle[0];
    const glm::vec3 e2    = triangle[2] - triangle[0];
    const glm::vec3 face  = glm::cross(e1, e2);
    const float faceLenSq = glm::dot(face, face);
    // |face|^2 is two edges' squared lengths times their corner's squared sine: against the edge lengths it asks about the angle alone, where a bound in meters would leave a two-centimeter triangle no face. The corner between the two shortest edges, the widest, has the largest sine, so a long thin triangle has a face whichever corner comes first, and only three corners all but in a line have none.
    const float e1Sq        = glm::dot(e1, e1);
    const float e2Sq        = glm::dot(e2, e2);
    const float e3Sq        = glm::dot(e2 - e1, e2 - e1);
    const float longest     = std::max(e1Sq, std::max(e2Sq, e3Sq));
    const float twoShortest = longest == e1Sq ? e2Sq * e3Sq : (longest == e2Sq ? e1Sq * e3Sq : e1Sq * e2Sq);
    if (faceLenSq <= PARALLEL_SINE_SQ * twoShortest) return 0;

    // Its center, and the triangle about it, where a float keeps the gap's digits.
    const bool box           = shape.kind == SupportShape::Kind::Box;
    const glm::vec3 center   = box ? shape.box.center : (shape.capsule.a + shape.capsule.b) * 0.5f;
    const glm::vec3 about[3] = {triangle[0] - center, triangle[1] - center, triangle[2] - center};

    // Along the face normal, never the shallowest way out, which flips with the shape's center; first, as a part that does not reach the face's plane needs no search.
    const glm::vec3 normal  = face / std::sqrt(faceLenSq);
    const glm::vec3 deepest = support(shape, -normal);
    const float reach = glm::dot(triangle[0] - deepest, normal);
    if (reach <= 0.0f) return 0;

    // Whether it reaches the triangle at all: the nearest points of the triangle and the part's polytope, a box, or a round part's segment met within its radius, each GJK step nearer than the last, so it ends in a few corners, where a search for overlap alone, or on a round part's surface, can close on a touch by ever shorter steps past its bound.
    BoxShape held = shape.box;
    held.center   = glm::vec3(0.0f);
    const SupportShape polytope = box
        ? supportOf(held)
        : supportOf(CapsuleShape{shape.capsule.a - center, shape.capsule.b - center, 0.0f});
    glm::vec3 onPart(0.0f);
    glm::vec3 onFace(0.0f);
    const bool apart = gjkNearest(polytope, supportOfPoints(about, 3), onPart, onFace);
    if (apart && glm::length(onPart - onFace) >= (box ? 0.0f : shape.capsule.radius)) return 0;

    // Outward from each edge, in-plane; counter-clockwise winding puts the inside on the left.
    glm::vec3 sides[3];
    for (int i = 0; i < 3; ++i) {
        sides[i] = glm::normalize(glm::cross(triangle[(i + 1) % 3] - triangle[i], normal));
    }

    // Met from the side, its way out is through the edge (docs/how-it-works.md, "The narrowphase"); not a shape that came through the face, however deep it reaches: its center over the face in front of it, or its core touching the face from in front, as a fast body's hold leaves one over a crest.
    bool over = glm::dot(center - triangle[0], normal) > 0.0f;
    for (int i = 0; i < 3; ++i) over = over && glm::dot(center - triangle[i], sides[i]) <= 0.0f;
    if (!over) {
        // Its core is its skeleton, the shape less its least half-size every way, grown by CORE_SIZE of that half-size (fast_bodies.cpp): a round part's skeleton is the segment just met, a box's the box less its least half-size.
        float core = CORE_SIZE * (box ? 0.0f : shape.capsule.radius);
        glm::vec3 onSkeleton = onPart;
        glm::vec3 onCore     = onFace;
        bool clear           = apart;
        if (box) {
            BoxShape bones = held;
            const glm::vec3& half = bones.halfExtents;
            const float least = std::min({half.x, half.y, half.z});
            bones.halfExtents = half - glm::vec3(least);
            core              = CORE_SIZE * least;
            clear             = gjkNearest(supportOf(bones), supportOfPoints(about, 3), onSkeleton, onCore);
        }
        over = clear
            && glm::dot(onSkeleton - about[0], normal) > 0.0f
            && glm::length(onSkeleton - onCore) <= core + CONTACT_TOLERANCE;
    }
    for (int i = 0; i < 3 && !over; ++i) {
        const float intrusion = glm::dot(triangle[i] - support(shape, -sides[i]), sides[i]);
        if (intrusion < reach) return 0;
    }

    ClipPoly poly;
    deepestFeature(shape, -normal, poly);
    for (int i = 0; i < 3; ++i) clipFeature(poly, triangle[i], sides[i]);

    glm::vec3 pts[MAX_CLIP_VERTS];
    float     depth[MAX_CLIP_VERTS];
    int n = 0;
    for (int i = 0; i < poly.n; ++i) {
        const float below = glm::dot(triangle[0] - poly.v[i], normal);
        if (below <= 0.0f) continue;   // above the face: not touching it
        pts[n]   = poly.v[i];
        depth[n] = below;
        ++n;
    }

    // Nothing of the feature lies over the triangle: it meets it past an edge.
    if (n == 0) {
        pts[0]   = deepest;
        depth[0] = reach;
        n        = 1;
    }

    int       keep[MAX_CONTACTS_PER_MANIFOLD];
    const int count = reduceToManifold(pts, depth, n, normal, keep);
    for (int i = 0; i < count; ++i) {
        out[i].point       = pts[keep[i]] + normal * (depth[keep[i]] * 0.5f);
        out[i].normal      = normal;
        out[i].penetration = depth[keep[i]];
    }
    return count;
}

int contactCapsuleCapsule(const CapsuleShape& a, const CapsuleShape& b, Contact* out) {
    glm::vec3 ca;
    glm::vec3 cb;
    closestSegmentSegment(a.a, a.b, b.a, b.b, ca, cb);

    const glm::vec3 delta = cb - ca;
    const float dist2     = glm::dot(delta, delta);
    const float reach     = a.radius + b.radius;
    if (dist2 > reach * reach) return 0;

    const glm::vec3 axisA  = a.b - a.a;
    const glm::vec3 axisB  = b.b - b.a;
    const glm::vec3 across = glm::cross(axisA, axisB);
    const float lengthSq   = glm::dot(axisA, axisA);

    const float dist = std::sqrt(dist2);
    glm::vec3 normal;
    if (dist > reach * COINCIDENT_SHARE) {
        normal = delta / dist;
    } else {
        // The axes touch: across both separates them, or, parallel or one a ball's, across the one that has length; along either would shove one through. Turned from A's middle to B's, as this pair's normal points from A to B.
        if (glm::dot(across, across) > PARALLEL_SINE_SQ * lengthSq * glm::dot(axisB, axisB)) {
            normal = glm::normalize(across);
        } else if (lengthSq > 0.0f) {
            normal = perpendicularTo(axisA);
        } else if (glm::dot(axisB, axisB) > 0.0f) {
            normal = perpendicularTo(axisB);
        } else {
            normal = glm::vec3(0.0f, 1.0f, 0.0f);
        }
        if (glm::dot(normal, (b.a + b.b) - (a.a + a.b)) < 0.0f) normal = -normal;
    }

    // Along the pair's normal, as a face's points share its normal: an end's own way out, deep in, can lie off to the side and shove the pair sideways.
    const auto touch = [&](Contact& contact, const glm::vec3& onA, const glm::vec3& onB, float apart) {
        contact.point       = (onA + normal * a.radius + onB - normal * b.radius) * 0.5f;
        contact.normal      = normal;
        contact.penetration = reach - apart;
    };

    // Running along each other (ALONG_SINE_SQ), the pair touches along a stretch: a point at each end of where their lengths overlap, when both are within reach, each as deep as it lies, so one laid on another rests on both rather than rocking from end to end down into it, and where they pass nearest between those ends, which crossing at an angle is the deepest.
    if (lengthSq > 0.0f && glm::dot(across, across) <= ALONG_SINE_SQ * lengthSq * glm::dot(axisB, axisB)) {
        const float length  = std::sqrt(lengthSq);
        const float fromB   = glm::dot(b.a - a.a, axisA) / lengthSq;
        const float toB     = glm::dot(b.b - a.a, axisA) / lengthSq;
        const float ends[2] = {std::max(0.0f, std::min(fromB, toB)), std::min(1.0f, std::max(fromB, toB))};
        if ((ends[1] - ends[0]) * length > CONTACT_TOLERANCE) {
            int count = 0;
            for (const float end : ends) {
                const glm::vec3 onA = a.a + axisA * end;
                const glm::vec3 onB = closestOnSegment(b.a, b.b, onA);
                const float apart   = glm::length(onB - onA);
                if (apart >= reach) break;
                touch(out[count], onA, onB, apart);
                ++count;
            }
            if (count == 2) {
                const float nearest = glm::dot(ca - a.a, axisA) / lengthSq;
                const bool  between = (nearest - ends[0]) * length > CONTACT_TOLERANCE
                    && (ends[1] - nearest) * length > CONTACT_TOLERANCE;
                if (between) touch(out[count++], ca, cb, dist);
                return count;
            }
        }
    }

    touch(out[0], ca, cb, dist);
    return 1;
}

} // namespace Vkm::Physics
