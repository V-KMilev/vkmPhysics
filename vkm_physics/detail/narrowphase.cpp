#include "vkm_physics/detail/narrowphase.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <utility>

#include <glm/glm.hpp>

#include "vkm_log/assert.h"

#include "vkm_physics/detail/gjk.h"
#include "vkm_physics/detail/perpendicular.h"
#include "vkm_physics/detail/solver.h"
#include "vkm_physics/detail/support.h"
#include "vkm_physics/tolerance.h"

namespace Vkm::Physics {

namespace {

constexpr float PARALLEL_SINE_SQ = std::numeric_limits<float>::epsilon();  ///< Two directions count as parallel below this squared sine of the angle between them. Below it the rounding of their cross product turns it by more than the sine itself
constexpr float ALONG_SINE_SQ    = 0.5f;    ///< A capsule runs along another one, or along a box's edge, up to this squared sine of the angle between them, 45 degrees. It then touches at both ends of the stretch the two share

float projectRadius(const BoxShape& box, const glm::vec3& axis) {
    return box.halfExtents.x * std::fabs(glm::dot(box.axes[0], axis))
        + box.halfExtents.y * std::fabs(glm::dot(box.axes[1], axis))
        + box.halfExtents.z * std::fabs(glm::dot(box.axes[2], axis));
}

float overlapOnAxis(const BoxShape& a, const BoxShape& b, const glm::vec3& axis, const glm::vec3& toCenter) {
    return projectRadius(a, axis) + projectRadius(b, axis) - std::fabs(glm::dot(toCenter, axis));
}

// The least overlap of a box and another convex shape over the axes that can part them, and which kind of axis that is.
struct LeastOverlap {
    float     overlap     = std::numeric_limits<float>::max();
    int       caseIndex   = -1;  ///< 0 to 2 is a face of the box, 3 to 5 a face of the other, and 6 + 3i + j the box's edge i with the other's edge j
    glm::vec3 axis{0.0f};        ///< From the box to the other
    float     faceOverlap = std::numeric_limits<float>::max();  ///< The least over the faces alone
    int       faceCase    = -1;
    glm::vec3 faceAxis{0.0f};
};

// The separating axis test of a box against a shape with @p faceCount face normals and three edge directions, all unit vectors. It tries the box's faces, the shape's faces, and the squares to an edge of each. @p overlapOn turns an axis to point from the box to the shape and returns how far the two overlap along it. Returns false when an axis parts them by more than @p margin, or when they only graze each other at an edge (docs/how-it-works.md, "Two shapes").
template <typename OverlapOn>
bool leastOverlap(
    const BoxShape& box,
    const glm::vec3* faces,
    int faceCount,
    const glm::vec3* edges,
    const OverlapOn& overlapOn,
    LeastOverlap& least,
    float margin
) {
    float faceOverlaps[6];
    const auto tryAxis = [&](glm::vec3 axis, int caseIndex) {
        const float len2 = glm::dot(axis, axis);
        // Parallel edges give no axis.
        if (len2 < PARALLEL_SINE_SQ) return true;
        axis /= std::sqrt(len2);
        const float overlap = overlapOn(axis);
        if (overlap < -margin) return false;
        if (caseIndex < 6) faceOverlaps[caseIndex] = overlap;
        if (overlap < least.overlap) {
            least.overlap   = overlap;
            least.caseIndex = caseIndex;
            least.axis      = axis;
        }
        return true;
    };
    for (int i = 0; i < 3; ++i) if (!tryAxis(box.axes[i], i)) return false;
    for (int i = 0; i < faceCount; ++i) if (!tryAxis(faces[i], 3 + i)) return false;
    least.faceOverlap = least.overlap;
    least.faceCase    = least.caseIndex;
    least.faceAxis    = least.axis;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            if (!tryAxis(glm::cross(box.axes[i], edges[j]), 6 + i * 3 + j)) return false;

    if (least.overlap > DEEPEST_SINK) return true;
    // They graze when they are as shallow along a face's axis that is nearer to square to the least one than to parallel.
    const auto grazes = [&](const glm::vec3& face, float overlap) {
        const float cosine = glm::dot(face, least.axis);
        return overlap <= DEEPEST_SINK && cosine * cosine < 1.0f - cosine * cosine;
    };
    for (int i = 0; i < 3; ++i) if (grazes(box.axes[i], faceOverlaps[i])) return false;
    for (int i = 0; i < faceCount; ++i) if (grazes(faces[i], faceOverlaps[3 + i])) return false;
    return true;
}

// The contacts along the axis that @p least chose, from @p face(caseIndex, axis) or @p edges(). A box that lies flat on a face sinks into it evenly, by at most DEEPEST_SINK. Edges that win by less say nothing, because taking them would leave the box a single point to rock on. When the face leaves no contact point, the edges are used after all.
template <typename Face, typename Edges>
int contactAlongLeast(const LeastOverlap& least, const Face& face, const Edges& edges) {
    if (least.caseIndex < 6) return face(least.caseIndex, least.axis);
    if (least.faceCase >= 0 && least.overlap >= least.faceOverlap - DEEPEST_SINK) {
        const int count = face(least.faceCase, least.faceAxis);
        if (count > 0) return count;
    }
    return edges();
}

std::array<glm::vec3, 4> faceVertices(const BoxShape& box, int axis, float sign) {
    const int a = (axis + 1) % 3;
    const int b = (axis + 2) % 3;
    const glm::vec3 center = box.center + box.axes[axis] * (box.halfExtents[axis] * sign);
    const glm::vec3 ua     = box.axes[a] * box.halfExtents[a];
    const glm::vec3 ub     = box.axes[b] * box.halfExtents[b];
    return {center + ua + ub, center + ua - ub, center - ua - ub, center - ua + ub};
}

constexpr int MAX_CLIP_VERTS = 8;  ///< A face has four corners, and each of the four planes that cut it adds at most one

struct ClipPoly {
    glm::vec3 v[MAX_CLIP_VERTS];
    int       n = 0;
    void push(const glm::vec3& p) {
        VKM_ASSERT(n < MAX_CLIP_VERTS, "a face clipped by four planes has at most eight corners");
        v[n++] = p;
    }
};

void clipToPlane(ClipPoly& poly, const glm::vec3& planePoint, const glm::vec3& planeNormal) {
    // Sutherland and Hodgman's method. It keeps what lies behind the plane.
    ClipPoly result;
    for (int i = 0; i < poly.n; ++i) {
        const glm::vec3& cur = poly.v[i];
        const glm::vec3& nxt = poly.v[(i + 1) % poly.n];
        const float dc = glm::dot(cur - planePoint, planeNormal);
        const float dn = glm::dot(nxt - planePoint, planeNormal);
        if (dc <= 0.0f) result.push(cur);

        // Only where an edge really crosses the plane. A corner exactly on it is kept as it is, as all four are when two boxes lie squarely on each other.
        if ((dc < 0.0f && dn > 0.0f) || (dc > 0.0f && dn < 0.0f)) {
            const float t = dc / (dc - dn);
            result.push(cur + t * (nxt - cur));
        }
    }
    poly = result;
}

// The first of n values that lies within CONTACT_TOLERANCE of the largest. Between two that are almost equal their order decides and not rounding, so a resting body keeps its contact points from step to step.
template <typename Value>
int firstMost(int n, const Value& value) {
    float most = value(0);
    for (int i = 1; i < n; ++i) most = std::max(most, value(i));
    int first = 0;
    while (value(first) < most - CONTACT_TOLERANCE) ++first;
    return first;
}

int reduceToManifold(const glm::vec3* pts, const float* depth, int n, const glm::vec3& normal, int* keep) {
    // Keep the deepest point, the one furthest from it, and the furthest on each side of the line between them. Where some are the same, the remaining points fill up in order, so that min(n, 4) are kept and none twice.
    int k = 0;
    const auto add = [&](int idx) {
        for (int j = 0; j < k; ++j) {
            if (keep[j] == idx) return;
        }
        if (k < MAX_CONTACTS_PER_MANIFOLD) keep[k++] = idx;
    };

    if (n > MAX_CONTACTS_PER_MANIFOLD) {
        const int deepest  = firstMost(n, [&](int i) { return depth[i]; });
        const int furthest = firstMost(n, [&](int i) { return glm::length(pts[i] - pts[deepest]); });
        const glm::vec3 spine = pts[furthest] - pts[deepest];
        const float apart = glm::length(spine);
        add(deepest);
        add(furthest);
        if (apart > 0.0f) {
            const glm::vec3 aside = glm::cross(normal, spine / apart);
            for (const float side : {1.0f, -1.0f}) {
                const int most = firstMost(n, [&](int i) { return side * glm::dot(aside, pts[i] - pts[deepest]); });
                if (side * glm::dot(aside, pts[most] - pts[deepest]) > 0.0f) add(most);
            }
        }
    }
    for (int i = 0; i < n && k < MAX_CONTACTS_PER_MANIFOLD; ++i) add(i);
    return k;
}

glm::vec3 closestOnSegment(const glm::vec3& p, const glm::vec3& q, const glm::vec3& point) {
    const glm::vec3 d    = q - p;
    const float lengthSq = glm::dot(d, d);
    if (lengthSq <= 0.0f) return p;
    return p + d * glm::clamp(glm::dot(point - p, d) / lengthSq, 0.0f, 1.0f);
}

// The nearest points of two segments (Ericson, Real-Time Collision Detection, 5.1.9), each of any length. In double, because for nearly parallel ones they come from a ratio of two small differences.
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
            // denom is a * e * sin^2 of the angle between the segments. Below the bound they count as parallel and any s will do: either way the point is off by less than CONTACT_TOLERANCE for segments as long as the world.
            const double denom = a * e - b * b;
            if (denom > std::numeric_limits<double>::epsilon() * a * e) {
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

    // Along the two axes that are not the edge's, the normal picks the corner.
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

int faceContact(
    const BoxShape& a,
    const BoxShape& b,
    int caseIndex,
    const glm::vec3& axis,
    Contact* out,
    float margin
) {
    const bool refIsA = caseIndex < 3;
    const BoxShape& ref = refIsA ? a : b;
    const BoxShape& inc = refIsA ? b : a;
    const int refAxis = refIsA ? caseIndex : caseIndex - 3;
    const glm::vec3 refNormal = refIsA ? axis : -axis;  // points out of ref, toward inc
    const float refSign = glm::dot(ref.axes[refAxis], refNormal) >= 0.0f ? 1.0f : -1.0f;

    // The face of inc whose normal points most directly against refNormal.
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
        if (dist > margin) continue;  // further above the reference face than the margin
        pts[n]   = v;
        depth[n] = -dist;
        ++n;
    }

    // A side plane that cuts just inside a corner leaves two points in its place. The one that is not a corner of the outline is dropped: as one of the four contacts it would let a stack of crates lean.
    for (int i = 0; i < n && n > 3;) {
        const glm::vec3& prev = pts[(i + n - 1) % n];
        const glm::vec3 side  = pts[(i + 1) % n] - prev;
        const float lengthSq  = glm::dot(side, side);
        const float along     = lengthSq > 0.0f ? glm::clamp(glm::dot(pts[i] - prev, side) / lengthSq, 0.0f, 1.0f) : 0.0f;
        if (glm::length(pts[i] - (prev + side * along)) > CONTACT_TOLERANCE) {
            ++i;
            continue;
        }
        for (int j = i + 1; j < n; ++j) {
            pts[j - 1]   = pts[j];
            depth[j - 1] = depth[j];
        }
        --n;
        i = 0;
    }

    int       keep[MAX_CONTACTS_PER_MANIFOLD];
    const int count = reduceToManifold(pts, depth, n, refNormal, keep);
    for (int i = 0; i < count; ++i) {
        out[i].point       = pts[keep[i]] + refNormal * (depth[keep[i]] * 0.5f);
        out[i].normal      = axis;  // from A to B
        out[i].penetration = depth[keep[i]];
    }
    return count;
}

glm::vec3 closestOnSegmentToBox(const glm::vec3& pa, const glm::vec3& pb, const glm::vec3& h) {
    // Exact: between the places where the segment crosses the box's planes, at most six, the squared distance is a parabola.
    const glm::vec3 dir = pb - pa;

    float cuts[8] = {0.0f, 1.0f};
    int cutCount  = 2;
    for (int i = 0; i < 3; ++i) {
        if (dir[i] == 0.0f) continue;
        for (const float bound : {-h[i], h[i]}) {
            const float t = (bound - pa[i]) / dir[i];
            if (t > 0.0f && t < 1.0f && cutCount < 8) cuts[cutCount++] = t;
        }
    }
    // By hand: with std::sort, compilers warn about a bound they cannot prove.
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
        if (t1 <= t0) continue;

        // Which planes the segment is outside of does not change within a stretch. It is read at the middle, away from the crossings.
        const glm::vec3 middle = pa + dir * ((t0 + t1) * 0.5f);
        float a = 0.0f;
        float b = 0.0f;
        for (int i = 0; i < 3; ++i) {
            float offset = 0.0f;
            if (middle[i] >  h[i]) offset =  h[i];
            else if (middle[i] < -h[i]) offset = -h[i];
            else continue;  // between this pair of planes
            const float k = pa[i] - offset;
            a += dir[i] * dir[i];
            b += 2.0f * dir[i] * k;
        }

        // The lowest point of the parabola within its stretch. The distance is measured again from that point, because the parabola's own terms lose millimeters on a long segment. A stretch inside the box is taken at its middle, as rounding can put its ends on either side of the surface.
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

// Whether a face square to @p axis holds a capsule along @p dir with a contact of normal @p normal. Where a capsule square to the end of the face tilts over it, the normal is square to the capsule and turned from the axis by the tilt alone. At a slant it leans further, and counts as an edge's.
bool isOutOfFace(const glm::vec3& normal, const glm::vec3& axis, const glm::vec3& dir) {
    const auto isAlong = [&](const glm::vec3& way) {
        const glm::vec3 off = glm::cross(normal, way);
        return glm::dot(off, off) < PARALLEL_SINE_SQ * glm::dot(way, way);
    };
    return isAlong(axis) || isAlong(axis * glm::dot(dir, dir) - dir * glm::dot(dir, axis));
}

// The contacts between a capsule and the face of the box that faces it: both ends of the stretch where the segment runs over the face, the corners of the face that reach into the capsule from the side when the face itself does not hold it, and the nearest point when it is deeper than all of them. When the segment runs inside the box (deep), only the ends of the stretch count, and only when the pair is pushed out through a face. pa, pb, normal and nearest are in the box's frame, normal from the capsule to the box; the contacts are written in world space.
int capsuleFaceContact(
    const BoxShape& box,
    const glm::vec3& pa,
    const glm::vec3& pb,
    const glm::vec3& normal,
    float radius,
    bool deep,
    const glm::vec3& nearest,
    float nearestDepth,
    Contact* out,
    float margin
) {
    int face = 0;
    for (int i = 1; i < 3; ++i) {
        if (std::fabs(normal[i]) > std::fabs(normal[face])) face = i;
    }
    const glm::vec3 dir = pb - pa;
    if (dir == glm::vec3(0.0f) || (deep && std::fabs(normal[face]) != 1.0f)) return 0;

    const glm::vec3& h  = box.halfExtents;
    const float outward = normal[face] < 0.0f ? 1.0f : -1.0f;
    // The two ends of the stretch, the four corners of the face and the nearest point.
    constexpr int CANDIDATES = 2 + 4 + 1;
    glm::vec3 points[CANDIDATES];
    float depths[CANDIDATES];
    int n = 0;
    const auto addReaching = [&](const glm::vec3& onFace, float depth) {
        if (depth <= -margin) return;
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
        if (dir[u] == 0.0f) {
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
    // Not for a capsule that stands on the face.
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
        glm::vec3 axis(0.0f);
        axis[face] = 1.0f;
        const int corners = isOutOfFace(normal, axis, dir) ? 0 : 4;
        const int u       = (face + 1) % 3;
        const int v       = (face + 2) % 3;
        for (int c = 0; c < corners; ++c) {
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

void deepestFeature(const SupportShape& shape, const glm::vec3& direction, ClipPoly& poly) {
    // The part of the shape that faces @p direction: the face of a box, both ends of a capsule pushed out by its radius, else the furthest point.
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
    // Of a segment, the end outside the plane moves to where the segment crosses it; a loop over its two ends would give that point twice.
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

        // The other end is on the plane or past it too: no crossing.
        const glm::vec3& other = poly.v[1 - i];
        const float otherD     = glm::dot(other - planePoint, planeNormal);
        if (otherD >= 0.0f) continue;
        kept.push(poly.v[i] + (other - poly.v[i]) * (d / (d - otherD)));
    }
    poly = kept;
}

// Whether a triangle lies in the plane of a face, to CONTACT_TOLERANCE, and faces the same way.
bool inPlane(const MetTriangle& face, const MetTriangle& triangle) {
    if (glm::dot(face.normal, triangle.normal) <= 0.0f) return false;
    for (const glm::vec3& corner : triangle.corners) {
        if (std::fabs(glm::dot(corner - face.corners[0], face.normal)) > CONTACT_TOLERANCE) return false;
    }
    return true;
}

// How far the shape reaches below the plane through @p point.
float depthBelow(const SupportShape& shape, const glm::vec3& point, const glm::vec3& normal) {
    return glm::dot(point - support(shape, -normal), normal);
}

// Whether a triangle lies behind a face and faces the other way, as the far side of a wall does. A shape that is pushed out of the face has then left the triangle too.
bool onFarSide(const MetTriangle& face, const MetTriangle& triangle) {
    if (glm::dot(face.normal, triangle.normal) >= 0.0f) return false;
    for (const glm::vec3& corner : triangle.corners) {
        if (glm::dot(corner - face.corners[0], face.normal) > CONTACT_TOLERANCE) return false;
    }
    return true;
}

// Takes the triangles out of @p met that the shape reached through a thin wall, and that would draw it on into the wall: the shape's center lies behind such a triangle, and the shape is no deeper in the face on the wall's other side.
void dropFarSides(std::vector<MetTriangle>& met, const SupportShape& shape) {
    const glm::vec3 center = middleOf(shape);
    const auto depthIn     = [&](const MetTriangle& face) { return depthBelow(shape, face.corners[0], face.normal); };
    for (size_t t = 0; t < met.size();) {
        const MetTriangle& triangle = met[t];
        const bool behind = glm::dot(center - triangle.corners[0], triangle.normal) <= 0.0f;
        const bool drawsIn = behind && std::any_of(met.begin(), met.end(), [&](const MetTriangle& face) {
            return onFarSide(face, triangle) && depthIn(face) <= depthIn(triangle);
        });
        if (drawsIn) met.erase(met.begin() + static_cast<std::ptrdiff_t>(t));
        else ++t;
    }
}

// The corners of the outline around points that lie in one plane, in order around the normal. A point that is left out lies inside it or at most CONTACT_TOLERANCE outside.
void outlineOf(const std::vector<glm::vec3>& points, const glm::vec3& normal, std::vector<glm::vec3>& outline) {
    const auto furthestFrom = [&](const glm::vec3& from) {
        glm::vec3 furthest = from;
        float mostSq = 0.0f;
        for (const glm::vec3& point : points) {
            const glm::vec3 delta = point - from;
            if (glm::dot(delta, delta) <= mostSq) continue;
            mostSq   = glm::dot(delta, delta);
            furthest = point;
        }
        return furthest;
    };
    // The point furthest from any point is a corner of the outline, and the one furthest from that corner is another.
    outline.clear();
    outline.push_back(furthestFrom(points.front()));
    const glm::vec3 across = furthestFrom(outline.front());
    if (glm::length(across - outline.front()) <= CONTACT_TOLERANCE) return;
    outline.push_back(across);

    // Push each side out to the point furthest beyond it, until no point is.
    for (size_t side = 0; side < outline.size() && outline.size() < points.size();) {
        const glm::vec3 from   = outline[side];
        const glm::vec3 square = glm::cross(outline[(side + 1) % outline.size()] - from, normal);
        const float span       = glm::length(square);
        // Nothing lies beyond a side that runs along the normal, as under a standing capsule.
        const glm::vec3 beyond = span > CONTACT_TOLERANCE ? square / span : glm::vec3(0.0f);
        float most = 0.0f;
        for (const glm::vec3& point : points) most = std::max(most, glm::dot(point - from, beyond));
        if (most <= CONTACT_TOLERANCE) {
            ++side;
            continue;
        }
        // Where several are equally far out, the outline has an edge parallel to this side. The one furthest along it is its corner.
        glm::vec3 corner = from;
        float furthestSq = 0.0f;
        for (const glm::vec3& point : points) {
            const glm::vec3 delta = point - from;
            if (glm::dot(delta, beyond) < most - CONTACT_TOLERANCE || glm::dot(delta, delta) <= furthestSq) continue;
            furthestSq = glm::dot(delta, delta);
            corner     = point;
        }
        outline.insert(outline.begin() + static_cast<std::ptrdiff_t>(side) + 1, corner);
    }
}

// A point of a shape over the edge between two faces of a mesh touches both, as deep along normals a few degrees apart. Two rows there leave the split of its load open, each pass moves it with a sideways part, and a body on ground that bends at every triangle creeps. So a new contact at the point of the shape of one in @p earlier is kept only where it still lies deeper than DEEPEST_SINK once that one has pushed the point out, the depth by which the narrowphase lets a box's edge lose to a face. Normals point at the shape. Returns how many of the @p count are kept, in order at the front.
int keepUntwinned(Contact* contacts, int count, const ContactManifold* earlier, size_t manifolds) {
    const auto onShape = [](const Contact& contact) { return contact.point - contact.normal * (0.5f * contact.penetration); };
    int kept = 0;
    for (int c = 0; c < count; ++c) {
        const glm::vec3 at = onShape(contacts[c]);
        bool twin = false;
        for (size_t m = 0; m < manifolds && !twin; ++m) {
            for (int e = 0; e < earlier[m].count && !twin; ++e) {
                const Contact& first = earlier[m].contacts[e];
                const glm::vec3 apart = onShape(first) - at;
                twin = glm::dot(apart, apart) < CONTACT_TOLERANCE * CONTACT_TOLERANCE
                    && contacts[c].penetration - first.penetration * glm::dot(first.normal, contacts[c].normal) <= DEEPEST_SINK;
            }
        }
        if (!twin) contacts[kept++] = contacts[c];
    }
    return kept;
}

int contactFace(
    std::vector<MetTriangle>& met,
    const SupportShape& shape,
    TriangleScratch& scratch,
    Contact* out,
    float margin
) {
    // The contacts with the triangles in @p met that lie in the plane of the first, to CONTACT_TOLERANCE. They are taken out of @p met. Those that the shape's side reaches only past their edges also go to scratch.pastEdge.
    const MetTriangle face = met.front();
    const auto depthOf = [&](const glm::vec3& point) { return glm::dot(face.corners[0] - point, face.normal); };

    // The corners of the area the feature covers in the plane's triangles. One that is off the plane is not replaced by another point.
    ClipPoly feature;
    deepestFeature(shape, -face.normal, feature);
    scratch.points.clear();
    size_t left = 0;
    for (size_t t = 0; t < met.size(); ++t) {
        // The first triangle gives the plane and always belongs to it: on a very large one, rounding can put its own corners off the plane.
        if (t > 0 && !inPlane(face, met[t])) {
            met[left++] = met[t];
            continue;
        }
        ClipPoly over = feature;
        for (int i = 0; i < 3; ++i) clipFeature(over, met[t].corners[i], met[t].sides[i]);
        bool below = false;
        for (int i = 0; i < over.n; ++i) {
            scratch.points.push_back(over.v[i]);
            below = below || depthOf(over.v[i]) > -margin;
        }
        if (!below) scratch.pastEdge.push_back(met[t]);
    }
    met.resize(left);
    if (scratch.points.empty()) return 0;

    outlineOf(scratch.points, face.normal, scratch.outline);
    scratch.depths.clear();
    size_t touching = 0;
    for (const glm::vec3& corner : scratch.outline) {
        if (depthOf(corner) <= -margin) continue;
        scratch.depths.push_back(depthOf(corner));
        scratch.outline[touching++] = corner;
    }

    int       keep[MAX_CONTACTS_PER_MANIFOLD];
    const int corners = static_cast<int>(scratch.depths.size());
    const int count   = reduceToManifold(scratch.outline.data(), scratch.depths.data(), corners, face.normal, keep);
    for (int i = 0; i < count; ++i) {
        const float depth  = scratch.depths[keep[i]];
        out[i].point       = scratch.outline[keep[i]] + face.normal * (depth * 0.5f);
        out[i].normal      = face.normal;
        out[i].penetration = depth;
    }
    return count;
}

// The feature of a triangle that a point lies on, by the corners it spans: two for an edge, one for a corner, none inside.
struct TriangleFeature {
    int corners[2] = {-1, -1};
};

TriangleFeature edgeFeature(int edge) { return TriangleFeature{{edge, (edge + 1) % 3}}; }

// A triangle cut by planes. Each corner says which feature of the triangle it lies on, and each side which edge of the triangle it runs along, or -1.
struct CutTriangle {
    glm::vec3       v[MAX_CLIP_VERTS];
    TriangleFeature on[MAX_CLIP_VERTS];
    int             along[MAX_CLIP_VERTS];
    int             n = 0;
    void push(const glm::vec3& point, const TriangleFeature& feature, int edge) {
        VKM_ASSERT(n < MAX_CLIP_VERTS, "a triangle cut by four planes has at most seven corners");
        v[n]     = point;
        on[n]    = feature;
        along[n] = edge;
        ++n;
    }
};

void cutToPlane(CutTriangle& cut, const glm::vec3& planePoint, const glm::vec3& planeNormal) {
    // As clipToPlane. A point where a side crosses the plane lies on the edge that side runs along, and the side that follows it runs along the plane.
    CutTriangle result;
    for (int i = 0; i < cut.n; ++i) {
        const int next = (i + 1) % cut.n;
        const float dc = glm::dot(cut.v[i] - planePoint, planeNormal);
        const float dn = glm::dot(cut.v[next] - planePoint, planeNormal);
        if (dc <= 0.0f) result.push(cut.v[i], cut.on[i], dc == 0.0f && dn > 0.0f ? -1 : cut.along[i]);
        if (!((dc < 0.0f && dn > 0.0f) || (dc > 0.0f && dn < 0.0f))) continue;
        const TriangleFeature onSide = cut.along[i] >= 0 ? edgeFeature(cut.along[i]) : TriangleFeature{};
        result.push(cut.v[i] + (dc / (dc - dn)) * (cut.v[next] - cut.v[i]), onSide, dc < 0.0f ? -1 : cut.along[i]);
    }
    cut = result;
}

// Whether @p axis leads out of the mesh at @p feature of @p triangle. It does when it does not lead out of the triangle's back, and no triangle in @p corners that holds the feature's corners has a corner beyond the plane through @p at, square to the axis. Inside a triangle only the normal leads out, and it is never asked here.
bool leadsOut(const glm::vec3* corners, size_t count, const MetTriangle& triangle, const TriangleFeature& feature, const glm::vec3& at, const glm::vec3& axis) {
    if (feature.corners[0] < 0 || glm::dot(axis, triangle.normal) < 0.0f) return false;
    const glm::vec3& first = triangle.corners[feature.corners[0]];
    const glm::vec3* second = feature.corners[1] >= 0 ? &triangle.corners[feature.corners[1]] : nullptr;
    for (size_t t = 0; t < count; ++t) {
        const glm::vec3* held = corners + 3 * t;
        const auto holds = [&](const glm::vec3& corner) { return held[0] == corner || held[1] == corner || held[2] == corner; };
        if (!holds(first) || (second && !holds(*second))) continue;
        for (int c = 0; c < 3; ++c) {
            if (held[c] == first || (second && held[c] == *second)) continue;
            if (glm::dot(axis, held[c] - at) > 0.0f) return false;
        }
    }
    return true;
}

// The contacts of a box that touches @p triangle only past its edges, where the two overlap least; returns how many. The separating axis test runs over the box's faces, the triangle's normal and the squares to an edge of each, and chooses as between two boxes. The triangle's normal gives nothing: the side of the box that faces the triangle lies above it, or the box met the triangle from the side, where the face does not push it.
int boxPastEdge(
    const BoxShape& box,
    const MetTriangle& triangle,
    const glm::vec3* corners,
    size_t count,
    Contact* out,
    float margin
) {
    glm::vec3 edges[3];
    for (int j = 0; j < 3; ++j) edges[j] = glm::normalize(triangle.corners[(j + 1) % 3] - triangle.corners[j]);
    const auto overlapOn = [&](glm::vec3& axis) {
        const float radius = projectRadius(box, axis);
        float low  = std::numeric_limits<float>::max();
        float high = -std::numeric_limits<float>::max();
        for (const glm::vec3& corner : triangle.corners) {
            low  = std::min(low, glm::dot(corner - box.center, axis));
            high = std::max(high, glm::dot(corner - box.center, axis));
        }
        if (high + radius < radius - low) {
            axis = -axis;
            return high + radius;
        }
        return radius - low;
    };
    LeastOverlap least;
    if (!leastOverlap(box, &triangle.normal, 1, edges, overlapOn, least, margin) || least.caseIndex < 0) return 0;

    const auto face = [&](int axis, const glm::vec3& toTriangle) {
        if (axis == 3) return 0;
        // The corners of the triangle inside the face of the box it reaches through, four at most as for a face: a box that lies across a ridge needs a point at each end of it, or it rocks.
        const glm::vec3 normal     = -toTriangle;
        const glm::vec3 faceCenter = box.center + toTriangle * box.halfExtents[axis];
        CutTriangle cut;
        for (int c = 0; c < 3; ++c) cut.push(triangle.corners[c], TriangleFeature{{c, -1}}, c);
        for (const int t : {(axis + 1) % 3, (axis + 2) % 3}) {
            cutToPlane(cut, faceCenter + box.axes[t] * box.halfExtents[t],  box.axes[t]);
            cutToPlane(cut, faceCenter - box.axes[t] * box.halfExtents[t], -box.axes[t]);
        }
        glm::vec3 inside[MAX_CLIP_VERTS];
        float     depths[MAX_CLIP_VERTS];
        int       n = 0;
        for (int i = 0; i < cut.n; ++i) {
            const float depth = glm::dot(cut.v[i] - faceCenter, normal);
            if (depth <= -margin || !leadsOut(corners, count, triangle, cut.on[i], cut.v[i], normal)) continue;
            inside[n]   = cut.v[i];
            depths[n++] = depth;
        }
        int keep[MAX_CONTACTS_PER_MANIFOLD];
        const int kept = reduceToManifold(inside, depths, n, normal, keep);
        for (int k = 0; k < kept; ++k) {
            out[k].point       = inside[keep[k]] - normal * (0.5f * depths[keep[k]]);
            out[k].normal      = normal;
            out[k].penetration = depths[keep[k]];
        }
        return kept;
    };

    // Midway between the box's edge and the triangle's, where they are nearest.
    const auto edge = [&] {
        const int ia = (least.caseIndex - 6) / 3;
        const int jt = (least.caseIndex - 6) % 3;
        glm::vec3 along = box.center;
        for (int k = 0; k < 3; ++k)
            if (k != ia)
                along += box.axes[k] * (glm::dot(box.axes[k], least.axis) > 0.0f ? box.halfExtents[k] : -box.halfExtents[k]);
        glm::vec3 onBox;
        glm::vec3 onTriangle;
        closestSegmentSegment(
            along - box.axes[ia] * box.halfExtents[ia],
            along + box.axes[ia] * box.halfExtents[ia],
            triangle.corners[jt],
            triangle.corners[(jt + 1) % 3],
            onBox,
            onTriangle
        );
        const glm::vec3 normal = -least.axis;
        if (!leadsOut(corners, count, triangle, edgeFeature(jt), onTriangle, normal)) return 0;
        out->point       = (onBox + onTriangle) * 0.5f;
        out->normal      = normal;
        out->penetration = least.overlap;
        return 1;
    };
    return contactAlongLeast(least, face, edge);
}

// The contact of a capsule that touches @p triangle only past its edges, across the edge its segment passes nearest; returns 1, or 0 when there is none.
int capsulePastEdge(
    const CapsuleShape& capsule,
    const MetTriangle& triangle,
    const glm::vec3* corners,
    size_t count,
    Contact* out,
    float margin
) {
    float nearestSq = std::numeric_limits<float>::max();
    int edge = 0;
    glm::vec3 onSegment(0.0f);
    glm::vec3 onEdge(0.0f);
    for (int j = 0; j < 3; ++j) {
        glm::vec3 s;
        glm::vec3 e;
        closestSegmentSegment(capsule.a, capsule.b, triangle.corners[j], triangle.corners[(j + 1) % 3], s, e);
        if (glm::dot(s - e, s - e) >= nearestSq) continue;
        nearestSq = glm::dot(s - e, s - e);
        edge      = j;
        onSegment = s;
        onEdge    = e;
    }
    // A segment that reaches the edge lies below the face, which holds it if anything does.
    const float apart = std::sqrt(nearestSq);
    if (!(apart > 0.0f) || apart >= capsule.radius + margin) return 0;
    const glm::vec3 normal = (onSegment - onEdge) / apart;
    const int next = (edge + 1) % 3;
    const TriangleFeature feature = onEdge == triangle.corners[edge] ? TriangleFeature{{edge, -1}}
        : (onEdge == triangle.corners[next] ? TriangleFeature{{next, -1}} : edgeFeature(edge));
    if (!leadsOut(corners, count, triangle, feature, onEdge, normal)) return 0;
    const float depth = capsule.radius - apart;
    out->point       = onEdge - normal * (0.5f * depth);
    out->normal      = normal;
    out->penetration = depth;
    return 1;
}

} // namespace

int contactBoxes(const BoxShape& a, const BoxShape& b, Contact* out, float margin) {
    // The separating axis test over 15 axes: the three face normals of each box and the nine cross products of their edges. The one with the least overlap decides which kind of contact is built.
    const glm::vec3 toCenter = b.center - a.center;
    LeastOverlap least;
    const auto overlapOn = [&](glm::vec3& axis) {
        if (glm::dot(axis, toCenter) < 0.0f) axis = -axis;
        return overlapOnAxis(a, b, axis, toCenter);
    };
    if (!leastOverlap(a, b.axes, 3, b.axes, overlapOn, least, margin) || least.caseIndex < 0) return 0;
    return contactAlongLeast(
        least,
        [&](int caseIndex, const glm::vec3& axis) { return faceContact(a, b, caseIndex, axis, out, margin); },
        [&] { return edgeEdgeContact(a, b, least.caseIndex, least.axis, least.overlap, out); }
    );
}

int contactCapsuleBox(const CapsuleShape& a, const BoxShape& b, Contact* out, float margin) {
    // In the box's own frame the nearest point of the box is found by clamping.
    const glm::mat3 rot(b.axes[0], b.axes[1], b.axes[2]);
    const glm::mat3 inv = glm::transpose(rot);
    const glm::vec3& h  = b.halfExtents;
    const glm::vec3 pa  = inv * (a.a - b.center);
    const glm::vec3 pb  = inv * (a.b - b.center);

    const glm::vec3 p       = closestOnSegmentToBox(pa, pb, h);
    const glm::vec3 surface = glm::clamp(p, -h, h);
    const glm::vec3 delta   = p - surface;
    const float dist2 = glm::dot(delta, delta);

    glm::vec3 normal(0.0f);   // from the capsule to the box
    glm::vec3 point(0.0f);
    float penetration = 0.0f;
    const float coincident = a.radius * COINCIDENT_SHARE;
    if (dist2 > coincident * coincident) {
        const float dist = std::sqrt(dist2);
        if (dist > a.radius + margin) return 0;
        normal      = -delta / dist;
        point       = surface;
        penetration = a.radius - dist;
    } else {
        // The segment reaches inside the box or touches it. It is pushed out the way that frees all of it soonest: through a face, or across an edge, square to both the edge and the segment.
        int axis    = 0;
        float sign  = 1.0f;
        float depth = std::numeric_limits<float>::max();
        for (int i = 0; i < 3; ++i) {
            const float up   = h[i] - std::min(pa[i], pb[i]);   // out through the face on the positive side of axis i
            const float down = h[i] + std::max(pa[i], pb[i]);   // out through the face on its negative side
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
        // Across each edge direction: seen along that way the segment is a single point, and the box reaches spans to either side of its center. A segment parallel to the edge is left to the faces.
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
            // On the edge the segment leaves across, at the point nearest to the segment.
            glm::vec3 corner = glm::sign(leave) * h;
            corner[edge] = 0.0f;
            glm::vec3 along(0.0f);
            along[edge] = h[edge];
            glm::vec3 onSegment;
            closestSegmentSegment(pa, pb, corner - along, corner + along, onSegment, point);
            normal = -leave;
        } else {
            // On the face the segment leaves through, below the end that leaves last.
            const bool aDeeper = sign > 0.0f ? pa[axis] <= pb[axis] : pa[axis] >= pb[axis];
            normal[axis] = -sign;
            point        = glm::clamp(aDeeper ? pa : pb, -h, h);
            point[axis]  = sign * h[axis];
        }
        penetration = a.radius + depth;
    }

    // One point alone is not used unless the segment lies inside the box: the nearest point holds the capsule better.
    const bool deep  = dist2 <= coincident * coincident;
    const int onFace = capsuleFaceContact(b, pa, pb, normal, a.radius, deep, point, penetration, out, margin);
    if (onFace >= 2 || (deep && onFace > 0)) return onFace;

    // Halfway between the box's surface and the capsule's deepest point, along the normal of the pair. onBox is in the box's frame.
    const auto touch = [&](Contact& contact, const glm::vec3& onBox, float depth) {
        contact.point       = b.center + rot * (onBox + normal * (depth * 0.5f));
        contact.normal      = rot * normal;
        contact.penetration = depth;
    };

    // A capsule along an edge (ALONG_SINE_SQ) gets a point at each end of the stretch they share when both are within reach, and the nearest point when it lies between them. It lies beside an edge when the nearest point is outside the box on both other axes.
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
                if (apart >= a.radius + margin) break;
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

bool isHeldByFace(const CapsuleShape& a, const BoxShape& b, const glm::vec3& normal) {
    return std::any_of(std::begin(b.axes), std::end(b.axes), [&](const glm::vec3& axis) {
        return isOutOfFace(normal, axis, a.b - a.a);
    });
}

Meeting meetTriangle(const SupportShape& shape, MetTriangle& triangle, float margin) {
    const glm::vec3* corners = triangle.corners;
    const glm::vec3 e1    = corners[1] - corners[0];
    const glm::vec3 e2    = corners[2] - corners[0];
    const glm::vec3 face  = glm::cross(e1, e2);
    const float faceLenSq = glm::dot(face, face);
    // face's squared length is the product of two squared edge lengths and the squared sine between them. The two shortest edges enclose the widest angle, so the test does not depend on which corner comes first, and only a triangle whose corners lie almost on a line has no face.
    const float e1Sq        = glm::dot(e1, e1);
    const float e2Sq        = glm::dot(e2, e2);
    const float e3Sq        = glm::dot(e2 - e1, e2 - e1);
    const float longest     = std::max(e1Sq, std::max(e2Sq, e3Sq));
    const float twoShortest = longest == e1Sq ? e2Sq * e3Sq : (longest == e2Sq ? e1Sq * e3Sq : e1Sq * e2Sq);
    if (faceLenSq <= PARALLEL_SINE_SQ * twoShortest) return Meeting::Apart;

    // From the center of the shape, where a float keeps the digits of a small gap.
    const bool box           = shape.kind == SupportShape::Kind::Box;
    const glm::vec3 center   = middleOf(shape);
    const glm::vec3 about[3] = {corners[0] - center, corners[1] - center, corners[2] - center};

    // The depth along the normal of the face, and never along a shorter way out, which could change sides as the center moves.
    const glm::vec3 normal = face / std::sqrt(faceLenSq);
    const float reach = depthBelow(shape, corners[0], normal);
    if (reach <= -margin) return Meeting::Apart;

    // A box's own faces as separating axes, and a corner of the triangle inside the box, each spare a search.
    bool reached = false;
    if (box) {
        bool inside[3] = {true, true, true};
        for (int i = 0; i < 3; ++i) {
            const float half = shape.box.halfExtents[i];
            float nearest  = INFINITY;
            float furthest = -INFINITY;
            for (int c = 0; c < 3; ++c) {
                const float along = glm::dot(about[c], shape.box.axes[i]);
                nearest   = std::min(nearest, along);
                furthest  = std::max(furthest, along);
                inside[c] = inside[c] && std::fabs(along) <= half;
            }
            if (nearest > half + margin || furthest < -half - margin) return Meeting::Apart;
        }
        reached = inside[0] || inside[1] || inside[2];
    }

    // The direction out of each edge, in the plane of the triangle.
    triangle.normal = normal;
    for (int i = 0; i < 3; ++i) {
        triangle.sides[i] = glm::normalize(glm::cross(corners[(i + 1) % 3] - corners[i], normal));
    }

    // A shape that met the triangle from the side leaves through the edge, and this face does not push it, though the edge may. One that came through the face did not, however deep it is: its center stands over the face in front of it, or its core touches the face from in front (docs/how-it-works.md, "Ground made of triangles").
    bool over     = glm::dot(center - corners[0], normal) > 0.0f;
    bool overEdge = false;
    for (int i = 0; i < 3; ++i) {
        const glm::vec3& side = triangle.sides[i];
        over     = over && glm::dot(center - corners[i], side) <= 0.0f;
        overEdge = overEdge || glm::dot(corners[i] - support(shape, -side), side) < reach;
    }
    const bool fromSide = overEdge && !over;
    if (reached && !fromSide) return Meeting::Face;

    // The distance from the triangle to the box, or to the segment of a round shape, on which GJK converges faster than on its surface. For a shape from the side it is to the skeleton: does its core touch the face from in front (CORE_SIZE, part.h)?
    BoxShape held = shape.box;
    held.center   = glm::vec3(0.0f);
    const glm::vec3& half = shape.box.halfExtents;
    const float least     = box ? std::min({half.x, half.y, half.z}) : shape.capsule.radius;
    if (fromSide) held.halfExtents -= glm::vec3(least);
    const SupportShape polytope = box
        ? supportOf(held)
        : supportOf(CapsuleShape{shape.capsule.a - center, shape.capsule.b - center, 0.0f});
    glm::vec3 onPart(0.0f);
    glm::vec3 onFace(0.0f);
    const bool apart = gjkNearest(polytope, supportOfPoints(about, 3), onPart, onFace);
    const float gap  = glm::length(onPart - onFace);
    if (!fromSide) return !apart || gap < (box ? 0.0f : least) + margin ? Meeting::Face : Meeting::Apart;
    return apart && glm::dot(onPart - about[0], normal) > 0.0f && gap <= CORE_SIZE * least + CONTACT_TOLERANCE ? Meeting::Face : Meeting::PastEdge;
}

bool senseTriangle(const glm::vec3* corners, const SupportShape& shape, Contact& out) {
    // From the center of the shape, where a float keeps the digits of a small gap.
    const bool box           = shape.kind == SupportShape::Kind::Box;
    const glm::vec3 center   = middleOf(shape);
    const glm::vec3 about[3] = {corners[0] - center, corners[1] - center, corners[2] - center};

    BoxShape held = shape.box;
    held.center   = glm::vec3(0.0f);
    const SupportShape polytope = box
        ? supportOf(held)
        : supportOf(CapsuleShape{shape.capsule.a - center, shape.capsule.b - center, 0.0f});
    glm::vec3 onShape(0.0f);
    glm::vec3 onTriangle(0.0f);
    const bool apart = gjkNearest(polytope, supportOfPoints(about, 3), onShape, onTriangle);
    if (apart && glm::length(onShape - onTriangle) > (box ? 0.0f : shape.capsule.radius)) return false;

    float weight[3];
    triangleWeights(about[0], about[1], about[2], weight);
    const glm::vec3 nearest = about[0] * weight[0] + about[1] * weight[1] + about[2] * weight[2];
    const float away        = glm::length(nearest);

    out       = Contact{};
    out.point = center + nearest;
    if (away > CONTACT_TOLERANCE) out.normal = -nearest / away;
    return true;
}

size_t contactTriangles(
    const glm::vec3* corners,
    size_t count,
    const SupportShape& shape,
    TriangleScratch& scratch,
    std::vector<ContactManifold>& manifolds,
    float margin
) {
    scratch.met.clear();
    scratch.pastEdge.clear();
    for (size_t t = 0; t < count; ++t) {
        MetTriangle triangle;
        std::copy_n(corners + 3 * t, 3, triangle.corners);
        const Meeting meeting = meetTriangle(shape, triangle, margin);
        if (meeting == Meeting::Face) scratch.met.push_back(triangle);
        if (meeting == Meeting::PastEdge) scratch.pastEdge.push_back(triangle);
    }
    dropFarSides(scratch.met, shape);

    const size_t first = manifolds.size();
    const auto add = [&](ContactManifold& manifold) {
        manifold.count = keepUntwinned(manifold.contacts, manifold.count, manifolds.data() + first, manifolds.size() - first);
        if (manifold.count > 0) manifolds.push_back(manifold);
    };
    while (!scratch.met.empty()) {
        ContactManifold manifold;
        manifold.count = contactFace(scratch.met, shape, scratch, manifold.contacts, margin);
        add(manifold);
    }
    const size_t onFaces = manifolds.size() - first;
    // After the planes, so that a point a plane holds keeps that contact.
    for (const MetTriangle& triangle : scratch.pastEdge) {
        ContactManifold manifold;
        manifold.count = shape.kind == SupportShape::Kind::Box
            ? boxPastEdge(shape.box, triangle, corners, count, manifold.contacts, margin)
            : capsulePastEdge(shape.capsule, triangle, corners, count, manifold.contacts, margin);
        add(manifold);
    }
    return onFaces;
}

int contactCapsuleCapsule(const CapsuleShape& a, const CapsuleShape& b, Contact* out, float margin) {
    glm::vec3 ca;
    glm::vec3 cb;
    closestSegmentSegment(a.a, a.b, b.a, b.b, ca, cb);

    const glm::vec3 delta = cb - ca;
    const float dist2     = glm::dot(delta, delta);
    const float reach     = a.radius + b.radius;
    if (dist2 > (reach + margin) * (reach + margin)) return 0;

    const glm::vec3 axisA  = a.b - a.a;
    const glm::vec3 axisB  = b.b - b.a;
    const glm::vec3 across = glm::cross(axisA, axisB);
    const float lengthSq   = glm::dot(axisA, axisA);

    const float dist = std::sqrt(dist2);
    glm::vec3 normal;
    if (dist > reach * COINCIDENT_SHARE) {
        normal = delta / dist;
    } else {
        // The two axes touch, so the nearest points give no direction. The way out is square to both, or to the one that has a length, from the middle of A to the middle of B.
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

    // All contacts use the normal of the pair. Deep inside, the way out at one end can point to the side.
    const auto touch = [&](Contact& contact, const glm::vec3& onA, const glm::vec3& onB, float apart) {
        contact.point       = (onA + normal * a.radius + onB - normal * b.radius) * 0.5f;
        contact.normal      = normal;
        contact.penetration = reach - apart;
    };

    // Capsules along each other (ALONG_SINE_SQ) get a point at each end of the stretch they share when both are within reach, and the nearest point when it lies between them.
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
                if (apart >= reach + margin) break;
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
