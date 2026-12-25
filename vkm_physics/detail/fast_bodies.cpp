#include "vkm_physics/detail/fast_bodies.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <utility>
#include <vector>

#include <glm/glm.hpp>
#include <glm/gtc/quaternion.hpp>

#include "vkm_physics/detail/body_frame.h"
#include "vkm_physics/detail/gjk.h"
#include "vkm_physics/detail/pairs.h"
#include "vkm_physics/detail/part_triangles.h"
#include "vkm_physics/detail/profile.h"
#include "vkm_physics/detail/shapes.h"
#include "vkm_physics/detail/support.h"
#include "vkm_physics/geometry/bounds.h"
#include "vkm_physics/geometry/rotation.h"
#include "vkm_physics/tolerance.h"

namespace Vkm::Physics {

namespace {

constexpr float ADVANCE_SLACK = 0.5f * CONTACT_TOLERANCE;  ///< How far from its target a gap may be and still count as met, meters. Less than what meetTriangle allows a core that touches a face, or the contacts would let go of a body held there

constexpr float ROOT_SLACK = 0.5f * ADVANCE_SLACK;  ///< How far from its gap a corner may be when the search for it ends, meters. It must be less than ADVANCE_SLACK, or the search may not advance (impactAt)

constexpr int SKELETON_CORNERS = 8;  ///< A flat box and a segment count as many as a box

// A part's skeleton, in its body's frame and measured from the center of mass: the part shrunk by its smallest half-size on every side, which leaves a point, a segment or a flat box.
struct Skeleton {
    glm::vec3 center = {0.0f, 0.0f, 0.0f};
    glm::vec3 half   = {0.0f, 0.0f, 0.0f};
    float     core   = 0.0f;  ///< Radius of the core around the skeleton, meters; zero for a part made of triangles
};

Skeleton skeletonOf(const Part& part, const glm::vec3& massCenter) {
    Skeleton skeleton;
    skeleton.center = part.center - massCenter;
    switch (part.shape) {
        case Shape::Box: {
            const float least = glm::min(
                part.halfExtents.x,
                glm::min(part.halfExtents.y, part.halfExtents.z)
            );
            skeleton.half = part.halfExtents - glm::vec3(least);
            skeleton.core = CORE_SIZE * least;
            break;
        }
        case Shape::Capsule:
            skeleton.half = glm::vec3(0.0f, part.halfHeight, 0.0f);
            skeleton.core = CORE_SIZE * part.radius;
            break;
        case Shape::Triangles:
        case Shape::HeightGrid:
            break;
    }
    return skeleton;
}

// A bit of @p corner is set for each axis on whose positive side it lies.
glm::vec3 cornerOf(const Skeleton& skeleton, int corner) {
    return skeleton.center + glm::vec3(
        corner & 1 ? skeleton.half.x : -skeleton.half.x,
        corner & 2 ? skeleton.half.y : -skeleton.half.y,
        corner & 4 ? skeleton.half.z : -skeleton.half.z
    );
}

// A skeleton and the move it makes. Positions are measured from a point near it, where a float keeps the digits of small distances.
struct Advance {
    Skeleton  skeleton;
    Move      move;
    glm::vec3 about = {0.0f, 0.0f, 0.0f};  ///< The skeleton's center as the move begins, from which positions are measured
    float     spun  = 0.0f;                ///< The furthest the turn alone can carry any point of the skeleton over the whole move, meters
};

Advance advanceOf(const Skeleton& skeleton, const Move& move) {
    const glm::mat3 began = glm::mat3_cast(move.turnedFrom);
    Advance advance;
    advance.skeleton = skeleton;
    advance.move     = move;
    advance.about    = move.from + began * skeleton.center;
    for (int corner = 0; corner < 8; ++corner) {
        const glm::vec3 point = began * cornerOf(skeleton, corner);
        advance.spun = std::max(advance.spun, glm::length(glm::cross(move.turn, point)));
    }
    return advance;
}

// How far a turn carries a point of the skeleton off the straight line between its start and its end: for a distance r from the axis and an angle a, r (1 - cos(a / 2)), less than r a^2 / 8 and at most 2 r.
float bulgeOf(const Advance& advance) {
    const float angle = glm::length(advance.move.turn);
    return angle > 0.0f ? advance.spun / angle * std::min(2.0f, angle * angle * 0.125f) : 0.0f;
}

glm::quat rotationAt(const Move& move, float share) {
    return turned(move.turnedFrom, move.turn, share);
}

// Where the skeleton is after @p share of its move, from the advance's point.
BoxShape skeletonAt(const Advance& advance, float share) {
    const glm::mat3 basis = glm::mat3_cast(rotationAt(advance.move, share));
    BoxShape box;
    const glm::vec3 along = (advance.move.from - advance.about) + advance.move.by * share;
    box.center = along + basis * advance.skeleton.center;
    for (int i = 0; i < 3; ++i) box.axes[i] = basis[i];
    box.halfExtents = advance.skeleton.half;
    return box;
}

// A point that lies at @p onSkeleton after @p share of the move lies here after @p to of it, both from the advance's point.
glm::vec3 carried(const Advance& advance, float share, const glm::vec3& onSkeleton, float to) {
    const glm::vec3 from  = (advance.move.from - advance.about) + advance.move.by * share;
    const glm::vec3 local = glm::conjugate(rotationAt(advance.move, share)) * (onSkeleton - from);
    return (advance.move.from - advance.about) + advance.move.by * to + rotationAt(advance.move, to) * local;
}

constexpr int MAX_CUT_CORNERS = 9;  ///< A triangle's own three, and one more for each of the six planes that cut it

// Cut a convex polygon of @p count corners to the part inside @p box (Sutherland and Hodgman). Returns how many corners are left.
int cutToBox(glm::vec3* polygon, int count, const AABB& box) {
    glm::vec3 kept[MAX_CUT_CORNERS];
    for (int plane = 0; plane < 6 && count > 0; ++plane) {
        const int axis = plane / 2;
        const float sign  = plane % 2 == 0 ? -1.0f : 1.0f;
        const float bound = plane % 2 == 0 ? -box.min[axis] : box.max[axis];
        int n = 0;
        for (int i = 0; i < count; ++i) {
            const glm::vec3& a = polygon[i];
            const glm::vec3& b = polygon[(i + 1) % count];
            const float outA   = sign * a[axis] - bound;
            const float outB   = sign * b[axis] - bound;
            if (outA <= 0.0f) kept[n++] = a;
            const bool crosses = (outA < 0.0f && outB > 0.0f) || (outA > 0.0f && outB < 0.0f);
            if (crosses) kept[n++] = a + (b - a) * (outA / (outA - outB));
        }
        count = n;
        for (int i = 0; i < count; ++i) polygon[i] = kept[i];
    }
    return count;
}

// Cut a segment to the part inside @p box; false when nothing is left.
bool cutToBox(glm::vec3* ends, const AABB& box) {
    const glm::vec3 along = ends[1] - ends[0];
    float low  = 0.0f;
    float high = 1.0f;
    for (int i = 0; i < 3; ++i) {
        if (along[i] == 0.0f) {
            if (ends[0][i] < box.min[i] || ends[0][i] > box.max[i]) return false;
            continue;
        }
        float enter = (box.min[i] - ends[0][i]) / along[i];
        float leave = (box.max[i] - ends[0][i]) / along[i];
        if (enter > leave) std::swap(enter, leave);
        low  = std::max(low, enter);
        high = std::min(high, leave);
        if (low > high) return false;
    }
    const glm::vec3 from = ends[0];
    ends[0] = from + along * low;
    ends[1] = from + along * high;
    return true;
}

// Where a corner of the skeleton is after @p share of the move, from the advance's point.
glm::vec3 cornerAt(const Advance& advance, int corner, float share) {
    const glm::vec3 along = (advance.move.from - advance.about) + advance.move.by * share;
    return along + rotationAt(advance.move, share) * cornerOf(advance.skeleton, corner);
}

// The skeleton's corner that is furthest along @p way after @p share of the move.
int furthestCorner(const Advance& advance, const glm::vec3& way, float share) {
    const glm::mat3 basis = glm::mat3_cast(rotationAt(advance.move, share));
    int corner = 0;
    for (int i = 0; i < 3; ++i) {
        if (glm::dot(basis[i], way) > 0.0f) corner |= 1 << i;
    }
    return corner;
}

// The smallest share of the move, up to @p limit, at which the skeleton comes within @p gap of @p shape, and the nearest points of the two there; false when it never does. @p onSkeleton and @p onShape come in with their nearest points as the move begins. It is Box2D's search for a time of impact (Catto): the skeleton's corner that ends furthest past the plane between the nearest points is followed to where it comes within the gap, and again from there.
bool impactAt(
    const Advance& advance,
    const SupportShape& shape,
    float gap,
    float limit,
    float& share,
    glm::vec3& onSkeleton,
    glm::vec3& onShape
) {
    // No point moves further than travel, each search step closes at least ADVANCE_SLACK - ROOT_SLACK of it, and each halving half of what is left: that bounds both counts. A search that runs out counts as met where it got to.
    const float travel = std::max(glm::length(advance.move.by) + advance.spun, ROOT_SLACK);
    const int steps     = 2 + static_cast<int>(std::ceil(travel / (ADVANCE_SLACK - ROOT_SLACK)));
    const int rootSteps = 2 + 2 * (std::ilogb(travel / ROOT_SLACK) + 1);
    float t1 = 0.0f;
    for (int i = 0; i < steps; ++i) {
        // The last step ended just short of the gap, so an overlap here can only come from rounding.
        glm::vec3 a = onSkeleton;
        glm::vec3 b = onShape;
        if (i > 0 && !gjkNearest(supportOf(skeletonAt(advance, t1)), shape, a, b)) return true;
        share      = t1;
        onSkeleton = a;
        onShape    = b;
        const float apart = glm::length(a - b);
        const glm::vec3 normal = (a - b) / apart;
        if (i > 0 && apart - gap <= ADVANCE_SLACK) return true;

        // How far a corner still is from being the gap away from the plane, negative once it is past that.
        const auto past = [&](int corner, float at) {
            return glm::dot(cornerAt(advance, corner, at) - b, normal) - gap;
        };
        float t2     = limit;
        bool reached = false;
        for (int push = 0; push < SKELETON_CORNERS && !reached; ++push) {
            const int corner = furthestCorner(advance, -normal, t2);
            float s2 = past(corner, t2);
            if (s2 > ROOT_SLACK) {
                if (push == 0) return false;
                reached = true;
                break;
            }
            if (s2 > -ROOT_SLACK) {
                reached = true;
                break;
            }
            float a1 = t1;
            float s1 = past(corner, t1);
            if (s1 <= ROOT_SLACK) return true;
            float a2 = t2;
            for (int root = 0; root < rootSteps; ++root) {
                const float t = root % 2 == 1 ? a1 + s1 * (a2 - a1) / (s1 - s2) : 0.5f * (a1 + a2);
                const float s = past(corner, t);
                if (std::fabs(s) <= ROOT_SLACK) {
                    a2 = t;
                    break;
                }
                if (s > 0.0f) {
                    a1 = t;
                    s1 = s;
                } else {
                    a2 = t;
                    s2 = s;
                }
            }
            t2 = a2;
        }
        // The share can grow no more in a float.
        if (t2 <= t1) return true;
        t1 = t2;
    }
    return true;
}

// Lower @p hold to where the skeleton's core first meets @p shape, whose surface lies @p rounding outside it; true when it did. @p face is a corner and the normal of a triangle, null for a box or a capsule.
bool meetShape(
    const Advance& advance,
    const SupportShape& shape,
    float rounding,
    const glm::vec3* face,
    Hold& hold
) {
    const bool point    = advance.skeleton.half == glm::vec3(0.0f);
    const bool centered = point && advance.skeleton.center == glm::vec3(0.0f);

    // For a skeleton that starts inside the surface or meets it right there. Holding its whole pose would stop a body that its contacts are still turning, so only one point of it is tested, with its core: the part's center, as in Box2D, or a corner that comes in from clear while the rest touches, as the far end of a body that rests on the other.
    const auto alone = [&](const glm::vec3& at) {
        Advance one = advance;
        one.skeleton.center = at;
        one.skeleton.half   = glm::vec3(0.0f);
        return one;
    };
    const auto byCenter = [&]() { return !point && meetShape(alone(advance.skeleton.center), shape, rounding, face, hold); };
    glm::vec3 a(0.0f);
    glm::vec3 b(0.0f);
    if (!gjkNearest(supportOf(skeletonAt(advance, 0.0f)), shape, a, b)) return byCenter();
    const float apart = glm::length(a - b) - rounding;
    if (apart <= 0.0f) return byCenter();
    const float core    = advance.skeleton.core;
    const bool touching = apart <= core + ADVANCE_SLACK;
    // Further away than its center's move and its turn together can close, it meets nothing.
    const float clear = apart - (touching ? CONTACT_TOLERANCE : core);
    if (clear > glm::length(advance.move.by) + advance.spun + ADVANCE_SLACK) return false;

    // Where the core already touches, the corner that goes in furthest may still start clear. It is held by its own core as well, and the earlier hold counts.
    const Advance end = alone(cornerOf(advance.skeleton, furthestCorner(advance, face ? -face[1] : b - a, 1.0f)));
    glm::vec3 onEnd(0.0f);
    glm::vec3 nearEnd(0.0f);
    const bool byEnd = touching && !point && gjkNearest(supportOf(skeletonAt(end, 0.0f)), shape, onEnd, nearEnd)
        && glm::length(onEnd - nearEnd) - rounding > core + ADVANCE_SLACK && meetShape(end, shape, rounding, face, hold);
    const float limit = centered ? hold.share : hold.turnShare;
    float t = 1.0f;
    glm::vec3 onSkeleton = a;
    glm::vec3 onShape    = b;
    if (!touching) {
        // The core's first touch. It counts only when the move would carry the skeleton through the plane of the surface there, from in front; a lighter touch is left to the contacts.
        if (!impactAt(advance, shape, core + rounding, limit, t, onSkeleton, onShape)) return false;
        const glm::vec3 out   = face ? face[1] : onSkeleton - onShape;
        const glm::vec3 plane = face ? face[0] : onShape + glm::normalize(out) * rounding;
        if (face && glm::dot(carried(advance, t, onSkeleton, 0.0f) - plane, out) <= 0.0f) return false;
        const glm::vec3 deepest = cornerAt(advance, furthestCorner(advance, -out, 1.0f), 1.0f);
        if (glm::dot(deepest - plane, out) >= 0.0f) return false;
    } else {
        // The core already touches: hold the body just before its skeleton would pass into the surface.
        if (!impactAt(
            advance,
            shape,
            rounding + CONTACT_TOLERANCE,
            limit,
            t,
            onSkeleton,
            onShape
        )) return byEnd;
        if (face && glm::dot(carried(advance, t, onSkeleton, 0.0f) - face[0], face[1]) <= 0.0f) return byEnd;
    }
    if (t == 0.0f && !centered) return byCenter() || byEnd;
    if (t >= limit) return byEnd;
    hold.share = std::min(hold.share, t);
    if (!centered) hold.turnShare = t;
    return true;
}

} // namespace

bool meetCore(
    const Part& part,
    const glm::vec3& massCenter,
    const Move& move,
    bool deep,
    const Part& barrier,
    const Pose& at,
    Hold& hold,
    std::vector<uint32_t>& triangles
) {
    const Skeleton skeleton = skeletonOf(part, massCenter);
    if (skeleton.core <= 0.0f) return false;
    const Advance advance = advanceOf(skeleton, move);
    if (!deep && glm::length(move.by) + advance.spun <= skeleton.core) return false;

    // Everything the core can reach in its move. Only the part of the barrier inside it is tested, so a float keeps its digits even on a huge surface.
    const float rounding = barrier.shape == Shape::Capsule ? barrier.radius : 0.0f;
    const float bulge    = bulgeOf(advance);
    AABB reach = AABB::empty();
    const glm::mat3 began = glm::mat3_cast(move.turnedFrom);
    const glm::mat3 ended = glm::mat3_cast(rotationAt(move, 1.0f));
    for (int corner = 0; corner < 8; ++corner) {
        reach.expand((move.from - advance.about) + began * cornerOf(skeleton, corner));
        reach.expand((move.from - advance.about) + move.by + ended * cornerOf(skeleton, corner));
    }
    const glm::vec3 grow(bulge + skeleton.core + rounding + CONTACT_TOLERANCE);
    reach = AABB{reach.min - grow, reach.max + grow};

    const glm::vec3 center = (at.position - advance.about) + at.basis * barrier.center;
    switch (barrier.shape) {
        case Shape::Box: {
            // In the box's own frame, where the cut is between two axis-aligned boxes.
            const glm::mat3 toLocal = glm::transpose(at.basis);
            AABB local = AABB::empty();
            for (int corner = 0; corner < 8; ++corner) {
                local.expand(toLocal * (glm::vec3(
                    corner & 1 ? reach.max.x : reach.min.x,
                    corner & 2 ? reach.max.y : reach.min.y,
                    corner & 4 ? reach.max.z : reach.min.z
                ) - center));
            }
            const glm::vec3 low  = glm::max(local.min, -barrier.halfExtents);
            const glm::vec3 high = glm::min(local.max, barrier.halfExtents);
            if (low.x > high.x || low.y > high.y || low.z > high.z) return false;
            BoxShape box;
            box.center = center + at.basis * ((low + high) * 0.5f);
            for (int i = 0; i < 3; ++i) box.axes[i] = at.basis[i];
            box.halfExtents = (high - low) * 0.5f;
            return meetShape(advance, supportOf(box), 0.0f, nullptr, hold);
        }

        case Shape::Capsule: {
            // As its segment with the radius as rounding: GJK converges slowly on a round surface.
            const glm::vec3 up = at.basis[1] * barrier.halfHeight;
            glm::vec3 ends[2]  = {center - up, center + up};
            if (!cutToBox(ends, reach)) return false;
            return meetShape(
                advance,
                supportOf(CapsuleShape{ends[0], ends[1], 0.0f}),
                rounding,
                nullptr,
                hold
            );
        }

        case Shape::Triangles:
        case Shape::HeightGrid: {
            // Along the path of the skeleton's center, in the part's frame, as far around it as the skeleton, its core and its turn can reach.
            const glm::mat3 toLocal = glm::transpose(at.basis);
            const glm::vec3 begins = toLocal * -center;
            const glm::vec3 path   = toLocal * (move.by + ended * skeleton.center - began * skeleton.center);
            const float length = glm::length(path);
            const float around = skeleton.core + glm::length(skeleton.half) + bulge + CONTACT_TOLERANCE;
            triangles.clear();
            trianglesAlong(
                barrier,
                begins,
                length > 0.0f ? path / length : glm::vec3(0.0f, 1.0f, 0.0f),
                length,
                around,
                triangles
            );

            // Skip a triangle that the whole skeleton starts behind, or that lies further in front than the move and the core can reach.
            glm::vec3 starts[8];
            for (int corner = 0; corner < 8; ++corner) starts[corner] = cornerAt(advance, corner, 0.0f);
            const float travel = skeleton.core + glm::length(move.by) + advance.spun + CONTACT_TOLERANCE;
            bool met = false;
            for (const uint32_t triangle : triangles) {
                glm::vec3 points[MAX_CUT_CORNERS];
                corners(barrier, triangle, points);
                for (int i = 0; i < 3; ++i) points[i] = center + at.basis * points[i];
                const glm::vec3 normal  = glm::cross(points[1] - points[0], points[2] - points[0]);
                const glm::vec3 face[2] = {points[0], normal};
                const float size = glm::length(face[1]);
                if (size == 0.0f) continue;
                float nearest  = INFINITY;
                float furthest = -INFINITY;
                for (const glm::vec3& corner : starts) {
                    const float off = glm::dot(corner - face[0], face[1]) / size;
                    nearest  = std::min(nearest, off);
                    furthest = std::max(furthest, off);
                }
                if (furthest <= 0.0f || nearest > travel) continue;
                const int count = cutToBox(points, 3, reach);
                if (count == 0) continue;
                const SupportShape cut = supportOfPoints(points, static_cast<uint32_t>(count));
                met = meetShape(advance, cut, 0.0f, face, hold) || met;
            }
            return met;
        }
    }
    return false;
}

void payRise(glm::vec3& velocity, const glm::vec3& down, float owed) {
    const float along      = glm::dot(velocity, down);
    const glm::vec3 across = velocity - down * along;
    const float vertical   = 0.5f * along * along;
    if (owed <= vertical) {
        velocity = across + down * std::copysign(std::sqrt(along * along - 2.0f * owed), along);
        return;
    }
    const float sideways = 0.5f * glm::dot(across, across);
    const float left     = owed - vertical;
    velocity = left < sideways ? across * std::sqrt(1.0f - left / sideways) : glm::vec3(0.0f);
}

void holdFastBodies(Tick& tick, float dt) {
    VKM_PHYSICS_ZONE("Physics/FastBodies");

    // The furthest that any point of a moving barrier travels in this step, at the corners of its bound.
    float carriedMost = 0.0f;
    for (const uint32_t barrier : tick.barriers) {
        const ColliderProxy& other = tick.proxies[barrier];
        const Body& placed = tick.bodies[other.body];
        const BodyFrame& began = tick.bodyFrames[other.body];
        if (began.position == placed.position && began.rotation == placed.rotation) continue;
        const AABB local     = bodyBounds(tick.parts + other.firstPart, other.partCount);
        const glm::mat3 from = glm::mat3_cast(began.rotation);
        const glm::mat3 to   = glm::mat3_cast(placed.rotation);
        for (int corner = 0; corner < 8; ++corner) {
            const glm::vec3 point(
                corner & 1 ? local.max.x : local.min.x,
                corner & 2 ? local.max.y : local.min.y,
                corner & 4 ? local.max.z : local.min.z
            );
            const glm::vec3 moved = placed.position + to * point - (began.position + from * point);
            carriedMost = std::max(carriedMost, glm::length(moved));
        }
    }

    // The deepest contact of each body with something no contact pushes, as the step began. Where one reaches into a part's core, a load can press the part on in moves shorter than the core's radius.
    std::vector<float>& depth = tick.coreDepth;
    depth.assign(tick.ids.size(), 0.0f);
    for (const ContactManifold& manifold : tick.contacts.manifolds) {
        const bool movesA = tick.solverBodies[manifold.bodyA].invMass > 0.0f;
        const bool movesB = tick.solverBodies[manifold.bodyB].invMass > 0.0f;
        if (movesA == movesB) continue;
        float most = 0.0f;
        for (int c = 0; c < manifold.count; ++c) most = std::max(most, manifold.contacts[c].penetration);
        const uint32_t body = movesA ? manifold.bodyA : manifold.bodyB;
        depth[body] = std::max(depth[body], most);
    }

    const auto moveOf = [&](uint32_t k) {
        const BodyFrame& frame = tick.bodyFrames[k];
        const SolverBody& solverBody = tick.solverBodies[k];
        Move move;
        move.from       = frame.position + frame.rotation * frame.model.center;
        move.by         = solverBody.position - move.from;
        move.turnedFrom = frame.rotation;
        move.turn       = solverBody.turn;
        return move;
    };

    // The parts whose move, with that of the fastest barrier, is longer than their core's radius, and those a contact had already pushed deep.
    std::vector<CoreRun>& cores = tick.cores;
    cores.clear();
    for (uint32_t k = 0; k < tick.ids.size(); ++k) {
        const SolverBody& solverBody = tick.solverBodies[k];
        if (solverBody.invMass == 0.0f || tick.proxyOf[k] == NO_PROXY) continue;
        const ColliderProxy& self = tick.proxies[tick.proxyOf[k]];
        if (self.trigger) continue;

        const BodyFrame& frame = tick.bodyFrames[k];
        const Move move = moveOf(k);
        const glm::mat3 began = glm::mat3_cast(frame.rotation);
        const glm::mat3 ended = glm::mat3_cast(solverBody.rotation);
        for (uint32_t i = self.firstPart; i < self.firstPart + self.partCount; ++i) {
            const Skeleton skeleton = skeletonOf(tick.parts[i], frame.model.center);
            if (skeleton.core <= 0.0f) continue;
            const Advance advance = advanceOf(skeleton, move);
            const bool deep = depth[k] * CORE_SIZE > skeleton.core * (1.0f - CORE_SIZE);
            if (!deep && glm::length(move.by) + advance.spun + carriedMost <= skeleton.core) continue;

            AABB swept = AABB::empty();
            for (int corner = 0; corner < 8; ++corner) {
                swept.expand(move.from + began * cornerOf(skeleton, corner));
                swept.expand(solverBody.position + ended * cornerOf(skeleton, corner));
            }
            const float grow = skeleton.core + bulgeOf(advance);
            CoreRun run;
            run.body   = k;
            run.proxy  = tick.proxyOf[k];
            run.part   = i;
            run.deep   = deep;
            run.swept  = AABB{swept.min - glm::vec3(grow), swept.max + glm::vec3(grow)};
            cores.push_back(run);
        }
    }
    if (cores.empty()) return;

    // The move as the barrier sees it: when its caller moved the barrier, the start of the move is carried along with it.
    const auto meet = [&](CoreRun& run, uint32_t barrier) {
        const ColliderProxy& other = tick.proxies[barrier];
        if (!other.bounds.overlaps(run.swept) || !collides(tick, tick.proxies[run.proxy], other)) return;

        const Body& placed = tick.bodies[other.body];
        const BodyFrame& began = tick.bodyFrames[other.body];
        Move move = moveOf(run.body);
        if (began.position != placed.position || began.rotation != placed.rotation) {
            // Exact only for small turns of the barrier.
            const glm::quat carry = placed.rotation * glm::conjugate(began.rotation);
            const glm::vec3 to    = move.from + move.by;
            move.from       = placed.position + carry * (move.from - began.position);
            move.by         = to - move.from;
            move.turnedFrom = glm::normalize(carry * move.turnedFrom);
            move.turn      -= rotationBetween(began.rotation, placed.rotation);
        }

        const Pose pose{placed.position, glm::mat3_cast(placed.rotation)};
        const glm::vec3 massCenter = tick.bodyFrames[run.body].model.center;
        for (uint32_t j = other.firstPart; j < other.firstPart + other.partCount; ++j) {
            const Hold before = run.hold;
            if (meetCore(
                tick.parts[run.part],
                massCenter,
                move,
                run.deep,
                tick.parts[j],
                pose,
                run.hold,
                tick.holdTriangles
            )) {
                if (run.hold.share < before.share) run.center = move.from + move.by * run.hold.share;
                if (run.hold.turnShare < before.turnShare) {
                    run.rotation = rotationAt(move, run.hold.turnShare);
                }
            }
        }
    };

    // Both lists are sorted along the broadphase's axis. Two that overlap on it are found from the one that starts first, the barrier when both start together. Only the earliest touch counts, but each search goes no further than the last hold, which shows in the last digits: so barriers that start together go by id.
    const int axis = tick.axis;
    std::vector<uint32_t>& order = tick.coreOrder;
    order.resize(cores.size());
    for (uint32_t c = 0; c < order.size(); ++c) order[c] = c;
    const auto coreStart = [&](uint32_t c) { return cores[c].swept.min[axis]; };
    const auto barrierStart = [&](uint32_t b) { return tick.proxies[b].bounds.min[axis]; };
    const auto idOf = [&](uint32_t b) { return tick.ids[tick.proxies[b].body]; };
    std::sort(order.begin(), order.end(), [&](uint32_t a, uint32_t b) {
        return std::make_pair(coreStart(a), a) < std::make_pair(coreStart(b), b);
    });
    std::vector<uint32_t>& barriers = tick.barriers;
    std::sort(barriers.begin(), barriers.end(), [&](uint32_t a, uint32_t b) {
        return std::make_pair(barrierStart(a), idOf(a)) < std::make_pair(barrierStart(b), idOf(b));
    });
    size_t first = 0;
    for (const uint32_t barrier : barriers) {
        const float end = tick.proxies[barrier].bounds.max[axis];
        while (first < order.size() && coreStart(order[first]) < barrierStart(barrier)) ++first;
        for (size_t c = first; c < order.size() && coreStart(order[c]) <= end; ++c) {
            meet(cores[order[c]], barrier);
        }
    }
    first = 0;
    for (const uint32_t c : order) {
        CoreRun& run = cores[c];
        while (first < barriers.size() && barrierStart(barriers[first]) <= run.swept.min[axis]) ++first;
        for (size_t b = first; b < barriers.size() && barrierStart(barriers[b]) <= run.swept.max[axis]; ++b) {
            meet(run, barriers[b]);
        }
    }

    // The center stops with the part that was stopped soonest, and the turn with the part whose turn was.
    for (size_t c = 0; c < cores.size();) {
        const uint32_t k = cores[c].body;
        const CoreRun* center = nullptr;
        const CoreRun* turn   = nullptr;
        for (; c < cores.size() && cores[c].body == k; ++c) {
            if (cores[c].hold.share < (center ? center->hold.share : 1.0f)) center = &cores[c];
            if (cores[c].hold.turnShare < (turn ? turn->hold.turnShare : 1.0f)) turn = &cores[c];
        }
        if (center) {
            // A body stopped partway keeps only that share of the speed its pull gave it; with all of it, a bounce would return the speed of a fall it did not make.
            SolverBody& held = tick.solverBodies[k];
            const float strong = glm::length(held.pull);
            if (strong > 0.0f) {
                const glm::vec3 down   = held.pull / strong;
                const glm::vec3 solved = held.linearVelocity;
                const float gained     = glm::dot(held.linearVelocity - held.beganVelocity, down);
                const float fell       = std::clamp(gained, 0.0f, strong * dt);
                held.linearVelocity -= down * ((1.0f - center->hold.share) * fell);
                // A contact of the same step can hide that gain from the velocity. So a body put back higher than the solve left it pays for the rise out of its speed, and never keeps more energy than it had there.
                const double rise = static_cast<double>(glm::dot(held.position - center->center, down));
                const double owed = 0.5 * (static_cast<double>(glm::dot(held.linearVelocity, held.linearVelocity)) - static_cast<double>(glm::dot(solved, solved)))
                    + static_cast<double>(strong) * rise;
                if (owed > 0.0) payRise(held.linearVelocity, down, static_cast<float>(owed));
            }
            held.position = center->center;
        }
        if (turn) {
            // The spin turns with the pose, so that it stays the same in the body's own axes.
            SolverBody& held = tick.solverBodies[k];
            held.angularVelocity = (turn->rotation * glm::conjugate(held.rotation)) * held.angularVelocity;
            held.rotation        = turn->rotation;
        }
    }
}

} // namespace Vkm::Physics
