#include "vkm_physics/detail/fast_bodies.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <tuple>
#include <utility>
#include <vector>

#include <glm/glm.hpp>
#include <glm/gtc/quaternion.hpp>

#include "vkm_physics/detail/body_frame.h"
#include "vkm_physics/detail/gjk.h"
#include "vkm_physics/detail/islands.h"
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

// Where a body's origin stands, and its rotation.
struct Placed {
    glm::vec3 position = {0.0f, 0.0f, 0.0f};
    glm::quat rotation = {1.0f, 0.0f, 0.0f, 0.0f};
};

// A part's skeleton, in its body's frame and measured from the point that Move follows: the part shrunk by its smallest half-size on every side, which leaves a point, a segment or a flat box.
struct Skeleton {
    glm::vec3 center = {0.0f, 0.0f, 0.0f};
    glm::vec3 half   = {0.0f, 0.0f, 0.0f};
    float     core   = 0.0f;  ///< Radius of the core around the skeleton, meters; zero for a part made of triangles
};

Skeleton skeletonOf(const Part& part, const glm::vec3& pivot) {
    Skeleton skeleton;
    skeleton.center = part.center - pivot;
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

// Whether the solve moved the body. Another one stands where its caller put it, or sleeps.
bool isSolved(const Tick& tick, uint32_t body) {
    return tick.solverBodies[body].invMass > 0.0f;
}

// The point of a body, in its own frame, that goes along a straight line in the step while the body turns about it: the center of mass, or the origin of one that its caller moves, whose velocity is the origin's.
glm::vec3 pivotOf(const Tick& tick, uint32_t body) {
    return isSolved(tick, body) ? tick.bodyFrames[body].model.center : glm::vec3(0.0f);
}

// How a body goes through the step.
Move moveOf(const Tick& tick, uint32_t body) {
    const BodyFrame& frame = tick.bodyFrames[body];
    const SolverBody& solverBody = tick.solverBodies[body];
    const Body& placed = tick.bodies[body];
    const bool solved = isSolved(tick, body);
    Move move;
    move.from       = frame.position + frame.rotation * pivotOf(tick, body);
    move.by         = (solved ? solverBody.position : placed.position) - move.from;
    move.turnedFrom = frame.rotation;
    move.turn       = solved ? solverBody.turn : rotationBetween(frame.rotation, placed.rotation);
    return move;
}

// @p move as seen from another body, which itself moved from @p began to where it is @p placed in the step: that body is taken as standing still there, and the start of the move is carried along with it. Exact only for small turns of the other body.
Move seenFrom(Move move, const BodyFrame& began, const Placed& placed) {
    if (began.position == placed.position && began.rotation == placed.rotation) return move;
    const glm::quat carry = placed.rotation * glm::conjugate(began.rotation);
    const glm::vec3 to    = move.from + move.by;
    move.from       = placed.position + carry * (move.from - began.position);
    move.by         = to - move.from;
    move.turnedFrom = glm::normalize(carry * move.turnedFrom);
    move.turn      -= rotationBetween(began.rotation, placed.rotation);
    return move;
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

// The box around everything within @p grow of the skeleton on its way, from the advance's point.
AABB reachOf(const Advance& advance, float grow) {
    AABB reach = AABB::empty();
    const Move& move = advance.move;
    const glm::mat3 began = glm::mat3_cast(move.turnedFrom);
    const glm::mat3 ended = glm::mat3_cast(rotationAt(move, 1.0f));
    for (int corner = 0; corner < 8; ++corner) {
        reach.expand((move.from - advance.about) + began * cornerOf(advance.skeleton, corner));
        reach.expand((move.from - advance.about) + move.by + ended * cornerOf(advance.skeleton, corner));
    }
    return AABB{reach.min - glm::vec3(grow), reach.max + glm::vec3(grow)};
}

// The part of a box that lies inside @p reach, cut in the box's own frame, where the cut is between two axis-aligned boxes; false when nothing does.
bool cutToBox(
    const Part& part,
    const glm::vec3& center,
    const glm::mat3& basis,
    const AABB& reach,
    BoxShape& box
) {
    const glm::mat3 toLocal = glm::transpose(basis);
    AABB local = AABB::empty();
    for (int corner = 0; corner < 8; ++corner) {
        local.expand(toLocal * (glm::vec3(
            corner & 1 ? reach.max.x : reach.min.x,
            corner & 2 ? reach.max.y : reach.min.y,
            corner & 4 ? reach.max.z : reach.min.z
        ) - center));
    }
    const glm::vec3 low  = glm::max(local.min, -part.halfExtents);
    const glm::vec3 high = glm::min(local.max, part.halfExtents);
    if (low.x > high.x || low.y > high.y || low.z > high.z) return false;
    box.center = center + basis * ((low + high) * 0.5f);
    for (int i = 0; i < 3; ++i) box.axes[i] = basis[i];
    box.halfExtents = (high - low) * 0.5f;
    return true;
}

// The triangles of @p part along the path of the skeleton's center, as far around it as the skeleton, its core and its turn can reach.
void trianglesNear(
    const Advance& advance,
    const Part& part,
    const glm::vec3& center,
    const glm::mat3& basis,
    std::vector<uint32_t>& triangles
) {
    const Skeleton& skeleton = advance.skeleton;
    const Move& move = advance.move;
    const glm::mat3 toLocal = glm::transpose(basis);
    const glm::mat3 began   = glm::mat3_cast(move.turnedFrom);
    const glm::mat3 ended   = glm::mat3_cast(rotationAt(move, 1.0f));
    const glm::vec3 begins = toLocal * -center;
    const glm::vec3 path   = toLocal * (move.by + ended * skeleton.center - began * skeleton.center);
    const float length = glm::length(path);
    const float around = skeleton.core + glm::length(skeleton.half) + bulgeOf(advance) + CONTACT_TOLERANCE;
    triangles.clear();
    trianglesAlong(
        part,
        begins,
        length > 0.0f ? path / length : glm::vec3(0.0f, 1.0f, 0.0f),
        length,
        around,
        triangles
    );
}

// A part itself in a skeleton's place: a box with its corners and no core, or a capsule's segment with the whole capsule as its core.
Skeleton wholeOf(const Part& part, const glm::vec3& pivot) {
    const bool box = part.shape == Shape::Box;
    Skeleton whole = skeletonOf(part, pivot);
    if (box) whole.half = part.halfExtents;
    whole.core = box ? 0.0f : part.radius;
    return whole;
}

// Where a body first touches another one on its way.
struct Passage {
    bool      met    = false;
    float     share  = 1.0f;                ///< How much of the move is made by then
    glm::vec3 point  = {0.0f, 0.0f, 0.0f};  ///< World space
    glm::vec3 normal = {0.0f, 1.0f, 0.0f};  ///< Points to the other body
};

// Lower @p passage to where the core first touches @p shape, whose surface lies @p rounding outside it. A core that touches it from the start does not come to it.
void passShape(const Advance& advance, const SupportShape& shape, float rounding, Passage& passage) {
    const float gap = advance.skeleton.core + rounding;
    glm::vec3 onCore(0.0f);
    glm::vec3 onShape(0.0f);
    if (!gjkNearest(supportOf(skeletonAt(advance, 0.0f)), shape, onCore, onShape)) return;
    if (glm::length(onCore - onShape) <= gap) return;
    float share = 1.0f;
    if (!impactAt(advance, shape, gap, passage.share, share, onCore, onShape)) return;
    passage.met    = true;
    passage.share  = share;
    passage.normal = glm::normalize(onShape - onCore);
    passage.point  = advance.about + onShape - passage.normal * rounding;
}

// Whether a part that ends its move touches @p shape there, whose surface lies @p rounding outside it.
bool endsOn(const Advance& whole, const SupportShape& shape, float rounding) {
    glm::vec3 onPart(0.0f);
    glm::vec3 onShape(0.0f);
    if (!gjkNearest(supportOf(skeletonAt(whole, 1.0f)), shape, onPart, onShape)) return true;
    return glm::length(onPart - onShape) <= whole.skeleton.core + rounding;
}

// Lower @p passage to where @p part first touches @p other on its way. False when the two touch as the move ends.
bool passPart(
    const Part& part,
    const glm::vec3& pivot,
    const Move& move,
    const Part& other,
    const Pose& at,
    Passage& passage,
    NarrowphaseChunk& scratch
) {
    const Advance whole  = advanceOf(wholeOf(part, pivot), move);
    const float rounding = other.shape == Shape::Capsule ? other.radius : 0.0f;
    const AABB reach     = reachOf(whole, bulgeOf(whole) + whole.skeleton.core + rounding + CONTACT_TOLERANCE);

    // The search ends up to ADVANCE_SLACK short of the touch or past it. So it follows the part made smaller by CONTACT_TOLERANCE, with a box's edges rounded: what it finds has truly touched, and has not only come near.
    Skeleton inner = whole.skeleton;
    if (part.shape == Shape::Box) inner.half -= glm::vec3(2.0f * CONTACT_TOLERANCE);
    inner.core = part.shape == Shape::Box ? CONTACT_TOLERANCE : part.radius - CONTACT_TOLERANCE;
    const Advance advance = advanceOf(inner, move);

    const glm::vec3 center = (at.position - whole.about) + at.basis * other.center;
    switch (other.shape) {
        case Shape::Box: {
            BoxShape box;
            if (!cutToBox(other, center, at.basis, reach, box)) return true;
            if (endsOn(whole, supportOf(box), 0.0f)) return false;
            passShape(advance, supportOf(box), 0.0f, passage);
            return true;
        }

        case Shape::Capsule: {
            const glm::vec3 up = at.basis[1] * other.halfHeight;
            glm::vec3 ends[2]  = {center - up, center + up};
            if (!cutToBox(ends, reach)) return true;
            const SupportShape segment = supportOf(CapsuleShape{ends[0], ends[1], 0.0f});
            if (endsOn(whole, segment, rounding)) return false;
            passShape(advance, segment, rounding, passage);
            return true;
        }

        case Shape::Triangles:
        case Shape::HeightGrid: {
            const std::vector<uint32_t>& candidates = scratch.meshCandidates;
            std::vector<glm::vec3>& points = scratch.meshCorners;
            trianglesNear(whole, other, center, at.basis, scratch.meshCandidates);
            points.resize(candidates.size() * 3);
            for (size_t t = 0; t < candidates.size(); ++t) corners(other, candidates[t], points.data() + 3 * t);
            for (glm::vec3& point : points) point = center + at.basis * point;

            for (size_t t = 0; t < candidates.size(); ++t) {
                glm::vec3 cut[MAX_CUT_CORNERS] = {points[3 * t], points[3 * t + 1], points[3 * t + 2]};
                const int count = cutToBox(cut, 3, reach);
                if (count == 0) continue;
                const SupportShape triangle = supportOfPoints(cut, static_cast<uint32_t>(count));
                if (endsOn(whole, triangle, 0.0f)) return false;
                passShape(advance, triangle, 0.0f, passage);
            }
            return true;
        }
    }
    return true;
}

// How the surface of a body goes through the step: its move, but for a spin that moves no point of the surface. That is any spin of a ball, and the spin of a capsule about its own axis.
Move surfaceMoveOf(const Tick& tick, uint32_t body) {
    const SolverBody& solverBody = tick.solverBodies[body];
    Move move = moveOf(tick, body);
    if (!isSolved(tick, body) || solverBody.freeAxis == glm::vec3(0.0f)) return move;
    move.turn = glm::vec3(0.0f);
    if (solverBody.spine == 0.0f) return move;
    const glm::vec3 axis = solverBody.rotation * glm::vec3(0.0f, 1.0f, 0.0f);
    const glm::quat tip(1.0f + glm::dot(solverBody.freeAxis, axis), glm::cross(solverBody.freeAxis, axis));
    move.turn = rotationBetween(glm::quat(1.0f, 0.0f, 0.0f, 0.0f), glm::normalize(tip));
    return move;
}

// Where the body of @p self first touches that of @p other on its way through the step; not met when it touches it no more than at the end, which the next step finds.
Passage passageOf(Tick& tick, const ColliderProxy& self, const ColliderProxy& other) {
    const Move selfMove  = surfaceMoveOf(tick, self.body);
    const Move otherMove = surfaceMoveOf(tick, other.body);
    const glm::quat turnedTo = rotationAt(otherMove, 1.0f);
    const Placed placed{otherMove.from + otherMove.by - turnedTo * pivotOf(tick, other.body), turnedTo};
    const Pose at{placed.position, glm::mat3_cast(placed.rotation)};
    const Move move = seenFrom(selfMove, tick.bodyFrames[other.body], placed);
    const glm::vec3 pivot = pivotOf(tick, self.body);
    Passage passage;
    for (uint32_t i = self.firstPart; i < self.firstPart + self.partCount; ++i) {
        if (madeOfTriangles(tick.parts[i].shape)) continue;
        for (uint32_t j = other.firstPart; j < other.firstPart + other.partCount; ++j) {
            if (!passPart(tick.parts[i], pivot, move, tick.parts[j], at, passage, tick.crossingScratch)) {
                return Passage{};
            }
        }
    }
    if (!passage.met) return passage;
    // The other body was taken as standing where it ends. The touch goes back to where the two were as they met.
    const float share    = passage.share;
    const glm::quat back = rotationAt(selfMove, share) * glm::conjugate(rotationAt(move, share));
    passage.point  = selfMove.from + selfMove.by * share + back * (passage.point - (move.from + move.by * share));
    passage.normal = back * passage.normal;
    return passage;
}

SweptProxy sweptOf(const Tick& tick, uint32_t proxy) {
    const ColliderProxy& self = tick.proxies[proxy];
    SweptProxy swept;
    swept.bounds = self.bounds;
    swept.proxy  = proxy;
    // The bounds of a body that its caller moves already hold its whole move.
    if (!isSolved(tick, self.body)) return swept;
    const Move move = surfaceMoveOf(tick, self.body);
    const glm::vec3 around(glm::length(move.turn) * tick.bodyFrames[self.body].reach);
    swept.by     = move.by;
    swept.bounds = {self.bounds.min + glm::min(move.by, 0.0f) - around, self.bounds.max + glm::max(move.by, 0.0f) + around};
    return swept;
}

// Whether one may cross the other: the bounds of the two meet while each goes its own straight way, and the step names such a pair. A trigger senses any body that is not Static. Without one, both must be bodies that contacts push: any other holds what comes to it.
bool mayCross(const Tick& tick, const SweptProxy& a, const SweptProxy& b) {
    if (!a.bounds.overlaps(b.bounds)) return false;
    // Those of two that fly side by side overlap, but never meet.
    const auto began = [](const SweptProxy& swept) {
        return AABB{swept.bounds.min - glm::min(swept.by, 0.0f), swept.bounds.max - glm::max(swept.by, 0.0f)};
    };
    const glm::vec3 half = began(a).halfExtent();
    const AABB around{began(b).min - half, began(b).max + half};
    if (!rayMeetsBox(began(a).center(), 1.0f / (a.by - b.by), around.min, around.max, 1.0f)) return false;
    const ColliderProxy& one   = tick.proxies[a.proxy];
    const ColliderProxy& other = tick.proxies[b.proxy];
    const bool loose = isIslandMember(tick, one.body) && isIslandMember(tick, other.body);
    return (one.trigger || other.trigger || loose) && collides(tick, one, other);
}

// Adds two bodies to Tick::touching when one crosses the other and the step has not named them yet.
void nameCrossing(Tick& tick, const SweptProxy& a, const SweptProxy& b) {
    if (!mayCross(tick, a, b)) return;

    // The one that turns further is followed, as seenFrom is exact only for small turns of the other. One with triangles is followed last, as they have no core.
    const auto rank = [&](const SweptProxy& swept) {
        const ColliderProxy& proxy = tick.proxies[swept.proxy];
        return std::make_tuple(proxy.hasTriangles, -glm::length(surfaceMoveOf(tick, proxy.body).turn), tick.ids[proxy.body]);
    };
    const bool followsA = rank(a) < rank(b);
    const ColliderProxy& self  = tick.proxies[followsA ? a.proxy : b.proxy];
    const ColliderProxy& other = tick.proxies[followsA ? b.proxy : a.proxy];

    const bool first = tick.ids[self.body] < tick.ids[other.body];
    Touch touch;
    touch.a = first ? self.body : other.body;
    touch.b = first ? other.body : self.body;
    for (const Touch& named : tick.touching) {
        if (named.a == touch.a && named.b == touch.b) return;
    }

    const Passage passage = passageOf(tick, self, other);
    if (!passage.met) return;
    touch.point  = passage.point;
    touch.normal = first ? passage.normal : -passage.normal;
    const auto movedBack = [&](uint32_t body) { return passage.point - moveOf(tick, body).by * passage.share; };
    touch.speed = closingSpeed(tick, touch.a, touch.b, movedBack(touch.a), movedBack(touch.b), touch.normal);
    tick.touching.push_back(touch);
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
    const AABB reach     = reachOf(advance, bulgeOf(advance) + skeleton.core + rounding + CONTACT_TOLERANCE);

    const glm::vec3 center = (at.position - advance.about) + at.basis * barrier.center;
    switch (barrier.shape) {
        case Shape::Box: {
            BoxShape box;
            if (!cutToBox(barrier, center, at.basis, reach, box)) return false;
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
            trianglesNear(advance, barrier, center, at.basis, triangles);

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

    // The parts whose move, with that of the fastest barrier, is longer than their core's radius, and those a contact had already pushed deep.
    std::vector<CoreRun>& cores = tick.cores;
    cores.clear();
    tick.fast.clear();
    for (uint32_t k = 0; k < tick.ids.size(); ++k) {
        const SolverBody& solverBody = tick.solverBodies[k];
        const BodyFrame& frame = tick.bodyFrames[k];
        const Body& placed = tick.bodies[k];
        const bool solved = isSolved(tick, k);
        const bool stands = frame.position == placed.position && frame.rotation == placed.rotation;
        // The hold leaves what the solve did not move where it is, and only a trigger asks whether that crossed it.
        if (!solved && (stands || !tick.hasTrigger)) continue;
        if (tick.proxyOf[k] == NO_PROXY) continue;
        const ColliderProxy& self = tick.proxies[tick.proxyOf[k]];

        const glm::vec3 pivot = pivotOf(tick, k);
        const Move move = moveOf(tick, k);
        bool fast = false;
        const glm::mat3 began = glm::mat3_cast(frame.rotation);
        const glm::mat3 ended = glm::mat3_cast(solverBody.rotation);
        for (uint32_t i = self.firstPart; i < self.firstPart + self.partCount; ++i) {
            const Skeleton skeleton = skeletonOf(tick.parts[i], pivot);
            if (skeleton.core <= 0.0f) continue;
            const Advance advance = advanceOf(skeleton, move);
            const float travel    = glm::length(move.by) + advance.spun;
            fast = fast || travel > skeleton.core;
            const bool deep = depth[k] * CORE_SIZE > skeleton.core * (1.0f - CORE_SIZE);
            if (!solved || self.trigger || (!deep && travel + carriedMost <= skeleton.core)) continue;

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
        if (fast) tick.fast.push_back(tick.proxyOf[k]);
    }
    if (cores.empty()) return;

    const auto meet = [&](CoreRun& run, uint32_t barrier) {
        const ColliderProxy& other = tick.proxies[barrier];
        if (!other.bounds.overlaps(run.swept) || !collides(tick, tick.proxies[run.proxy], other)) return;

        const Body& placed = tick.bodies[other.body];
        const Move move    = seenFrom(moveOf(tick, run.body), tick.bodyFrames[other.body], {placed.position, placed.rotation});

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
            held.turn            = rotationBetween(tick.bodyFrames[k].rotation, held.rotation);
        }
    }
}

void listCrossings(Tick& tick) {
    VKM_PHYSICS_ZONE("Physics/Crossings");

    if (tick.fast.empty()) return;

    const int axis = tick.axis;
    std::vector<SweptProxy>& swept = tick.swept;
    swept.clear();
    for (const uint32_t proxy : tick.fast) swept.push_back(sweptOf(tick, proxy));
    std::sort(swept.begin(), swept.end(), [&](const SweptProxy& a, const SweptProxy& b) {
        return a.bounds.min[axis] < b.bounds.min[axis];
    });

    const size_t touched = tick.touching.size();
    for (size_t i = 0; i < swept.size(); ++i) {
        for (size_t j = i + 1; j < swept.size() && swept[j].bounds.min[axis] <= swept[i].bounds.max[axis]; ++j) {
            nameCrossing(tick, swept[i], swept[j]);
        }
    }
    for (uint32_t proxy = 0; proxy < tick.proxies.size(); ++proxy) {
        const ColliderProxy& self = tick.proxies[proxy];
        // Nothing crosses a level, which can be most of the world.
        if ((self.fixed && !self.trigger) || std::binary_search(tick.fast.begin(), tick.fast.end(), proxy)) continue;
        const SweptProxy slow = sweptOf(tick, proxy);
        for (const SweptProxy& fast : swept) {
            if (fast.bounds.min[axis] > slow.bounds.max[axis]) break;
            if (fast.bounds.max[axis] >= slow.bounds.min[axis]) nameCrossing(tick, fast, slow);
        }
    }

    // By id, so that the order of the bodies changes nothing.
    const auto keyOf = [&](const Touch& touch) { return pairKey(tick.ids[touch.a], tick.ids[touch.b]); };
    std::sort(tick.touching.begin() + touched, tick.touching.end(), [&](const Touch& a, const Touch& b) {
        return keyOf(a) < keyOf(b);
    });
}

} // namespace Vkm::Physics
