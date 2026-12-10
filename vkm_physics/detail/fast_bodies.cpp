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

constexpr float ADVANCE_SLACK = 0.5f * CONTACT_TOLERANCE;  ///< How near its target a gap counts as met: half the tolerance the narrowphase grants a core touching a face (contactTriangle).

constexpr float ROOT_SLACK = 0.5f * ADVANCE_SLACK;  ///< How near its gap one corner is found: under ADVANCE_SLACK, so each search step that does not meet moves that corner at least half the slack nearer, which bounds the steps by the move (impactAt).

constexpr int SKELETON_CORNERS = 8;  ///< A skeleton's corners, a flat box's or a segment's counted as a box's: a corner pushed back from where another one reaches first, at most once each (Box2D's push-back, bound by a polygon's vertices).

// A part's skeleton, in its body's frame about the mass's center: the part less its least half-size every way, a point, a segment or a flat box. Its core is the skeleton grown by CORE_SIZE of that half-size, and the part the skeleton grown by all of it, so a core reaches every end of a long part as it does a ball's center.
struct Skeleton {
    glm::vec3 center = {0.0f, 0.0f, 0.0f};
    glm::vec3 half   = {0.0f, 0.0f, 0.0f};
    float     core   = 0.0f;  ///< The core's radius about it; zero for a part of triangles, which has none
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

// The skeleton's corner @p corner, a bit per axis set for its positive side, from the mass's center in its body's frame.
glm::vec3 cornerOf(const Skeleton& skeleton, int corner) {
    return skeleton.center + glm::vec3(
        corner & 1 ? skeleton.half.x : -skeleton.half.x,
        corner & 2 ? skeleton.half.y : -skeleton.half.y,
        corner & 4 ? skeleton.half.z : -skeleton.half.z
    );
}

// What a time of impact follows: a skeleton along a move, about a point near it, where a float keeps the digits of its distance from what it meets.
struct Advance {
    Skeleton  skeleton;
    Move      move;
    glm::vec3 about = {0.0f, 0.0f, 0.0f};  ///< The skeleton's center as the move begins
    float     spun  = 0.0f;                ///< The most any point of the skeleton moves about the turn's axis over the move: no point is further from the axis than as it began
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

// How far a turn bows a point of the skeleton off the line between where it begins and ends: one at r from the turn's axis turned by a, r (1 - cos(a / 2)), under r a^2 / 8 and 2 r.
float bulgeOf(const Advance& advance) {
    const float angle = glm::length(advance.move.turn);
    return angle > 0.0f ? advance.spun / angle * std::min(2.0f, angle * angle * 0.125f) : 0.0f;
}

glm::quat rotationAt(const Move& move, float share) {
    return turned(move.turnedFrom, move.turn, share);
}

// The skeleton a share of the way along its move, about the advance's point.
BoxShape skeletonAt(const Advance& advance, float share) {
    const glm::mat3 basis = glm::mat3_cast(rotationAt(advance.move, share));
    BoxShape box;
    const glm::vec3 along = (advance.move.from - advance.about) + advance.move.by * share;
    box.center = along + basis * advance.skeleton.center;
    for (int i = 0; i < 3; ++i) box.axes[i] = basis[i];
    box.halfExtents = advance.skeleton.half;
    return box;
}

// The point of the skeleton at @p onSkeleton a share of the way along, about the advance's point, where its move puts it at @p to of the way.
glm::vec3 carried(const Advance& advance, float share, const glm::vec3& onSkeleton, float to) {
    const glm::vec3 from  = (advance.move.from - advance.about) + advance.move.by * share;
    const glm::vec3 local = glm::conjugate(rotationAt(advance.move, share)) * (onSkeleton - from);
    return (advance.move.from - advance.about) + advance.move.by * to + rotationAt(advance.move, to) * local;
}

constexpr int MAX_CUT_CORNERS = 9;  ///< A triangle cut by a box's six planes keeps at most three corners and one more for each plane.

// The part of a convex polygon of @p count corners inside @p box, cut by its six planes in turn (Sutherland and Hodgman); its corner count, zero where none is left.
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

// A segment cut to the part of it inside @p box, by the slabs of each axis; false where none is.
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

// Where a corner of the skeleton stands a share of the way along, about the advance's point.
glm::vec3 cornerAt(const Advance& advance, int corner, float share) {
    const glm::vec3 along = (advance.move.from - advance.about) + advance.move.by * share;
    return along + rotationAt(advance.move, share) * cornerOf(advance.skeleton, corner);
}

// The skeleton's corner furthest along @p way a share of the way along.
int furthestCorner(const Advance& advance, const glm::vec3& way, float share) {
    const glm::mat3 basis = glm::mat3_cast(rotationAt(advance.move, share));
    int corner = 0;
    for (int i = 0; i < 3; ++i) {
        if (glm::dot(basis[i], way) > 0.0f) corner |= 1 << i;
    }
    return corner;
}

// The least share of the move, up to @p limit, at which the skeleton comes within @p gap of @p shape, and their nearest points there; false for none. @p onSkeleton and @p onShape hold their nearest points where the move starts as it begins. As Box2D finds a time of impact (Catto): from the nearest points where the search stands, the skeleton's corner furthest past the plane square to them, through the shape's point, is followed to where it reaches the gap, and the nearest points taken again there; none reaching it by the limit, the move meets nothing, and one already within it where the search stands is met there. A conservative advancement's bound would stall on a long part touching at one end while its other end swings in.
bool impactAt(
    const Advance& advance,
    const SupportShape& shape,
    float gap,
    float limit,
    float& share,
    glm::vec3& onSkeleton,
    glm::vec3& onShape
) {
    // No point of the skeleton moves further than travel along the whole move, and each step that does not meet moves the corner it follows at least the slack less ROOT_SLACK nearer along the nearest points' line: so the steps are bound by the move over that, and a corner is found within ROOT_SLACK of its gap in as many halvings as bring the move down to it, a secant between each two. Bound so by what each searches, a search meets wherever its move goes, at any size and speed; one ended short, by rounding, is met where it got to, as clear as the last step left it.
    const float travel = std::max(glm::length(advance.move.by) + advance.spun, ROOT_SLACK);
    const int steps     = 2 + static_cast<int>(std::ceil(travel / (ADVANCE_SLACK - ROOT_SLACK)));
    const int rootSteps = 2 + 2 * static_cast<int>(std::ceil(std::log2(travel / ROOT_SLACK)));
    float t1 = 0.0f;
    for (int i = 0; i < steps; ++i) {
        // Overlapping where the last search ended, past the gap it stopped short of only as a float rounds: met where that search began.
        glm::vec3 a = onSkeleton;
        glm::vec3 b = onShape;
        if (i > 0 && !gjkNearest(supportOf(skeletonAt(advance, t1)), shape, a, b)) return true;
        share      = t1;
        onSkeleton = a;
        onShape    = b;
        const float apart = glm::length(a - b);
        const glm::vec3 normal = (a - b) / apart;
        if (i > 0 && apart - gap <= ADVANCE_SLACK) return true;

        // Where along the move each corner furthest past the plane reaches the gap, nearest first.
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
        // Gone no further, as a float rounds the share: met where it got to.
        if (t2 <= t1) return true;
        t1 = t2;
    }
    return true;
}

// Lowers @p hold where the skeleton's core first meets @p shape, its surface @p rounding out from it, and holds the core there; @p face is a triangle's corner and front, null for a box or a capsule. A skeleton that is its body's mass's center, a lone ball's or the core about a lone part's center, holds that center alone, which no turn moves.
bool meetShape(
    const Advance& advance,
    const SupportShape& shape,
    float rounding,
    const glm::vec3* face,
    Hold& hold
) {
    const bool point    = advance.skeleton.half == glm::vec3(0.0f);
    const bool centered = point && advance.skeleton.center == glm::vec3(0.0f);

    // Its skeleton inside the surface as the step began, or met where it starts: a hold of its pose there would stop a body its solve goes on turning in, step after step, its speed growing. The core about its center holds that center instead, as Box2D falls back to a time of impact of a core about a shape's center: where that is its mass's center, met where it starts too, its turn going on; its center inside too, or off its mass's center, its contacts push it out.
    const auto byCenter = [&]() {
        if (point) return false;
        Advance center = advance;
        center.skeleton.half = glm::vec3(0.0f);
        return meetShape(center, shape, rounding, face, hold);
    };
    glm::vec3 a(0.0f);
    glm::vec3 b(0.0f);
    if (!gjkNearest(supportOf(skeletonAt(advance, 0.0f)), shape, a, b)) return byCenter();
    const float apart = glm::length(a - b) - rounding;
    if (apart <= 0.0f) return byCenter();
    const float core    = advance.skeleton.core;
    const bool touching = apart <= core + ADVANCE_SLACK;
    // No point of the skeleton moves further than its center does and its turn carries its furthest corner: one further off than that from where it is held, its core's touch or, touching, the hair short of the surface, meets nothing.
    const float clear = apart - (touching ? CONTACT_TOLERANCE : core);
    if (clear > glm::length(advance.move.by) + advance.spun + ADVANCE_SLACK) return false;

    const float limit = centered ? hold.share : hold.turnShare;
    float t = 1.0f;
    glm::vec3 onSkeleton = a;
    glm::vec3 onShape    = b;
    if (!touching) {
        // The core's first touch, held only where its move would end the skeleton past the surface's plane there, its touching point having come from in front of it: a triangle's own plane, by its winding, or a box's or a capsule's where they touch. A shallower touch, a slope rising under a ball or a rod grazing a wall, its contacts hold.
        if (!impactAt(advance, shape, core + rounding, limit, t, onSkeleton, onShape)) return false;
        const glm::vec3 out   = face ? face[1] : onSkeleton - onShape;
        const glm::vec3 plane = face ? face[0] : onShape + glm::normalize(out) * rounding;
        if (face && glm::dot(carried(advance, t, onSkeleton, 0.0f) - plane, out) <= 0.0f) return false;
        const glm::vec3 deepest = cornerAt(advance, furthestCorner(advance, -out, 1.0f), 1.0f);
        if (glm::dot(deepest - plane, out) >= 0.0f) return false;
    } else {
        // Its core touching as the step begins: held a hair short of where its skeleton would pass into the surface, a triangle's from its front.
        if (!impactAt(
            advance,
            shape,
            rounding + CONTACT_TOLERANCE,
            limit,
            t,
            onSkeleton,
            onShape
        )) return false;
        if (face && glm::dot(carried(advance, t, onSkeleton, 0.0f) - face[0], face[1]) <= 0.0f) return false;
    }
    if (t == 0.0f && !centered) return byCenter();
    if (t >= limit) return false;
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

    // What of the barrier its core can reach over the move: the skeleton's corners where it begins and ends, grown by how far its turn bows a point off the line between, its core, the barrier's rounding and a hair. Cut to that, a surface many times the skeleton's size keeps a float's digits at its size, not the surface's, and nothing it does not cut away can come nearer.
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
            // The box and the reach in the box's frame, both square to its axes there.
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
            // Its segment, the radius its surface stands out by: GJK closes on a corner far sooner than on a round.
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
            // Walked along the skeleton's center's path, as far round it as the skeleton, its core and its turn's bulge off that path reach, in the part's frame.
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

            // A face the skeleton lies wholly behind as the move begins holds nothing (meetShape), nor one further in front than any point of it moves and its core reaches.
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

void holdFastBodies(Tick& tick, float dt) {
    // Its velocities stay as the solve left them but the pull of the move it is held short of (docs/how-it-works.md, "Fast bodies").
    VKM_PHYSICS_ZONE("Physics/FastBodies");

    // How far a barrier its caller carries moves this step at most, at a corner of its bound, where a length of an affine map peaks: a part moved less than its core's radius less this meets nothing its core did not already touch.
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

    // Each body's deepest contact with what no contact pushes as the step began. A body at rest sinks far less than the quarter of a part its core leaves out ("The domain"); one reached past it may have its core touching, and a rod held there on one end moves in by less than its core's radius a step, so it is met however little it moved.
    std::vector<float>& depth = tick.coreDepth;
    depth.assign(tick.ids.size(), 0.0f);
    for (const ContactManifold& manifold : tick.manifolds) {
        float most = 0.0f;
        for (int c = 0; c < manifold.count; ++c) most = std::max(most, manifold.contacts[c].penetration);
        if (tick.solverBodies[manifold.bodyB].invMass == 0.0f) {
            depth[manifold.bodyA] = std::max(depth[manifold.bodyA], most);
        }
        if (tick.solverBodies[manifold.bodyA].invMass == 0.0f) {
            depth[manifold.bodyB] = std::max(depth[manifold.bodyB], most);
        }
    }

    // A body's move as the solve left it.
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

    // Each part that went, or met a barrier that went, further than its core's radius at any point of it, or that a contact reached past its core's quarter: its run, its core's bound over its body's move.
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

            // Its corners where it began and where it ended, grown by its core and by how far its turn bows a point off the line between.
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

    // Against the barriers it collides with by the pairs' rule, culled by the bound the core runs through. Its move is as each barrier sees it: from where it began, carried with a barrier its caller moved from where that began the step, to where the solve left it. Only the earliest touch is kept, so no order decides it.
    const auto meet = [&](CoreRun& run, uint32_t barrier) {
        const ColliderProxy& other = tick.proxies[barrier];
        if (!other.bounds.overlaps(run.swept) || !collides(tick, tick.proxies[run.proxy], other)) return;

        const Body& placed = tick.bodies[other.body];
        const BodyFrame& began = tick.bodyFrames[other.body];
        Move move = moveOf(run.body);
        if (began.position != placed.position || began.rotation != placed.rotation) {
            // Turned with the barrier, the rest of its turn is its own less the barrier's, to first order in the barrier's.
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

    // Cores and barriers each in order along the broadphase's axis. Two whose spans on it meet are found from the one that starts first, a barrier on a tie, so a core meets only the barriers its run reaches.
    const int axis = tick.axis;
    std::vector<uint32_t>& order = tick.coreOrder;
    order.resize(cores.size());
    for (uint32_t c = 0; c < order.size(); ++c) order[c] = c;
    const auto coreStart = [&](uint32_t c) { return cores[c].swept.min[axis]; };
    const auto barrierStart = [&](uint32_t b) { return tick.proxies[b].bounds.min[axis]; };
    std::sort(order.begin(), order.end(), [&](uint32_t a, uint32_t b) {
        return std::make_pair(coreStart(a), a) < std::make_pair(coreStart(b), b);
    });
    std::vector<uint32_t>& barriers = tick.barriers;
    std::sort(barriers.begin(), barriers.end(), [&](uint32_t a, uint32_t b) {
        return std::make_pair(barrierStart(a), a) < std::make_pair(barrierStart(b), b);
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

    // Each body's center is held where the part that went the least share of its move touched, and its turn where the least of a part's skeleton did.
    for (size_t c = 0; c < cores.size();) {
        const uint32_t k = cores[c].body;
        const CoreRun* center = nullptr;
        const CoreRun* turn   = nullptr;
        for (; c < cores.size() && cores[c].body == k; ++c) {
            if (cores[c].hold.share < (center ? center->hold.share : 1.0f)) center = &cores[c];
            if (cores[c].hold.turnShare < (turn ? turn->hold.turnShare : 1.0f)) turn = &cores[c];
        }
        if (center) {
            // Held a share of the way along its move, it has fallen only that share of what the step's pull gave it: kept at the step's end speed, it would carry, where it is held, the speed of a fall it did not make, which a bounce returns. What the pull gave is the step's change along it, from none, as a floor holds a body sliding into a wall, to the whole step's pull.
            SolverBody& held = tick.solverBodies[k];
            held.position = center->center;
            const float strong = glm::length(held.pull);
            if (strong > 0.0f) {
                const glm::vec3 down = held.pull / strong;
                const float gained   = glm::dot(held.linearVelocity - held.beganVelocity, down);
                const float fell     = std::clamp(gained, 0.0f, strong * dt);
                held.linearVelocity -= down * ((1.0f - center->hold.share) * fell);
            }
        }
        if (turn) {
            // Its spin turned as the hold turns its pose, so it keeps its place in the body: left where it was in the world, a thin body's fast spin about its length would find the body's hard axis turned under it.
            SolverBody& held = tick.solverBodies[k];
            held.angularVelocity = (turn->rotation * glm::conjugate(held.rotation)) * held.angularVelocity;
            held.rotation        = turn->rotation;
        }
    }
}

} // namespace Vkm::Physics
