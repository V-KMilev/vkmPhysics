// Queries and geometry: casting at parts, the slab test, the triangle test, the tree, the bounds, and the turn between two orientations.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <random>
#include <set>
#include <utility>
#include <vector>

#include <glm/gtc/constants.hpp>

#include "vkm_physics/detail/mesh_bvh.h"
#include "vkm_physics/detail/support.h"
#include "vkm_physics/geometry/bounds.h"
#include "vkm_physics/geometry/rotation.h"
#include "vkm_physics/geometry/triangle.h"
#include "vkm_physics/sweep.h"

#include "vkm_test/check.h"
#include "world.h"

using namespace Vkm::Physics;
using namespace Vkm::PhysicsTest;

namespace {

struct Met {
    bool      met = false;
    float     t   = -1.0f;
    glm::vec3 normal{0.0f};
};

Met cast(
    const Part& part,
    const TriangleMesh* mesh,
    const glm::vec3& center,
    const glm::quat& rotation,
    const glm::vec3& origin,
    const glm::vec3& dir,
    float radius,
    float limit = 100.0f
) {
    // Its body stands so the part's center lands on @p center.
    Part placed = part;
    if (mesh) placed.mesh = mesh;
    const glm::mat3 basis = glm::mat3_cast(rotation);
    const Pose      body{center - basis * part.center, basis};
    Hit             hit;
    Met             met;
    met.met = sweepPart(placed, body, Cast{origin, glm::normalize(dir), radius, limit}, hit);
    if (met.met) {
        met.t      = hit.t;
        met.normal = hit.normal;
    }
    return met;
}

const glm::quat NONE(1.0f, 0.0f, 0.0f, 0.0f);

// Whether a segment, its direction's components none zero, passes through a box: the spans it is within each pair of faces meet.
bool segmentMeets(const glm::vec3& origin, const glm::vec3& dir, float length, const AABB& box) {
    float enter = 0.0f;
    float leave = length;
    for (int i = 0; i < 3; ++i) {
        const float a = (box.min[i] - origin[i]) / dir[i];
        const float b = (box.max[i] - origin[i]) / dir[i];
        enter = std::max(enter, std::min(a, b));
        leave = std::min(leave, std::max(a, b));
    }
    return enter <= leave;
}

} // namespace

TEST("a ray and a swept sphere meet a box at the distance and face they reach, from inside at once out of the nearest face, and not past the limit") {
    const Part box     = boxPart(glm::vec3(1.0f, 0.5f, 2.0f));
    const glm::vec3 at = glm::vec3(10.0f, 0.0f, 0.0f);

    Met ray = cast(box, nullptr, at, NONE, glm::vec3(0.0f), glm::vec3(1, 0, 0), 0.0f);
    CHECK(ray.met);
    CHECK_NEAR(ray.t, 9.0f, 1e-4f);
    CHECK_NEAR(ray.normal, glm::vec3(-1, 0, 0), 1e-5f);

    Met sphere = cast(box, nullptr, at, NONE, glm::vec3(0.0f), glm::vec3(1, 0, 0), 0.25f);
    CHECK(sphere.met);
    CHECK_NEAR(sphere.t, 8.75f, 1e-4f);
    CHECK_NEAR(sphere.normal, glm::vec3(-1, 0, 0), 1e-5f);

    // Turned a quarter about y: its long side faces the ray.
    const glm::quat turned = glm::angleAxis(glm::radians(90.0f), glm::vec3(0, 1, 0));
    ray = cast(box, nullptr, at, turned, glm::vec3(0.0f), glm::vec3(1, 0, 0), 0.0f);
    CHECK_NEAR(ray.t, 8.0f, 1e-4f);
    CHECK_NEAR(ray.normal, glm::vec3(-1, 0, 0), 1e-5f);

    // Down onto its top, past its edge by less than the sphere's radius: the edge stops it.
    sphere = cast(box, nullptr, at, NONE, glm::vec3(11.1f, 5.0f, 0.0f), glm::vec3(0, -1, 0), 0.25f);
    CHECK(sphere.met);
    CHECK(sphere.t > 4.25f);
    CHECK(sphere.t < 4.5f);

    // Starting on a face, into the box, out of it or along it: at once, out of that face.
    for (const glm::vec3& dir : {glm::vec3(1, 0, 0), glm::vec3(-1, 0, 0), glm::vec3(0, 0, 1)}) {
        const Met on = cast(box, nullptr, at, NONE, glm::vec3(9.0f, 0.1f, 0.3f), dir, 0.0f);
        CHECK(on.t == 0.0f);
        CHECK(on.normal == glm::vec3(-1, 0, 0));
    }

    // From a millimeter under its top, a ray or a sphere: the top; from its center, or a point as near its side as its top, where two faces are nearest, none.
    const glm::vec3 east(1, 0, 0);
    for (const float radius : {0.0f, 0.25f}) {
        const Met inside = cast(box, nullptr, at, NONE, glm::vec3(10.2f, 0.499f, 0.3f), east, radius);
        CHECK(inside.t == 0.0f);
        CHECK(inside.normal == glm::vec3(0, 1, 0));
        const Met middle = cast(box, nullptr, at, NONE, at, east, radius);
        CHECK(middle.t == 0.0f);
        CHECK(middle.normal == glm::vec3(0.0f));
        const Met corner = cast(box, nullptr, at, NONE, glm::vec3(10.75f, 0.25f, 0.3f), east, radius);
        CHECK(corner.t == 0.0f);
        CHECK(corner.normal == glm::vec3(0.0f));
    }

    // Turned off every axis, from points on its top placed in the world as a caller places them, a hit of the last cast: into the box or along its face, its top, whichever way the point rounds.
    const glm::quat leaning = glm::angleAxis(0.6f, glm::normalize(glm::vec3(1.0f, 2.0f, 3.0f)));
    const glm::vec3 up = leaning * glm::vec3(0, 1, 0);
    std::mt19937    random(3);
    std::uniform_real_distribution<float> across(-0.9f, 0.9f);
    for (int i = 0; i < 200; ++i) {
        const float u = across(random);
        const float v = 2.0f * across(random);
        const glm::vec3 point = at + leaning * glm::vec3(u, 0.5f, v);
        const Met into = cast(box, nullptr, at, leaning, point, -up, 0.0f, 1.0f);
        CHECK(into.met);
        CHECK(into.t < 1e-5f);
        CHECK_NEAR(into.normal, up, 1e-5f);
        const Met along = cast(box, nullptr, at, leaning, point, leaning * glm::vec3(1, 0, 0), 0.0f, 1.0f);
        CHECK((!along.met || glm::length(along.normal - up) < 1e-5f));
    }

    // From a face's plane, off the box past two of its faces, into the one it reaches last: that face, not the nearer one.
    const glm::vec3 slanting(0.0f, -1.0f, -0.15f);
    const Met past = cast(box, nullptr, at, NONE, glm::vec3(9.0f, 1.5f, 2.2f), slanting, 0.0f);
    CHECK(past.t > 1.0f);
    CHECK_NEAR(past.normal, glm::vec3(0, 0, 1), 1e-5f);

    CHECK(cast(box, nullptr, at, NONE, glm::vec3(10.2f, 0.1f, 0.3f), glm::vec3(1, 0, 0), 0.25f).t == 0.0f);
    // Its center outside, a tenth over the top, within its radius of it.
    sphere = cast(box, nullptr, at, NONE, glm::vec3(10.2f, 0.6f, 0.3f), glm::vec3(1, 0, 0), 0.25f);
    CHECK(sphere.t == 0.0f);
    CHECK_NEAR(sphere.normal, glm::vec3(0, 1, 0), 1e-5f);
    CHECK(!cast(box, nullptr, at, NONE, glm::vec3(0.0f), glm::vec3(1, 0, 0), 0.0f, 8.9f).met);
    CHECK(!cast(box, nullptr, at, NONE, glm::vec3(0.0f), glm::vec3(1, 0, 0), 0.25f, 8.7f).met);
    CHECK(!cast(box, nullptr, at, NONE, glm::vec3(0.0f, 0.6f, 0.0f), glm::vec3(1, 0, 0), 0.0f).met);
    CHECK(!cast(box, nullptr, at, NONE, glm::vec3(0.0f), glm::vec3(-1, 0, 0), 0.0f).met);
}

TEST("a cast of limit zero meets a box, a capsule and triangles only where it starts touching them") {
    const glm::vec3 at(10.0f, 0.0f, 0.0f);
    const glm::vec3 east(1, 0, 0);
    const Part box = boxPart(glm::vec3(1.0f));
    CHECK(cast(box, nullptr, at, NONE, glm::vec3(10.5f, 0.0f, 0.0f), east, 0.0f, 0.0f).t == 0.0f);
    CHECK(cast(box, nullptr, at, NONE, glm::vec3(8.9f, 0.0f, 0.0f), east, 0.25f, 0.0f).t == 0.0f);
    CHECK(!cast(box, nullptr, at, NONE, glm::vec3(8.7f, 0.0f, 0.0f), east, 0.25f, 0.0f).met);

    const Part capsule = capsulePart(0.5f, 1.0f);
    CHECK(cast(capsule, nullptr, at, NONE, glm::vec3(9.4f, 1.2f, 0.0f), east, 0.2f, 0.0f).t == 0.0f);
    CHECK(!cast(capsule, nullptr, at, NONE, glm::vec3(9.2f, 0.0f, 0.0f), east, 0.2f, 0.0f).met);

    const TriangleMesh mesh = gridMesh(10.0f, 5);
    Part triangles;
    triangles.shape = Shape::Triangles;
    const glm::vec3 down(0, -1, 0);
    CHECK(cast(triangles, &mesh, at, NONE, glm::vec3(10.3f, 0.1f, 0.2f), down, 0.25f, 0.0f).t == 0.0f);
    CHECK(!cast(triangles, &mesh, at, NONE, glm::vec3(10.3f, 0.3f, 0.2f), down, 0.25f, 0.0f).met);
}

TEST("a swept sphere past a box's corner meets whichever of the corner's three edges it reaches, as the capsule along that edge does") {
    const Part box = boxPart(glm::vec3(0.5f));
    // Each edge's capsule turned from +Y onto it.
    const glm::quat onto[3] = {
        glm::angleAxis(glm::radians(-90.0f), glm::vec3(0, 0, 1)),
        NONE,
        glm::angleAxis(glm::radians(90.0f), glm::vec3(1, 0, 0)),
    };
    for (int k = 0; k < 3; ++k) {
        // Down the edge from past the corner, drifting in toward it: clear of the corner, onto the edge's side.
        glm::vec3 origin(0.595f);
        origin[k] = 0.8f;
        glm::vec3 dir(-0.05f);
        dir[k] = -1.0f;
        glm::vec3 middle(0.5f);
        middle[k] = 0.0f;
        const Met atEdge = cast(capsulePart(0.1f, 0.5f), nullptr, middle, onto[k], origin, dir, 0.0f);
        const Met atBox  = cast(box, nullptr, glm::vec3(0.0f), NONE, origin, dir, 0.1f);
        REQUIRE(atEdge.met);
        CHECK(atBox.met);
        CHECK_NEAR(atBox.t, atEdge.t, 1e-5f);
        CHECK_NEAR(atBox.normal, atEdge.normal, 1e-4f);
    }
}

TEST("a ray and a swept sphere meet a capsule and a ball at their surface, from inside at once, and not past the limit") {
    const Part capsule = capsulePart(0.5f, 1.0f);
    const glm::vec3 at = glm::vec3(0.0f, 0.0f, 10.0f);

    Met side = cast(capsule, nullptr, at, NONE, glm::vec3(0.0f, 0.3f, 0.0f), glm::vec3(0, 0, 1), 0.0f);
    CHECK_NEAR(side.t, 9.5f, 1e-4f);
    CHECK_NEAR(side.normal, glm::vec3(0, 0, -1), 1e-5f);
    // Its cap, from above, as a sphere of 0.2 swept down.
    Met cap = cast(capsule, nullptr, at, NONE, glm::vec3(0.0f, 10.0f, 10.0f), glm::vec3(0, -1, 0), 0.2f);
    CHECK_NEAR(cap.t, 10.0f - 1.5f - 0.2f, 1e-4f);
    CHECK_NEAR(cap.normal, glm::vec3(0, 1, 0), 1e-5f);
    // Lying along x.
    const glm::quat lying = glm::angleAxis(glm::radians(90.0f), glm::vec3(0, 0, 1));
    Met along = cast(capsule, nullptr, at, lying, glm::vec3(-10.0f, 0.0f, 10.0f), glm::vec3(1, 0, 0), 0.0f);
    CHECK_NEAR(along.t, 8.5f, 1e-4f);

    const Part ball = capsulePart(1.0f, 0.0f);
    const glm::vec3 east(1.0f, 0.0f, 0.0f);
    Met diagonal = cast(ball, nullptr, glm::vec3(0.0f), NONE, glm::vec3(-5.0f, 0.6f, 0.0f), east, 0.0f);
    CHECK_NEAR(diagonal.t, 5.0f - 0.8f, 1e-4f);
    CHECK_NEAR(diagonal.normal, glm::vec3(-0.8f, 0.6f, 0.0f), 1e-4f);

    CHECK(cast(ball, nullptr, glm::vec3(0.0f), NONE, glm::vec3(0.2f, 0.0f, 0.0f), east, 0.0f).t == 0.0f);
    CHECK(!cast(ball, nullptr, glm::vec3(0.0f), NONE, glm::vec3(-5.0f, 0.0f, 0.0f), east, 0.0f, 3.9f).met);
    CHECK(!cast(ball, nullptr, glm::vec3(0.0f), NONE, glm::vec3(-5.0f, 1.01f, 0.0f), east, 0.0f).met);
    CHECK(!cast(capsule, nullptr, at, NONE, glm::vec3(0.0f, 0.3f, 0.0f), glm::vec3(0, 0, 1), 0.0f, 9.4f).met);
}

TEST("a cast from inside a capsule on its axis, or from a ball's center, meets at once with a zero normal") {
    const glm::mat3 basis(1.0f);
    const Part capsule = capsulePart(0.5f, 1.0f);
    const Part ball    = capsulePart(1.0f, 0.0f);
    const std::pair<Part, glm::vec3> starts[] = {
        {capsule, glm::vec3(0.0f, 0.2f, 0.0f)},
        {capsule, glm::vec3(0.0f, 1.0f, 0.0f)},
        {ball, glm::vec3(0.0f)},
    };
    for (const auto& [part, origin] : starts) {
        for (const float radius : {0.0f, 0.25f}) {
            Hit hit{-1.0f, glm::vec3(0.0f, 1.0f, 0.0f)};  // What a caller held before the cast.
            const glm::vec3 east(1.0f, 0.0f, 0.0f);
            CHECK(sweepPart(part, Pose{glm::vec3(0.0f), basis}, Cast{origin, east, radius, 10.0f}, hit));
            CHECK(hit.t == 0.0f);
            CHECK(hit.normal == glm::vec3(0.0f));
        }
    }
}

TEST("a ray or a swept sphere from a ball's or a capsule's surface, as a float places it, pointing in, meets it at once") {
    std::mt19937 random(5);
    std::uniform_real_distribution<float> unit(-1.0f, 1.0f);
    const auto draw = [&] { return glm::vec3(unit(random), unit(random), unit(random)); };
    // A ball, a capsule's wall and its cap, swept by a ray and by a sphere a tenth of their radius.
    for (const float halfHeight : {0.0f, 2.0f}) {
        for (const bool cap : {false, true}) {
            for (const float swept : {0.0f, 0.05f}) {
                const Part part = capsulePart(0.5f, halfHeight);
                int missed = 0;
                for (int i = 0; i < 2000; ++i) {
                    const Pose pose{draw(), glm::mat3(1.0f)};
                    glm::vec3 out = glm::normalize(draw());
                    glm::vec3 center = pose.position;
                    if (halfHeight > 0.0f && cap) {
                        out.y  = std::fabs(out.y) + 0.2f;
                        out    = glm::normalize(out);
                        center += glm::vec3(0.0f, halfHeight, 0.0f);
                    } else if (halfHeight > 0.0f) {
                        out.y  = 0.0f;
                        out    = glm::normalize(out);
                        center += glm::vec3(0.0f, 0.9f * halfHeight * unit(random), 0.0f);
                    }
                    const glm::vec3 in = glm::normalize(-out + 0.6f * draw());
                    if (glm::dot(in, -out) < 0.2f) continue;
                    Hit hit;
                    const Cast from{center + out * (0.5f + swept), in, swept, 10.0f};
                    if (!sweepPart(part, pose, from, hit) || hit.t > 1e-5f) ++missed;
                }
                CHECK(missed == 0);
            }
        }
    }
}

TEST("a cast meets a ball, a capsule's side, a box's edge and a triangle a fraction of a millimeter round with the normal out of it") {
    const glm::vec3 east(1, 0, 0);
    const float r = 0.0002f;
    const glm::vec3 at(1.0f, 0.0f, 0.0f);
    Met hit = cast(capsulePart(r, 0.0f), nullptr, at, NONE, glm::vec3(0.0f), east, 0.0f);
    REQUIRE(hit.met);
    CHECK_NEAR(hit.normal, glm::vec3(-1, 0, 0), 1e-3f);
    hit = cast(capsulePart(r, 1.0f), nullptr, at, NONE, glm::vec3(0.0f, 0.5f, 0.0f), east, 0.0f);
    REQUIRE(hit.met);
    CHECK_NEAR(hit.normal, glm::vec3(-1, 0, 0), 1e-3f);

    // A swept sphere of that radius past a box's edge: the edge, between its two faces.
    const glm::vec3 down(0, -1, 0);
    const glm::vec3 above(0.01f + 0.5f * r, 1.0f, 0.0f);
    hit = cast(boxPart(glm::vec3(0.01f)), nullptr, glm::vec3(0.0f), NONE, above, down, r);
    REQUIRE(hit.met);
    CHECK(hit.normal.x > 0.1f);
    CHECK(hit.normal.y > 0.1f);

    // And starting half its radius over a triangle's face: at once, out of the face.
    const TriangleMesh floor = gridMesh(2.0f, 1);
    Part triangles;
    triangles.shape = Shape::Triangles;
    hit = cast(triangles, &floor, glm::vec3(0.0f), NONE, glm::vec3(0.3f, 0.5f * r, 0.2f), down, r);
    REQUIRE(hit.met);
    CHECK(hit.t == 0.0f);
    CHECK_NEAR(hit.normal, glm::vec3(0, 1, 0), 1e-3f);
}

TEST("a cast a fraction of a millimeter round meets a two-meter capsule's side and cap and box's edge and corner from a meter off where they are, with the normal out of them") {
    // Each passes half the radius off the axis, the end or the edge, so it meets a third of the way round.
    const float r    = 0.0002f;
    const float off  = 0.5f * r;
    const float rise = std::sqrt(0.75f) * r;
    const Part capsule = capsulePart(r, 1.0f);
    const glm::vec3 at(1.0f, 0.0f, 0.0f);
    const glm::vec3 east(1, 0, 0);
    Met hit = cast(capsule, nullptr, at, NONE, glm::vec3(0.0f, 0.5f, off), east, 0.0f);
    REQUIRE(hit.met);
    CHECK_NEAR(hit.t, 1.0f - rise, 0.1f * r);
    CHECK_NEAR(hit.normal, glm::vec3(-std::sqrt(0.75f), 0.0f, 0.5f), 1e-3f);
    hit = cast(capsule, nullptr, at, NONE, glm::vec3(0.0f, 1.0f + off, 0.0f), east, 0.0f);
    REQUIRE(hit.met);
    CHECK_NEAR(hit.t, 1.0f - rise, 0.1f * r);
    CHECK_NEAR(hit.normal, glm::vec3(-std::sqrt(0.75f), 0.5f, 0.0f), 1e-3f);

    // A swept sphere down past the box's edge, then past its corner, half the radius out along both faces.
    const Part box = boxPart(glm::vec3(1.0f));
    const glm::vec3 down(0, -1, 0);
    hit = cast(box, nullptr, glm::vec3(0.0f), NONE, glm::vec3(1.0f + off, 2.0f, 0.0f), down, r);
    REQUIRE(hit.met);
    CHECK_NEAR(hit.t, 1.0f - rise, 0.1f * r);
    CHECK_NEAR(hit.normal, glm::vec3(0.5f, std::sqrt(0.75f), 0.0f), 1e-3f);
    hit = cast(box, nullptr, glm::vec3(0.0f), NONE, glm::vec3(1.0f + off, 2.0f, 1.0f + off), down, r);
    REQUIRE(hit.met);
    CHECK_NEAR(hit.t, 1.0f - std::sqrt(0.5f) * r, 0.1f * r);
    CHECK_NEAR(hit.normal, glm::vec3(0.5f, std::sqrt(0.5f), 0.5f), 1e-3f);
}

TEST("a ray from a kilometer off meets a ball and a capsule where one at hand does, a centimeter inside their edge, and ones a centimeter round, turned any way, within a fiftieth of their radius") {
    // Far off, the solve's terms grow with the distance, and their rounding with them.
    const Part ball    = capsulePart(0.3f, 0.0f);
    const Part capsule = capsulePart(0.3f, 0.5f);
    const glm::vec3 east(1.0f, 0.0f, 0.0f);
    for (const Part& part : {ball, capsule}) {
        for (const float far : {1000.0f, 5000.0f}) {
            const auto from = [&](float z) {
                const glm::vec3 origin(-far, 0.0f, z);
                return cast(part, nullptr, glm::vec3(0.0f), NONE, origin, east, 0.0f, 2.0f * far);
            };
            const Met inside = from(0.29f);
            REQUIRE(inside.met);
            CHECK_NEAR(inside.t, far - std::sqrt(0.3f * 0.3f - 0.29f * 0.29f), 0.01f);
            CHECK(!from(0.31f).met);
        }
    }

    // A centimeter round, turned at random, a kilometer down its own Z, half its radius off: where the exact solve of those floats meets it, in double.
    std::mt19937 random(5);
    const auto unit = [&] { return static_cast<float>(random() % 20001) / 10000.0f - 1.0f; };
    const float r = 0.01f;
    double worstT      = 0.0;
    double worstNormal = 0.0;
    for (const float halfHeight : {0.0f, 1.0f}) {
        for (int i = 0; i < 500; ++i) {
            glm::quat turn;
            for (int k = 0; k < 4; ++k) turn[k] = unit();
            turn.w += 0.01f;
            const glm::mat3 basis = glm::mat3_cast(glm::normalize(turn));
            const glm::vec3 dir = -basis[2];
            const float along = 0.8f * halfHeight * unit();
            const glm::vec3 origin = basis[1] * along + basis[0] * (0.5f * r) - dir * 1000.0f;
            const Pose at{glm::vec3(0.0f), basis};
            Hit hit;
            REQUIRE(sweepPart(capsulePart(r, halfHeight), at, Cast{origin, dir, 0.0f, 2000.0f}, hit));

            // Across the axis; a ball's center is its whole axis.
            const glm::dvec3 axis = halfHeight > 0.0f ? glm::dvec3(basis[1]) : glm::dvec3(0.0);
            const auto across = [&](const glm::dvec3& v) { return v - axis * glm::dot(v, axis); };
            const glm::dvec3 o = across(glm::dvec3(origin));
            const glm::dvec3 d = across(glm::dvec3(dir));
            const double a = glm::dot(d, d);
            const double b = glm::dot(o, d);
            const double c = glm::dot(o, o) - double(r) * r;
            const double t = (-b - std::sqrt(b * b - a * c)) / a;
            const glm::dvec3 normal = glm::normalize(o + d * t);
            worstT      = std::max(worstT, std::abs(hit.t - t) / r);
            worstNormal = std::max(worstNormal, glm::length(glm::dvec3(hit.normal) - normal));
        }
    }
    CHECK(worstT < 0.02);
    CHECK(worstNormal < 0.01);
}

TEST("a ray a few degrees off a short capsule's axis meets its cap, where the cap is") {
    // A centimeter-tall capsule, and a ray down onto its cap from just beside its radius.
    const Part capsule = capsulePart(0.3f, 0.005f);
    const glm::vec3 cap(0.0f, 0.005f, 0.0f);
    const glm::vec3 origin(0.31f, 5.0f, 0.0f);
    const glm::vec3 dir = glm::normalize(glm::vec3(-0.03f, -1.0f, 0.0f));

    const Met hit = cast(capsule, nullptr, glm::vec3(0.0f), NONE, origin, dir, 0.0f);
    REQUIRE(hit.met);
    const glm::vec3 point = origin + dir * hit.t;
    CHECK_NEAR(glm::length(point - cap), 0.3f, 1e-4f);
    CHECK_NEAR(hit.normal, (point - cap) / 0.3f, 1e-3f);
}

TEST("a ray meets a capsule a fifth of a millimeter long at its far cap, as a capsule, not a ball at one end") {
    // A millimeter in radius; the ray meets its upper cap, and passes over a ball at its segment's start.
    const Part capsule = capsulePart(0.001f, 0.0001f);
    const glm::vec3 origin(-0.01f, 0.00105f, 0.0f);
    const Met hit = cast(capsule, nullptr, glm::vec3(0.0f), NONE, origin, glm::vec3(1.0f, 0.0f, 0.0f), 0.0f);
    REQUIRE(hit.met);
    const glm::vec3 point = origin + glm::vec3(hit.t, 0.0f, 0.0f);
    CHECK_NEAR(glm::length(point - glm::vec3(0.0f, 0.0001f, 0.0f)), 0.001f, 1e-6f);
}

TEST("a ray nearly along a capsule twenty meters long meets it where it reaches its radius") {
    // Along X, a centimeter in radius; the ray starts 16 m along it, under a millimeter outside it, and closes on it 3 mm a meter.
    const Part capsule     = capsulePart(0.01f, 10.0f);
    const glm::quat alongX = glm::angleAxis(glm::radians(-90.0f), glm::vec3(0.0f, 0.0f, 1.0f));
    const glm::vec3 origin(6.08239269f, 0.0108208163f, 0.0f);
    const glm::vec3 dir(0.99999547f, -0.00300197327f, 0.0f);
    const Met hit = cast(capsule, nullptr, glm::vec3(0.0f), alongX, origin, dir, 0.0f);
    REQUIRE(hit.met);
    CHECK_NEAR(hit.t, (0.01f - origin.y) / glm::normalize(dir).y, 1e-3f);
}

TEST("a ray from outside a capsule two kilometers long, leaning in on it by a ten-thousandth, meets its side") {
    // It reaches the radius 500 m along, far from either cap.
    const Part capsule = capsulePart(1.0f, 1000.0f);
    const glm::vec3 origin(1.05f, 1100.0f, 0.0f);
    const glm::vec3 dir = glm::normalize(glm::vec3(-0.0001f, -1.0f, 0.0f));
    const Met hit = cast(capsule, nullptr, glm::vec3(0.0f), NONE, origin, dir, 0.0f, 2000.0f);
    REQUIRE(hit.met);
    CHECK_NEAR(hit.t, 500.0f, 0.5f);
    CHECK_NEAR(hit.normal, glm::vec3(1, 0, 0), 1e-4f);
}

TEST("a ray and a swept sphere meet triangles at the face they reach, from either side, and not past the limit") {
    const TriangleMesh mesh = gridMesh(10.0f, 5);
    Part               part;
    part.shape = Shape::Triangles;
    const glm::vec3 at(0.0f, 2.0f, 0.0f);

    Met down = cast(part, &mesh, at, NONE, glm::vec3(0.3f, 7.0f, -0.7f), glm::vec3(0, -1, 0), 0.0f);
    CHECK_NEAR(down.t, 5.0f, 1e-4f);
    CHECK_NEAR(down.normal, glm::vec3(0, 1, 0), 1e-5f);
    Met up = cast(part, &mesh, at, NONE, glm::vec3(0.3f, -3.0f, -0.7f), glm::vec3(0, 1, 0), 0.5f);
    CHECK_NEAR(up.t, 4.5f, 1e-4f);
    CHECK_NEAR(up.normal, glm::vec3(0, -1, 0), 1e-5f);
    // Slanted, and the mesh turned and placed by its body.
    const glm::quat tilted = glm::angleAxis(glm::radians(30.0f), glm::vec3(1, 0, 0));
    Met slanted = cast(part, &mesh, at, tilted, glm::vec3(0.0f, 7.0f, 0.0f), glm::vec3(0, -1, 0), 0.0f);
    CHECK_NEAR(slanted.t, 5.0f, 1e-4f);
    CHECK_NEAR(slanted.normal, tilted * glm::vec3(0, 1, 0), 1e-5f);

    // Touching where it starts.
    CHECK(cast(part, &mesh, at, NONE, glm::vec3(0.3f, 2.2f, -0.7f), glm::vec3(1, 0, 0), 0.5f).t == 0.0f);
    CHECK(!cast(part, &mesh, at, NONE, glm::vec3(0.3f, 7.0f, -0.7f), glm::vec3(0, -1, 0), 0.0f, 4.9f).met);
    CHECK(!cast(part, &mesh, at, NONE, glm::vec3(5.2f, 7.0f, 0.0f), glm::vec3(0, -1, 0), 0.0f).met);
    // A mesh of no triangles meets nothing.
    const TriangleMesh none;
    CHECK(!cast(part, &none, at, NONE, glm::vec3(0.3f, 7.0f, -0.7f), glm::vec3(0, -1, 0), 0.0f).met);
}

TEST("a sphere starting beside a triangle's edge, within its radius, meets it at once out of that edge, at each of the three") {
    // Its front up; beside each edge a tenth of the way along, a tenth of a meter out and a twentieth up.
    const glm::vec3 corner[3] = {{0.0f, 0.0f, 0.0f}, {0.0f, 0.0f, 2.0f}, {2.0f, 0.0f, 0.0f}};
    const TriangleMesh mesh(std::vector<glm::vec3>(corner, corner + 3));
    Part part;
    part.shape = Shape::Triangles;
    for (int i = 0; i < 3; ++i) {
        const glm::vec3 from  = corner[i];
        const glm::vec3 to    = corner[(i + 1) % 3];
        const glm::vec3 along = glm::normalize(to - from);
        const glm::vec3 near  = from + (to - from) * 0.1f;
        glm::vec3 out = near - corner[(i + 2) % 3];
        out = glm::normalize(out - along * glm::dot(out, along));
        const glm::vec3 away = out * 0.1f + glm::vec3(0.0f, 0.05f, 0.0f);
        const glm::vec3 down(0, -1, 0);
        const Met hit = cast(part, &mesh, glm::vec3(0.0f), NONE, near + away, down, 0.25f, 0.0f);
        REQUIRE(hit.met);
        CHECK(hit.t == 0.0f);
        CHECK_NEAR(hit.normal, glm::normalize(away), 1e-4f);
    }
}

TEST("rayMeetsBox tells a ray along an axis or in a face's plane meeting a box, and not one passing it") {
    const glm::vec3 low(-1.0f);
    const glm::vec3 high(1.0f);
    const auto inverse = [](const glm::vec3& dir) { return 1.0f / glm::normalize(dir); };

    CHECK(rayMeetsBox(glm::vec3(-5.0f, 0.0f, 0.0f), inverse({1, 0, 0}), low, high, 10.0f));
    CHECK(!rayMeetsBox(glm::vec3(-5.0f, 0.0f, 0.0f), inverse({1, 0, 0}), low, high, 3.9f));
    CHECK(!rayMeetsBox(glm::vec3(-5.0f, 2.0f, 0.0f), inverse({1, 0, 0}), low, high, 10.0f));
    CHECK(!rayMeetsBox(glm::vec3(5.0f, 0.0f, 0.0f), inverse({1, 0, 0}), low, high, 10.0f));
    // In the plane of a face, along it: a NaN from 0 times infinity rejects nothing.
    CHECK(rayMeetsBox(glm::vec3(-5.0f, 1.0f, 0.0f), inverse({1, 0, 0}), low, high, 10.0f));
    CHECK(rayMeetsBox(glm::vec3(-5.0f, -1.0f, 0.0f), inverse({1, 0, 0}), low, high, 10.0f));
    CHECK(rayMeetsBox(glm::vec3(-5.0f, 1.0f, 1.0f), inverse({1, 0, 0}), low, high, 10.0f));
    CHECK(rayMeetsBox(glm::vec3(0.0f, -5.0f, -1.0f), inverse({0, 1, 0}), low, high, 10.0f));
    CHECK(!rayMeetsBox(glm::vec3(-5.0f, 1.0f, 0.0f), inverse({1, 0, 0}), low, high, 3.9f));
    CHECK(rayMeetsBox(glm::vec3(0.0f), inverse({1, 1, 1}), low, high, 0.1f));
    CHECK(rayMeetsBox(glm::vec3(-3.0f, -3.0f, 0.0f), inverse({1, 1, 0}), low, high, 10.0f));
    CHECK(!rayMeetsBox(glm::vec3(-3.0f, -1.0f, 0.0f), inverse({-1, 1, 0}), low, high, 10.0f));
}

TEST("rayTriangle finds where a line crosses a triangle, ahead or behind, a tenth of a millimeter across too, and nothing beside it or in its plane") {
    const glm::vec3 a(0.0f, 0.0f, 0.0f);
    const glm::vec3 b(2.0f, 0.0f, 0.0f);
    const glm::vec3 c(0.0f, 0.0f, 2.0f);
    float t = -7.0f;
    CHECK(rayTriangle(glm::vec3(0.5f, 3.0f, 0.5f), glm::vec3(0, -1, 0), a, b, c, t));
    CHECK_NEAR(t, 3.0f, 1e-5f);
    CHECK(rayTriangle(glm::vec3(0.5f, 3.0f, 0.5f), glm::vec3(0, 1, 0), a, b, c, t));
    CHECK_NEAR(t, -3.0f, 1e-5f);
    CHECK(rayTriangle(glm::vec3(0.5f, 3.0f, 0.5f), glm::vec3(0, -2, 0), a, b, c, t));
    CHECK_NEAR(t, 1.5f, 1e-5f);
    // A tenth of a millimeter across: the product of its sides is under a float's epsilon.
    const float tiny = 0.0001f;
    const glm::vec3 over(0.25f * tiny, 3.0f, 0.25f * tiny);
    CHECK(rayTriangle(over, glm::vec3(0, -1, 0), a, b * (0.5f * tiny), c * (0.5f * tiny), t));
    CHECK_NEAR(t, 3.0f, 1e-5f);

    t = -7.0f;
    CHECK(!rayTriangle(glm::vec3(1.5f, 3.0f, 1.5f), glm::vec3(0, -1, 0), a, b, c, t));
    CHECK(!rayTriangle(glm::vec3(-0.1f, 3.0f, 0.5f), glm::vec3(0, -1, 0), a, b, c, t));
    CHECK(!rayTriangle(glm::vec3(-1.0f, 0.0f, 0.5f), glm::vec3(1, 0, 0), a, b, c, t));
    CHECK(t == -7.0f);
}

TEST("the tree finds every triangle a brute-force test finds, none twice, handing back under five times as many, and an empty mesh has no tree") {
    std::mt19937           random(5);
    std::vector<glm::vec3> points;
    const auto unit = [&] { return static_cast<float>(random() % 20001) / 10000.0f - 1.0f; };
    for (int i = 0; i < 600; ++i) {
        const glm::vec3 center{unit() * 20.0f, unit() * 3.0f, unit() * 20.0f};
        for (int k = 0; k < 3; ++k) points.push_back(center + glm::vec3{unit(), unit(), unit()} * 0.8f);
    }
    const std::vector<MeshNode> nodes = buildMeshBvh(points);
    REQUIRE(!nodes.empty());

    int missed  = 0;
    int doubled = 0;
    size_t walked   = 0;
    size_t expected = 0;
    for (int query = 0; query < 200; ++query) {
        const glm::vec3 center{unit() * 20.0f, unit() * 3.0f, unit() * 20.0f};
        const glm::vec3 half(std::abs(unit()) * 3.0f + 0.1f);
        std::vector<uint32_t> found;
        queryMeshBvh(nodes, AABB{center - half, center + half}, found);
        const std::set<uint32_t> unique(found.begin(), found.end());
        doubled += static_cast<int>(found.size() - unique.size());

        // And along a segment, as a sweep walks it.
        const glm::vec3 dir = glm::normalize(glm::vec3{unit(), unit() * 0.2f, unit()} + glm::vec3(0.01f));
        std::vector<uint32_t> along;
        queryMeshBvhSegment(nodes, center, dir, 15.0f, 0.3f, along);
        const std::set<uint32_t> alongUnique(along.begin(), along.end());
        doubled += static_cast<int>(along.size() - alongUnique.size());
        walked += found.size() + along.size();

        for (uint32_t triangle = 0; triangle < points.size() / 3; ++triangle) {
            AABB bound = AABB::empty();
            for (int k = 0; k < 3; ++k) bound.expand(points[triangle * 3 + k]);
            const bool inBox = glm::all(glm::lessThanEqual(bound.min, center + half))
                && glm::all(glm::greaterThanEqual(bound.max, center - half));
            if (inBox && !unique.count(triangle)) ++missed;

            // Within 0.3 of the segment: the bound grown by it meets the segment.
            const AABB grown{bound.min - glm::vec3(0.3f), bound.max + glm::vec3(0.3f)};
            const bool near = segmentMeets(center, dir, 15.0f, grown);
            if (near && !alongUnique.count(triangle)) ++missed;
            expected += (inBox ? 1 : 0) + (near ? 1 : 0);
        }
    }
    CHECK(missed == 0);
    CHECK(doubled == 0);
    // A leaf hands back its neighbors too: a few times what the brute force finds, where a walk that culled nothing would hand back the whole mesh.
    CHECK(walked < 5 * expected);

    std::vector<glm::vec3> none;
    CHECK(buildMeshBvh(none).empty());
    std::vector<glm::vec3> partial = {glm::vec3(0.0f), glm::vec3(1.0f)};
    CHECK(buildMeshBvh(partial).empty());
    std::vector<uint32_t> found;
    queryMeshBvh({}, AABB{glm::vec3(-1.0f), glm::vec3(1.0f)}, found);
    CHECK(found.empty());
}

TEST("a part's bound and a body's hold every point the shape routines can return") {
    std::mt19937 random(8);
    const auto unit = [&] { return static_cast<float>(random() % 20001) / 10000.0f - 1.0f; };
    const TriangleMesh mesh = gridMesh(6.0f, 3);
    Part triangles;
    triangles.shape  = Shape::Triangles;
    triangles.center = glm::vec3(1.0f, 2.0f, 3.0f);
    triangles.mesh   = &mesh;
    const std::vector<Part> parts = {
        boxPart(glm::vec3(0.3f, 0.7f, 0.2f), glm::vec3(-1.0f, 0.5f, 0.0f)),
        capsulePart(0.4f, 0.9f, glm::vec3(2.0f, 0.0f, -1.0f)),
        triangles,
    };
    const AABB body = bodyBounds(parts.data(), static_cast<uint32_t>(parts.size()));

    int outside = 0;
    for (const Part& part : parts) {
        const AABB local = partBounds(part);
        SupportShape shape;
        std::vector<glm::vec3> placed;
        if (part.shape == Shape::Box) {
            BoxShape box;
            box.center      = part.center;
            box.halfExtents = part.halfExtents;
            shape           = supportOf(box);
        } else if (part.shape == Shape::Capsule) {
            const glm::vec3 half(0.0f, part.halfHeight, 0.0f);
            shape = supportOf(CapsuleShape{part.center - half, part.center + half, part.radius});
        } else {
            for (uint32_t t = 0; t < mesh.triangleCount(); ++t) {
                glm::vec3 corner[3];
                mesh.corners(t, corner);
                for (const glm::vec3& p : corner) placed.push_back(p + part.center);
            }
            shape = supportOfPoints(placed.data(), static_cast<uint32_t>(placed.size()));
        }
        for (int i = 0; i < 500; ++i) {
            const glm::vec3 p = support(shape, glm::vec3{unit(), unit(), unit()} + glm::vec3(1e-3f));
            const float slack = 1e-5f;
            const bool inPart = glm::all(glm::lessThanEqual(part.center + local.min - slack, p))
                && glm::all(glm::greaterThanEqual(part.center + local.max + slack, p));
            const bool inBody = glm::all(glm::lessThanEqual(body.min - slack, p))
                && glm::all(glm::greaterThanEqual(body.max + slack, p));
            outside += !inPart + !inBody;
        }
    }
    CHECK(outside == 0);
    CHECK(bodyBounds(nullptr, 0).min == glm::vec3(0.0f));
    CHECK(bodyBounds(nullptr, 0).max == glm::vec3(0.0f));
}

TEST("rotationBetween is the spin that turns one orientation into another in a second, the short way round") {
    std::mt19937 random(4);
    const auto unit = [&] { return static_cast<float>(random() % 20001) / 10000.0f - 1.0f; };
    float worst = 0.0f;
    for (int i = 0; i < 500; ++i) {
        const glm::quat from = glm::normalize(glm::quat{unit(), unit(), unit(), unit() + 0.01f});
        const glm::quat to   = glm::normalize(glm::quat{unit(), unit(), unit(), unit() + 0.01f});
        const glm::vec3 spin = rotationBetween(from, to);
        CHECK(glm::length(spin) <= glm::pi<float>() + 1e-4f);
        // Turned by the spin for one second, from reaches to.
        const float     angle = glm::length(spin);
        const glm::quat turn  = angle > 0.0f ? glm::angleAxis(angle, spin / angle) : glm::quat(1, 0, 0, 0);
        const glm::quat got   = turn * from;
        worst = std::max(worst, 1.0f - std::abs(glm::dot(got, to)));
    }
    CHECK(worst < 1e-5f);
    // The short way: a quarter turn back is a quarter turn, not three.
    const glm::quat quarter = glm::angleAxis(glm::radians(90.0f), glm::vec3(0, 1, 0));
    CHECK_NEAR(rotationBetween(quarter, NONE), glm::vec3(0.0f, -glm::half_pi<float>(), 0.0f), 1e-5f);
    CHECK_NEAR(rotationBetween(quarter, -quarter), glm::vec3(0.0f), 1e-6f);
}

TEST("rotationBetween's angle is atan2's within three parts in ten million, and the same bits in every build") {
    double worst = 0.0;
    for (int i = 1; i <= 100000; ++i) {
        const double half    = glm::half_pi<double>() * i / 100000.0;
        const float sine     = static_cast<float>(std::sin(half));
        const float cosine   = static_cast<float>(std::cos(half));
        const glm::vec3 spin = rotationBetween(NONE, glm::quat(cosine, sine, 0.0f, 0.0f));
        const double exact   = 2.0 * std::atan2(static_cast<double>(sine), static_cast<double>(cosine));
        worst = std::max(worst, std::abs(spin.x - exact) / exact);
    }
    CHECK(worst < 3e-7);

    // A pair whose angle the C library's atan2f rounds a bit the other way, on glibc: no build may.
    const glm::quat from(0x1.c8481ep-3f, -0x1.4cc4a2p-1f, -0x1.2af3a6p-1f, -0x1.bad53p-2f);
    const glm::quat to(0x1.7d8a74p-1f, 0x1.92a678p-2f, -0x1.11c774p-1f, -0x1.075e0ep-4f);
    const glm::vec3 spin = rotationBetween(from, to);
    uint32_t bits[3];
    std::memcpy(bits, &spin, sizeof(bits));
    CHECK(bits[0] == 0x3f83c8a6u);
    CHECK(bits[1] == 0x3e9123fcu);
    CHECK(bits[2] == 0x401a2faeu);
}

TEST("turned turns about the spin's axis by its length times the time, its half angle's sine and cosine within two parts in ten million out to 6400 radians, and the same bits in every build") {
    double worst = 0.0;
    for (int i = 0; i <= 200000; ++i) {
        const float half   = static_cast<float>(6400.0 * i / 200000.0);
        const glm::quat q  = turned(NONE, glm::vec3(2.0f, 0.0f, 0.0f), half);
        const double angle = static_cast<double>(half);
        worst = std::max({worst, std::abs(q.w - std::cos(angle)), std::abs(q.x - std::sin(angle))});
    }
    CHECK(worst < 2e-7);
    // Turned back for as long, it is where it began; no spin, or no time, leaves it as it is.
    const glm::quat start = glm::normalize(glm::quat(0.5f, 0.5f, -0.5f, 0.4f));
    const glm::vec3 spin(3.7f, -120.0f, 41.0f);
    CHECK(std::abs(glm::dot(turned(turned(start, spin, 0.25f), spin, -0.25f), start)) > 1.0f - 1e-6f);
    CHECK(turned(start, glm::vec3(0.0f), 1.0f) == start);
    CHECK(turned(start, spin, 0.0f) == start);

    // A turn the C library's sine and cosine round a bit the other way, on glibc: no build may.
    const glm::vec3 rounded(-0x1.486666p+7f, -0x1.506666p+7f, -0x1.0028f4p+5f);
    const glm::quat q = turned(glm::quat(0.5f, 0.5f, -0.5f, 0.5f), rounded, 1.0f / 64.0f);
    uint32_t bits[4];
    std::memcpy(bits, &q, sizeof(bits));
    CHECK(bits[0] == 0xbf608498u);
    CHECK(bits[1] == 0x3d883270u);
    CHECK(bits[2] == 0x3eefe9ffu);
    CHECK(bits[3] == 0xbda95c08u);
}

TEST("a height grid finds every square a brute-force test finds, by a box or along a segment, none twice, handing back under twice as many") {
    const HeightGrid grid(hills(41, 0.5f), 41, 0.5f);
    REQUIRE(grid.triangleCount() == 2 * 40 * 40);
    CHECK(grid.serial() != 0);
    std::mt19937 random(9);
    const auto unit = [&] { return static_cast<float>(random() % 20001) / 10000.0f - 1.0f; };
    int missed  = 0;
    int doubled = 0;
    size_t walked   = 0;
    size_t expected = 0;
    for (int query = 0; query < 200; ++query) {
        const glm::vec3 center{unit() * 12.0f, unit() * 0.5f, unit() * 12.0f};
        const glm::vec3 half(std::abs(unit()) * 2.0f + 0.05f);
        std::vector<uint32_t> found;
        grid.trianglesIn(AABB{center - half, center + half}, found);
        const std::set<uint32_t> unique(found.begin(), found.end());
        doubled += static_cast<int>(found.size() - unique.size());

        const glm::vec3 dir = glm::normalize(glm::vec3{unit(), unit() * 0.2f, unit()} + glm::vec3(0.01f));
        std::vector<uint32_t> along;
        grid.trianglesAlong(center, dir, 15.0f, 0.3f, along);
        const std::set<uint32_t> alongUnique(along.begin(), along.end());
        doubled += static_cast<int>(along.size() - alongUnique.size());
        walked += found.size() + along.size();

        for (uint32_t triangle = 0; triangle < grid.triangleCount(); ++triangle) {
            glm::vec3 corner[3];
            grid.corners(triangle, corner);
            AABB bound = AABB::empty();
            for (const glm::vec3& p : corner) bound.expand(p);
            const bool inBox = glm::all(glm::lessThanEqual(bound.min, center + half))
                && glm::all(glm::greaterThanEqual(bound.max, center - half));
            if (inBox && !unique.count(triangle)) ++missed;

            const AABB grown{bound.min - glm::vec3(0.3f), bound.max + glm::vec3(0.3f)};
            const bool near = segmentMeets(center, dir, 15.0f, grown);
            if (near && !alongUnique.count(triangle)) ++missed;
            expected += (inBox ? 1 : 0) + (near ? 1 : 0);
        }
    }
    CHECK(missed == 0);
    CHECK(doubled == 0);
    // A grid's squares are its cells, so it hands back little more than the brute force finds.
    CHECK(walked < 2 * expected);

    std::vector<uint32_t> none;
    HeightGrid().trianglesIn(AABB{glm::vec3(-1.0f), glm::vec3(1.0f)}, none);
    CHECK(none.empty());
    // A box over the hills finds no square, however many lie under it.
    grid.trianglesIn(AABB{glm::vec3(-5.0f, 50.0f, -5.0f), glm::vec3(5.0f, 51.0f, 5.0f)}, none);
    CHECK(none.empty());
    CHECK(HeightGrid().serial() == 0);
}

TEST("a cast at a height grid meets what a cast at the mesh of its triangles meets") {
    const HeightGrid   grid(hills(41, 0.5f), 41, 0.5f);
    const TriangleMesh mesh = meshOf(grid);
    Part ground;
    ground.shape = Shape::HeightGrid;
    ground.grid  = &grid;
    Part triangles;
    triangles.shape = Shape::Triangles;
    triangles.mesh  = &mesh;
    CHECK(partBounds(ground).min == partBounds(triangles).min);
    CHECK(partBounds(ground).max == partBounds(triangles).max);

    std::mt19937 random(11);
    const auto unit = [&] { return static_cast<float>(random() % 20001) / 10000.0f - 1.0f; };
    const glm::quat turned = glm::angleAxis(0.4f, glm::normalize(glm::vec3(0.2f, 1.0f, 0.1f)));
    const glm::vec3 at(1.0f, 0.0f, -2.0f);
    int disagree = 0;
    for (int i = 0; i < 400; ++i) {
        const glm::vec3 origin{unit() * 12.0f, 1.0f + std::abs(unit()) * 3.0f, unit() * 12.0f};
        const glm::vec3 dir{unit(), -1.0f, unit()};
        const float radius = i % 2 ? 0.0f : 0.2f;
        const Met onGrid   = cast(ground, nullptr, at, turned, origin, dir, radius, 20.0f);
        const Met onMesh   = cast(triangles, nullptr, at, turned, origin, dir, radius, 20.0f);
        if (onGrid.met != onMesh.met) {
            ++disagree;
        } else if (onGrid.met) {
            const float gap  = std::abs(onGrid.t - onMesh.t);
            const float turn = glm::length(onGrid.normal - onMesh.normal);
            if (gap > 1e-4f || turn > 1e-3f) ++disagree;
        }
    }
    CHECK(disagree == 0);
}

TEST("a height grid stands its heights row by row about its center, each square split from its first corner to its far one, and a move leaves none behind") {
    // Three points a side, 2 m apart: the corner at i = 2, j = 0 raised a meter, at x = 2, z = -2.
    std::vector<float> heights(9, 0.0f);
    heights[2] = 1.0f;
    HeightGrid grid(heights, 3, 2.0f);
    CHECK(grid.bounds().min == glm::vec3(-2.0f, 0.0f, -2.0f));
    CHECK(grid.bounds().max == glm::vec3(2.0f, 1.0f, 2.0f));
    Part ground;
    ground.shape = Shape::HeightGrid;
    ground.grid  = &grid;
    // Square (1, 0) splits from (0, -2) to (2, 0): the raised corner is only in its triangle on the -z side of that line.
    const glm::vec3 down(0, -1, 0);
    const Met near = cast(ground, nullptr, glm::vec3(0.0f), NONE, glm::vec3(1.8f, 5.0f, -1.8f), down, 0.0f);
    const Met far  = cast(ground, nullptr, glm::vec3(0.0f), NONE, glm::vec3(0.2f, 5.0f, -0.2f), down, 0.0f);
    REQUIRE(near.met);
    REQUIRE(far.met);
    CHECK_NEAR(near.t, 5.0f - 0.8f, 1e-4f);
    CHECK_NEAR(far.t, 5.0f, 1e-4f);
    CHECK(near.normal.y > 0.0f);

    const uint64_t serial = grid.serial();
    const HeightGrid moved(std::move(grid));
    CHECK(moved.serial() == serial);
    CHECK(moved.triangleCount() == 8);
    CHECK(grid.serial() == 0);
    CHECK(grid.triangleCount() == 0);
    CHECK(HeightGrid(heights, 3, 2.0f).serial() != serial);
}

TEST("a height grid holds at most its heights and a twentieth more") {
    // The size of the lab's terrain, 512 squares a side: as a mesh of its triangles and their tree, 22.5 MB; as a grid, its heights' 1.05 MB and 32 KB of blocks.
    const uint32_t resolution = 513;
    const HeightGrid grid(hills(resolution, 1.0f), resolution, 1.0f);
    const size_t heights = static_cast<size_t>(resolution) * resolution * sizeof(float);
    CHECK(grid.bytes() * 20 <= heights * 21);
}

TEST("a mesh holds its corners and its tree, at most a node a triangle, and none of the room either grew in") {
    const HeightGrid grid(hills(41, 0.5f), 41, 0.5f);
    std::vector<glm::vec3> points;
    points.reserve(grid.triangleCount() * 3 * 4);
    for (uint32_t triangle = 0; triangle < grid.triangleCount(); ++triangle) {
        glm::vec3 corner[3];
        grid.corners(triangle, corner);
        points.insert(points.end(), corner, corner + 3);
    }
    const size_t corners = points.size() * sizeof(glm::vec3);
    std::vector<glm::vec3> copy = points;
    const size_t nodes = buildMeshBvh(copy).size();
    const TriangleMesh mesh(std::move(points));
    CHECK(nodes <= mesh.triangleCount());
    CHECK(mesh.bytes() == corners + nodes * sizeof(MeshNode));
}
