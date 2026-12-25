// Rays and spheres cast at parts, the tests of a ray against a box and a triangle, the tree of a mesh, bounds, and the turn between two orientations.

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

#include "vkm_log/assert.h"

#include "vkm_physics/detail/mesh_bvh.h"
#include "vkm_physics/detail/support.h"
#include "vkm_physics/geometry/bounds.h"
#include "vkm_physics/geometry/rotation.h"
#include "vkm_physics/geometry/triangle.h"
#include "vkm_physics/sweep.h"

#include "vkm_test/check.h"
#include "vkm_test/scratch.h"
#include "world.h"

using namespace Vkm::Physics;
using namespace Vkm::PhysicsTest;
using Vkm::Test::Ended;
using Vkm::Test::inChild;
using Vkm::Test::skip;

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
    // So that the center of its part lies at @p center.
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

// Whether a segment passes through a box: the stretches it spends between each pair of faces must overlap. No component of its direction may be zero.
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

TEST("a ray or a swept sphere hits a box at the right distance and with the normal of the face it meets") {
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

    // Turned by a quarter about Y, the box shows the ray its long side.
    const glm::quat turned = glm::angleAxis(glm::radians(90.0f), glm::vec3(0, 1, 0));
    ray = cast(box, nullptr, at, turned, glm::vec3(0.0f), glm::vec3(1, 0, 0), 0.0f);
    CHECK_NEAR(ray.t, 8.0f, 1e-4f);
    CHECK_NEAR(ray.normal, glm::vec3(-1, 0, 0), 1e-5f);

    // Past the edge of its top, by less than the sphere's radius, so that the edge stops it.
    sphere = cast(box, nullptr, at, NONE, glm::vec3(11.1f, 5.0f, 0.0f), glm::vec3(0, -1, 0), 0.25f);
    CHECK(sphere.met);
    CHECK(sphere.t > 4.25f);
    CHECK(sphere.t < 4.5f);

    // A cast that starts on a face hits it at once, with the normal of that face, wherever it heads.
    for (const glm::vec3& dir : {glm::vec3(1, 0, 0), glm::vec3(-1, 0, 0), glm::vec3(0, 0, 1)}) {
        const Met on = cast(box, nullptr, at, NONE, glm::vec3(9.0f, 0.1f, 0.3f), dir, 0.0f);
        CHECK(on.t == 0.0f);
        CHECK(on.normal == glm::vec3(-1, 0, 0));
    }

    // A cast that starts a millimeter below the top hits the top. Where two faces are nearest, the normal is zero.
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

    // The casts start from points on the top, as a caller starts from the hit of its last cast. Whichever way the point was rounded, a cast into the box must hit the top, and one along its face the top or nothing.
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

    // The ray starts in the plane of one face, outside two faces of the box. It hits the face it reaches last and not the nearer one.
    const glm::vec3 slanting(0.0f, -1.0f, -0.15f);
    const Met past = cast(box, nullptr, at, NONE, glm::vec3(9.0f, 1.5f, 2.2f), slanting, 0.0f);
    CHECK(past.t > 1.0f);
    CHECK_NEAR(past.normal, glm::vec3(0, 0, 1), 1e-5f);

    CHECK(cast(box, nullptr, at, NONE, glm::vec3(10.2f, 0.1f, 0.3f), glm::vec3(1, 0, 0), 0.25f).t == 0.0f);
    // The center starts outside, a tenth of a meter above the top, which is less than the radius.
    sphere = cast(box, nullptr, at, NONE, glm::vec3(10.2f, 0.6f, 0.3f), glm::vec3(1, 0, 0), 0.25f);
    CHECK(sphere.t == 0.0f);
    CHECK_NEAR(sphere.normal, glm::vec3(0, 1, 0), 1e-5f);
    CHECK(!cast(box, nullptr, at, NONE, glm::vec3(0.0f), glm::vec3(1, 0, 0), 0.0f, 8.9f).met);
    CHECK(!cast(box, nullptr, at, NONE, glm::vec3(0.0f), glm::vec3(1, 0, 0), 0.25f, 8.7f).met);
    CHECK(!cast(box, nullptr, at, NONE, glm::vec3(0.0f, 0.6f, 0.0f), glm::vec3(1, 0, 0), 0.0f).met);
    CHECK(!cast(box, nullptr, at, NONE, glm::vec3(0.0f), glm::vec3(-1, 0, 0), 0.0f).met);
}

TEST("a cast with a limit of zero hits only what it already touches where it starts") {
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

TEST("a swept sphere that passes the corner of a box hits whichever edge it reaches") {
    const Part box = boxPart(glm::vec3(0.5f));
    // A rotation for each edge that turns a capsule from the Y axis onto it.
    const glm::quat onto[3] = {
        glm::angleAxis(glm::radians(-90.0f), glm::vec3(0, 0, 1)),
        NONE,
        glm::angleAxis(glm::radians(90.0f), glm::vec3(1, 0, 0)),
    };
    for (int k = 0; k < 3; ++k) {
        // Down along the edge from past the corner, closing in on it slowly, so that it misses the corner and meets the side of the edge.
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

TEST("a ray that slants by less than a float's epsilon meets the box it reaches") {
    // Over 900 m a slant of a ten-millionth brings it 0.09 mm down, into the box's side. Such a slant once counted as none.
    const Part box = boxPart(glm::vec3(0.5f));
    const Met ray  = cast(box, nullptr, glm::vec3(0.0f), NONE, glm::vec3(-900.0f, 0.50005f, 0.0f), glm::vec3(1.0f, -1e-7f, 0.0f), 0.0f, 1000.0f);
    CHECK(ray.met);
    CHECK_NEAR(ray.t, 899.5f, 1e-3f);
    CHECK_NEAR(ray.normal, glm::vec3(-1, 0, 0), 1e-5f);
}

TEST("a ray or a swept sphere hits a capsule or a ball at its surface, unless that is past the limit") {
    const Part capsule = capsulePart(0.5f, 1.0f);
    const glm::vec3 at = glm::vec3(0.0f, 0.0f, 10.0f);

    Met side = cast(capsule, nullptr, at, NONE, glm::vec3(0.0f, 0.3f, 0.0f), glm::vec3(0, 0, 1), 0.0f);
    CHECK_NEAR(side.t, 9.5f, 1e-4f);
    CHECK_NEAR(side.normal, glm::vec3(0, 0, -1), 1e-5f);
    // The capsule's round end.
    Met cap = cast(capsule, nullptr, at, NONE, glm::vec3(0.0f, 10.0f, 10.0f), glm::vec3(0, -1, 0), 0.2f);
    CHECK_NEAR(cap.t, 10.0f - 1.5f - 0.2f, 1e-4f);
    CHECK_NEAR(cap.normal, glm::vec3(0, 1, 0), 1e-5f);
    // The capsule lies along X.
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

TEST("a cast from the axis of a capsule or the center of a ball hits at once with a zero normal") {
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
            Hit hit{-1.0f, glm::vec3(0.0f, 1.0f, 0.0f)};  // What the caller's hit held before the cast
            const glm::vec3 east(1.0f, 0.0f, 0.0f);
            CHECK(sweepPart(part, Pose{glm::vec3(0.0f), basis}, Cast{origin, east, radius, 10.0f}, hit));
            CHECK(hit.t == 0.0f);
            CHECK(hit.normal == glm::vec3(0.0f));
        }
    }
}

TEST("a cast that starts on the surface of a ball or a capsule and points inward hits at once") {
    std::mt19937 random(5);
    std::uniform_real_distribution<float> unit(-1.0f, 1.0f);
    const auto draw = [&] { return glm::vec3(unit(random), unit(random), unit(random)); };
    // A ball, the wall of a capsule and its round end, each hit by a ray and by a sphere of a tenth of their radius.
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

TEST("a cast hits shapes a fraction of a millimeter thick with the normal out of them") {
    const glm::vec3 east(1, 0, 0);
    const float r = 0.0002f;
    const glm::vec3 at(1.0f, 0.0f, 0.0f);
    Met hit = cast(capsulePart(r, 0.0f), nullptr, at, NONE, glm::vec3(0.0f), east, 0.0f);
    REQUIRE(hit.met);
    CHECK_NEAR(hit.normal, glm::vec3(-1, 0, 0), 1e-3f);
    hit = cast(capsulePart(r, 1.0f), nullptr, at, NONE, glm::vec3(0.0f, 0.5f, 0.0f), east, 0.0f);
    REQUIRE(hit.met);
    CHECK_NEAR(hit.normal, glm::vec3(-1, 0, 0), 1e-3f);

    // A sphere of that radius swept past the edge of a box hits the edge, between its two faces.
    const glm::vec3 down(0, -1, 0);
    const glm::vec3 above(0.01f + 0.5f * r, 1.0f, 0.0f);
    hit = cast(boxPart(glm::vec3(0.01f)), nullptr, glm::vec3(0.0f), NONE, above, down, r);
    REQUIRE(hit.met);
    CHECK(hit.normal.x > 0.1f);
    CHECK(hit.normal.y > 0.1f);

    // A sphere that starts half its radius above the face of a triangle hits it at once, along the normal of the face.
    const TriangleMesh floor = gridMesh(2.0f, 1);
    Part triangles;
    triangles.shape = Shape::Triangles;
    hit = cast(triangles, &floor, glm::vec3(0.0f), NONE, glm::vec3(0.3f, 0.5f * r, 0.2f), down, r);
    REQUIRE(hit.met);
    CHECK(hit.t == 0.0f);
    CHECK_NEAR(hit.normal, glm::vec3(0, 1, 0), 1e-3f);
}

TEST("a cast from a meter away hits a very thin shape exactly where it is") {
    // Each cast passes the axis, the end or the edge at half the radius, so the normal where it hits leans 30 degrees off the cast.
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

    // Past the edge of the box and then past its corner, off by half its radius along each face.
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

TEST("a ray from a kilometer away hits a ball or a capsule where a ray from nearby does") {
    // Far away, the numbers in the solve grow with the distance, and so does their rounding.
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

    // The ray comes down their own Z axis from a kilometer away, half their radius off. The hit must lie where the exact solution, worked out in double, puts it.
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

            // The part across the axis. A ball has no axis, so its center takes that place.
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

TEST("a ray almost along the axis of a short capsule hits the round end where it is") {
    // Its segment is one centimeter long. The ray comes down onto its round end from just outside its radius.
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

TEST("a ray hits a capsule a fifth of a millimeter long as a capsule and not as a ball") {
    // The ray hits its upper end and passes over a ball placed at the start of its segment.
    const Part capsule = capsulePart(0.001f, 0.0001f);
    const glm::vec3 origin(-0.01f, 0.00105f, 0.0f);
    const Met hit = cast(capsule, nullptr, glm::vec3(0.0f), NONE, origin, glm::vec3(1.0f, 0.0f, 0.0f), 0.0f);
    REQUIRE(hit.met);
    const glm::vec3 point = origin + glm::vec3(hit.t, 0.0f, 0.0f);
    CHECK_NEAR(glm::length(point - glm::vec3(0.0f, 0.0001f, 0.0f)), 0.001f, 1e-6f);
}

TEST("a ray almost along a capsule 20 m long hits it where it reaches the side") {
    // The ray starts 16 m along the capsule, less than a millimeter outside it, and closes in by 3 mm for each meter.
    const Part capsule     = capsulePart(0.01f, 10.0f);
    const glm::quat alongX = glm::angleAxis(glm::radians(-90.0f), glm::vec3(0.0f, 0.0f, 1.0f));
    const glm::vec3 origin(6.08239269f, 0.0108208163f, 0.0f);
    const glm::vec3 dir(0.99999547f, -0.00300197327f, 0.0f);
    const Met hit = cast(capsule, nullptr, glm::vec3(0.0f), alongX, origin, dir, 0.0f);
    REQUIRE(hit.met);
    CHECK_NEAR(hit.t, (0.01f - origin.y) / glm::normalize(dir).y, 1e-3f);
}

TEST("a ray that leans very slightly toward a capsule 2 km long hits its side") {
    // The ray reaches the capsule's wall after 500 m, far from both ends.
    const Part capsule = capsulePart(1.0f, 1000.0f);
    const glm::vec3 origin(1.05f, 1100.0f, 0.0f);
    const glm::vec3 dir = glm::normalize(glm::vec3(-0.0001f, -1.0f, 0.0f));
    const Met hit = cast(capsule, nullptr, glm::vec3(0.0f), NONE, origin, dir, 0.0f, 2000.0f);
    REQUIRE(hit.met);
    CHECK_NEAR(hit.t, 500.0f, 0.5f);
    CHECK_NEAR(hit.normal, glm::vec3(1, 0, 0), 1e-4f);
}

TEST("a ray or a swept sphere hits a mesh from either side, unless that is past the limit") {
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
    // Turned by its body, so the ray meets it at a slant.
    const glm::quat tilted = glm::angleAxis(glm::radians(30.0f), glm::vec3(1, 0, 0));
    Met slanted = cast(part, &mesh, at, tilted, glm::vec3(0.0f, 7.0f, 0.0f), glm::vec3(0, -1, 0), 0.0f);
    CHECK_NEAR(slanted.t, 5.0f, 1e-4f);
    CHECK_NEAR(slanted.normal, tilted * glm::vec3(0, 1, 0), 1e-5f);

    // The sphere touches the mesh where it starts.
    CHECK(cast(part, &mesh, at, NONE, glm::vec3(0.3f, 2.2f, -0.7f), glm::vec3(1, 0, 0), 0.5f).t == 0.0f);
    CHECK(!cast(part, &mesh, at, NONE, glm::vec3(0.3f, 7.0f, -0.7f), glm::vec3(0, -1, 0), 0.0f, 4.9f).met);
    CHECK(!cast(part, &mesh, at, NONE, glm::vec3(5.2f, 7.0f, 0.0f), glm::vec3(0, -1, 0), 0.0f).met);
    const TriangleMesh none;
    CHECK(!cast(part, &none, at, NONE, glm::vec3(0.3f, 7.0f, -0.7f), glm::vec3(0, -1, 0), 0.0f).met);
}

TEST("a sphere that starts beside an edge of a triangle and touches it hits that edge at once") {
    // The sphere starts beside each edge, a tenth of the way along it, a tenth of a meter out and a twentieth of a meter up.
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

TEST("rayMeetsBox is right for a ray along an axis and for one in the plane of a face") {
    const glm::vec3 low(-1.0f);
    const glm::vec3 high(1.0f);
    const auto inverse = [](const glm::vec3& dir) { return 1.0f / glm::normalize(dir); };

    CHECK(rayMeetsBox(glm::vec3(-5.0f, 0.0f, 0.0f), inverse({1, 0, 0}), low, high, 10.0f));
    CHECK(!rayMeetsBox(glm::vec3(-5.0f, 0.0f, 0.0f), inverse({1, 0, 0}), low, high, 3.9f));
    CHECK(!rayMeetsBox(glm::vec3(-5.0f, 2.0f, 0.0f), inverse({1, 0, 0}), low, high, 10.0f));
    CHECK(!rayMeetsBox(glm::vec3(5.0f, 0.0f, 0.0f), inverse({1, 0, 0}), low, high, 10.0f));
    // A ray in the plane of a face gives a NaN, from 0 times infinity, which must reject nothing.
    CHECK(rayMeetsBox(glm::vec3(-5.0f, 1.0f, 0.0f), inverse({1, 0, 0}), low, high, 10.0f));
    CHECK(rayMeetsBox(glm::vec3(-5.0f, -1.0f, 0.0f), inverse({1, 0, 0}), low, high, 10.0f));
    CHECK(rayMeetsBox(glm::vec3(-5.0f, 1.0f, 1.0f), inverse({1, 0, 0}), low, high, 10.0f));
    CHECK(rayMeetsBox(glm::vec3(0.0f, -5.0f, -1.0f), inverse({0, 1, 0}), low, high, 10.0f));
    CHECK(!rayMeetsBox(glm::vec3(-5.0f, 1.0f, 0.0f), inverse({1, 0, 0}), low, high, 3.9f));
    CHECK(rayMeetsBox(glm::vec3(0.0f), inverse({1, 1, 1}), low, high, 0.1f));
    CHECK(rayMeetsBox(glm::vec3(-3.0f, -3.0f, 0.0f), inverse({1, 1, 0}), low, high, 10.0f));
    CHECK(!rayMeetsBox(glm::vec3(-3.0f, -1.0f, 0.0f), inverse({-1, 1, 0}), low, high, 10.0f));
}

TEST("rayTriangle finds where a line crosses a triangle, ahead or behind, also a very small one") {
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
    // For a triangle a tenth of a millimeter across, the product of its sides is smaller than a float's epsilon.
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

TEST("the tree of a mesh finds every triangle near a box or a segment, and each only once") {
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

        // The same along a segment, as a sweep searches the tree.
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

            // Within 0.3 of the segment when the segment passes through its bound grown by that much.
            const AABB grown{bound.min - glm::vec3(0.3f), bound.max + glm::vec3(0.3f)};
            const bool near = segmentMeets(center, dir, 15.0f, grown);
            if (near && !alongUnique.count(triangle)) ++missed;
            expected += (inBox ? 1 : 0) + (near ? 1 : 0);
        }
    }
    CHECK(missed == 0);
    CHECK(doubled == 0);
    // A leaf brings its neighbors along, so the tree returns a few times what testing every triangle finds.
    CHECK(walked < 5 * expected);

    std::vector<glm::vec3> none;
    CHECK(buildMeshBvh(none).empty());
    std::vector<glm::vec3> partial = {glm::vec3(0.0f), glm::vec3(1.0f)};
    CHECK(buildMeshBvh(partial).empty());
    std::vector<uint32_t> found;
    queryMeshBvh({}, AABB{glm::vec3(-1.0f), glm::vec3(1.0f)}, found);
    CHECK(found.empty());
}

TEST("the bounds of a part and of a body hold every point of their shapes") {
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

TEST("rotationBetween gives the spin that turns one rotation into another in a second, the short way") {
    std::mt19937 random(4);
    const auto unit = [&] { return static_cast<float>(random() % 20001) / 10000.0f - 1.0f; };
    float worst = 0.0f;
    for (int i = 0; i < 500; ++i) {
        const glm::quat from = glm::normalize(glm::quat{unit(), unit(), unit(), unit() + 0.01f});
        const glm::quat to   = glm::normalize(glm::quat{unit(), unit(), unit(), unit() + 0.01f});
        const glm::vec3 spin = rotationBetween(from, to);
        CHECK(glm::length(spin) <= glm::pi<float>() + 1e-4f);
        // Turned by this spin for one second, from must become to.
        const float     angle = glm::length(spin);
        const glm::quat turn  = angle > 0.0f ? glm::angleAxis(angle, spin / angle) : glm::quat(1, 0, 0, 0);
        const glm::quat got   = turn * from;
        worst = std::max(worst, 1.0f - std::abs(glm::dot(got, to)));
    }
    CHECK(worst < 1e-5f);
    // The shorter way: a quarter turn back stays a quarter turn.
    const glm::quat quarter = glm::angleAxis(glm::radians(90.0f), glm::vec3(0, 1, 0));
    CHECK_NEAR(rotationBetween(quarter, NONE), glm::vec3(0.0f, -glm::half_pi<float>(), 0.0f), 1e-5f);
    CHECK_NEAR(rotationBetween(quarter, -quarter), glm::vec3(0.0f), 1e-6f);
}

TEST("rotationBetween is accurate, and gives the same bits in every build") {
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

    // For this pair the atan2f of a common C library rounds the angle one bit differently, which no build may do.
    const glm::quat from(0x1.c8481ep-3f, -0x1.4cc4a2p-1f, -0x1.2af3a6p-1f, -0x1.bad53p-2f);
    const glm::quat to(0x1.7d8a74p-1f, 0x1.92a678p-2f, -0x1.11c774p-1f, -0x1.075e0ep-4f);
    const glm::vec3 spin = rotationBetween(from, to);
    uint32_t bits[3];
    std::memcpy(bits, &spin, sizeof(bits));
    CHECK(bits[0] == 0x3f83c8a6u);
    CHECK(bits[1] == 0x3e9123fcu);
    CHECK(bits[2] == 0x401a2faeu);
}

TEST("turned is accurate even after many turns, and gives the same bits in every build") {
    double worst = 0.0;
    for (int i = 0; i <= 200000; ++i) {
        const float half   = static_cast<float>(6400.0 * i / 200000.0);
        const glm::quat q  = turned(NONE, glm::vec3(2.0f, 0.0f, 0.0f), half);
        const double angle = static_cast<double>(half);
        worst = std::max({worst, std::abs(q.w - std::cos(angle)), std::abs(q.x - std::sin(angle))});
    }
    CHECK(worst < 2e-7);
    // Turned back for the same time, it is where it started.
    const glm::quat start = glm::normalize(glm::quat(0.5f, 0.5f, -0.5f, 0.4f));
    const glm::vec3 spin(3.7f, -120.0f, 41.0f);
    CHECK(std::abs(glm::dot(turned(turned(start, spin, 0.25f), spin, -0.25f), start)) > 1.0f - 1e-6f);
    CHECK(turned(start, glm::vec3(0.0f), 1.0f) == start);
    CHECK(turned(start, spin, 0.0f) == start);

    // For this turn the sine and cosine of a common C library round one bit differently, which no build may do.
    const glm::vec3 rounded(-0x1.486666p+7f, -0x1.506666p+7f, -0x1.0028f4p+5f);
    const glm::quat q = turned(glm::quat(0.5f, 0.5f, -0.5f, 0.5f), rounded, 1.0f / 64.0f);
    uint32_t bits[4];
    std::memcpy(bits, &q, sizeof(bits));
    CHECK(bits[0] == 0xbf608498u);
    CHECK(bits[1] == 0x3d883270u);
    CHECK(bits[2] == 0x3eefe9ffu);
    CHECK(bits[3] == 0xbda95c08u);
}

TEST("a height grid finds every square near a box or a segment, and each only once") {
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
    // The grid tests the bound of each square, so it returns little more than testing every triangle finds.
    CHECK(walked < 2 * expected);

    std::vector<uint32_t> none;
    HeightGrid().trianglesIn(AABB{glm::vec3(-1.0f), glm::vec3(1.0f)}, none);
    CHECK(none.empty());
    // A box above the hills finds no square, however many lie below it.
    grid.trianglesIn(AABB{glm::vec3(-5.0f, 50.0f, -5.0f), glm::vec3(5.0f, 51.0f, 5.0f)}, none);
    CHECK(none.empty());
    CHECK(HeightGrid().serial() == 0);
}

TEST("a cast hits a height grid where it hits a mesh of the same triangles") {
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

TEST("a height grid lays out its heights row by row around its center") {
    // Three points a side, 2 m apart. The corner at x = 2, z = -2 is one meter higher.
    std::vector<float> heights(9, 0.0f);
    heights[2] = 1.0f;
    const HeightGrid grid(heights, 3, 2.0f);
    CHECK(grid.bounds().min == glm::vec3(-2.0f, 0.0f, -2.0f));
    CHECK(grid.bounds().max == glm::vec3(2.0f, 1.0f, 2.0f));
    Part ground;
    ground.shape = Shape::HeightGrid;
    ground.grid  = &grid;
    // Square (1, 0) is split from (0, -2) to (2, 0), so the raised corner belongs only to the triangle on the -Z side of that line.
    const glm::vec3 down(0, -1, 0);
    const Met near = cast(ground, nullptr, glm::vec3(0.0f), NONE, glm::vec3(1.8f, 5.0f, -1.8f), down, 0.0f);
    const Met far  = cast(ground, nullptr, glm::vec3(0.0f), NONE, glm::vec3(0.2f, 5.0f, -0.2f), down, 0.0f);
    REQUIRE(near.met);
    REQUIRE(far.met);
    CHECK_NEAR(near.t, 5.0f - 0.8f, 1e-4f);
    CHECK_NEAR(far.t, 5.0f, 1e-4f);
    CHECK(near.normal.y > 0.0f);
}

TEST("a height grid that is moved takes its serial number along and leaves an empty grid behind") {
    const std::vector<float> heights(9, 0.0f);
    HeightGrid grid(heights, 3, 2.0f);
    const uint64_t serial = grid.serial();
    const HeightGrid moved(std::move(grid));
    CHECK(moved.serial() == serial);
    CHECK(moved.triangleCount() == 8);
    CHECK(grid.serial() == 0);
    CHECK(grid.triangleCount() == 0);
    CHECK(HeightGrid(heights, 3, 2.0f).serial() != serial);
}

TEST("every mesh has a serial number of its own, and a mesh emptied by a move has none") {
    std::vector<uint64_t> serials;
    for (int i = 0; i < 4; ++i) serials.push_back(gridMesh(2.0f, 2).serial());
    for (size_t i = 0; i < serials.size(); ++i) {
        CHECK(serials[i] != 0);
        for (size_t j = 0; j < i; ++j) CHECK(serials[i] != serials[j]);
    }
    TriangleMesh built    = gridMesh(2.0f, 2);
    const uint64_t serial = built.serial();
    const TriangleMesh moved(std::move(built));
    CHECK(moved.serial() == serial);
    CHECK(built.serial() == 0);
    CHECK(built.triangleCount() == 0);
    CHECK(TriangleMesh().serial() == 0);
}

TEST("a height grid that is written in pieces answers exactly as one built of the same heights") {
    std::mt19937 random(21);
    const auto unit = [&] { return static_cast<float>(random() % 20001) / 10000.0f - 1.0f; };
    // One square, a block less one square, one block, one square more, two blocks and five.
    for (const uint32_t resolution : {2u, 8u, 9u, 10u, 17u, 41u}) {
        const float spacing = 0.5f;
        const float width   = static_cast<float>(resolution - 1) * spacing;
        const uint32_t last = resolution - 1;
        std::vector<float> heights = hills(resolution, spacing);
        HeightGrid grid(heights, resolution, spacing);
        int differ = 0;
        for (int round = 0; round < 120; ++round) {
            const auto point = [&] { return random() % resolution; };
            const glm::uvec2 a{point(), point()};
            const glm::uvec2 b{point(), point()};
            glm::uvec2 from = glm::min(a, b);
            glm::uvec2 to   = glm::max(a, b);
            // A single point, the whole grid, a run along its first edge and along its last, and between two random points.
            switch (round % 6) {
                case 0:
                    to = from;
                    break;
                case 1:
                    from = glm::uvec2(0);
                    to   = glm::uvec2(last);
                    break;
                case 2:
                    from.x = to.x = 0;
                    break;
                case 3:
                    from.y = to.y = last;
                    break;
                default:
                    break;
            }
            // Above all the others, below them all, or level at a zero of either sign, so that the bound has to grow and shrink.
            const float level = std::vector<float>{3.0f, -3.0f, 0.0f, -0.0f, 1.0f}[random() % 5];
            const float rough = round % 2 == 0 ? 0.0f : 0.5f;
            std::vector<float> handed(heights.size(), std::nanf(""));
            for (uint32_t j = from.y; j <= to.y; ++j) {
                for (uint32_t i = from.x; i <= to.x; ++i) {
                    const size_t at = static_cast<size_t>(j) * resolution + i;
                    heights[at] = rough == 0.0f ? level : level + rough * unit();
                    handed[at]  = heights[at];
                }
            }
            grid.write(handed, {{from, to}});
            const HeightGrid built(heights, resolution, spacing);
            if (std::memcmp(&grid.bounds(), &built.bounds(), sizeof(AABB)) != 0) ++differ;
            for (uint32_t triangle = 0; triangle < built.triangleCount(); ++triangle) {
                glm::vec3 written[3];
                glm::vec3 whole[3];
                grid.corners(triangle, written);
                built.corners(triangle, whole);
                if (std::memcmp(written, whole, sizeof(whole)) != 0) ++differ;
            }
            for (int query = 0; query < 20; ++query) {
                const glm::vec3 center = glm::vec3{unit() * width, unit() * 4.0f, unit() * width} * 0.6f;
                const glm::vec3 half(std::abs(unit()) * 2.0f + 0.05f);
                const glm::vec3 dir = glm::normalize(glm::vec3{unit(), unit(), unit()} + glm::vec3(0.01f));
                std::vector<uint32_t> written;
                std::vector<uint32_t> whole;
                grid.trianglesIn(AABB{center - half, center + half}, written);
                built.trianglesIn(AABB{center - half, center + half}, whole);
                grid.trianglesAlong(center, dir, 15.0f, 0.3f, written);
                built.trianglesAlong(center, dir, 15.0f, 0.3f, whole);
                if (written != whole) ++differ;
            }
        }
        CHECK(differ == 0);
        CHECK(grid.bytes() == HeightGrid(heights, resolution, spacing).bytes());
    }
}

TEST("a write gives a new serial number only to the grid and to the ground that it changed") {
    std::vector<float> heights = hills(41, 0.5f);
    HeightGrid grid(heights, 41, 0.5f);
    const uint64_t built = grid.serial();
    // A point in the middle of square (i, j); the grid has 20 squares on each side of its center.
    const auto under = [&](uint32_t i, uint32_t j) {
        const glm::vec2 middle = (glm::vec2(i, j) - 19.5f) * 0.5f;
        const glm::vec3 at(middle.x, 0.0f, middle.y);
        return grid.serialUnder(AABB{at - glm::vec3(0.1f), at + glm::vec3(0.1f)});
    };
    for (const uint32_t at : {0u, 7u, 8u, 20u, 39u}) CHECK(under(at, at) == built);
    const auto raise = [&](uint32_t i, uint32_t j) { heights[j * 41 + i] += 0.25f; };

    // Written with the heights it already has, no number may change, neither the grid's nor a block's.
    grid.write(heights, {{glm::uvec2(0), glm::uvec2(40)}});
    CHECK(grid.serial() == built);
    for (uint32_t at = 0; at < 40; ++at) CHECK(under(at, 39 - at) == built);

    // With one point raised, the four squares around it get the new number and no other does, not even one beside them. This point lies where four blocks of eight squares a side meet.
    raise(8, 16);
    grid.write(heights, {{glm::uvec2(0), glm::uvec2(40)}});
    const uint64_t written = grid.serial();
    CHECK(written != built);
    CHECK(HeightGrid(heights, 41, 0.5f).serial() != written);
    for (const uint32_t i : {7u, 8u}) {
        for (const uint32_t j : {15u, 16u}) CHECK(under(i, j) == written);
    }
    CHECK(under(9, 16) == built);
    CHECK(under(8, 17) == built);
    CHECK(under(16, 16) == built);
    CHECK(under(7, 7) == built);
    CHECK(under(39, 39) == built);
    // A box over many blocks gets the newest of their numbers. A box beside the grid gets 0, and so does one over a grid without ground.
    const AABB all{glm::vec3(-20.0f), glm::vec3(20.0f)};
    CHECK(grid.serialUnder(all) == written);
    uint64_t last = written;
    for (const glm::uvec2& at : {glm::uvec2(40, 40), glm::uvec2(40, 0), glm::uvec2(0, 40), glm::uvec2(0)}) {
        raise(at.x, at.y);
        grid.write(heights, {{at, at}});
        CHECK(grid.serial() > last);
        last = grid.serial();
        CHECK(grid.serialUnder(all) == last);
        const glm::uvec2 square = glm::min(at, 39u);
        CHECK(under(square.x, square.y) == last);
    }
    // Only the points of the region are read, so a point raised beside it changes nothing yet.
    raise(20, 20);
    grid.write(heights, {{glm::uvec2(0), glm::uvec2(19, 40)}});
    CHECK(grid.serial() == last);
    CHECK(grid.serialUnder(AABB{glm::vec3(11.0f, 0.0f, 0.0f), glm::vec3(12.0f, 1.0f, 1.0f)}) == 0);
    CHECK(HeightGrid().serialUnder(AABB{glm::vec3(-1.0f), glm::vec3(1.0f)}) == 0);

    const HeightGrid moved(std::move(grid));
    CHECK(moved.serial() == last);
    CHECK(moved.serialUnder(AABB{glm::vec3(1.0f), glm::vec3(1.5f)}) == built);
}

TEST("a write renumbers the squares around each point it changed and no other, and a box never answers older than a change under it") {
    // Five blocks of eight squares and one of a single square. A point on the line between two blocks belongs to both.
    const uint32_t resolution = 42;
    const uint32_t squares    = resolution - 1;
    std::vector<float> heights = hills(resolution, 0.5f);
    HeightGrid grid(heights, resolution, 0.5f);
    // A box just inside the squares from first to last.
    const auto under = [&](const glm::uvec2& first, const glm::uvec2& last) {
        const glm::vec2 from = (glm::vec2(first) + 0.1f - 0.5f * static_cast<float>(squares)) * 0.5f;
        const glm::vec2 to   = (glm::vec2(last) + 0.9f - 0.5f * static_cast<float>(squares)) * 0.5f;
        return grid.serialUnder(AABB{glm::vec3(from.x, 0.0f, from.y), glm::vec3(to.x, 1.0f, to.y)});
    };
    // The grid's number when each square last changed.
    std::vector<uint64_t> changedAt(static_cast<size_t>(squares) * squares, grid.serial());

    std::mt19937 random(3);
    int wrong = 0;
    for (int round = 0; round < 300; ++round) {
        // One to three regions, which may overlap, with one or two points changed in each, about half of them on a line between blocks.
        std::vector<HeightGrid::Region> regions;
        std::vector<glm::uvec2> changed;
        for (int r = 0; r < 1 + round % 3; ++r) {
            const glm::uvec2 a(random() % resolution, random() % resolution);
            const glm::uvec2 b(random() % resolution, random() % resolution);
            const HeightGrid::Region region{glm::min(a, b), glm::max(a, b)};
            regions.push_back(region);
            for (int k = 0; k < 1 + (round / 3) % 2; ++k) {
                const glm::uvec2 size = region.last - region.first + 1u;
                glm::uvec2 at(region.first.x + random() % size.x, region.first.y + random() % size.y);
                for (int side = 0; side < 2; ++side) {
                    const uint32_t line = (at[side] + 4) / 8 * 8;
                    if (random() % 2 == 0 && line >= region.first[side] && line <= region.last[side]) at[side] = line;
                }
                heights[at.y * resolution + at.x] += 0.25f;
                changed.push_back(at);
            }
        }
        const uint64_t was = grid.serial();
        grid.write(heights, regions);
        CHECK(grid.serial() > was);

        // A point is a corner of up to four squares.
        for (uint32_t j = 0; j < squares; ++j) {
            for (uint32_t i = 0; i < squares; ++i) {
                bool moved = false;
                for (const glm::uvec2& at : changed) moved = moved || (i <= at.x && at.x <= i + 1 && j <= at.y && at.y <= j + 1);
                if (moved) changedAt[static_cast<size_t>(j) * squares + i] = grid.serial();
                const uint64_t number = under({i, j}, {i, j});
                if (moved ? number != grid.serial() : number > was) ++wrong;
            }
        }
        for (int box = 0; box < 20; ++box) {
            const glm::uvec2 a(random() % squares, random() % squares);
            const glm::uvec2 b(random() % squares, random() % squares);
            const glm::uvec2 first = glm::min(a, b);
            const glm::uvec2 last  = glm::max(a, b);
            uint64_t newest = 0;
            for (uint32_t j = first.y; j <= last.y; ++j) {
                for (uint32_t i = first.x; i <= last.x; ++i) newest = std::max(newest, changedAt[static_cast<size_t>(j) * squares + i]);
            }
            if (under(first, last) < newest) ++wrong;
        }
    }
    CHECK(wrong == 0);
}

TEST("a height grid takes at most an eighth more memory than its heights") {
    // 512 squares a side: 1.05 MB for the heights and 128 KB for the blocks.
    const uint32_t resolution = 513;
    const HeightGrid grid(hills(resolution, 1.0f), resolution, 1.0f);
    const size_t heights = static_cast<size_t>(resolution) * resolution * sizeof(float);
    CHECK(grid.bytes() * 8 <= heights * 9);
}

TEST("a mesh takes no more memory than its corners and its tree need") {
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

TEST("a mesh and a height grid assert on points that they cannot hold") {
    if (!Vkm::Log::ASSERTS) skip("the library's asserts are off in this build (VKM_LOG_ASSERTS)");

    const glm::vec3 a(0.0f);
    const glm::vec3 b(1.0f, 0.0f, 0.0f);
    const glm::vec3 c(0.0f, 0.0f, 1.0f);
    const glm::vec3 lost(std::nanf(""), 0.0f, 0.0f);
    CHECK(inChild([&] { const TriangleMesh mesh({a, b, c}); }) == Ended::Returned);
    CHECK(inChild([&] { const TriangleMesh mesh({a, b, c, a}); }) == Ended::Stopped);
    CHECK(inChild([&] { const TriangleMesh mesh({a, b, lost}); }) == Ended::Stopped);

    const std::vector<float> flat(9, 0.0f);
    std::vector<float> holed = flat;
    holed[4] = INFINITY;
    CHECK(inChild([&] { const HeightGrid grid(flat, 3, 1.0f); }) == Ended::Returned);
    CHECK(inChild([&] { const HeightGrid grid(std::vector<float>(8, 0.0f), 3, 1.0f); }) == Ended::Stopped);
    CHECK(inChild([&] { const HeightGrid grid(flat, 3, 0.0f); }) == Ended::Stopped);
    CHECK(inChild([&] { const HeightGrid grid(holed, 3, 1.0f); }) == Ended::Stopped);

    const auto write = [&](
        const std::vector<float>& heights,
        const glm::uvec2& first,
        const glm::uvec2& last
    ) {
        return inChild([&] {
            HeightGrid grid(flat, 3, 1.0f);
            grid.write(heights, {{first, last}});
        });
    };
    CHECK(write(flat, {0, 0}, {2, 2}) == Ended::Returned);
    CHECK(write(holed, {2, 0}, {2, 2}) == Ended::Returned);
    CHECK(write(holed, {0, 0}, {1, 1}) == Ended::Stopped);
    CHECK(write(std::vector<float>(8, 0.0f), {0, 0}, {1, 1}) == Ended::Stopped);
    CHECK(write(flat, {0, 0}, {3, 2}) == Ended::Stopped);
    CHECK(write(flat, {0, 0}, {2, 3}) == Ended::Stopped);
    CHECK(write(flat, {2, 0}, {1, 2}) == Ended::Stopped);
    CHECK(write(flat, {0, 2}, {2, 1}) == Ended::Stopped);
    CHECK(inChild([] { HeightGrid().write({}, {{glm::uvec2(0), glm::uvec2(0)}}); }) == Ended::Stopped);
}

TEST("sweepPart asserts on a cast that breaks its rules") {
    if (!Vkm::Log::ASSERTS) skip("the library's asserts are off in this build (VKM_LOG_ASSERTS)");

    const Part part = boxPart(glm::vec3(1.0f));
    const auto cast = [&](const Cast& at) {
        return inChild([&] {
            Hit hit;
            sweepPart(part, Pose{}, at, hit);
        });
    };
    const glm::vec3 from(0.0f, 10.0f, 0.0f);
    CHECK(cast(Cast{from, glm::vec3(0.0f, -1.0f, 0.0f), 0.5f, 20.0f}) == Ended::Returned);
    CHECK(cast(Cast{from, glm::vec3(0.0f, -2.0f, 0.0f), 0.5f, 20.0f}) == Ended::Stopped);
    // A direction just past UNIT_SLACK, and one just within it.
    CHECK(cast(Cast{from, glm::vec3(0.0f, -1.0006f, 0.0f), 0.5f, 20.0f}) == Ended::Stopped);
    CHECK(cast(Cast{from, glm::vec3(0.0f, -1.0004f, 0.0f), 0.5f, 20.0f}) == Ended::Returned);
    CHECK(cast(Cast{from, glm::vec3(0.0f, -1.0f, 0.0f), -0.5f, 20.0f}) == Ended::Stopped);
    CHECK(cast(Cast{from, glm::vec3(0.0f, -1.0f, 0.0f), 0.5f, -1.0f}) == Ended::Stopped);
}
