// Rays and spheres cast at parts, the tests of a ray against a box and a triangle, the tree of a mesh, bounds, and the turn between two orientations.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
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
    // A normal that no cast here may leave as it was.
    Hit hit{-1.0f, glm::vec3(0.6f, 0.8f, 0.0f)};
    Met met;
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

TEST("a ray or a swept sphere hits a box where it first reaches it, with the normal there") {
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

    // With a limit of zero it hits only what it already touches.
    CHECK(cast(box, nullptr, at, NONE, glm::vec3(10.5f, 0.0f, 0.0f), east, 0.0f, 0.0f).t == 0.0f);
    CHECK(cast(box, nullptr, at, NONE, glm::vec3(8.9f, 0.0f, 0.0f), east, 0.25f, 0.0f).t == 0.0f);
    CHECK(!cast(box, nullptr, at, NONE, glm::vec3(8.7f, 0.0f, 0.0f), east, 0.25f, 0.0f).met);

    // Down along each edge from past the corner, closing in on it slowly, so that the sphere misses the corner and meets the side of the edge. A ray at a capsule along that edge says where. Each rotation turns a capsule from the Y axis onto one edge.
    const glm::quat onto[3] = {
        glm::angleAxis(glm::radians(-90.0f), glm::vec3(0, 0, 1)),
        NONE,
        glm::angleAxis(glm::radians(90.0f), glm::vec3(1, 0, 0))
    };
    for (int k = 0; k < 3; ++k) {
        glm::vec3 origin = box.halfExtents + 0.095f;
        glm::vec3 dir(-0.05f);
        glm::vec3 middle = box.halfExtents;
        origin[k] += 0.205f;
        dir[k]    = -1.0f;
        middle[k] = 0.0f;
        const Met atEdge = cast(capsulePart(0.1f, box.halfExtents[k]), nullptr, at + middle, onto[k], at + origin, dir, 0.0f);
        const Met atBox  = cast(box, nullptr, at, NONE, at + origin, dir, 0.1f);
        REQUIRE(atEdge.met);
        CHECK(atBox.met);
        CHECK_NEAR(atBox.t, atEdge.t, 1e-5f);
        CHECK_NEAR(atBox.normal, atEdge.normal, 1e-4f);
    }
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
    // With a limit of zero it hits only what it already touches.
    CHECK(cast(capsule, nullptr, at, NONE, at + glm::vec3(-0.6f, 1.2f, 0.0f), east, 0.2f, 0.0f).t == 0.0f);
    CHECK(!cast(capsule, nullptr, at, NONE, at + glm::vec3(-0.8f, 0.0f, 0.0f), east, 0.2f, 0.0f).met);

    // From the axis of the capsule or the center of the ball, no way out is the nearest, so the normal is zero.
    for (const float radius : {0.0f, 0.25f}) {
        const Met inside[] = {
            cast(capsule, nullptr, at, NONE, at + glm::vec3(0.0f, 0.2f, 0.0f), east, radius),
            cast(capsule, nullptr, at, NONE, at + glm::vec3(0.0f, 1.0f, 0.0f), east, radius),
            cast(ball, nullptr, at, NONE, at, east, radius)
        };
        for (const Met& hit : inside) {
            CHECK(hit.t == 0.0f);
            CHECK(hit.normal == glm::vec3(0.0f));
        }
    }

    // The casts start from points on the surface, as a caller starts from the hit of its last cast. However such a point was rounded, a cast that points inward hits at once.
    std::mt19937 random(5);
    std::uniform_real_distribution<float> unit(-1.0f, 1.0f);
    const auto draw = [&] { return glm::vec3(unit(random), unit(random), unit(random)); };
    for (const float halfHeight : {0.0f, 2.0f}) {
        for (const bool wall : {false, true}) {
            for (const float swept : {0.0f, 0.05f}) {
                int missed = 0;
                for (int i = 0; i < 2000; ++i) {
                    const Pose pose{draw(), glm::mat3(1.0f)};
                    glm::vec3 out = draw();
                    if (wall) out.y = 0.0f;
                    out = glm::normalize(out);
                    const float share = wall ? 0.9f * unit(random) : std::copysign(1.0f, out.y);
                    const glm::vec3 center = pose.position + glm::vec3(0.0f, share * halfHeight, 0.0f);
                    const glm::vec3 in     = glm::normalize(-out + 0.6f * draw());
                    if (glm::dot(in, -out) < 0.2f) continue;
                    Hit hit;
                    const Cast from{center + out * (0.5f + swept), in, swept, 10.0f};
                    if (!sweepPart(capsulePart(0.5f, halfHeight), pose, from, hit) || hit.t > 1e-5f) ++missed;
                }
                std::printf("  a half-height of %g, from the %s, swept by %g\n", static_cast<double>(halfHeight), wall ? "wall" : "ends", static_cast<double>(swept));
                CHECK(missed == 0);
            }
        }
    }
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

    // With a limit of zero the sphere hits only what it already touches. It starts beside each edge of a single triangle, a tenth of the way along it, a tenth of a meter out and a twentieth of a meter up.
    CHECK(!cast(part, &mesh, at, NONE, glm::vec3(0.3f, 2.3f, 0.2f), glm::vec3(0, -1, 0), 0.25f, 0.0f).met);
    const glm::vec3 corner[3] = {{0.0f, 0.0f, 0.0f}, {0.0f, 0.0f, 2.0f}, {2.0f, 0.0f, 0.0f}};
    const TriangleMesh single(std::vector<glm::vec3>(corner, corner + 3));
    for (int i = 0; i < 3; ++i) {
        const glm::vec3 along  = glm::normalize(corner[(i + 1) % 3] - corner[i]);
        const glm::vec3 beside = glm::mix(corner[i], corner[(i + 1) % 3], 0.1f);
        glm::vec3 out = beside - corner[(i + 2) % 3];
        out = glm::normalize(out - along * glm::dot(out, along));
        const glm::vec3 away = out * 0.1f + glm::vec3(0.0f, 0.05f, 0.0f);
        const Met hit = cast(part, &single, at, NONE, at + beside + away, glm::vec3(0, -1, 0), 0.25f, 0.0f);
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

TEST("rotationBetween gives the spin by which turned takes one rotation to another, to the same bits in every build") {
    std::mt19937 random(4);
    const auto unit = [&] { return static_cast<float>(random() % 20001) / 10000.0f - 1.0f; };
    float worst = 0.0f;
    for (int i = 0; i < 500; ++i) {
        const glm::quat from = glm::normalize(glm::quat{unit(), unit(), unit(), unit() + 0.01f});
        const glm::quat to   = glm::normalize(glm::quat{unit(), unit(), unit(), unit() + 0.01f});
        const glm::vec3 spin = rotationBetween(from, to);
        CHECK(glm::length(spin) <= glm::pi<float>() + 1e-4f);
        worst = std::max(worst, 1.0f - std::abs(glm::dot(turned(from, spin, 1.0f), to)));
        worst = std::max(worst, 1.0f - std::abs(glm::dot(turned(to, spin, -1.0f), from)));
    }
    CHECK(worst < 1e-5f);
    // The shorter way: a quarter turn back stays a quarter turn.
    const glm::quat quarter = glm::angleAxis(glm::radians(90.0f), glm::vec3(0, 1, 0));
    CHECK_NEAR(rotationBetween(quarter, NONE), glm::vec3(0.0f, -glm::half_pi<float>(), 0.0f), 1e-5f);
    CHECK_NEAR(rotationBetween(quarter, -quarter), glm::vec3(0.0f), 1e-6f);
    CHECK(turned(quarter, glm::vec3(0.0f), 1.0f) == quarter);
    CHECK(turned(quarter, glm::vec3(3.7f, -120.0f, 41.0f), 0.0f) == quarter);

    // Each is accurate alone too: the angle of a turn up to half a circle, and a turn that goes around many times.
    double worstAngle = 0.0;
    double worstTurn  = 0.0;
    for (int i = 1; i <= 200000; ++i) {
        const double half   = glm::half_pi<double>() * i / 200000.0;
        const float  sine   = static_cast<float>(std::sin(half));
        const float  cosine = static_cast<float>(std::cos(half));
        const double exact  = 2.0 * std::atan2(static_cast<double>(sine), static_cast<double>(cosine));
        worstAngle = std::max(worstAngle, std::abs(rotationBetween(NONE, glm::quat(cosine, sine, 0.0f, 0.0f)).x - exact) / exact);

        const float seconds = static_cast<float>(6400.0 * i / 200000.0);
        const double angle  = static_cast<double>(seconds);
        const glm::quat q   = turned(NONE, glm::vec3(2.0f, 0.0f, 0.0f), seconds);
        worstTurn = std::max({worstTurn, std::abs(q.w - std::cos(angle)), std::abs(q.x - std::sin(angle))});
    }
    CHECK(worstAngle < 3e-7);
    CHECK(worstTurn < 2e-7);

    // For this pair and this turn the atan2f, the sine and the cosine of a common C library round one bit differently, which no build may do.
    const glm::quat from(0x1.c8481ep-3f, -0x1.4cc4a2p-1f, -0x1.2af3a6p-1f, -0x1.bad53p-2f);
    const glm::quat to(0x1.7d8a74p-1f, 0x1.92a678p-2f, -0x1.11c774p-1f, -0x1.075e0ep-4f);
    const glm::vec3 spin = rotationBetween(from, to);
    const uint32_t spinBits[3] = {0x3f83c8a6u, 0x3e9123fcu, 0x401a2faeu};
    CHECK(std::memcmp(&spin, spinBits, sizeof(spinBits)) == 0);
    const glm::vec3 rounded(-0x1.486666p+7f, -0x1.506666p+7f, -0x1.0028f4p+5f);
    const glm::quat q = turned(glm::quat(0.5f, 0.5f, -0.5f, 0.5f), rounded, 1.0f / 64.0f);
    const uint32_t turnBits[4] = {0xbf608498u, 0x3d883270u, 0x3eefe9ffu, 0xbda95c08u};
    CHECK(std::memcmp(&q, turnBits, sizeof(turnBits)) == 0);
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

TEST("every mesh and every height grid has a serial number of its own, which it takes along when it is moved") {
    const auto numbered = [](auto built, const auto& twin) {
        const uint64_t serial    = built.serial();
        const uint32_t triangles = built.triangleCount();
        CHECK(serial != 0);
        CHECK(twin.serial() != 0);
        CHECK(twin.serial() != serial);
        const auto moved(std::move(built));
        CHECK(moved.serial() == serial);
        CHECK(moved.triangleCount() == triangles);
        CHECK(built.serial() == 0);
        CHECK(built.triangleCount() == 0);
    };
    numbered(gridMesh(2.0f, 2), gridMesh(2.0f, 2));
    const std::vector<float> heights(9, 0.0f);
    numbered(HeightGrid(heights, 3, 2.0f), HeightGrid(heights, 3, 2.0f));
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

TEST("a write to a height grid renumbers the squares around each point that it changed, and no other") {
    // Five blocks of eight squares and one of a single square. A point on the line between two blocks belongs to both.
    const uint32_t resolution = 42;
    const uint32_t squares    = resolution - 1;
    std::vector<float> heights = hills(resolution, 0.5f);
    HeightGrid grid(heights, resolution, 0.5f);
    // A box just inside the squares from first to last.
    const auto over = [&](const glm::uvec2& first, const glm::uvec2& last) {
        const glm::vec2 from = (glm::vec2(first) + 0.1f - 0.5f * static_cast<float>(squares)) * 0.5f;
        const glm::vec2 to   = (glm::vec2(last) + 0.9f - 0.5f * static_cast<float>(squares)) * 0.5f;
        return AABB{glm::vec3(from.x, 0.0f, from.y), glm::vec3(to.x, 1.0f, to.y)};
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
                const uint64_t number = grid.serialUnder(over({i, j}, {i, j}));
                if (moved ? number != grid.serial() : number > was) ++wrong;
            }
        }
        // A box over several squares never answers older than a change under it.
        for (int box = 0; box < 20; ++box) {
            const glm::uvec2 a(random() % squares, random() % squares);
            const glm::uvec2 b(random() % squares, random() % squares);
            const glm::uvec2 first = glm::min(a, b);
            const glm::uvec2 last  = glm::max(a, b);
            uint64_t newest = 0;
            for (uint32_t j = first.y; j <= last.y; ++j) {
                for (uint32_t i = first.x; i <= last.x; ++i) newest = std::max(newest, changedAt[static_cast<size_t>(j) * squares + i]);
            }
            if (grid.serialUnder(over(first, last)) < newest) ++wrong;
        }
    }
    CHECK(wrong == 0);

    // Written with the heights that it has, or with a point raised beside the region, it keeps every number.
    const uint64_t last = grid.serial();
    grid.write(heights, {{glm::uvec2(0), glm::uvec2(squares)}});
    CHECK(grid.serial() == last);
    heights[0] += 0.25f;
    grid.write(heights, {{glm::uvec2(1), glm::uvec2(squares)}});
    CHECK(grid.serial() == last);
    // There is no ground beside a grid, nor in an empty one.
    const AABB beside{glm::vec3(11.0f, 0.0f, 0.0f), glm::vec3(12.0f, 1.0f, 1.0f)};
    CHECK(grid.serialUnder(beside) == 0);
    CHECK(HeightGrid().serialUnder(beside) == 0);
    // The numbers of its squares move with it.
    const AABB corner     = over({0, 0}, {0, 0});
    const uint64_t before = grid.serialUnder(corner);
    REQUIRE(before != last);
    const HeightGrid moved(std::move(grid));
    CHECK(moved.serialUnder(corner) == before);
}

TEST("a height grid takes at most an eighth more memory than its heights") {
    // 512 squares a side: 1.05 MB for the heights and 128 KB for the blocks.
    const uint32_t resolution = 513;
    const HeightGrid grid(hills(resolution, 1.0f), resolution, 1.0f);
    const size_t heights = static_cast<size_t>(resolution) * resolution * sizeof(float);
    CHECK(grid.bytes() * 8 <= heights * 9);
}

TEST("a mesh, a height grid and a cast assert on numbers that break their rules") {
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

    const auto swept = [&](const glm::vec3& dir, float radius, float limit) {
        return inChild([&] {
            Hit hit;
            sweepPart(boxPart(glm::vec3(1.0f)), Pose{}, Cast{glm::vec3(0.0f, 10.0f, 0.0f), dir, radius, limit}, hit);
        });
    };
    const glm::vec3 down(0.0f, -1.0f, 0.0f);
    CHECK(swept(down, 0.5f, 20.0f) == Ended::Returned);
    CHECK(swept(down * 2.0f, 0.5f, 20.0f) == Ended::Stopped);
    // A direction just past UNIT_SLACK, and one just within it.
    CHECK(swept(down * 1.0006f, 0.5f, 20.0f) == Ended::Stopped);
    CHECK(swept(down * 1.0004f, 0.5f, 20.0f) == Ended::Returned);
    CHECK(swept(down, -0.5f, 20.0f) == Ended::Stopped);
    CHECK(swept(down, 0.5f, -1.0f) == Ended::Stopped);
}
