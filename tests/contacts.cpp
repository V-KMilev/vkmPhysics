// The contact points of each pair of shapes, which pairs a step collides, what a pair at rest keeps, and what a step reports of who touched whom.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <memory>
#include <random>
#include <set>
#include <utility>
#include <vector>

#include <glm/gtc/constants.hpp>
#include <glm/gtc/quaternion.hpp>

#include "vkm_physics/detail/gjk.h"
#include "vkm_physics/detail/narrowphase.h"
#include "vkm_physics/detail/pairs.h"
#include "vkm_physics/detail/solver.h"
#include "vkm_physics/detail/step_contacts.h"
#include "vkm_physics/detail/support.h"
#include "vkm_physics/part.h"
#include "vkm_physics/sweep.h"
#include "vkm_physics/tolerance.h"

#include "vkm_test/check.h"
#include "world.h"

using namespace Vkm::Physics;
using namespace Vkm::PhysicsTest;

namespace {

const glm::quat NONE(1.0f, 0.0f, 0.0f, 0.0f);

constexpr float STILL_SPEED = 1e-3f;  ///< The fastest a body that lies still may move, m/s: a millimeter a second

BoxShape boxShape(const glm::vec3& center, const glm::vec3& half, const glm::quat& rotation = NONE) {
    const glm::mat3 r = glm::mat3_cast(rotation);
    BoxShape        box;
    box.center      = center;
    box.axes[0]     = r[0];
    box.axes[1]     = r[1];
    box.axes[2]     = r[2];
    box.halfExtents = half;
    return box;
}

CapsuleShape capsuleShape(
    const glm::vec3& center,
    float radius,
    float halfHeight,
    const glm::quat& rotation = NONE
) {
    const glm::vec3 axis = rotation * glm::vec3(0.0f, halfHeight, 0.0f);
    return {center - axis, center + axis, radius};
}

glm::quat randomRotation(std::mt19937& random) {
    const auto unit = [&] { return static_cast<float>(random() % 20001) / 10000.0f - 1.0f; };
    return glm::normalize(glm::quat{unit(), unit(), unit(), unit() + 0.01f});
}

glm::vec3 randomPoint(std::mt19937& random, float spread) {
    const auto unit = [&] { return static_cast<float>(random() % 20001) / 10000.0f - 1.0f; };
    return glm::vec3{unit(), unit(), unit()} * spread;
}

bool wellFormed(const Contact* contacts, int count, const glm::vec3& a, const glm::vec3& b) {
    if (count < 0 || count > MAX_CONTACTS_PER_MANIFOLD) return false;
    for (int i = 0; i < count; ++i) {
        if (std::abs(glm::length(contacts[i].normal) - 1.0f) > 1e-4f) return false;
        if (!(contacts[i].penetration > 0.0f)) return false;
        if (glm::length(b - a) > 0.05f && glm::dot(contacts[i].normal, b - a) <= 0.0f) return false;
    }
    return true;
}

TriangleMesh cubeMesh(float half) {
    std::vector<glm::vec3> points;
    for (int axis = 0; axis < 3; ++axis) {
        for (const float side : {-1.0f, 1.0f}) {
            glm::vec3 n(0.0f);
            n[axis] = side;
            const glm::vec3 u          = glm::vec3(n.y, n.z, n.x) * half;
            const glm::vec3 v          = glm::cross(n, u);
            const glm::vec3 c          = n * half;
            const glm::vec3 corners[4] = {c - u - v, c + u - v, c + u + v, c - u + v};
            // Counter-clockwise around n.
            for (const int i : {0, 1, 2, 0, 2, 3}) points.push_back(corners[i]);
        }
    }
    return TriangleMesh(std::move(points));
}

// Whether a point lies under the body that rests at the middle of the floor.
bool middle(const glm::vec3& point) { return std::abs(point.x) < 1.3f && std::abs(point.z) < 1.3f; }

TriangleMesh pitted(const TriangleMesh& floor) {
    std::vector<glm::vec3> points;
    for (uint32_t t = 0; t < floor.triangleCount(); ++t) {
        glm::vec3 corner[3];
        floor.corners(t, corner);
        for (glm::vec3& point : corner) {
            if (middle(point)) point.y -= 1.0f;
        }
        points.insert(points.end(), corner, corner + 3);
    }
    return TriangleMesh(std::move(points));
}

// The floor without the triangles at its middle; its bound stays the same.
TriangleMesh holed(const TriangleMesh& floor) {
    std::vector<glm::vec3> points;
    for (uint32_t t = 0; t < floor.triangleCount(); ++t) {
        glm::vec3 corner[3];
        floor.corners(t, corner);
        if (!middle(corner[0]) || !middle(corner[1]) || !middle(corner[2])) {
            points.insert(points.end(), corner, corner + 3);
        }
    }
    return TriangleMesh(std::move(points));
}

bool sameGeometry(const ContactManifold& a, const ContactManifold& b) {
    if (a.count != b.count) return false;
    for (int i = 0; i < a.count; ++i) {
        if (a.contacts[i].point != b.contacts[i].point || a.contacts[i].normal != b.contacts[i].normal
            || a.contacts[i].penetration != b.contacts[i].penetration) {
            return false;
        }
    }
    return true;
}

bool sameContacts(const World& a, const World& b) {
    const std::vector<ContactManifold>& ofA = a.stepper.manifolds();
    const std::vector<ContactManifold>& ofB = b.stepper.manifolds();
    return std::equal(ofA.begin(), ofA.end(), ofB.begin(), ofB.end(), sameGeometry);
}

// A static ground of @p grid, or of the same triangles as a mesh.
uint32_t addGround(
    World& world,
    const HeightGrid& grid,
    bool asMesh = false,
    const glm::vec3& position = glm::vec3(0.0f),
    const glm::quat& rotation = NONE
) {
    Body ground;
    ground.motion   = Motion::Static;
    ground.position = position;
    ground.rotation = rotation;
    Part part;
    if (asMesh) {
        world.meshes.push_back(meshOf(grid));
        part.shape = Shape::Triangles;
        part.mesh  = &world.meshes.back();
    } else {
        part.shape = Shape::HeightGrid;
        part.grid  = &grid;
    }
    return world.add(ground, {part});
}

std::set<std::pair<uint32_t, uint32_t>> touchedIds(const World& world) {
    std::set<std::pair<uint32_t, uint32_t>> touched;
    for (const Touch& touch : world.stepper.touching()) {
        touched.insert({world.bodies[touch.a].id, world.bodies[touch.b].id});
    }
    return touched;
}

// The least overlap of a box and a triangle along the thirteen axes that could separate them, negative when one does.
float overlapOf(const BoxShape& box, const glm::vec3* triangle) {
    const glm::vec3 edges[3] = {triangle[1] - triangle[0], triangle[2] - triangle[1], triangle[0] - triangle[2]};
    std::vector<glm::vec3> axes(box.axes, box.axes + 3);
    axes.push_back(glm::cross(edges[0], edges[1]));
    for (const glm::vec3& axis : box.axes) {
        for (const glm::vec3& edge : edges) axes.push_back(glm::cross(axis, edge));
    }
    float least = INFINITY;
    for (const glm::vec3& along : axes) {
        if (glm::length(along) < 1e-3f) continue;
        const glm::vec3 axis = glm::normalize(along);
        float reach = 0.0f;
        for (int i = 0; i < 3; ++i) reach += box.halfExtents[i] * std::fabs(glm::dot(box.axes[i], axis));
        float low  = INFINITY;
        float high = -INFINITY;
        for (int c = 0; c < 3; ++c) {
            low  = std::min(low, glm::dot(triangle[c] - box.center, axis));
            high = std::max(high, glm::dot(triangle[c] - box.center, axis));
        }
        least = std::min(least, std::min(reach - low, high + reach));
    }
    return least;
}

// The contacts of @p shape with @p triangles, given as three corners each, as a pair finds them.
std::vector<ContactManifold> contactsOf(const std::vector<glm::vec3>& triangles, const SupportShape& shape) {
    TriangleScratch scratch;
    std::vector<ContactManifold> manifolds;
    contactTriangles(triangles.data(), triangles.size() / 3, shape, scratch, manifolds);
    return manifolds;
}

// The contacts of @p shape with a single triangle.
int contactTriangle(const glm::vec3* triangle, const SupportShape& shape, Contact* out) {
    const std::vector<ContactManifold> manifolds = contactsOf({triangle, triangle + 3}, shape);
    if (manifolds.empty()) return 0;
    std::copy_n(manifolds[0].contacts, manifolds[0].count, out);
    return manifolds[0].count;
}

// The triangles of a floor of @p squares by @p squares squares, each @p cell across, starting at the origin, with @p height at each point.
std::vector<glm::vec3> squaresOf(int squares, float cell, float (*height)(float, float)) {
    std::vector<glm::vec3> triangles;
    const auto at = [&](int i, int j) {
        const float x = cell * static_cast<float>(i);
        const float z = cell * static_cast<float>(j);
        return glm::vec3(x, height(x, z), z);
    };
    for (int j = 0; j < squares; ++j) {
        for (int i = 0; i < squares; ++i) {
            for (const glm::vec3& corner : {at(i, j), at(i, j + 1), at(i + 1, j)}) triangles.push_back(corner);
            for (const glm::vec3& corner : {at(i + 1, j), at(i, j + 1), at(i + 1, j + 1)}) triangles.push_back(corner);
        }
    }
    return triangles;
}

// Whether @p manifold has a point within @p slack of @p point.
bool holds(const ContactManifold& manifold, const glm::vec3& point, float slack) {
    for (int c = 0; c < manifold.count; ++c) {
        if (glm::length(manifold.contacts[c].point - point) <= slack) return true;
    }
    return false;
}

} // namespace

TEST("every contact between boxes and capsules has a unit normal from A to B and a positive depth") {
    std::mt19937 random(42);
    int met   = 0;
    int wrong = 0;
    Contact      out[MAX_CONTACTS_PER_MANIFOLD];
    for (int i = 0; i < 3000; ++i) {
        const glm::vec3 a = randomPoint(random, 0.2f);
        const glm::vec3 b = randomPoint(random, 1.2f);
        const BoxShape boxA = boxShape(a, glm::vec3(0.5f, 0.3f, 0.4f), randomRotation(random));
        const BoxShape boxB = boxShape(b, glm::vec3(0.6f, 0.2f, 0.5f), randomRotation(random));
        const CapsuleShape capsuleA = capsuleShape(a, 0.3f, 0.4f, randomRotation(random));
        const CapsuleShape capsuleB = capsuleShape(b, 0.4f, 0.3f * (i % 2), randomRotation(random));

        int n = contactBoxes(boxA, boxB, out);
        met += n > 0;
        wrong += !wellFormed(out, n, a, b);
        n = contactCapsuleBox(capsuleA, boxB, out);
        met += n > 0;
        wrong += !wellFormed(out, n, a, b);
        n = contactCapsuleCapsule(capsuleA, capsuleB, out);
        met += n > 0;
        wrong += !wellFormed(out, n, a, b);
    }
    CHECK(met > 1000);
    CHECK(wrong == 0);
}

TEST("two boxes touch at four points face on face and at one point where two edges cross") {
    Contact out[MAX_CONTACTS_PER_MANIFOLD];
    const BoxShape below = boxShape(glm::vec3(0.0f), glm::vec3(0.5f));

    REQUIRE(contactBoxes(below, boxShape(glm::vec3(0.1f, 0.99f, 0.0f), glm::vec3(0.5f)), out) == 4);
    for (const Contact& contact : out) {
        CHECK_NEAR(contact.normal, glm::vec3(0.0f, 1.0f, 0.0f), 1e-5f);
        CHECK_NEAR(contact.penetration, 0.01f, 1e-4f);
    }

    // Tilted slightly on its face, it must still get a face contact.
    const glm::quat tilt = glm::angleAxis(glm::radians(0.5f), glm::vec3(1.0f, 0.0f, 0.0f));
    const int n = contactBoxes(below, boxShape(glm::vec3(0.0f, 0.995f, 0.0f), glm::vec3(0.5f), tilt), out);
    CHECK(n >= 2);
    CHECK(glm::dot(out[0].normal, glm::vec3(0.0f, 1.0f, 0.0f)) > std::cos(glm::radians(0.6f)));

    // Two edges that cross at right angles, 1 cm deep.
    const float reach = 0.5f * std::sqrt(2.0f);
    const glm::quat aboutZ = glm::angleAxis(glm::radians(45.0f), glm::vec3(0, 0, 1));
    const glm::quat aboutX = glm::angleAxis(glm::radians(45.0f), glm::vec3(1, 0, 0));
    const BoxShape ridge = boxShape(glm::vec3(0.0f), glm::vec3(0.5f), aboutZ);
    const BoxShape keel  = boxShape(glm::vec3(0.0f, 2.0f * reach - 0.01f, 0.0f), glm::vec3(0.5f), aboutX);
    REQUIRE(contactBoxes(ridge, keel, out) == 1);
    CHECK_NEAR(out[0].normal, glm::vec3(0.0f, 1.0f, 0.0f), 1e-4f);
    CHECK_NEAR(out[0].penetration, 0.01f, 1e-4f);
    CHECK_NEAR(out[0].point, glm::vec3(0.0f, reach - 0.005f, 0.0f), 1e-3f);
}

TEST("a capsule touches a box at two points when it lies on it and at one when it stands on it") {
    Contact        out[MAX_CONTACTS_PER_MANIFOLD];
    const BoxShape box = boxShape(glm::vec3(0.0f), glm::vec3(0.5f));

    const glm::vec3 up(0.0f, 1.0f, 0.0f);
    const glm::vec3 ahead(0.0f, 0.0f, 1.0f);
    const auto lying = [&](float degrees, const glm::vec3& about) {
        return glm::angleAxis(glm::radians(degrees), about) * glm::angleAxis(glm::half_pi<float>(), ahead);
    };
    REQUIRE(contactCapsuleBox(capsuleShape(glm::vec3(0.0f, 0.79f, 0.0f), 0.3f, 0.4f, lying(0.0f, up)), box, out) == 2);
    for (int i = 0; i < 2; ++i) {
        CHECK_NEAR(out[i].normal, glm::vec3(0.0f, -1.0f, 0.0f), 1e-5f);
        CHECK_NEAR(out[i].penetration, 0.01f, 1e-4f);
    }
    CHECK(std::abs(out[0].point.x - out[1].point.x) > 0.7f);

    REQUIRE(contactCapsuleBox(capsuleShape(glm::vec3(0.0f, 1.19f, 0.0f), 0.3f, 0.4f), box, out) == 1);
    CHECK_NEAR(out[0].normal, glm::vec3(0.0f, -1.0f, 0.0f), 1e-5f);
    CHECK_NEAR(out[0].penetration, 0.01f, 1e-4f);

    // The end of the segment lies a centimeter inside the face, so the capsule is pushed out by its radius plus that centimeter.
    REQUIRE(contactCapsuleBox(capsuleShape(glm::vec3(0.0f, 0.89f, 0.0f), 0.3f, 0.4f), box, out) == 1);
    CHECK_NEAR(out[0].normal, glm::vec3(0.0f, -1.0f, 0.0f), 1e-5f);
    CHECK_NEAR(out[0].penetration, 0.31f, 1e-4f);

    // A capsule longer than the box, slightly turned, comes nearest to it at one end. It is held at both, each as deep as that end of the box lies inside the capsule, as it would rock on one alone.
    struct Row {
        const char*  name;
        CapsuleShape capsule;
        BoxShape     box;
        glm::vec3    end;  ///< The point of the box that touches; the other one mirrors it in x
    };
    const BoxShape brick = boxShape(glm::vec3(0.0f), glm::vec3(0.04f, 0.02f, 0.02f));
    const BoxShape plank = boxShape(glm::vec3(0.0f), glm::vec3(0.2f, 0.02f, 0.02f));
    const glm::vec3 beside(0.0f, 0.55f, 0.55f);
    const glm::vec3 edge(0.5f, 0.5f, 0.5f);
    const glm::vec3 below(0.0f, -0.025f, 0.025f);
    const Row rows[] = {
        {"a rod along an edge, 1e-4 degrees off it", capsuleShape(beside, 0.1f, 2.0f, lying(1e-4f, up)), box, edge},
        {"a rod along an edge, 1e-3 degrees off it", capsuleShape(beside, 0.1f, 2.0f, lying(1e-3f, up)), box, edge},
        {"a rod along an edge, 0.01 degrees off it", capsuleShape(beside, 0.1f, 2.0f, lying(0.01f, up)), box, edge},
        {"a rod along an edge, 0.5 degrees off it",  capsuleShape(beside, 0.1f, 2.0f, lying(0.5f, up)), box, edge},
        {"a rod along an edge, 2 degrees off it",    capsuleShape(beside, 0.1f, 2.0f, lying(2.0f, up)), box, edge},
        {"a brick on a log, 3.1 degrees off it",     capsuleShape(below, 0.01f, 1.0f, lying(3.1f, up)), brick, glm::vec3(0.04f, -0.02f, 0.02f)},
        {"a brick on a log, 4.5 degrees off it",     capsuleShape(below, 0.01f, 1.0f, lying(4.5f, up)), brick, glm::vec3(0.04f, -0.02f, 0.02f)},
        {"a plank along a thin log",                 capsuleShape(glm::vec3(0.0f, -0.028f, 0.0f), 0.01f, 100.0f, lying(0.057f, ahead)), plank, glm::vec3(0.2f, -0.02f, 0.0f)},
        {"a plank along a log of 50 m",              capsuleShape(glm::vec3(0.0f, -50.015f, 0.0f), 50.0f, 100.0f, lying(0.5f, ahead)), plank, glm::vec3(0.2f, -0.02f, 0.0f)}
    };
    for (const Row& row : rows) {
        std::printf("  %s\n", row.name);
        REQUIRE(contactCapsuleBox(row.capsule, row.box, out) >= 2);
        CHECK(out[0].point.x * out[1].point.x < 0.0f);
        const glm::dvec3 from(row.capsule.a);
        const glm::dvec3 along = glm::normalize(glm::dvec3(row.capsule.b) - from);
        for (int i = 0; i < 2; ++i) {
            const glm::dvec3 end(std::copysign(row.end.x, out[i].point.x), row.end.y, row.end.z);
            const double depth = row.capsule.radius - glm::length(glm::cross(end - from, along));
            CHECK_NEAR(std::fabs(out[i].point.x), row.end.x, 1e-3f);
            CHECK_NEAR(out[i].penetration, static_cast<float>(depth), 1e-4f);
        }
    }
    // One end of the stretch beside the edge dips to 1.8 cm from the edge while the other rises to 12.3 cm, out of reach.
    const glm::quat dipping = lying(6.0f, glm::normalize(glm::vec3(0.0f, 1.0f, -1.0f)));
    CHECK(contactCapsuleBox(capsuleShape(beside, 0.1f, 2.0f, dipping), box, out) == 1);
    // Turned about the line from the edge to its axis, it comes nearest to the edge at its middle, and is held there too.
    const glm::quat tilted = lying(2.0f, glm::normalize(glm::vec3(0.0f, 1.0f, 1.0f)));
    REQUIRE(contactCapsuleBox(capsuleShape(beside, 0.1f, 2.0f, tilted), box, out) == 3);
    CHECK(out[2].penetration > std::max(out[0].penetration, out[1].penetration));
    CHECK(std::fabs(out[2].point.x) < 1e-3f);
}

TEST("a capsule that lies over the edge of a box rests on two points unless it barely reaches over the face") {
    Contact         out[MAX_CONTACTS_PER_MANIFOLD];
    const BoxShape  box   = boxShape(glm::vec3(0.0f), glm::vec3(0.5f));
    const glm::quat lying = glm::angleAxis(glm::radians(90.0f), glm::vec3(0.0f, 0.0f, 1.0f));
    // The axis runs 1 mm above the top face, and the radius is 2 mm. `over` is how much of the segment lies over the face.
    const auto overEdge = [&](float halfHeight, float over) {
        return capsuleShape(glm::vec3(0.5f - over + halfHeight, 0.501f, 0.0f), 0.002f, halfHeight, lying);
    };
    // One point with 0.05 mm of it over the face, two with 0.5 mm.
    CHECK(contactCapsuleBox(overEdge(0.0005f, 0.00005f), box, out) == 1);
    CHECK(contactCapsuleBox(overEdge(5.0f, 0.0005f), box, out) == 2);

    // Along the edge at +Z, its axis 9 cm above the top and 1 mm past the side. The top is the face that counts, although no point of the axis is above it.
    const CapsuleShape alongEdge = capsuleShape(glm::vec3(0.0f, 0.59f, 0.501f), 0.1f, 0.2f, lying);
    const int n = contactCapsuleBox(alongEdge, box, out);
    REQUIRE(n >= 2);
    CHECK(std::fabs(std::fabs(out[0].point.x) - 0.2f) < 1e-5f);
    CHECK(std::fabs(out[0].point.x + out[1].point.x) < 1e-5f);
    for (int i = 0; i < n; ++i) CHECK(out[i].point.z <= 0.5f + 1e-5f);
}

TEST("a rod sunk past the axis of a log is pushed out sideways and not out through its own end") {
    // A rod 2 cm thick and 60 cm long has sunk into a log that crosses under it, past the log's axis. The short way out is up, 2 cm; through the rod's end it would be 20 cm.
    Contact out[MAX_CONTACTS_PER_MANIFOLD];
    const glm::quat rolled = glm::angleAxis(glm::radians(30.0f), glm::vec3(0.0f, 0.0f, 1.0f));
    const BoxShape rod     = boxShape(glm::vec3(0.0f), glm::vec3(0.01f, 0.01f, 0.3f), rolled);
    const glm::quat alongX = glm::angleAxis(glm::half_pi<float>(), glm::vec3(0.0f, 0.0f, 1.0f));
    REQUIRE(
        contactCapsuleBox(capsuleShape(glm::vec3(0.0f, -0.005f, 0.1f), 0.0135f, 5.0f, alongX), rod, out) >= 1
    );
    CHECK(std::fabs(out[0].normal.z) < 1e-3f);
    CHECK(out[0].penetration < 0.05f);
}

TEST("a capsule up to 200 m long touches a box at its true depth") {
    // The distance from the segment to the box, by a search in double.
    const auto distance = [](const glm::dvec3& from, const glm::dvec3& to) {
        const auto off = [&](double t) {
            const glm::dvec3 at = from + (to - from) * t;
            return glm::length(at - glm::clamp(at, glm::dvec3(-1.0), glm::dvec3(1.0)));
        };
        double lo = 0.0;
        double hi = 1.0;
        for (int i = 0; i < 200; ++i) {
            const double third = (hi - lo) / 3.0;
            if (off(lo + third) < off(hi - third)) hi -= third;
            else lo += third;
        }
        return off(lo);
    };
    std::mt19937 random(7);
    std::uniform_real_distribution<float> spread(-1.0f, 1.0f);
    const BoxShape box = boxShape(glm::vec3(0.0f), glm::vec3(1.0f));
    int touching = 0;
    Contact out[MAX_CONTACTS_PER_MANIFOLD];
    for (int i = 0; i < 2000; ++i) {
        const float halfHeight = i % 2 ? 100.0f : 10.0f;
        const glm::vec3 drawn{spread(random), 0.01f * spread(random), spread(random)};
        const glm::vec3 along = glm::normalize(drawn);
        const glm::vec3 middle{1.2f * spread(random), 1.0f + 0.012f * spread(random), 1.2f * spread(random)};
        const CapsuleShape capsule = {middle - along * halfHeight, middle + along * halfHeight, 0.01f};
        const double apart = distance(glm::dvec3(capsule.a), glm::dvec3(capsule.b));
        // Only pairs that clearly touch, with the capsule's axis clearly outside the box.
        if (0.01 - apart <= 1e-4 || apart < 1e-3) continue;
        ++touching;
        const int count = contactCapsuleBox(capsule, box, out);
        REQUIRE(count > 0);
        float deepest = 0.0f;
        for (int c = 0; c < count; ++c) deepest = std::max(deepest, out[c].penetration);
        CHECK_NEAR(deepest, 0.01f - static_cast<float>(apart), 1e-4f);
    }
    CHECK(touching > 200);
}

TEST("two capsules touch as deep as they overlap, and at both ends when they lie along each other") {
    struct Row {
        const char*  name;
        CapsuleShape a;
        CapsuleShape b;
        int          count;
        glm::vec3    normal;  ///< From a to b
        glm::vec3    point;   ///< Of the deepest contact
        float        depth;   ///< Of the same one, meters
        float        slack;
    };
    const auto alongX = [](float radians) {
        return glm::angleAxis(radians, glm::vec3(0, 1, 0)) * glm::angleAxis(glm::half_pi<float>(), glm::vec3(0, 0, 1));
    };
    const glm::quat alongZ = glm::angleAxis(glm::half_pi<float>(), glm::vec3(1, 0, 0));
    const glm::vec3 up(0.0f, 1.0f, 0.0f);
    const glm::vec3 ahead(0.0f, 0.0f, 1.0f);
    const CapsuleShape rod  = capsuleShape(glm::vec3(0.0f), 0.1f, 1.0f, alongX(0.0f));
    const CapsuleShape twig = capsuleShape(glm::vec3(0.0f), 0.01f, 0.02f, alongX(0.0f));
    // A log of 40 m beside a rod of 178 m, 5e-4 rad off parallel: one end is 1.5 cm deep and the other 5 mm clear. In float the nearest points can land on the clear end.
    const CapsuleShape wire = capsuleShape(glm::vec3(0.0f), 0.05f, 89.0f, alongX(0.0f));
    const glm::vec3 beside(0.0f, 0.0f, 2.045f);
    const float dip = 20.0f * std::sin(5e-4f);
    const Row rows[] = {
        {"crossed",                       capsuleShape(glm::vec3(0.0f), 0.3f, 1.0f, alongX(0.0f)), capsuleShape(glm::vec3(0.0f, 0.5f, 0.0f), 0.22f, 1.0f, alongZ), 1, up, glm::vec3(0.0f, 0.29f, 0.0f), 0.02f, 1e-5f},
        {"two balls",                     capsuleShape(glm::vec3(0.0f), 0.5f, 0.0f), capsuleShape(glm::vec3(0.6f, 0.8f, 0.0f), 0.6f, 0.0f), 1, glm::vec3(0.6f, 0.8f, 0.0f), glm::vec3(0.27f, 0.36f, 0.0f), 0.1f, 1e-5f},
        {"along each other, 2 degrees",   rod, capsuleShape(glm::vec3(0.0f, 0.19f, 0.0f), 0.1f, 1.0f, alongX(glm::radians(2.0f))), 3, up, glm::vec3(0.0f, 0.095f, 0.0f), 0.01f, 1e-5f},
        {"along each other, 10 degrees",  twig, capsuleShape(glm::vec3(0.0f, 0.019f, 0.0f), 0.01f, 0.02f, alongX(glm::radians(10.0f))), 3, up, glm::vec3(0.0f, 0.0095f, 0.0f), 0.001f, 1e-5f},
        {"almost parallel, one way",      wire, capsuleShape(beside, 2.0f, 20.0f, alongX(5e-4f)), 1, ahead, glm::vec3(20.0f, 0.0f, 0.0475f - 0.5f * dip), 0.005f + dip, CONTACT_TOLERANCE},
        {"almost parallel, the other way", wire, capsuleShape(beside, 2.0f, 20.0f, alongX(-5e-4f)), 1, ahead, glm::vec3(-20.0f, 0.0f, 0.0475f - 0.5f * dip), 0.005f + dip, CONTACT_TOLERANCE}
    };
    Contact out[MAX_CONTACTS_PER_MANIFOLD];
    for (const Row& row : rows) {
        for (const bool swapped : {false, true}) {
            std::printf("  %s%s\n", row.name, swapped ? ", swapped" : "");
            const int count = swapped ? contactCapsuleCapsule(row.b, row.a, out) : contactCapsuleCapsule(row.a, row.b, out);
            REQUIRE(count == row.count);
            const Contact& deepest = *std::max_element(out, out + count, [](const Contact& a, const Contact& b) {
                return a.penetration < b.penetration;
            });
            CHECK_NEAR(deepest.normal, swapped ? -row.normal : row.normal, row.slack);
            CHECK_NEAR(deepest.point, row.point, row.slack);
            CHECK_NEAR(deepest.penetration, row.depth, row.slack);
        }
    }
    const CapsuleShape ball = capsuleShape(glm::vec3(0.0f), 0.5f, 0.0f);
    CHECK(contactCapsuleCapsule(ball, capsuleShape(glm::vec3(0.6f, 0.81f, 0.0f), 0.49f, 0.0f), out) == 0);
}

TEST("two capsules whose axes almost meet are pushed apart across the axes and never along them") {
    Contact out[MAX_CONTACTS_PER_MANIFOLD];
    // One along X and one along Y, their axes half a millimeter apart along Z, which is square to both.
    const glm::quat    alongX  = glm::angleAxis(glm::radians(90.0f), glm::vec3(0, 0, 1));
    const CapsuleShape lying   = capsuleShape(glm::vec3(0.0f), 0.3f, 1.0f, alongX);
    const CapsuleShape upright = capsuleShape(glm::vec3(0.0f, 0.0f, 0.0005f), 0.3f, 1.0f);
    REQUIRE(contactCapsuleCapsule(lying, upright, out) == 1);
    CHECK_NEAR(out[0].normal, glm::vec3(0.0f, 0.0f, 1.0f), 1e-5f);
    CHECK_NEAR(out[0].penetration, 0.5995f, 1e-4f);

    // Side by side, 0.9 mm apart. They touch at each end of the stretch they share, with a normal from A's middle to B's.
    for (const float side : {1.0f, -1.0f}) {
        const glm::vec3    middle(0.0009f * side, 0.3f, 0.0005f);
        const CapsuleShape beside = capsuleShape(middle, 0.3f, 1.0f);
        REQUIRE(contactCapsuleCapsule(upright, beside, out) == 2);
        for (int i = 0; i < 2; ++i) {
            CHECK(std::abs(out[i].normal.y) < 1e-5f);
            CHECK(glm::dot(out[i].normal, middle - glm::vec3(0.0f, 0.0f, 0.0005f)) > 0.0f);
        }
        CHECK_NEAR(std::min(out[0].point.y, out[1].point.y), -0.7f, 1e-4f);
        CHECK_NEAR(std::max(out[0].point.y, out[1].point.y), 1.0f, 1e-4f);
    }

    // A ball whose center lies 0.3 mm off the axis of a post. The normal must point across the post, never along it.
    const CapsuleShape ball = capsuleShape(glm::vec3(0.0f, 0.0f, 0.0003f), 0.1f, 0.0f);
    REQUIRE(contactCapsuleCapsule(ball, capsuleShape(glm::vec3(0.0f), 0.2f, 1.0f), out) == 1);
    CHECK(std::abs(out[0].normal.y) < 1e-5f);
}

TEST("a capsule that lies along another one, or in a cradle of two, falls asleep without rocking") {
    // On one contact point the upper capsule would rock from end to end down into the lower ones.
    const glm::quat alongX = glm::angleAxis(glm::radians(90.0f), glm::vec3(0, 0, 1));
    for (const float turn : {0.0f, 0.001f, glm::pi<float>()}) {
        for (const bool cradle : {false, true}) {
            World world;
            const auto lying = [&](const glm::vec3& at, Motion motion) {
                const uint32_t body = world.capsule(at, 0.1f, 1.0f);
                world[body].rotation = alongX;
                world[body].motion   = motion;
                return body;
            };
            const float rise = cradle ? std::sqrt(0.2f * 0.2f - 0.15f * 0.15f) : 0.2f;
            for (const float z : cradle ? std::vector<float>{-0.15f, 0.15f} : std::vector<float>{0.0f}) {
                lying(glm::vec3(0.0f, 0.1f, z), Motion::Static);
            }
            const uint32_t laid = lying(glm::vec3(0.0f, 0.1f + rise, 0.0f), Motion::Dynamic);
            world[laid].rotation = glm::angleAxis(turn, glm::vec3(0, 1, 0)) * alongX;
            world.step(300);
            CHECK(world[laid].sleeping);
            CHECK_NEAR(world[laid].position.y, 0.1f + rise, 0.002f);
        }
    }
}

TEST("a triangle pushes a shape out of its front, however deep the shape has sunk") {
    struct Row {
        const char*  name;
        glm::vec3    triangle[3];
        SupportShape shape;
        int          count;
        float        normal;      ///< Along y
        float        shallowest;  ///< Of its contacts, meters
        float        deepest;
    };
    const SupportShape resting = supportOf(boxShape(glm::vec3(-1.0f, 0.49f, -1.0f), glm::vec3(0.5f)));
    const SupportShape sunk    = supportOf(capsuleShape(glm::vec3(-1.0f, -0.2f, -1.0f), 0.3f, 0.0f));
    // The axis of one rod is 20 degrees off the face, and the balls around both its ends reach below the face. At 60 degrees the ball at the high end clears it.
    const auto rod = [](float height, float degrees) {
        const glm::quat leaning = glm::angleAxis(glm::radians(90.0f - degrees), glm::vec3(0.0f, 0.0f, 1.0f));
        return supportOf(capsuleShape(glm::vec3(-1.0f, height, -1.0f), 0.01f, 0.01f, leaning));
    };
    const float low  = 0.01f * std::sin(glm::radians(20.0f));
    const float high = 0.01f * std::sin(glm::radians(60.0f));
    // A sliver 60 m long and 1.5 cm wide at its square end, and a line, whose middle corner lies a tenth of a millimeter off it, so that the direction of its face is only rounding.
    const glm::vec3 acute(-50.0f, 0.0f, 0.0f);
    const glm::vec3 wide(10.0f, 0.0f, 0.015f);
    const glm::vec3 square(10.0f, 0.0f, 0.0f);
    const SupportShape speck = supportOf(boxShape(glm::vec3(5.0f, 0.004f, 0.0055f), glm::vec3(0.005f)));
    const SupportShape mote  = supportOf(boxShape(glm::vec3(0.0f, 0.004f, -0.00005f), glm::vec3(0.005f)));
    const Row rows[] = {
        {"a box on the front",              {{-5, 0, -5}, {-5, 0, 5}, {5, 0, -5}}, resting, 4, 1.0f, 0.01f, 0.01f},
        {"a box behind the front",          {{-5, 0, -5}, {5, 0, -5}, {-5, 0, 5}}, resting, 4, -1.0f, 0.99f, 0.99f},
        {"a ball sunk most of the way",     {{-5, 0, -5}, {-5, 0, 5}, {5, 0, -5}}, sunk, 1, 1.0f, 0.5f, 0.5f},
        {"a rod that both ends hold",       {{-5, 0, -5}, {-5, 0, 5}, {5, 0, -5}}, rod(0.005f, 20.0f), 2, 1.0f, 0.005f - low, 0.005f + low},
        {"a rod that one end holds",        {{-5, 0, -5}, {-5, 0, 5}, {5, 0, -5}}, rod(0.015f, 60.0f), 1, 1.0f, high - 0.005f, high - 0.005f},
        {"a sliver, its acute corner first", {acute, wide, square}, speck, 4, 1.0f, 0.001f, 0.001f},
        {"a sliver, its wide corner first",  {wide, square, acute}, speck, 4, 1.0f, 0.001f, 0.001f},
        {"a sliver, its square corner first", {square, acute, wide}, speck, 4, 1.0f, 0.001f, 0.001f},
        {"a line, which has no front",      {{-10.0f, 0.0f, 0.0f}, {10.0f, 0.0f, 0.0f}, {0.0f, 0.0f, -0.0001f}}, mote, 0, 0.0f, 0.0f, 0.0f}
    };
    Contact out[MAX_CONTACTS_PER_MANIFOLD];
    for (const Row& row : rows) {
        std::printf("  %s\n", row.name);
        const int count = contactTriangle(row.triangle, row.shape, out);
        REQUIRE(count == row.count);
        float shallowest = count > 0 ? INFINITY : 0.0f;
        float deepest    = 0.0f;
        for (int i = 0; i < count; ++i) {
            CHECK_NEAR(out[i].normal, glm::vec3(0.0f, row.normal, 0.0f), 1e-5f);
            shallowest = std::min(shallowest, out[i].penetration);
            deepest    = std::max(deepest, out[i].penetration);
        }
        CHECK_NEAR(shallowest, row.shallowest, 1e-5f);
        CHECK_NEAR(deepest, row.deepest, 1e-5f);
    }
}

TEST("a crate over the edge of a platform keeps the same four contact points and stays where it lies") {
    for (int place = 0; place < 12; ++place) {
        World world;
        world.params.dt = place % 2 == 0 ? 1.0f / 60.0f : 1.0f / 128.0f;
        const uint32_t ground = world.floor(0.0f, glm::vec3(2.0f, 1.0f, 2.0f));
        const float over      = 0.008f * static_cast<float>(place + 1);
        const glm::vec3 at(2.0f - over, 0.301f, 0.04f * static_cast<float>(place));
        const uint32_t crate  = world.box(at, glm::vec3(0.4f, 0.3f, 0.4f));
        world[crate].rotation    = glm::angleAxis(glm::quarter_pi<float>(), glm::vec3(0.0f, 1.0f, 0.0f));
        world[crate].restitution = 0.0f;
        world[crate].canSleep    = false;
        world.step(300);
        const glm::vec3 lay = world[crate].position;
        REQUIRE(manifoldOf(world, ground, crate) != nullptr);
        const ContactManifold kept = *manifoldOf(world, ground, crate);
        REQUIRE(kept.count == 4);
        for (int i = 0; i < 600; ++i) {
            world.step();
            const ContactManifold* now = manifoldOf(world, ground, crate);
            REQUIRE(now != nullptr);
            REQUIRE(now->count == 4);
            for (const Contact& contact : now->contacts) CHECK(holds(kept, contact.point, 1e-3f));
        }
        CHECK(glm::length(world[crate].position - lay) < 1e-5f);
    }
}

TEST("a part on a flat floor of triangles has one manifold, with the contacts of a box floor") {
    const auto flat = [](float, float) { return 0.0f; };
    const BoxShape under = boxShape(glm::vec3(2.0f, -0.5f, 2.0f), glm::vec3(2.0f, 0.5f, 2.0f));
    const auto asOnBox = [&](const std::vector<glm::vec3>& floor, const BoxShape& part) {
        Contact onBox[MAX_CONTACTS_PER_MANIFOLD];
        const int count = contactBoxes(under, part, onBox);
        const std::vector<ContactManifold> found = contactsOf(floor, supportOf(part));
        REQUIRE(count > 0);
        REQUIRE(found.size() == 1u);
        REQUIRE(found[0].count == count);
        for (int i = 0; i < count; ++i) CHECK(holds(found[0], onBox[i].point, 1e-3f));
        return found[0];
    };
    std::mt19937 random(7);
    for (const float cell : {2.0f, 0.5f, 0.07f}) {
        std::vector<glm::vec3> floor = squaresOf(static_cast<int>(4.0f / cell), cell, flat);
        for (int turn = 0; turn < 40; ++turn) {
            for (size_t t = floor.size() / 3 - 1; t > 0; --t) {
                const size_t other = random() % (t + 1);
                for (size_t c = 0; c < 3; ++c) std::swap(floor[3 * t + c], floor[3 * other + c]);
            }
            const glm::quat yaw = glm::angleAxis(0.157f * static_cast<float>(turn), glm::vec3(0.0f, 1.0f, 0.0f));
            const glm::vec3 at(1.9f + 0.01f * static_cast<float>(turn), 0.2995f, 2.03f);
            const ContactManifold crate = asOnBox(floor, boxShape(at, glm::vec3(0.4f, 0.3f, 0.5f), yaw));
            REQUIRE(crate.count == 4);
            for (const Contact& contact : crate.contacts) {
                CHECK(contact.normal == glm::vec3(0.0f, 1.0f, 0.0f));
                CHECK_NEAR(contact.penetration, 0.0005f, 1e-6f);
            }

            const glm::quat lying = yaw * glm::angleAxis(glm::half_pi<float>(), glm::vec3(1.0f, 0.0f, 0.0f));
            const CapsuleShape log = capsuleShape(at - glm::vec3(0.0f, 0.1f, 0.0f), 0.2f, 0.6f, lying);
            const std::vector<ContactManifold> logs = contactsOf(floor, supportOf(log));
            REQUIRE(logs.size() == 1u);
            REQUIRE(logs[0].count == 2);
            for (const glm::vec3& end : {log.a, log.b}) CHECK(holds(logs[0], glm::vec3(end.x, 0.0f, end.z), 1e-3f));

            const CapsuleShape ball = capsuleShape(at, 0.3f, 0.0f);
            const std::vector<ContactManifold> balls = contactsOf(floor, supportOf(ball));
            REQUIRE(balls.size() == 1u);
            CHECK(balls[0].count == 1);
        }
    }

    // Over the corner of the floor, with a quarter of its face on it.
    const std::vector<glm::vec3> floor = squaresOf(16, 0.25f, flat);
    CHECK(asOnBox(floor, boxShape(glm::vec3(0.1f, 0.2995f, 0.2f), glm::vec3(0.4f, 0.3f, 0.5f))).count == 4);
    // A rod across the border at any angle. A seam between triangles that crosses its sides adds no contact.
    for (int turn = 0; turn < 24; ++turn) {
        const glm::quat yaw = glm::angleAxis(0.6f + 0.08f * static_cast<float>(turn), glm::vec3(0.0f, 1.0f, 0.0f));
        CHECK(asOnBox(floor, boxShape(glm::vec3(0.4f, 0.0495f, 2.0f), glm::vec3(0.05f, 0.05f, 1.0f), yaw)).count == 4);
    }
    // Tilted so that one side of its face is off the floor. Nothing takes the place of the corners there.
    const glm::quat tilt = glm::angleAxis(0.01f, glm::vec3(0.0f, 0.0f, 1.0f));
    CHECK(asOnBox(floor, boxShape(glm::vec3(2.0f, 0.302f, 2.0f), glm::vec3(0.4f, 0.3f, 0.45f), tilt)).count == 2);

    // With a hole inside its face, the box keeps its own four corners. With one at a corner, the area left has five, and four of them are kept.
    const auto without = [&](float low, float high) {
        std::vector<glm::vec3> holed;
        for (size_t t = 0; t < floor.size(); t += 3) {
            const glm::vec3 middle = (floor[t] + floor[t + 1] + floor[t + 2]) / 3.0f;
            if (std::min(middle.x, middle.z) > low && std::max(middle.x, middle.z) < high) continue;
            holed.insert(holed.end(), floor.begin() + static_cast<std::ptrdiff_t>(t), floor.begin() + static_cast<std::ptrdiff_t>(t) + 3);
        }
        return holed;
    };
    const BoxShape across = boxShape(glm::vec3(2.0f, 0.2995f, 2.0f), glm::vec3(0.4f, 0.3f, 0.45f));
    CHECK(asOnBox(without(1.75f, 2.25f), across).count == 4);
    const std::vector<ContactManifold> notched = contactsOf(without(2.25f, 3.0f), supportOf(across));
    REQUIRE(notched.size() == 1u);
    REQUIRE(notched[0].count == 4);
    for (const Contact& contact : notched[0].contacts) {
        float nearest = 1.0f;
        for (const glm::vec2& corner : {glm::vec2(1.6f, 1.55f), glm::vec2(2.4f, 1.55f), glm::vec2(2.4f, 2.25f), glm::vec2(2.25f, 2.45f), glm::vec2(1.6f, 2.45f)}) {
            nearest = std::min(nearest, glm::length(glm::vec2(contact.point.x, contact.point.z) - corner));
        }
        CHECK(nearest < 1e-3f);
    }
}

// The two sides of a floor @p thick, its middle at a height of 0: a triangle that faces up and one that faces down.
std::vector<glm::vec3> thinFloor(float thick) {
    const float top = 0.5f * thick;
    return {{-9, top, -9}, {-9, top, 9}, {9, top, -9}, {-9, -top, -9}, {9, -top, -9}, {-9, -top, 9}};
}

TEST("a body that falls onto a thin floor of triangles comes to rest on it, however fast it lands") {
    const float half = 0.3f;
    for (const float thick : {0.0f, 0.01f, 0.045f}) {
        for (const float speed : {3.0f, 6.0f, 9.0f}) {
            for (int from = 0; from < 10; ++from) {
                World world;
                world.meshes.emplace_back(thinFloor(thick));
                Body floor;
                floor.motion = Motion::Static;
                Part sides;
                sides.shape = Shape::Triangles;
                sides.mesh  = &world.meshes.back();
                world.add(floor, {sides});
                // Each starts a little higher than the one before, so it meets the floor at another moment of a step and sinks in by another depth.
                const glm::vec3 above(-3.0f, 1.0f + 0.01f * static_cast<float>(from), -3.0f);
                const uint32_t crate = world.box(above, glm::vec3(half));
                const uint32_t ball  = world.capsule(above + glm::vec3(1.0f, 0.0f, 0.0f), half, 0.0f);
                for (const uint32_t body : {crate, ball}) {
                    world[body].linearVelocity = glm::vec3(0.0f, -speed, 0.0f);
                    world[body].restitution    = 0.0f;
                }
                world.step(120);
                CHECK_NEAR(world[crate].position.y, 0.5f * thick + half, MAX_SINK);
                CHECK_NEAR(world[ball].position.y, 0.5f * thick + half, MAX_SINK);
            }
        }
    }
}

TEST("a shape that touches a triangle only past its edge gets a contact there, as deep as it reaches in, and not at its own deepest point") {
    // A flat floor whose edge runs along z at x = 1, and shapes beyond it that dip under that edge by 30 micrometers while their deepest points lie far below the floor's plane, off the floor.
    const uint32_t side = 5;
    const HeightGrid field(std::vector<float>(side * side, 0.0f), side, 0.5f);
    const glm::vec3 under(1.0f, 0.0f, -0.3f);
    const float dip = 3e-5f;

    // A cube on its corner, its diagonal upright and tipped a tenth of a radian, so that the face that faces down the most lies wholly past the floor's edge. Its edge from that corner, between the two faces that face the floor, runs under the floor's edge.
    const glm::vec3 x(-std::sqrt(2.0f / 3.0f), std::sqrt(1.0f / 3.0f), 0.0f);
    const glm::vec3 y(std::sqrt(1.0f / 6.0f), std::sqrt(1.0f / 3.0f), std::sqrt(0.5f));
    const glm::quat cube = glm::angleAxis(-0.1f, glm::vec3(0.0f, 0.0f, 1.0f)) * glm::quat_cast(glm::mat3(x, y, glm::cross(x, y)));
    const glm::vec3 along = cube * glm::vec3(1.0f, 0.0f, 0.0f);
    const float beyond = 0.01f;
    const glm::vec3 corner = under + glm::vec3(beyond, -beyond * along.y / -along.x - dip, 0.0f);

    // A box tipped onto its edge, that edge 1 cm past the floor's edge. The floor's edge pokes into the steeper of the box's two lower faces, between the box's ends, and holds the face at both ends.
    const glm::quat tipped = glm::angleAxis(0.7f, glm::vec3(0.0f, 0.0f, 1.0f));
    const glm::vec3 outward = tipped * glm::vec3(-1.0f, 0.0f, 0.0f);
    const glm::vec3 edge(under.x + beyond, (dip + -beyond * outward.x) / outward.y, -0.25f);

    // A capsule that leans across the floor's edge: its segment passes it at its radius less the dip, its lower end hangs past it.
    const float lean   = 0.5f;
    const float radius = 0.1f;
    const glm::vec3 down(std::sin(lean), -std::cos(lean), 0.0f);
    const glm::vec3 nearest = under + glm::vec3(std::cos(lean), std::sin(lean), 0.0f) * (radius - dip);

    // The spacing of floats from 1 to 2 m, where the coordinates of this test lie: what rounding moves a point by.
    const float spacing = std::numeric_limits<float>::epsilon();

    for (const bool mesh : {false, true}) {
        for (int shape = 0; shape < 3; ++shape) {
            World world;
            addGround(world, field, mesh);
            if (shape == 0) {
                const uint32_t body = world.box(corner + cube * glm::vec3(0.1f), glm::vec3(0.1f));
                world[body].rotation = cube;
            } else if (shape == 1) {
                const uint32_t body = world.box(edge + tipped * glm::vec3(0.1f, 0.1f, 0.0f), glm::vec3(0.1f));
                world[body].rotation = tipped;
            } else {
                const uint32_t body = world.capsule(nearest - down * 0.25f, radius, 0.4f);
                world[body].rotation = glm::angleAxis(lean, glm::vec3(0.0f, 0.0f, 1.0f));
            }
            world.step();
            REQUIRE(world.stepper.manifolds().size() == 1u);
            const ContactManifold& touch = world.stepper.manifolds()[0];
            REQUIRE(touch.count == (shape == 1 ? 2 : 1));
            for (int c = 0; c < touch.count; ++c) {
                const Contact& contact = touch.contacts[c];
                CHECK(contact.penetration > 0.0f);
                CHECK(contact.penetration <= dip + spacing);
                if (shape == 1) {
                    CHECK(glm::length(glm::vec2(contact.point.x - under.x, contact.point.y - under.y)) <= dip + spacing);
                    CHECK(std::fabs(std::fabs(contact.point.z - edge.z) - 0.1f) <= dip + spacing);
                } else {
                    CHECK(glm::distance(contact.point, under) <= dip + spacing);
                }
            }
            if (shape == 1) CHECK(std::fabs(touch.contacts[0].point.z - touch.contacts[1].point.z) > 0.1f);
        }
    }
}

TEST("a triangle pushes from past its edge only where the triangle beyond that edge does not stand in front") {
    // The shapes of the last test across a seam of the ground at x = 1, beyond which it runs on flat, folds up or folds down. They dip under the seam as before, and further on they lie deep in the ground beyond. Unless that ground falls away more steeply than the push from the seam rises, it stands in front of it, and holds the shapes alone.
    const uint32_t side = 9;
    const float spacing = 0.5f;
    const glm::vec3 under(1.0f, 0.0f, -0.3f);
    const float dip = 3e-5f;
    const glm::vec3 x(-std::sqrt(2.0f / 3.0f), std::sqrt(1.0f / 3.0f), 0.0f);
    const glm::vec3 y(std::sqrt(1.0f / 6.0f), std::sqrt(1.0f / 3.0f), std::sqrt(0.5f));
    const glm::quat cube = glm::angleAxis(-0.1f, glm::vec3(0.0f, 0.0f, 1.0f)) * glm::quat_cast(glm::mat3(x, y, glm::cross(x, y)));
    const glm::vec3 along = cube * glm::vec3(1.0f, 0.0f, 0.0f);
    const float beyond = 0.01f;
    const glm::vec3 corner = under + glm::vec3(beyond, -beyond * along.y / -along.x - dip, 0.0f);
    const float lean   = 0.5f;
    const float radius = 0.1f;
    const glm::vec3 down(std::sin(lean), -std::cos(lean), 0.0f);
    const glm::vec3 nearest = under + glm::vec3(std::cos(lean), std::sin(lean), 0.0f) * (radius - dip);

    for (const float fold : {0.0f, 0.1f, -0.1f}) {
        std::vector<float> heights;
        for (uint32_t j = 0; j < side; ++j) {
            for (uint32_t i = 0; i < side; ++i) heights.push_back(fold * std::max(0.0f, static_cast<float>(i) * spacing - 2.0f - under.x));
        }
        const HeightGrid field(heights, side, spacing);
        for (const bool mesh : {false, true}) {
            for (const bool box : {true, false}) {
                World world;
                addGround(world, field, mesh);
                if (box) {
                    const uint32_t body = world.box(corner + cube * glm::vec3(0.1f), glm::vec3(0.1f));
                    world[body].rotation = cube;
                } else {
                    const uint32_t body = world.capsule(nearest - down * 0.25f, radius, 0.4f);
                    world[body].rotation = glm::angleAxis(lean, glm::vec3(0.0f, 0.0f, 1.0f));
                }
                world.step();
                // The ground beyond is one plane, so one manifold.
                CHECK(world.stepper.manifolds().size() == 1u);
            }
        }
    }
}

TEST("a box in front of a triangle's face touches it exactly when no axis separates the two") {
    std::mt19937 random(13);
    const auto unit = [&] { return static_cast<float>(random() % 20001) / 10000.0f; };
    int met    = 0;
    int missed = 0;
    for (int drawn = 0; drawn < 20000; ++drawn) {
        MetTriangle triangle;
        for (glm::vec3& corner : triangle.corners) corner = randomPoint(random, 1.0f);
        const glm::vec3 face = glm::cross(triangle.corners[1] - triangle.corners[0], triangle.corners[2] - triangle.corners[0]);
        if (glm::length(face) < 0.05f) continue;
        // Over a point of the face, in front of it by up to the box's own size.
        float a = unit();
        float b = unit();
        if (a + b > 2.0f) {
            a = 2.0f - a;
            b = 2.0f - b;
        }
        const glm::vec3 over = triangle.corners[0] + (triangle.corners[1] - triangle.corners[0]) * (0.5f * a) + (triangle.corners[2] - triangle.corners[0]) * (0.5f * b);
        const glm::vec3 half = glm::vec3(0.05f) + glm::vec3(unit(), unit(), unit()) * 0.4f;
        const BoxShape box   = boxShape(over + glm::normalize(face) * ((0.02f + unit() * 0.5f) * glm::length(half)), half, randomRotation(random));
        const float overlap  = overlapOf(box, triangle.corners);
        // Skip a box that touches so lightly that a float cannot tell.
        if (std::fabs(overlap) < 1e-4f) continue;
        const bool meets = meetTriangle(supportOf(box), triangle) == Meeting::Face;
        CHECK(meets == (overlap > 0.0f));
        met += meets;
        missed += !meets;
    }
    REQUIRE(met > 1000);
    REQUIRE(missed > 1000);
}

TEST("a triangle a kilometer across has one manifold, although rounding moves its corners off its plane") {
    std::mt19937 random(11);
    std::uniform_real_distribution<float> along(-MAX_EXTENT, MAX_EXTENT);
    int rounded = 0;
    for (int drawn = 0; drawn < 400; ++drawn) {
        std::vector<glm::vec3> slope(3);
        for (glm::vec3& corner : slope) corner = glm::vec3(along(random), along(random), along(random));
        const glm::vec3 face   = glm::cross(slope[1] - slope[0], slope[2] - slope[0]);
        const glm::vec3 normal = face / glm::length(face);
        for (int c : {1, 2}) rounded += std::fabs(glm::dot(slope[c] - slope[0], normal)) > CONTACT_TOLERANCE;
        const glm::vec3 middle = (slope[0] + slope[1] + slope[2]) / 3.0f;
        CHECK(contactsOf(slope, supportOf(capsuleShape(middle + normal * 0.4f, 0.5f, 0.0f))).size() == 1u);
    }
    REQUIRE(rounded > 0);
}

TEST("what lies awake across a seam of the ground, flat or in a valley, lies still, held by the planes under it") {
    skipSanitized();
    // The seam runs along x = 0 of a grid and of a mesh of the same triangles, flat or with both sides rising at 5 degrees. Three crates lie across it at three offsets, in one of four yaws, and a log lies along it. Once they have settled they are held for a minute, slower than STILL_SPEED.
    const uint32_t side = 17;
    const float spacing = 0.5f;
    const glm::vec3 half(0.4f, 0.3f, 0.5f);
    const float reach = glm::length(glm::vec2(half.x, half.z));
    for (const float slope : {0.0f, 0.0875f}) {
        std::vector<float> heights;
        for (uint32_t j = 0; j < side; ++j) {
            for (uint32_t i = 0; i < side; ++i) heights.push_back(slope * std::fabs(static_cast<float>(i) * spacing - 4.0f));
        }
        const HeightGrid field(heights, side, spacing);
        for (const bool mesh : {false, true}) {
            for (int turn = 0; turn < 4; ++turn) {
                std::printf("  %s with a slope of %g, crates turned by %g degrees\n", mesh ? "a mesh" : "a grid", static_cast<double>(slope), 22.5 * turn);
                World world;
                addGround(world, field, mesh);
                for (int place = 0; place < 3; ++place) {
                    const float offset = 0.2f * static_cast<float>(place) * half.x;
                    const glm::vec3 at(offset, half.y + slope * (offset + reach) + 0.01f, 1.5f * static_cast<float>(place) - 2.9f);
                    const uint32_t crate = world.box(at, half);
                    world[crate].rotation = glm::angleAxis(glm::quarter_pi<float>() * 0.5f * static_cast<float>(turn), glm::vec3(0.0f, 1.0f, 0.0f));
                }
                const uint32_t log = world.capsule(glm::vec3(0.0f, 0.21f, 2.0f), 0.2f, 0.6f);
                world[log].rotation = glm::angleAxis(glm::half_pi<float>(), glm::vec3(1.0f, 0.0f, 0.0f));
                for (Body& body : world.bodies) body.canSleep = false;
                world.step(600);
                float fastest = 0.0f;
                for (int i = 0; i < 3600; ++i) {
                    world.step();
                    std::vector<int> planes(world.bodies.size(), 0);
                    for (const ContactManifold& manifold : world.stepper.manifolds()) {
                        ++planes[manifold.bodyA];
                        ++planes[manifold.bodyB];
                    }
                    for (uint32_t body = 1; body < world.bodies.size(); ++body) {
                        CHECK(planes[body] <= (slope > 0.0f ? 2 : 1));
                        fastest = std::max(fastest, glm::length(world[body].linearVelocity));
                    }
                }
                CHECK(fastest < STILL_SPEED);
            }
        }
    }
}

TEST("a ball and a lying capsule roll over the seams of a floor of tiles as over one floor, slow or fast, straight or slanting") {
    const float radius = 0.25f;
    struct Floor {
        const char* name;
        bool        boxes;
        bool        meshes;
    };
    const Floor floors[] = {{"boxes", true, false}, {"meshes", false, true}, {"boxes and meshes in turn", true, true}};
    const auto tile = [](World& world, const glm::vec3& top, bool mesh) {
        if (mesh) {
            world[world.meshFloor(0.0f, 1.0f, 1)].position = top;
        } else {
            world[world.floor(0.0f, glm::vec3(0.5f))].position = top - glm::vec3(0.0f, 0.5f, 0.0f);
        }
    };
    for (const float halfHeight : {0.0f, 0.5f}) {
        for (const float turn : {0.0f, 0.6f}) {
            for (const float speed : {1.0f, 3.0f, 10.0f, 20.0f}) {
                const glm::quat yaw = glm::angleAxis(-turn, glm::vec3(0.0f, 1.0f, 0.0f));
                const glm::vec3 way = yaw * glm::vec3(1.0f, 0.0f, 0.0f);
                // Where it ends after two seconds.
                const auto rolled = [&](World& world) {
                    const uint32_t body = world.capsule(glm::vec3(0.03f, radius, 0.17f), radius, halfHeight);
                    world[body].rotation        = yaw * glm::angleAxis(glm::half_pi<float>(), glm::vec3(1.0f, 0.0f, 0.0f));
                    world[body].linearVelocity  = speed * way;
                    world[body].angularVelocity = glm::cross(glm::vec3(0.0f, 1.0f, 0.0f), way) * (speed / radius);
                    for (int i = 0; i < 120; ++i) {
                        world.step();
                        CHECK(world[body].position.y <= radius + CONTACT_TOLERANCE);
                    }
                    return world[body].position;
                };
                World whole;
                whole.floor();
                const glm::vec3 meant = rolled(whole);
                for (const Floor& floor : floors) {
                    std::printf("  a %s over %s at %g m/s, turned by %g\n", halfHeight > 0.0f ? "capsule" : "ball", floor.name, static_cast<double>(speed), static_cast<double>(turn));
                    World tiled;
                    for (int x = -1; x < 42; ++x) {
                        for (int z = -2; z < 26; ++z) {
                            const glm::vec3 top(x, 0.0f, z);
                            if (std::fabs(glm::dot(top, glm::cross(way, glm::vec3(0.0f, 1.0f, 0.0f)))) > 2.0f) continue;
                            tile(tiled, top, floor.meshes && (!floor.boxes || (x + z) % 2 != 0));
                        }
                    }
                    CHECK(glm::length(rolled(tiled) - meant) < 0.01f * glm::length(meant));
                }
            }
        }
    }
}

TEST("a crate slides onto the next tile as over one floor, also where it has barely reached it as a step begins") {
    const glm::vec3 half(0.25f);
    const float     sunk = 3e-4f;
    for (const float yaw : {0.0f, 0.3f}) {
        for (const float reach : {0.5f * sunk, 0.9f * sunk}) {
            // The speed after a step that begins with its front @p reach past x = 0.
            const auto slid = [&](World& world) {
                const float front    = half.x * (std::cos(yaw) + std::sin(yaw));
                const uint32_t crate = world.box(glm::vec3(reach - front, half.y - sunk, 0.1f), half);
                world[crate].rotation       = glm::angleAxis(yaw, glm::vec3(0.0f, 1.0f, 0.0f));
                world[crate].linearVelocity = glm::vec3(3.0f, 0.0f, 0.0f);
                world.step();
                return world[crate].linearVelocity;
            };
            World whole;
            whole.floor();
            const glm::vec3 meant = slid(whole);
            for (const int meshes : {0, 1, 2}) {
                std::printf("  turned by %g, %g mm past the seam, from a %s onto a %s\n", static_cast<double>(yaw), 1e3 * static_cast<double>(reach), meshes == 2 ? "mesh" : "box", meshes > 0 ? "mesh" : "box");
                World tiled;
                for (const float side : {-0.5f, 0.5f}) {
                    if (meshes == 2 || (meshes == 1 && side > 0.0f)) tiled[tiled.meshFloor(0.0f, 1.0f, 1)].position.x = side;
                    else tiled[tiled.floor(0.0f, glm::vec3(0.5f))].position.x = side;
                }
                CHECK(glm::length(slid(tiled) - meant) < 0.01f * glm::length(meant));
            }
        }
    }
}

TEST("two boxes that graze each other at an edge do not touch, and they do where one of them reaches further in") {
    const float     shallow = 0.5f * DEEPEST_SINK;
    const glm::vec3 half(0.25f);
    const BoxShape  tile = boxShape(glm::vec3(0.5f, -0.5f, 0.0f), glm::vec3(0.5f));
    const BoxShape  wall = boxShape(glm::vec3(0.5f, 0.5f, 0.0f), glm::vec3(0.5f));
    // Of a crate, the edge that reaches @p in past x = 0 and @p down below y = 0.
    const auto crateAt = [&](float in, float down, float tip) {
        const glm::quat turn = glm::angleAxis(tip, glm::vec3(0.0f, 0.0f, 1.0f));
        return boxShape(glm::vec3(in, -down, 0.0f) - turn * glm::vec3(half.x, -half.y, 0.0f), half, turn);
    };
    struct Row {
        const char* name;
        BoxShape    crate;
        BoxShape    ground;
        int         count;
    };
    const Row rows[] = {
        {"over the edge of a tile by less than it may sink", crateAt(shallow, shallow, 0.0f),         tile, 0},
        {"tipped forward over the edge of a tile",           crateAt(0.8f * shallow, shallow, -0.2f), tile, 0},
        {"against a curb of 2 mm",                           crateAt(shallow, 2e-3f, 0.0f),           tile, 4},
        {"on a ledge of 2 mm",                               crateAt(2e-3f, shallow, 0.0f),           tile, 4},
        {"flat on a tile",                                   crateAt(0.5f, shallow, 0.0f),            tile, 4},
        {"tipped against the foot of a wall",                crateAt(shallow, shallow, 0.2f),         wall, 2}
    };
    Contact out[MAX_CONTACTS_PER_MANIFOLD];
    for (const Row& row : rows) {
        std::printf("  a crate %s\n", row.name);
        CHECK(contactBoxes(row.crate, row.ground, out) == row.count);
        CHECK(contactBoxes(row.ground, row.crate, out) == row.count);
    }
}

TEST("a round part that a face holds still touches each edge that stands out of the face, and each that another part meets") {
    const float radius = 0.25f;
    const float sunk   = 2e-4f;
    struct Row {
        const char*            name;
        std::vector<glm::vec3> tops;    ///< Of the tiles, each 1 m wide and a body of its own
        glm::vec3              center;  ///< Of the round part
        size_t                 touches;
    };
    const Row rows[] = {
        {"a flush seam ahead",  {{-0.5f, 0.0f, 0.0f}, {0.5f, 0.0f, 0.0f}},    {-0.005f, radius - sunk, 0.0f},           1},
        {"a curb of 2 mm",      {{-0.5f, 0.0f, 0.0f}, {0.5f, 0.002f, 0.0f}},  {-0.03f, radius - sunk, 0.0f},            2},
        {"a wall",              {{-0.5f, 0.0f, 0.0f}, {0.5f, 0.9f, 0.0f}},    {sunk - radius, radius - sunk, 0.0f},     2},
        {"a gap of 3 cm",       {{-0.515f, 0.0f, 0.0f}, {0.515f, 0.0f, 0.0f}}, {0.0f, radius - 5e-4f - sunk, 0.0f},     2}
    };
    for (const Row& row : rows) {
        for (const float halfHeight : {0.0f, 0.3f}) {
            std::printf("  a %s at %s\n", halfHeight > 0.0f ? "lying capsule" : "ball", row.name);
            World world;
            for (const glm::vec3& top : row.tops) world[world.floor(0.0f, glm::vec3(0.5f))].position = top - glm::vec3(0.0f, 0.5f, 0.0f);
            const uint32_t body = world.capsule(row.center, radius, halfHeight);
            world[body].rotation = glm::angleAxis(glm::half_pi<float>(), glm::vec3(1.0f, 0.0f, 0.0f));
            world.step();
            CHECK(world.stepper.touching().size() == row.touches);
        }
    }

    // One ball of a dumbbell lies on a tile, and the other on the edge of the next tile, over a hole.
    World world;
    for (const float x : {-0.5f, 1.005f}) world[world.floor(0.0f, glm::vec3(0.5f))].position = glm::vec3(x, -0.5f, 0.0f);
    Body dumbbell;
    dumbbell.position = glm::vec3(0.0f, radius - sunk, 0.0f);
    world.add(dumbbell, {capsulePart(radius, 0.0f, glm::vec3(-0.5f, 0.0f, 0.0f)), capsulePart(radius, 0.0f, glm::vec3(0.5f, 0.0f, 0.0f))});
    world.step();
    CHECK(world.stepper.touching().size() == 2u);
}

TEST("a log with one heavier end lies still across two tiles, one of them higher by almost as much as a body may sink") {
    for (const float heavier : {0.05f, 0.1f}) {
        std::printf("  its middle %g m from its center of mass\n", static_cast<double>(heavier));
        World world;
        for (const float side : {-1.0f, 1.0f}) {
            const float top = side > 0.0f ? 0.95f * DEEPEST_SINK : 0.0f;
            world[world.floor(top, glm::vec3(1.0f))].position.x = side;
        }
        Body body;
        body.position = glm::vec3(0.0f, 0.21f, 0.0f);
        body.rotation = glm::angleAxis(glm::half_pi<float>(), glm::vec3(0.0f, 0.0f, 1.0f));
        body.canSleep = false;
        const uint32_t log = world.add(body, {capsulePart(0.2f, 0.6f, glm::vec3(0.0f, heavier, 0.0f))});
        world.step(600);
        for (int i = 0; i < 600; ++i) {
            world.step();
            CHECK(glm::length(world[log].linearVelocity) < STILL_SPEED);
        }
    }
}

TEST("a crate or a plate lying awake on ground that bends at every triangle lies still") {
    skipSanitized();
    // Gentle hills, ground rough at every triangle and a hollow, as a grid and as a mesh of the same triangles, each with a crate and a plate at eight places drawn at random and turned at random, at steps of 1/60 and 1/128 s. Once it has settled for 10 s it is held for 20 s, slower than STILL_SPEED.
    using Ground = float (*)(float, float);
    const uint32_t side = 25;
    const float spacing = 0.5f;
    const float middle = 0.5f * static_cast<float>(side - 1) * spacing;
    const Ground grounds[] = {
        [](float x, float z) { return 0.3f * std::sin(x * 0.7f) * std::cos(z * 0.5f); },
        [](float x, float z) { return 0.01f * std::sin(x * 37.0f) * std::cos(z * 23.0f); },
        [](float x, float z) { return 0.02f * (x * x + z * z); },
    };
    const glm::vec3 halves[] = {{0.4f, 0.3f, 0.5f}, {0.5f, 0.05f, 0.3f}};
    for (const Ground height : grounds) {
        std::vector<float> heights;
        for (uint32_t j = 0; j < side; ++j) {
            for (uint32_t i = 0; i < side; ++i) heights.push_back(height(static_cast<float>(i) * spacing - middle, static_cast<float>(j) * spacing - middle));
        }
        const HeightGrid field(heights, side, spacing);
        for (const bool mesh : {false, true}) {
            for (const glm::vec3& half : halves) {
                for (int place = 0; place < 8; ++place) {
                    std::mt19937 random(static_cast<uint32_t>(place));
                    std::uniform_real_distribution<float> unit(0.0f, 1.0f);
                    World world;
                    world.params.dt = place % 2 ? 1.0f / 128.0f : 1.0f / 60.0f;
                    addGround(world, field, mesh);
                    const float x = unit(random) * 0.8f - 0.4f;
                    const float z = unit(random) * 2.0f - 1.0f;
                    // Over the highest ground under its reach, so that it lands from no more than 2 mm.
                    const float reach = glm::length(half);
                    float high = -INFINITY;
                    for (float dx = -reach; dx <= reach; dx += 0.05f) {
                        for (float dz = -reach; dz <= reach; dz += 0.05f) high = std::max(high, height(x + dx, z + dz));
                    }
                    const uint32_t body = world.box(glm::vec3(x, high + half.y + 0.002f, z), half);
                    world[body].rotation = glm::angleAxis(unit(random) * glm::two_pi<float>(), glm::vec3(0.0f, 1.0f, 0.0f));
                    world[body].canSleep = false;
                    const int second = static_cast<int>(std::lround(1.0f / world.params.dt));
                    world.step(10 * second);
                    float fastest = 0.0f;
                    for (int i = 0; i < 20 * second; ++i) {
                        world.step();
                        fastest = std::max(fastest, glm::length(world[body].linearVelocity));
                    }
                    CHECK(fastest < STILL_SPEED);
                }
            }
        }
    }
}

TEST("a body that lies across a sharp ridge is held at the ridge, as deep as the ridge reaches in, and rests there") {
    // Each face rises 2 in 1 and meets the body from the side: the body's center lies beyond the face's edge, and it reaches past that edge by less than it lies below the face's plane. Placed at a depth, one step holds it at the ridge. Dropped from a millimeter over the ridge, it rests there, slower than STILL_SPEED.
    struct Ground {
        const char* name;
        float       ridge;  ///< How far a ridge runs from the middle on either side, meters; there is only one at 0
        bool        spike;  ///< Whether the ridge is a single point, on which nothing can rest
        float       half;   ///< Half the length of the body across it, meters
        glm::vec3   at;
        glm::quat   turn;
    };
    const glm::quat aside = glm::angleAxis(0.3f, glm::vec3(0.0f, 1.0f, 0.0f));
    const Ground grounds[] = {
        {"a ridge",    0.0f, false, 0.3f, glm::vec3(0.0f, 1.1f, 0.25f), NONE},
        {"two ridges", 0.5f, false, 0.8f, glm::vec3(0.05f, 1.1f, 0.25f), NONE},
        {"a spike",    0.0f, true,  0.3f, aside * glm::vec3(0.05f, 1.1f, 0.0f), aside}
    };
    const int side = 9;
    for (const Ground& ground : grounds) {
        std::vector<float> heights;
        for (int j = 0; j < side; ++j) {
            for (int i = 0; i < side; ++i) {
                const bool high = std::fabs(0.5f * static_cast<float>(i - 4)) == ground.ridge && (j == 4 || !ground.spike);
                heights.push_back(high ? 1.0f : 0.0f);
            }
        }
        const HeightGrid field(heights, side, 0.5f);
        for (const bool mesh : {false, true}) {
            for (const bool capsule : {false, true}) {
                std::printf("  a %s on %s of a %s\n", capsule ? "log" : "plank", ground.name, mesh ? "mesh" : "grid");
                const auto place = [&](World& world, float sink) {
                    addGround(world, field, mesh);
                    const glm::vec3 at = ground.at - glm::vec3(0.0f, sink, 0.0f);
                    if (!capsule) {
                        const uint32_t plank = world.box(at, glm::vec3(ground.half, 0.1f, 0.2f));
                        world[plank].rotation = ground.turn;
                        return plank;
                    }
                    const uint32_t log = world.capsule(at, 0.1f, ground.half);
                    world[log].rotation = ground.turn * glm::angleAxis(glm::half_pi<float>(), glm::vec3(0.0f, 0.0f, 1.0f));
                    return log;
                };
                for (const float sink : {1e-3f, 1e-2f}) {
                    World world;
                    place(world, sink);
                    world.step();
                    REQUIRE(!world.stepper.manifolds().empty());
                    for (const ContactManifold& manifold : world.stepper.manifolds()) {
                        for (int c = 0; c < manifold.count; ++c) {
                            const Contact& contact = manifold.contacts[c];
                            CHECK(std::fabs(contact.penetration - sink) < CONTACT_TOLERANCE);
                            CHECK(glm::distance(contact.normal, glm::vec3(0.0f, 1.0f, 0.0f)) <= std::numeric_limits<float>::epsilon());
                            CHECK(std::fabs(std::fabs(contact.point.x) - ground.ridge) <= sink);
                            CHECK(std::fabs(contact.point.y - 1.0f) <= sink);
                        }
                    }
                    if (!ground.spike) continue;
                    // Each face that the point belongs to gives that one point, so only the first is kept.
                    REQUIRE(world.stepper.manifolds().size() == 1u);
                    REQUIRE(world.stepper.manifolds()[0].count == 1);
                    CHECK(std::fabs(world.stepper.manifolds()[0].contacts[0].point.z) <= sink);
                }
                if (ground.spike) continue;
                World world;
                const uint32_t body = place(world, -1e-3f);
                world[body].canSleep = false;
                world.step(300);
                float deepest = 0.0f;
                float low     = world[body].position.y;
                float high    = low;
                float fastest = 0.0f;
                for (int i = 0; i < 300; ++i) {
                    world.step();
                    for (const ContactManifold& manifold : world.stepper.manifolds()) {
                        for (int c = 0; c < manifold.count; ++c) deepest = std::max(deepest, manifold.contacts[c].penetration);
                    }
                    low     = std::min(low, world[body].position.y);
                    high    = std::max(high, world[body].position.y);
                    fastest = std::max(fastest, glm::length(world[body].linearVelocity));
                }
                CHECK(deepest > 0.0f);
                CHECK(deepest <= DEEPEST_SINK);
                CHECK(high - low <= CONTACT_TOLERANCE);
                CHECK(fastest < STILL_SPEED);
            }
        }
    }
}

TEST("a capsule that tips over onto a floor ends up lying on it, also the thinnest that a step takes") {
    // Each capsule is half as thick as it is long and stands on its lower end, 10 degrees off upright.
    for (const bool mesh : {true, false}) {
        for (const float length : {4.0f * MIN_SIZE, 0.05f, 0.1f, 1.0f}) {
            World world;
            const uint32_t ground = mesh ? world.meshFloor() : world.floor();
            const float radius = length * 0.25f;
            const float tilt   = glm::radians(10.0f);
            const uint32_t capsule =
                world.capsule(glm::vec3(0.3f, radius * std::cos(tilt) + radius, 0.2f), radius, radius);
            world[capsule].rotation = glm::angleAxis(tilt, glm::vec3(0.0f, 0.0f, 1.0f));
            world[capsule].canSleep = false;
            world.step(120);
            CHECK_NEAR(tiltDegrees(world[capsule]), 90.0f, 1.0f);
            CHECK_NEAR(world[capsule].position.y, radius, 5e-4f);
            CHECK(manifoldOf(world, capsule, ground) != nullptr);
            CHECK(touches(world, capsule, ground));
        }
    }
}

TEST("a triangle does not push a shape that sits low beside its edge") {
    Contact         out[MAX_CONTACTS_PER_MANIFOLD];
    // The edge under test runs along x = 1, with the face at x < 1.
    const glm::vec3 ledge[3] = {{-5, 0, -5}, {1, 0, 5}, {1, 0, -5}};

    // Beside the edge: 20 cm in past it and 90 cm below the face.
    const SupportShape low = supportOf(boxShape(glm::vec3(1.3f, -0.4f, 0.0f), glm::vec3(0.5f)));
    CHECK(contactTriangle(ledge, low, out) == 0);

    // Just as far in, but on top.
    const SupportShape high = supportOf(boxShape(glm::vec3(1.3f, 0.49f, 0.0f), glm::vec3(0.5f)));
    REQUIRE(contactTriangle(ledge, high, out) > 0);
    CHECK_NEAR(out[0].normal, glm::vec3(0.0f, 1.0f, 0.0f), 1e-5f);
    CHECK_NEAR(out[0].penetration, 0.01f, 1e-4f);
}

TEST("boxes and capsules rest on every mesh of a body, but two meshes never touch") {
    World world;
    world.floor();
    world.meshes.push_back(cubeMesh(0.5f));
    Part hull;
    hull.shape = Shape::Triangles;
    hull.mesh  = &world.meshes.back();
    Part step = hull;
    step.center = glm::vec3(2.0f, 0.5f, 0.0f);

    Body lift;
    lift.motion   = Motion::Kinematic;
    lift.position = glm::vec3(0.0f, 0.5f, 0.0f);
    const uint32_t block = world.add(lift, {hull, step});
    // A trigger made of the same triangles, over the side of the block and the floor beside it.
    lift.position = glm::vec3(0.0f, 0.5f, 0.95f);
    lift.trigger  = true;
    const uint32_t sensor = world.add(lift, {hull});

    const uint32_t ball   = world.capsule(glm::vec3(-0.25f, 3.0f, -0.2f), 0.3f, 0.0f);
    const uint32_t crate  = world.box(glm::vec3(2.25f, 4.0f, 0.2f), glm::vec3(0.2f));
    const uint32_t beside = world.box(glm::vec3(0.0f, 3.0f, 1.2f), glm::vec3(0.2f));
    world.step(240);

    // The ball lies on the block and the crate on its step. The other box lies beside the block on the floor, inside the trigger.
    CHECK_NEAR(world[ball].position.y, 1.3f, 1e-3f);
    CHECK_NEAR(world[crate].position.y, 1.7f, 1e-3f);
    CHECK_NEAR(world[beside].position.y, 0.2f, 1e-3f);
    CHECK(manifoldOf(world, ball, block) != nullptr);
    CHECK(manifoldOf(world, crate, block) != nullptr);
    CHECK(touches(world, sensor, beside));
    CHECK(!touches(world, sensor, block));
}

TEST("GJK tells how far apart two shapes are, and when they overlap") {
    const glm::quat turned     = glm::angleAxis(glm::radians(45.0f), glm::vec3(0.0f, 1.0f, 0.0f));
    const glm::vec3 above[3]   = {{-1, 0.6f, -1}, {-1, 0.6f, 1}, {1, 0.6f, -1}};
    const glm::vec3 through[3] = {{-1, 0.4f, -1}, {-1, 0.4f, 1}, {1, 0.4f, -1}};
    const glm::vec3 small[3]   = {{-0.05f, 0, -0.05f}, {-0.05f, 0, 0.05f}, {0.05f, 0, -0.05f}};
    // From a random search, about the middle of a segment 1.6 cm and 88 cm long. GJK gets near the answer, takes a corner a second time and is left with an edge ten times as far away. It must return the nearer point it already had.
    const glm::vec3 segments[2][2] = {
        {{-1.57653463f, -8.92099953f, -10.0438566f}, {-1.59763682f, -9.07417679f, -10.0562429f}},
        {{0.617304683f, -8.70244217f, 6.17947865f}, {1.13141847f, -9.4103775f, 6.00528812f}}
    };
    glm::vec3 drawn[2][3] = {
        {{-1.05539441f, -8.12948513f, -9.32867146f}, {-2.82505703f, -10.2842407f, -12.6624851f}, {-2.8546505f, -11.2494879f, -11.7612123f}},
        {{3.87173533f, -6.55398464f, 9.40541649f}, {30.1664028f, 3.29101276f, 33.6790161f}, {-19.5931072f, -23.3150177f, -13.961441f}}
    };
    SupportShape found[2];
    for (int i = 0; i < 2; ++i) {
        const glm::vec3 center = (segments[i][0] + segments[i][1]) * 0.5f;
        found[i] = supportOf(CapsuleShape{segments[i][0] - center, segments[i][1] - center, 0.0f});
        for (glm::vec3& corner : drawn[i]) corner = corner - center;
    }
    const SupportShape box   = supportOf(boxShape(glm::vec3(0.0f), glm::vec3(0.5f)));
    const SupportShape brick = supportOf(boxShape(glm::vec3(0.0f), glm::vec3(0.02f)));
    const SupportShape face  = supportOfPoints(small, 3);
    const glm::vec3 edge = glm::vec3(0.0f, -0.02f, 0.02f);
    const glm::vec3 out  = glm::normalize(glm::vec3(0.0f, -1.0f, 1.0f));
    struct Row {
        const char*  name;
        SupportShape a;
        SupportShape b;
        float        gap;  ///< 0 for shapes that overlap, meters
    };
    const Row rows[] = {
        {"boxes that meet in a face",     box, supportOf(boxShape(glm::vec3(1.0f, 0.2f, 0.0f), glm::vec3(0.5f))), 0.0f},
        {"boxes beside each other",       box, supportOf(boxShape(glm::vec3(1.01f, 0.2f, 0.0f), glm::vec3(0.5f))), 0.01f},
        {"a box within another",          box, supportOf(boxShape(glm::vec3(0.1f), glm::vec3(0.1f))), 0.0f},
        {"the corner of a turned box in", box, supportOf(boxShape(glm::vec3(1.2f, 0.0f, 0.0f), glm::vec3(0.5f), turned)), 0.0f},
        {"the corner of a turned box out", box, supportOf(boxShape(glm::vec3(1.22f, 0.0f, 0.0f), glm::vec3(0.5f), turned)), 0.72f - std::sqrt(0.5f)},
        {"a ball on a box",               box, supportOf(capsuleShape(glm::vec3(0.0f, 0.99f, 0.0f), 0.5f, 0.0f)), 0.0f},
        {"a ball over a box",             box, supportOf(capsuleShape(glm::vec3(0.0f, 1.01f, 0.0f), 0.5f, 0.0f)), 0.01f},
        {"a ball off the edge of a box",  box, supportOf(capsuleShape(glm::vec3(0.9f, 0.9f, 0.0f), 0.5f, 0.0f)), std::sqrt(0.32f) - 0.5f},
        {"a triangle over a box",         box, supportOfPoints(above, 3), 0.1f},
        {"a triangle through a box",      box, supportOfPoints(through, 3), 0.0f},
        {"a brick over a small triangle", face, supportOf(boxShape(glm::vec3(-0.02f, 0.035f, -0.07f), glm::vec3(0.02f))), 0.015f},
        {"a brick in a small triangle",   face, supportOf(boxShape(glm::vec3(-0.02f, 0.019f, -0.069f), glm::vec3(0.02f))), 0.0f},
        {"a small ball off a brick",      brick, supportOf(capsuleShape(edge + out * 0.035f, 0.02f, 0.0f)), 0.015f},
        {"a small ball in a brick",       brick, supportOf(capsuleShape(edge + out * 0.019f, 0.02f, 0.0f)), 0.0f},
        {"a short segment by a triangle", found[0], supportOfPoints(drawn[0], 3), 0.002606f},
        {"a long segment by a triangle",  found[1], supportOfPoints(drawn[1], 3), 0.0748f}
    };
    for (const Row& row : rows) {
        for (const bool swapped : {false, true}) {
            std::printf("  %s%s\n", row.name, swapped ? ", swapped" : "");
            glm::vec3 onA(0.0f);
            glm::vec3 onB(0.0f);
            const bool apart = swapped ? gjkNearest(row.b, row.a, onA, onB) : gjkNearest(row.a, row.b, onA, onB);
            CHECK(apart == (row.gap > 0.0f));
            if (apart) CHECK_NEAR(glm::length(onB - onA), row.gap, 1e-4f);
        }
    }
}

TEST("a step reports exactly the pairs that touch, each once and with the lower id first") {
    std::mt19937 random(9);
    World        world;
    world.params.gravity = glm::vec3(0.0f);
    std::vector<uint32_t> ids(160);
    for (uint32_t i = 0; i < ids.size(); ++i) ids[i] = 10 + i * 3;
    for (size_t i = ids.size(); i > 1; --i) std::swap(ids[i - 1], ids[random() % i]);
    for (uint32_t i = 0; i < ids.size(); ++i) {
        Body body;
        body.id       = ids[i];
        body.position = randomPoint(random, 4.0f);
        body.rotation = randomRotation(random);
        if (i % 3 == 0) world.add(body, {capsulePart(0.4f, 0.3f * (i % 2))});
        else world.add(body, {boxPart(glm::vec3(0.5f, 0.3f, 0.4f))});
    }
    const std::vector<Body> start = world.bodies;
    world.step();

    // Every pair tested directly, with the shapes where the step found them.
    const auto boxOf = [&](const Body& body) {
        return boxShape(body.position, world.parts[body.firstPart].halfExtents, body.rotation);
    };
    const auto capsuleOf = [&](const Body& body) {
        const Part& part = world.parts[body.firstPart];
        return capsuleShape(body.position, part.radius, part.halfHeight, body.rotation);
    };
    const auto isCapsule = [&](const Body& body) {
        return world.parts[body.firstPart].shape == Shape::Capsule;
    };

    std::set<std::pair<uint32_t, uint32_t>> expected;
    Contact                                 out[MAX_CONTACTS_PER_MANIFOLD];
    for (uint32_t i = 0; i < start.size(); ++i) {
        for (uint32_t j = i + 1; j < start.size(); ++j) {
            const Body& a = start[i];
            const Body& b = start[j];
            int n = 0;
            if (isCapsule(a) && isCapsule(b)) n = contactCapsuleCapsule(capsuleOf(a), capsuleOf(b), out);
            else if (isCapsule(a)) n = contactCapsuleBox(capsuleOf(a), boxOf(b), out);
            else if (isCapsule(b)) n = contactCapsuleBox(capsuleOf(b), boxOf(a), out);
            else n = contactBoxes(boxOf(a), boxOf(b), out);
            if (n > 0) expected.insert(std::minmax(a.id, b.id));
        }
    }

    int lowerFirst = 0;
    for (const Touch& touch : world.stepper.touching()) lowerFirst += world[touch.a].id < world[touch.b].id;
    const std::set<std::pair<uint32_t, uint32_t>> touched = touchedIds(world);
    CHECK(expected.size() > 50u);
    CHECK(touched == expected);
    CHECK(world.stepper.touching().size() == touched.size());
    CHECK(lowerFirst == static_cast<int>(world.stepper.touching().size()));
    for (const ContactManifold& manifold : world.stepper.manifolds()) {
        const Body& a = start[manifold.bodyA];
        const Body& b = start[manifold.bodyB];
        CHECK(a.id < b.id);
        CHECK(wellFormed(manifold.contacts, manifold.count, a.position, b.position));
    }
}

TEST("two bodies collide only when their layers, their triggers and their joints allow it") {
    CHECK(layersCollide(1, 2, 2, 1));
    CHECK(!layersCollide(1, ~0, 2, 2));
    CHECK(!layersCollide(2, 2, 1, ~0));
    CHECK(layersCollide(4, 4 | 1, 4, 4));

    World world;
    world.params.gravity = glm::vec3(0.0f);
    const auto pairAt = [&](float x) {
        const uint32_t a = world.box(glm::vec3(x, 0.0f, 0.0f));
        const uint32_t b = world.box(glm::vec3(x + 0.9f, 0.0f, 0.0f));
        return std::make_pair(a, b);
    };
    const auto [mutualA, mutualB]    = pairAt(0.0f);
    const auto [oneWayA, oneWayB]    = pairAt(5.0f);
    const auto [senseA, onStatic]    = pairAt(10.0f);
    const auto [senseB, onDynamic]   = pairAt(15.0f);
    const auto [senseC, onKinematic] = pairAt(20.0f);
    const auto [staticFirst, senseD] = pairAt(35.0f);

    world[mutualA].layer        = 1;
    world[mutualA].collidesWith = 2;
    world[mutualB].layer        = 2;
    world[mutualB].collidesWith = 1;
    world[oneWayA].layer        = 1;
    world[oneWayB].layer        = 2;
    world[oneWayB].collidesWith = 2;
    world[senseA].trigger       = true;
    world[onStatic].motion      = Motion::Static;
    world[senseB].trigger       = true;
    world[senseC].trigger       = true;
    world[onKinematic].motion   = Motion::Kinematic;
    world[staticFirst].motion   = Motion::Static;
    world[senseD].trigger       = true;

    const auto [heldA, heldB] = pairAt(25.0f);
    const auto [toldA, toldB] = pairAt(30.0f);
    Joint joint;
    joint.bodyA = heldA;
    joint.bodyB = heldB;
    world.joints.push_back(joint);
    joint.bodyA            = toldA;
    joint.bodyB            = toldB;
    joint.collideConnected = true;
    world.joints.push_back(joint);
    const std::vector<Body> start = world.bodies;
    world.step();

    CHECK(touches(world, mutualA, mutualB));
    CHECK(!touches(world, oneWayA, oneWayB));
    CHECK(!touches(world, senseA, onStatic));
    CHECK(!touches(world, staticFirst, senseD));
    CHECK(touches(world, senseB, onDynamic));
    CHECK(touches(world, senseC, onKinematic));
    CHECK(!touches(world, heldA, heldB));
    CHECK(touches(world, toldA, toldB));

    // A trigger senses what it overlaps, and neither of the two is pushed.
    CHECK(manifoldOf(world, senseB, onDynamic) == nullptr);
    CHECK(world[senseB].position == start[senseB].position);
    CHECK(world[onDynamic].position == start[onDynamic].position);
}

TEST("a resting pair always has the contacts that colliding it afresh would find") {
    World kept;
    kept.floor();
    const uint32_t box = kept.box(glm::vec3(0.3f, 0.495f, -0.2f));
    kept[box].rotation = glm::angleAxis(0.3f, glm::vec3(0.0f, 1.0f, 0.0f));
    kept[box].sleeping = true;
    kept.step(5);
    REQUIRE(kept[box].sleeping);

    const auto freshFrom = [&]() {
        auto fresh = std::make_unique<World>();
        fresh->bodies = kept.bodies;
        fresh->parts  = kept.parts;
        fresh->step();
        return fresh;
    };

    std::unique_ptr<World> fresh = freshFrom();
    kept.step();
    REQUIRE(kept.stepper.manifolds().size() == 1u);
    REQUIRE(fresh->stepper.manifolds().size() == 1u);
    CHECK(sameGeometry(kept.stepper.manifolds()[0], fresh->stepper.manifolds()[0]));

    // The caller moves the floor, so the pair is collided where it is now.
    kept[0].position.y -= 0.002f;
    fresh = freshFrom();
    kept.step();
    REQUIRE(kept.stepper.manifolds().size() == 1u);
    CHECK(sameGeometry(kept.stepper.manifolds()[0], fresh->stepper.manifolds()[0]));
    CHECK(kept.stepper.manifolds()[0].contacts[0].penetration < 0.004f);
}

TEST("a body asleep on a mesh wakes and falls when the mesh is built anew, turned or moved away under it") {
    struct Change {
        const char* name;
        void (*make)(World& world);
    };
    const Change changes[] = {
        {"a pit, whose bound still meets the box's", [](World& world) { world.meshes.back() = pitted(world.meshes.back()); }},
        {"a hole, with the bound as before",         [](World& world) { world.meshes.back() = holed(world.meshes.back()); }},
        {"turned",                                   [](World& world) { world[0].rotation = glm::angleAxis(glm::radians(-30.0f), glm::vec3(0.0f, 0.0f, 1.0f)); }},
        {"moved within its body",                    [](World& world) { world.parts[0].center.x = -8.0f; }}
    };
    for (const Change& change : changes) {
        std::printf("  %s\n", change.name);
        World world;
        world.meshes.push_back(gridMesh(10.0f, 8));
        // The mesh lies under the box and off the origin of its body. Two posts far off keep the body's bound where it is when the mesh moves.
        Part ground;
        ground.shape    = Shape::Triangles;
        ground.mesh     = &world.meshes.back();
        ground.center.x = 4.0f;
        Body body;
        body.motion     = Motion::Static;
        body.position.x = -4.0f;
        const glm::vec3 post(0.1f, 0.5f, 5.0f);
        world.add(body, {ground, boxPart(post, glm::vec3(-20.0f, -0.5f, 0.0f)), boxPart(post, glm::vec3(20.0f, -0.5f, 0.0f))});
        const uint32_t box = world.box(glm::vec3(0.0f, 0.495f, 0.0f));
        world[box].sleeping = true;
        world.step(5);
        REQUIRE(world[box].sleeping);

        change.make(world);
        world.step(30);
        CHECK(!world[box].sleeping);
        CHECK(world[box].position.y < 0.0f);
    }
}

TEST("a write to a height grid wakes each body whose ground it changes, dug or raised, and no other") {
    // Level except for a hill, whose middle is the point (14, 12), and a pit at a corner, so that the first writes below do not change the grid's bound.
    const uint32_t side = 65;
    std::vector<float> heights(side * side, 0.0f);
    for (uint32_t z = 11; z <= 13; ++z) {
        for (uint32_t x = 13; x <= 15; ++x) heights[z * side + x] = 1.0f;
    }
    heights.back() = -2.0f;
    HeightGrid written(heights, side, 0.5f);
    const HeightGrid left(heights, side, 0.5f);

    World worlds[2];
    addGround(worlds[0], written);
    addGround(worlds[1], left);
    uint32_t dug = 0, buried = 0, asleep = 0, awake = 0, plank = 0;
    for (World& world : worlds) {
        dug    = world.box(glm::vec3(-10.0f, 0.3f, 0.0f), glm::vec3(0.3f));
        buried = world.box(glm::vec3(0.0f, 0.3f, 0.0f), glm::vec3(0.3f));
        asleep = world.box(glm::vec3(10.0f, 0.3f, -5.0f), glm::vec3(0.3f));
        awake  = world.box(glm::vec3(10.0f, 0.3f, 5.0f), glm::vec3(0.3f));
        plank  = world.box(glm::vec3(-10.2f, 1.0998f, -10.0f), glm::vec3(1.5f, 0.1f, 0.3f));
        const uint32_t post = world.floor(1.0f, glm::vec3(0.2f, 0.5f, 0.3f));
        world[post].position.x = -11.4f;
        world[post].position.z = -10.0f;
        world[awake].canSleep  = false;
        world.step(120);
        REQUIRE(world[dug].sleeping);
        REQUIRE(world[buried].sleeping);
        REQUIRE(world[asleep].sleeping);
        REQUIRE(world[plank].sleeping);
        REQUIRE(!world[awake].sleeping);
    }
    World& world = worlds[0];
    World& twin  = worlds[1];

    // Set the ground around point (i, j), two meters each way, to @p height.
    const auto level = [&](uint32_t i, uint32_t j, float height) {
        for (uint32_t z = j - 4; z <= j + 4; ++z) {
            for (uint32_t x = i - 4; x <= i + 4; ++x) heights[z * side + x] = height;
        }
        written.write(heights, {{glm::uvec2(i - 4, j - 4), glm::uvec2(i + 4, j + 4)}});
    };
    level(12, 32, -1.0f);
    level(32, 32, 0.1f);
    for (int step = 0; step < 60; ++step) {
        world.step();
        twin.step();
        // Away from the writes, everything must match to the bit.
        for (const uint32_t rested : {asleep, awake}) {
            REQUIRE(fingerprint({world[rested]}) == fingerprint({twin[rested]}));
            REQUIRE(manifoldOf(world, 0, rested));
            CHECK(sameGeometry(*manifoldOf(world, 0, rested), *manifoldOf(twin, 0, rested)));
            CHECK(manifoldOf(world, 0, rested)->contacts[0].normalImpulse
                == manifoldOf(twin, 0, rested)->contacts[0].normalImpulse);
        }
    }
    CHECK(world[asleep].sleeping);
    CHECK_NEAR(world[dug].position.y, -0.7f, 5e-3f);
    // The ground rose into it, and it is pushed out onto the raised ground.
    CHECK_NEAR(world[buried].position.y, 0.4f, 5e-3f);

    // Without its hill the grid's bound no longer reaches up to the plank, which tips over the post.
    REQUIRE(world[plank].sleeping);
    level(14, 12, 0.0f);
    world.step(30);
    CHECK(tiltDegrees(world[plank]) > 5.0f);
}

TEST("a world on a height grid that is written in pieces steps exactly as on a grid built anew") {
    skipSanitized();
    const uint32_t side = 65;
    std::vector<float> heights = hills(side, 0.5f);
    HeightGrid written(heights, side, 0.5f);
    HeightGrid rebuilt(heights, side, 0.5f);

    // Turned and off the origin, so that its corners are rounded when they are placed.
    const glm::vec3 at(0.37f, -1.13f, 0.71f);
    const glm::quat turn = glm::angleAxis(0.4f, glm::normalize(glm::vec3(0.1f, 1.0f, 0.05f)));
    World worlds[2];
    addGround(worlds[0], written, false, at, turn);
    addGround(worlds[1], rebuilt, false, at, turn);
    for (World& world : worlds) {
        // A higher id than every body, so the ground is the second body of each pair.
        world[0].id = 100;
        for (int body = 0; body < 36; ++body) {
            const float x = static_cast<float>(body % 6) * 4.0f - 10.0f;
            const float z = static_cast<float>(body / 6) * 4.0f - 10.0f;
            const uint32_t index = body % 3 == 0
                ? world.capsule(glm::vec3(x, 1.0f, z), 0.2f, 0.3f)
                : world.box(glm::vec3(x, 1.0f, z), glm::vec3(0.25f, 0.2f, 0.3f));
            const float yaw = 0.3f * static_cast<float>(body);

            world[index].rotation       = glm::angleAxis(yaw, glm::vec3(0.0f, 1.0f, 0.0f));
            world[index].angularDamping = 1.0f;
            // A grid built anew is new under every body, and wakes each. Written to, it wakes only those over the write.
            world[index].canSleep = false;
        }
    }

    std::mt19937 random(5);
    int parted = 0;
    for (int step = 0; step < 1200; ++step) {
        // Once the bodies have settled, a small patch changes every fifth of a second.
        if (step >= 240 && step % 12 == 0) {
            const glm::uvec2 a{random() % side, random() % side};
            const glm::uvec2 size{random() % 12, random() % 12};
            const glm::uvec2 b = glm::min(a + size, glm::uvec2(side - 1));
            const int kind = static_cast<int>(random() % 4);
            const float by = static_cast<float>(random() % 2001) / 10000.0f - 0.1f;
            for (uint32_t j = a.y; j <= b.y; ++j) {
                for (uint32_t i = a.x; i <= b.x; ++i) {
                    float& height = heights[j * side + i];
                    if (kind == 0) height = by * 20.0f;
                    else if (kind == 1) height = 0.0f;
                    else height += by;
                }
            }
            written.write(heights, {{a, b}});
            rebuilt = HeightGrid(heights, side, 0.5f);
        }
        for (World& world : worlds) {
            world.step();
            // Where the ground rose past the middle of a body, the body falls through it, and the caller drops it in again.
            for (Body& body : world.bodies) {
                if (body.position.y > -10.0f) continue;
                body.position       = glm::vec3(body.position.x, 3.0f, body.position.z) * 0.5f;
                body.linearVelocity = glm::vec3(0.0f);
            }
        }
        const bool alike = fingerprint(worlds[0].bodies) == fingerprint(worlds[1].bodies)
            && sameContacts(worlds[0], worlds[1]);
        if (!alike) ++parted;
    }
    CHECK(parted == 0);
}

TEST("a step reports a touch once, where the two struck hardest and at the speed at which they came together") {
    struct Row {
        const char* name;
        float       velocity;
        float       spin;
        float       speed;
        float       end;  ///< Where along the board the touch is, meters; 0 when every corner struck alike
    };
    const Row rows[] = {
        {"falls flat",             -3.0f,  0.0f, 3.0f,  0.0f},
        {"rises out of the floor",  3.0f,  0.0f, 0.0f,  0.0f},
        {"falls on its right end", -3.5f, -3.5f, 7.0f,  1.0f},
        {"falls on its left end",  -3.5f,  3.5f, 7.0f, -1.0f}
    };
    for (const Row& row : rows) {
        std::printf("  a board that %s\n", row.name);
        World world;
        world.params.gravity = glm::vec3(0.0f);
        const uint32_t ground = world.floor();
        const uint32_t board  = world.box(glm::vec3(0.0f, 0.019f, 0.0f), glm::vec3(1.0f, 0.02f, 0.2f));
        world[ground].id             = 9;
        world[board].id              = 7;
        world[board].linearVelocity  = glm::vec3(0.0f, row.velocity, 0.0f);
        world[board].angularVelocity = glm::vec3(0.0f, 0.0f, row.spin);
        world.step();

        REQUIRE(world.stepper.touching().size() == 1u);
        const Touch& touch = world.stepper.touching()[0];
        CHECK(touch.a == board);
        CHECK(touch.b == ground);
        CHECK_NEAR(touch.speed, row.speed, 1e-5f);
        CHECK_NEAR(touch.normal, glm::vec3(0.0f, -1.0f, 0.0f), 1e-5f);
        REQUIRE(world.stepper.manifolds().size() == 1u);
        CHECK(holds(world.stepper.manifolds()[0], touch.point, 0.0f));
        if (row.end != 0.0f) CHECK_NEAR(touch.point.x, row.end, 1e-3f);
    }
}

TEST("a body just over the ground touches it in the step that it lands, and not when it rises or hangs there") {
    // Its pull closes the gap within a step, so the pair has a contact as the step begins. Only the push of the solve says that the two touched. The product of the two frictions does not fit a float, and a contact without a push must still have no friction.
    struct Row {
        const char* name;
        glm::vec3   velocity;
        bool        hooked;
        bool        lands;
    };
    const Row rows[] = {
        {"falls", glm::vec3(0.0f),             false, true},
        {"rises", glm::vec3(4.0f, 1.0f, 0.0f), false, false},
        {"hangs", glm::vec3(0.0f),             true,  false}
    };
    for (const Row& row : rows) {
        for (const bool upright : {false, true}) {
            std::printf("  a %s that %s\n", upright ? "capsule" : "box", row.name);
            World world;
            world.floor();
            const glm::vec3 at(0.0f, upright ? 0.902f : 0.502f, 0.0f);
            const uint32_t body = upright ? world.capsule(at, 0.3f, 0.6f) : world.box(at);
            for (Body& each : world.bodies) each.friction = std::numeric_limits<float>::max();
            world[body].canSleep       = false;
            world[body].linearDamping  = 0.0f;
            world[body].linearVelocity = row.velocity;
            if (row.hooked) {
                Joint hook;
                hook.bodyA         = body;
                hook.fixedPosition = at;
                world.joints.push_back(hook);
            }
            for (int i = 0; i < (row.hooked ? 60 : 1); ++i) {
                world.step();
                CHECK(world.stepper.touching().size() == (row.lands ? 1u : 0u));
                CHECK(world.stepper.manifolds().size() == (row.lands ? 1u : 0u));
            }
            CHECK(world[body].held == (row.lands || row.hooked));
            CHECK_NEAR(world[body].linearVelocity.x, row.velocity.x, 1e-3f);
        }
    }
}
