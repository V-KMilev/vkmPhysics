// The contact points of each pair of shapes, which pairs a step collides, what a pair at rest keeps, and what a step reports of who touched whom.

#include <algorithm>
#include <cmath>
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
    contactTriangles(triangles.data(), triangles.size() / 3, shape, false, scratch, manifolds);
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

TEST("a crate keeps its face until an edge wins by more than a body at rest sinks") {
    // The crate leans out over the long edge of a platform, and a little along it. Where its own edge crosses the platform's it is 5 mm deep. Its lowest corner, out in the air, makes the face's overlap larger by the drop from there.
    const BoxShape platform = boxShape(glm::vec3(0.0f, -0.5f, 0.0f), glm::vec3(0.5f, 0.5f, 5.0f));
    const auto touching = [&](float drop) {
        const float out   = std::asin(drop / 0.8f);
        const float along = std::asin(1.5f * drop / 4.5f);
        const glm::quat turn = glm::angleAxis(along, glm::vec3(1, 0, 0)) * glm::angleAxis(-out, glm::vec3(0, 0, 1));
        const glm::vec3 crossing(0.5f, -0.005f, 0.5f);
        const glm::vec3 center = crossing - turn * glm::vec3(-0.3f, -0.5f, 0.5f);
        Contact points[MAX_CONTACTS_PER_MANIFOLD];
        return contactBoxes(platform, boxShape(center, glm::vec3(0.5f), turn), points);
    };
    CHECK(touching(0.5f * DEEPEST_SINK) == 4);
    CHECK(touching(2.0f * DEEPEST_SINK) == 1);
}

TEST("two boxes that barely overlap where two edges cross still touch") {
    // From a random search: the edges overlap less than the face does, but by less than the margin that prefers the face, and B reaches past the plane of that face only where A's face is not.
    BoxShape a;
    a.axes[0]     = glm::vec3(0x1.61039p-4f, 0x1.d82052p-1f, 0x1.823b32p-2f);
    a.axes[1]     = glm::vec3(-0x1.fb8a3ep-1f, 0x1.542eep-5f, 0x1.fff128p-4f);
    a.axes[2]     = glm::vec3(0x1.97eaf8p-4f, -0x1.89e5b2p-2f, 0x1.d5d894p-1f);
    a.halfExtents = glm::vec3(0x1.d10506p-2f, 0x1.a5b71ap-2f, 0x1.2de18p-3f);
    BoxShape b;
    b.center      = glm::vec3(0x1.35387ep-2f, 0x1.464b88p-1f, -0x1.62a4b6p-1f);
    b.axes[0]     = glm::vec3(-0x1.92c038p-2f, -0x1.d4dd92p-1f, 0x1.4f596p-4f);
    b.axes[1]     = glm::vec3(-0x1.4cf342p-1f, 0x1.5c31a4p-2f, 0x1.5bd1cep-1f);
    b.axes[2]     = glm::vec3(-0x1.4cc53cp-1f, 0x1.b62aeap-3f, -0x1.755fep-1f);
    b.halfExtents = glm::vec3(0x1.452ea6p-2f, 0x1.cb53d4p-3f, 0x1.3071p-1f);

    Contact out[MAX_CONTACTS_PER_MANIFOLD];
    const int count = contactBoxes(a, b, out);
    REQUIRE(count > 0);
    for (int i = 0; i < count; ++i) CHECK(glm::dot(out[i].normal, b.center - a.center) > 0.0f);
}

TEST("a capsule touches a box at two points when it lies on it and at one when it stands on it") {
    Contact        out[MAX_CONTACTS_PER_MANIFOLD];
    const BoxShape table = boxShape(glm::vec3(0.0f), glm::vec3(1.0f, 0.5f, 1.0f));

    const glm::quat flat = glm::angleAxis(glm::radians(90.0f), glm::vec3(0.0f, 0.0f, 1.0f));
    const CapsuleShape onTop = capsuleShape(glm::vec3(0.0f, 0.79f, 0.0f), 0.3f, 0.4f, flat);
    const int lying = contactCapsuleBox(onTop, table, out);
    REQUIRE(lying == 2);
    for (int i = 0; i < lying; ++i) {
        CHECK_NEAR(out[i].normal, glm::vec3(0.0f, -1.0f, 0.0f), 1e-5f);
        CHECK_NEAR(out[i].penetration, 0.01f, 1e-4f);
    }
    CHECK(std::abs(out[0].point.x - out[1].point.x) > 0.7f);

    REQUIRE(contactCapsuleBox(capsuleShape(glm::vec3(0.0f, 1.19f, 0.0f), 0.3f, 0.4f), table, out) == 1);
    CHECK_NEAR(out[0].normal, glm::vec3(0.0f, -1.0f, 0.0f), 1e-5f);
    CHECK_NEAR(out[0].penetration, 0.01f, 1e-4f);

    // The end of the segment lies a centimeter inside the face, so the capsule is pushed out by its radius plus that centimeter.
    REQUIRE(contactCapsuleBox(capsuleShape(glm::vec3(0.0f, 0.89f, 0.0f), 0.3f, 0.4f), table, out) == 1);
    CHECK_NEAR(out[0].normal, glm::vec3(0.0f, -1.0f, 0.0f), 1e-5f);
    CHECK_NEAR(out[0].penetration, 0.31f, 1e-4f);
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

TEST("a long capsule that lies along an edge of a box touches it at each end of the edge that it reaches") {
    Contact         out[MAX_CONTACTS_PER_MANIFOLD];
    const BoxShape  box   = boxShape(glm::vec3(0.0f), glm::vec3(0.5f));
    const glm::quat lying = glm::angleAxis(glm::half_pi<float>(), glm::vec3(0.0f, 0.0f, 1.0f));
    // Along the edge between the top and the side at +Z, 5 cm off both, which is 7.1 cm from the edge.
    const glm::vec3 middle(0.0f, 0.55f, 0.55f);
    // Turned about the up axis, it comes nearest to the edge at one of its ends.
    for (const float degrees : {1e-4f, 1e-3f, 0.01f, 0.5f, 2.0f}) {
        const glm::quat turned = glm::angleAxis(glm::radians(degrees), glm::vec3(0.0f, 1.0f, 0.0f)) * lying;
        const int n = contactCapsuleBox(capsuleShape(middle, 0.1f, 2.0f, turned), box, out);
        REQUIRE(n >= 2);
        CHECK_NEAR(std::fabs(out[0].point.x), 0.5f, 1e-3f);
        CHECK_NEAR(out[0].point.x + out[1].point.x, 0.0f, 1e-3f);
    }
    // One end of the stretch beside the edge dips to 1.8 cm from the edge while the other rises to 12.3 cm, out of reach.
    const glm::vec3 across  = glm::normalize(glm::vec3(0.0f, 1.0f, -1.0f));
    const glm::quat dipping = glm::angleAxis(glm::radians(6.0f), across) * lying;
    CHECK(contactCapsuleBox(capsuleShape(middle, 0.1f, 2.0f, dipping), box, out) == 1);
    // A short box on a log turned by more than three degrees. Both ends of its edge reach into the log, 1.5 mm more and 1.5 mm less than 2.9 mm deep.
    const BoxShape brick = boxShape(glm::vec3(0.0f), glm::vec3(0.04f, 0.02f, 0.02f));
    for (const float degrees : {3.1f, 4.5f}) {
        const glm::quat log = glm::angleAxis(glm::radians(degrees), glm::vec3(0.0f, 1.0f, 0.0f)) * lying;
        const CapsuleShape under = capsuleShape(glm::vec3(0.0f, -0.025f, 0.025f), 0.01f, 1.0f, log);
        REQUIRE(contactCapsuleBox(under, brick, out) >= 2);
        CHECK_NEAR(out[0].point.x + out[1].point.x, 0.0f, 0.01f);
    }
    // Turned about the line from the edge to its axis, it comes nearest to the edge at its middle.
    const glm::vec3 toAxis = glm::normalize(glm::vec3(0.0f, 1.0f, 1.0f));
    const glm::quat tilted = glm::angleAxis(glm::radians(2.0f), toAxis) * lying;
    REQUIRE(contactCapsuleBox(capsuleShape(middle, 0.1f, 2.0f, tilted), box, out) == 3);
    CHECK(out[2].penetration > std::max(out[0].penetration, out[1].penetration));
    CHECK(std::fabs(out[2].point.x) < 1e-3f);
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

TEST("a plank that lies along a slightly turned log touches it at both ends, each at its true depth") {
    // A plank 40 cm long lies along a log, 2 mm deep in one with a radius of 1 cm, then 5 mm deep in one of 50 m. The nearest point is at the lower end of the face: on that one alone the plank would rock down into the log.
    Contact out[MAX_CONTACTS_PER_MANIFOLD];
    const BoxShape  plank  = boxShape(glm::vec3(0.0f), glm::vec3(0.2f, 0.02f, 0.02f));
    const glm::quat alongX = glm::angleAxis(glm::half_pi<float>(), glm::vec3(0.0f, 0.0f, 1.0f));
    for (const float radius : {0.01f, 50.0f}) {
        const bool wide   = radius > 1.0f;
        const float tilt  = wide ? glm::radians(0.5f) : 1e-3f;
        const glm::vec3 axisAt(0.0f, -0.02f - radius + (wide ? 0.005f : 0.002f), 0.0f);
        const glm::quat turn = glm::angleAxis(tilt, glm::vec3(0.0f, 0.0f, 1.0f)) * alongX;
        const int n = contactCapsuleBox(capsuleShape(axisAt, radius, 100.0f, turn), plank, out);
        REQUIRE(n >= 2);
        // As deep as the end of the face lies inside the log.
        const glm::dvec3 along = glm::dvec3(turn * glm::vec3(0.0f, 1.0f, 0.0f));
        for (int i = 0; i < 2; ++i) {
            const glm::dvec3 end(out[i].point.x < 0.0f ? -0.2 : 0.2, -0.02, 0.0);
            const glm::dvec3 off = end - glm::dvec3(axisAt);
            const double depth   = radius - glm::length(off - along * glm::dot(off, along));
            CHECK_NEAR(std::fabs(out[i].point.x), 0.2f, 1e-3f);
            CHECK_NEAR(out[i].penetration, static_cast<float>(depth), 1e-4f);
        }
        CHECK(out[0].point.x * out[1].point.x < 0.0f);
    }
}

TEST("a box that leans on a much wider log rests on corners at both of its ends") {
    // A face of 12 by 4 cm lies 5 mm deep in a log with a radius of 50 m and leans across it by half a degree, so the log's axis passes 44 cm to the side of the face.
    Contact out[MAX_CONTACTS_PER_MANIFOLD];
    const BoxShape  box    = boxShape(glm::vec3(0.0f), glm::vec3(0.06f, 0.02f, 0.02f));
    const float     radius = 50.0f;
    const glm::vec3 along(std::cos(glm::radians(60.0f)), 0.0f, std::sin(glm::radians(60.0f)));
    const glm::quat lean = glm::angleAxis(glm::radians(0.5f), along);
    const glm::vec3 axisAt = lean * glm::vec3(0.0f, -0.02f - radius + 0.005f, 0.0f);
    const glm::quat turn = glm::angleAxis(glm::half_pi<float>(), glm::vec3(along.z, 0.0f, -along.x));
    const int n = contactCapsuleBox(capsuleShape(axisAt, radius, 100.0f, turn), box, out);
    REQUIRE(n >= 3);
    float least = 1.0f;
    float most  = -1.0f;
    for (int i = 0; i < n; ++i) {
        // Each contact is a corner of the face, as deep as it lies inside the log.
        const glm::dvec3 corner(
            out[i].point.x < 0.0f ? -0.06 : 0.06,
            -0.02,
            out[i].point.z < 0.0f ? -0.02 : 0.02
        );
        const glm::dvec3 off = corner - glm::dvec3(axisAt);
        const glm::dvec3 axis(along);
        CHECK_NEAR(
            out[i].penetration,
            static_cast<float>(radius - glm::length(off - axis * glm::dot(off, axis))),
            1e-4f
        );
        least = std::min(least, out[i].point.x);
        most  = std::max(most, out[i].point.x);
    }
    CHECK(least < -0.05f);
    CHECK(most > 0.05f);
}

TEST("a stick with a very long log through it is pushed out across the log and not along it") {
    // A log 2 km long runs through a stick of 21 cm, 289 m from the log's end. Rounding puts the point where its axis crosses the stick's surface 30 micrometers outside the stick.
    Contact out[MAX_CONTACTS_PER_MANIFOLD];
    const BoxShape stick = boxShape(glm::vec3(0.0f), glm::vec3(0.0315f, 0.105f, 0.0105f));
    const glm::vec3 from(-3.459651f, -289.4895f, -0.4672294f);
    const glm::vec3 run(23.67176f, 1995.396f, 3.153078f);
    const int n = contactCapsuleBox(CapsuleShape{from, from + run, 0.01f}, stick, out);
    REQUIRE(n >= 1);
    for (int i = 0; i < n; ++i) {
        CHECK(out[i].penetration < 0.05f);
        CHECK(std::fabs(out[i].normal.y) < 0.1f);
    }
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

TEST("the contact normals of a capsule and a box point from the lower id to the higher one") {
    for (const bool capsuleFirst : {true, false}) {
        World world;
        world.params.gravity = glm::vec3(0.0f);
        Body  table;
        table.id       = capsuleFirst ? 2 : 1;
        table.motion   = Motion::Static;
        const uint32_t box = world.add(table, {boxPart(glm::vec3(1.0f, 0.5f, 1.0f))});
        Body  lying;
        lying.id       = capsuleFirst ? 1 : 2;
        lying.position = glm::vec3(0.0f, 0.79f, 0.0f);
        lying.rotation = glm::angleAxis(glm::radians(90.0f), glm::vec3(0.0f, 0.0f, 1.0f));
        const uint32_t capsule = world.add(lying, {capsulePart(0.3f, 0.4f)});
        world.step();

        const ContactManifold* manifold = manifoldOf(world, box, capsule);
        REQUIRE(manifold != nullptr);
        REQUIRE(manifold->count == 2);
        CHECK(world[manifold->bodyA].id == 1u);
        const glm::vec3 fromAToB = world[manifold->bodyB].position - world[manifold->bodyA].position;
        for (int i = 0; i < manifold->count; ++i) {
            CHECK(glm::dot(manifold->contacts[i].normal, fromAToB) > 0.0f);
        }
    }
}

TEST("a capsule with a radius under a millimeter touches a box only when it reaches it") {
    Contact         out[MAX_CONTACTS_PER_MANIFOLD];
    const BoxShape  box   = boxShape(glm::vec3(0.0f), glm::vec3(0.5f));
    const glm::quat lying = glm::angleAxis(glm::radians(90.0f), glm::vec3(0.0f, 0.0f, 1.0f));
    const glm::quat along = glm::angleAxis(glm::radians(90.0f), glm::vec3(1.0f, 0.0f, 0.0f));

    // The axis is 0.9 mm above the top face, or 0.85 mm away from an edge. A radius of 0.1 mm reaches neither.
    const glm::vec3 overFace = glm::vec3(0.0f, 0.5009f, 0.0f);
    const glm::vec3 outward  = glm::normalize(glm::vec3(1.0f, 1.0f, 0.0f));
    const glm::vec3 offEdge  = glm::vec3(0.5f, 0.5f, 0.0f) + outward * 0.00085f;
    CHECK(contactCapsuleBox(capsuleShape(overFace, 0.0001f, 0.01f, lying), box, out) == 0);
    CHECK(contactCapsuleBox(capsuleShape(offEdge, 0.0001f, 0.01f, along), box, out) == 0);

    // 0.3 mm above the face, a radius of 0.5 mm reaches it.
    const glm::vec3 nearFace = glm::vec3(0.0f, 0.5003f, 0.0f);
    const int count = contactCapsuleBox(capsuleShape(nearFace, 0.0005f, 0.01f, lying), box, out);
    CHECK(count > 0);
    for (int i = 0; i < count; ++i) CHECK_NEAR(out[i].penetration, 0.0002f, 1e-5f);
}

TEST("a capsule under a millimeter long touches another capsule along its length and not only at one end") {
    Contact out[MAX_CONTACTS_PER_MANIFOLD];
    // A capsule of 0.8 mm along X, and a ball above its far end.
    const CapsuleShape shortOne = {glm::vec3(0.0f), glm::vec3(0.0008f, 0.0f, 0.0f), 0.001f};
    const CapsuleShape ball     = capsuleShape(glm::vec3(0.0008f, 0.0015f, 0.0f), 0.001f, 0.0f);
    REQUIRE(contactCapsuleCapsule(shortOne, ball, out) == 1);
    CHECK_NEAR(out[0].normal, glm::vec3(0.0f, 1.0f, 0.0f), 1e-4f);
    CHECK_NEAR(out[0].penetration, 0.0005f, 1e-6f);
}

TEST("a capsule under a millimeter long touches a box at its nearer end, whichever end comes first") {
    Contact        out[MAX_CONTACTS_PER_MANIFOLD];
    const BoxShape box = boxShape(glm::vec3(0.0f), glm::vec3(0.5f));
    // The segment is 0.3 mm long and points away from the box's face at +X, its near end 0.05 mm off the face.
    const glm::vec3 nearEnd(0.50005f, 0.0f, 0.0f);
    const glm::vec3 farEnd(0.50035f, 0.0f, 0.0f);
    const CapsuleShape nearFirst{nearEnd, farEnd, 0.0001f};
    const CapsuleShape farFirst{farEnd, nearEnd, 0.0001f};
    for (const CapsuleShape& capsule : {nearFirst, farFirst}) {
        REQUIRE(contactCapsuleBox(capsule, box, out) == 1);
        CHECK_NEAR(out[0].penetration, 0.00005f, 1e-6f);
    }

    // A capsule of 0.2 mm with a radius of 1 cm stands on the face at +Y. The balls around both its ends reach into the face, but only the lower one gets a point.
    const CapsuleShape standing{glm::vec3(0.0f, 0.509f, 0.0f), glm::vec3(0.0f, 0.5092f, 0.0f), 0.01f};
    REQUIRE(contactCapsuleBox(standing, box, out) == 1);
    CHECK_NEAR(out[0].penetration, 0.001f, 1e-6f);
}

TEST("two crossed capsules, or two balls, touch at one point and as deep as they overlap") {
    Contact out[MAX_CONTACTS_PER_MANIFOLD];
    // Crossed at right angles, 2 cm deep.
    const glm::quat    alongX = glm::angleAxis(glm::radians(90.0f), glm::vec3(0, 0, 1));
    const glm::quat    alongZ = glm::angleAxis(glm::radians(90.0f), glm::vec3(1, 0, 0));
    const CapsuleShape across = capsuleShape(glm::vec3(0.0f), 0.3f, 1.0f, alongX);
    const CapsuleShape along  = capsuleShape(glm::vec3(0.0f, 0.5f, 0.0f), 0.22f, 1.0f, alongZ);
    REQUIRE(contactCapsuleCapsule(across, along, out) == 1);
    CHECK_NEAR(out[0].normal, glm::vec3(0.0f, 1.0f, 0.0f), 1e-5f);
    CHECK_NEAR(out[0].penetration, 0.02f, 1e-5f);
    CHECK_NEAR(out[0].point, glm::vec3(0.0f, 0.29f, 0.0f), 1e-5f);

    // Two balls touch along the line between their centers.
    const CapsuleShape ballA = capsuleShape(glm::vec3(0.0f), 0.5f, 0.0f);
    const CapsuleShape ballB = capsuleShape(glm::vec3(0.6f, 0.8f, 0.0f), 0.6f, 0.0f);
    REQUIRE(contactCapsuleCapsule(ballA, ballB, out) == 1);
    CHECK_NEAR(out[0].normal, glm::vec3(0.6f, 0.8f, 0.0f), 1e-5f);
    CHECK_NEAR(out[0].penetration, 0.1f, 1e-5f);
    CHECK(contactCapsuleCapsule(ballA, capsuleShape(glm::vec3(0.6f, 0.81f, 0.0f), 0.49f, 0.0f), out) == 0);
}

TEST("two long capsules that are almost parallel touch at the end that reaches deepest") {
    // A log of 40 m beside a thin one, 5e-4 rad off parallel: one end is 1.5 cm deep and the other 5 mm clear. In float, the nearest points could land on the clear end, and the pair would not touch at all.
    Contact out[MAX_CONTACTS_PER_MANIFOLD];
    const glm::quat alongX = glm::angleAxis(glm::radians(90.0f), glm::vec3(0, 0, 1));
    for (const float turn : {5e-4f, -5e-4f})
    for (const bool swapped : {false, true}) {
        const glm::quat turned = glm::angleAxis(turn, glm::vec3(0, 1, 0)) * alongX;
        const CapsuleShape thin = capsuleShape(glm::vec3(0.0f), 0.05f, 89.0f, alongX);
        const CapsuleShape log  = capsuleShape(glm::vec3(0.0f, 0.0f, 2.045f), 2.0f, 20.0f, turned);
        const int count = swapped
            ? contactCapsuleCapsule(log, thin, out)
            : contactCapsuleCapsule(thin, log, out);
        REQUIRE(count >= 1);
        float deepest = 0.0f;
        for (int i = 0; i < count; ++i) deepest = std::max(deepest, out[i].penetration);
        CHECK_NEAR(deepest, 2.05f - (2.045f - 20.0f * std::sin(5e-4f)), CONTACT_TOLERANCE);
    }
}

TEST("two capsules that lie almost along each other touch at both ends of the stretch they share") {
    // Turned from each other by 2 degrees, 1 cm deep where they cross and 7 mm at the ends.
    Contact out[MAX_CONTACTS_PER_MANIFOLD];
    const glm::quat alongX = glm::angleAxis(glm::radians(90.0f), glm::vec3(0, 0, 1));
    const glm::quat turned = glm::angleAxis(glm::radians(2.0f), glm::vec3(0, 1, 0)) * alongX;
    const CapsuleShape lower = capsuleShape(glm::vec3(0.0f), 0.1f, 1.0f, alongX);
    const CapsuleShape upper = capsuleShape(glm::vec3(0.0f, 0.19f, 0.0f), 0.1f, 1.0f, turned);
    const int n = contactCapsuleCapsule(lower, upper, out);
    REQUIRE(n == 3);
    float deepest = 0.0f;
    for (int i = 0; i < n; ++i) deepest = std::max(deepest, out[i].penetration);
    CHECK_NEAR(deepest, 0.01f, 1e-5f);
    // Turned by 10 degrees. Both ends of the stretch they share are in reach, so the upper one rests on both.
    const glm::quat aside    = glm::angleAxis(glm::radians(10.0f), glm::vec3(0, 1, 0)) * alongX;
    const CapsuleShape under = capsuleShape(glm::vec3(0.0f), 0.01f, 0.02f, alongX);
    const CapsuleShape over  = capsuleShape(glm::vec3(0.0f, 0.019f, 0.0f), 0.01f, 0.02f, aside);
    CHECK(contactCapsuleCapsule(under, over, out) >= 2);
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
    Contact         out[MAX_CONTACTS_PER_MANIFOLD];
    const glm::vec3 up[3]   = {{-5, 0, -5}, {-5, 0, 5}, {5, 0, -5}};
    const glm::vec3 down[3] = {{-5, 0, -5}, {5, 0, -5}, {-5, 0, 5}};

    // A box 1 cm deep in the face, from above.
    const SupportShape resting = supportOf(boxShape(glm::vec3(-1.0f, 0.49f, -1.0f), glm::vec3(0.5f)));
    const int n = contactTriangle(up, resting, out);
    REQUIRE(n == 4);
    for (int i = 0; i < n; ++i) {
        CHECK_NEAR(out[i].normal, glm::vec3(0.0f, 1.0f, 0.0f), 1e-5f);
        CHECK_NEAR(out[i].penetration, 0.01f, 1e-4f);
    }
    // The front faces down and the box is behind it, so it is pushed out through the front, the whole way.
    REQUIRE(contactTriangle(down, resting, out) > 0);
    CHECK_NEAR(out[0].normal, glm::vec3(0.0f, -1.0f, 0.0f), 1e-5f);
    CHECK_NEAR(out[0].penetration, 0.99f, 1e-4f);

    // A ball that has sunk most of the way through is still pushed out of the front.
    const SupportShape sunk = supportOf(capsuleShape(glm::vec3(-1.0f, -0.2f, -1.0f), 0.3f, 0.0f));
    REQUIRE(contactTriangle(up, sunk, out) > 0);
    CHECK_NEAR(out[0].normal, glm::vec3(0.0f, 1.0f, 0.0f), 1e-5f);
    CHECK_NEAR(out[0].penetration, 0.5f, 1e-3f);
}

TEST("a thin triangle collides whichever corner comes first, unless it is too thin to have a front") {
    Contact out[MAX_CONTACTS_PER_MANIFOLD];
    // A triangle 20 m long and 1.5 cm wide at its square end. A box of 1 cm lies 1 mm deep in it near that end.
    const glm::vec3 acute(-10.0f, 0.0f, 0.0f);
    const glm::vec3 wide(10.0f, 0.0f, 0.015f);
    const glm::vec3 square(10.0f, 0.0f, 0.0f);
    const SupportShape box = supportOf(boxShape(glm::vec3(5.0f, 0.004f, 0.0055f), glm::vec3(0.005f)));
    const glm::vec3 orders[3][3] = {{acute, wide, square}, {wide, square, acute}, {square, acute, wide}};
    for (const auto& sliver : orders) {
        REQUIRE(contactTriangle(sliver, box, out) == 4);
        CHECK_NEAR(out[0].normal, glm::vec3(0.0f, 1.0f, 0.0f), 1e-5f);
        CHECK_NEAR(out[0].penetration, 0.001f, 1e-5f);
    }

    // The middle corner lies a tenth of a millimeter off the line between the other two, so the direction of the face is only rounding.
    const glm::vec3 line[3] = {{-10.0f, 0.0f, 0.0f}, {10.0f, 0.0f, 0.0f}, {0.0f, 0.0f, -0.0001f}};
    const SupportShape over = supportOf(boxShape(glm::vec3(0.0f, 0.004f, -0.00005f), glm::vec3(0.005f)));
    CHECK(contactTriangle(line, over, out) == 0);
}

TEST("a capsule touches a triangle at each end that reaches below its face") {
    Contact         out[MAX_CONTACTS_PER_MANIFOLD];
    const glm::vec3 up[3] = {{-5, 0, -5}, {-5, 0, 5}, {5, 0, -5}};

    // Its axis is 20 degrees off the face. The balls around both its ends reach below the face, by 1.6 mm and 8.4 mm.
    const glm::quat leaning = glm::angleAxis(glm::radians(70.0f), glm::vec3(0.0f, 0.0f, 1.0f));
    const glm::vec3 low(-1.0f, 0.005f, -1.0f);
    const SupportShape both = supportOf(capsuleShape(low, 0.01f, 0.01f, leaning));
    REQUIRE(contactTriangle(up, both, out) == 2);
    const float shallow = std::min(out[0].penetration, out[1].penetration);
    const float deep    = std::max(out[0].penetration, out[1].penetration);
    CHECK_NEAR(shallow, 0.01f - 0.005f - 0.01f * std::sin(glm::radians(20.0f)), 1e-5f);
    CHECK_NEAR(deep, 0.01f - 0.005f + 0.01f * std::sin(glm::radians(20.0f)), 1e-5f);

    // 60 degrees off the face, the ball at its high end clears the face.
    const glm::quat steep = glm::angleAxis(glm::radians(30.0f), glm::vec3(0.0f, 0.0f, 1.0f));
    const glm::vec3 high(-1.0f, 0.015f, -1.0f);
    const SupportShape one = supportOf(capsuleShape(high, 0.01f, 0.01f, steep));
    REQUIRE(contactTriangle(up, one, out) == 1);
    CHECK_NEAR(out[0].penetration, 0.01f - 0.015f + 0.01f * std::cos(glm::radians(30.0f)), 1e-5f);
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
            const BoxShape crate = boxShape(at, glm::vec3(0.4f, 0.3f, 0.5f), yaw);
            const std::vector<ContactManifold> boxes = contactsOf(floor, supportOf(crate));
            REQUIRE(boxes.size() == 1u);
            REQUIRE(boxes[0].count == 4);
            Contact onBox[MAX_CONTACTS_PER_MANIFOLD];
            REQUIRE(contactBoxes(under, crate, onBox) == 4);
            for (const Contact& contact : onBox) CHECK(holds(boxes[0], contact.point, 1e-3f));
            for (const Contact& contact : boxes[0].contacts) {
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
}

TEST("triangles share a manifold only where they lie in one plane") {
    // Two squares that meet at x = 1, with the far side of the second one raised.
    const auto hinge = [](float rise) {
        return std::vector<glm::vec3>{
            {0, 0, 0}, {0, 0, 1}, {1, 0, 0}, {1, 0, 0}, {0, 0, 1}, {1, 0, 1},
            {1, 0, 0}, {1, 0, 1}, {2, rise, 0}, {2, rise, 0}, {1, 0, 1}, {2, rise, 1}
        };
    };
    const SupportShape plate = supportOf(boxShape(glm::vec3(1.0f, 0.0995f, 0.5f), glm::vec3(0.4f, 0.1f, 0.3f)));
    CHECK(contactsOf(hinge(0.9f * CONTACT_TOLERANCE), plate).size() == 1u);
    CHECK(contactsOf(hinge(-0.9f * CONTACT_TOLERANCE), plate).size() == 1u);
    CHECK(contactsOf(hinge(1.1f * CONTACT_TOLERANCE), plate).size() == 2u);
    CHECK(contactsOf(hinge(-1.1f * CONTACT_TOLERANCE), plate).size() == 2u);
}

// The two sides of a floor @p thick, its middle at a height of 0: a triangle that faces up and one that faces down.
std::vector<glm::vec3> thinFloor(float thick) {
    const float top = 0.5f * thick;
    return {{-9, top, -9}, {-9, top, 9}, {9, top, -9}, {-9, -top, -9}, {9, -top, -9}, {-9, -top, 9}};
}

TEST("a shape that reaches through a thin floor of triangles is pushed out of the side its center is nearer to, and not by the other") {
    const float radius = 0.2f;
    for (const float thick : {0.0f, 0.01f, 0.05f}) {
        for (const float height : {0.1f, 0.01f, -0.01f, -0.1f}) {
            const glm::vec3 center(-3.0f, height, -3.0f);
            const float out = height > 0.0f ? 1.0f : -1.0f;
            const SupportShape shapes[] = {supportOf(boxShape(center, glm::vec3(radius))), supportOf(capsuleShape(center, radius, 0.0f))};
            for (const SupportShape& shape : shapes) {
                const std::vector<ContactManifold> manifolds = contactsOf(thinFloor(thick), shape);
                REQUIRE(manifolds.size() == 1u);
                for (int c = 0; c < manifolds[0].count; ++c) {
                    CHECK(manifolds[0].contacts[c].normal == glm::vec3(0.0f, out, 0.0f));
                    CHECK_NEAR(manifolds[0].contacts[c].penetration, 0.5f * thick + radius - std::fabs(height), 1e-6f);
                }
            }
        }
    }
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

TEST("a shape over the edge between two faces of a mesh or height grid touches them once at each of its points") {
    // A ridge along x = 0 whose sides fall 1 in 20, and a box flat across it, half a millimeter into its top: its lower edges cross the ridge in the faces of both sides.
    const uint32_t side = 5;
    const float spacing = 0.5f;
    std::vector<float> heights;
    for (uint32_t j = 0; j < side; ++j) {
        for (uint32_t i = 0; i < side; ++i) heights.push_back(-0.05f * std::abs(static_cast<float>(i) * spacing - 1.0f));
    }
    const HeightGrid field(heights, side, spacing);
    for (const bool mesh : {false, true}) {
        World world;
        addGround(world, field, mesh);
        world.box(glm::vec3(0.0f, 0.1f - 5e-4f, 0.0f), glm::vec3(0.3f, 0.1f, 0.2f));
        world.step();
        // The ground is A, so the box's point lies against the normal.
        std::vector<glm::vec3> points;
        for (const ContactManifold& manifold : world.stepper.manifolds()) {
            for (int c = 0; c < manifold.count; ++c) points.push_back(manifold.contacts[c].point - manifold.contacts[c].normal * (0.5f * manifold.contacts[c].penetration));
        }
        CHECK(points.size() == 2u);
        for (size_t a = 0; a < points.size(); ++a) {
            for (size_t b = a + 1; b < points.size(); ++b) CHECK(glm::distance(points[a], points[b]) > CONTACT_TOLERANCE);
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

TEST("a box that lies on the point of a spike is held at the point, as deep as the point reaches in") {
    // A spike a meter high in flat ground, whose faces rise 2 in 1, and a box lying flat on its point, a millimeter down. The side of the box that faces each face is far off it, and the box's deepest point below each face's plane lies beside the face.
    const uint32_t side = 5;
    const float spacing = 0.5f;
    std::vector<float> heights(side * side, 0.0f);
    heights[2 * side + 2] = 1.0f;
    const HeightGrid field(heights, side, spacing);
    const float poke = 1e-3f;
    const glm::vec3 point(0.0f, 1.0f, 0.0f);
    for (const bool mesh : {false, true}) {
        World world;
        addGround(world, field, mesh);
        const uint32_t box = world.box(point + glm::vec3(0.05f, 0.1f - poke, 0.02f), glm::vec3(0.3f, 0.1f, 0.3f));
        world[box].rotation = glm::angleAxis(0.3f, glm::vec3(0.0f, 1.0f, 0.0f));
        world.step();
        // Each face the point belongs to gives that one point, so only the first is kept.
        REQUIRE(world.stepper.manifolds().size() == 1u);
        const ContactManifold& touch = world.stepper.manifolds()[0];
        REQUIRE(touch.count == 1);
        CHECK(std::fabs(touch.contacts[0].penetration - poke) < CONTACT_TOLERANCE);
        CHECK(glm::distance(touch.contacts[0].point, point) <= poke);
        CHECK(touch.contacts[0].normal == glm::vec3(0.0f, 1.0f, 0.0f));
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

TEST("a part partly over flat ground touches at the corners of the area that lies over the ground") {
    const auto flat = [](float, float) { return 0.0f; };
    // Over the corner of the floor at the origin, with a quarter of its face on the floor.
    const std::vector<glm::vec3> floor = squaresOf(16, 0.25f, flat);
    const SupportShape over = supportOf(boxShape(glm::vec3(0.1f, 0.2995f, 0.2f), glm::vec3(0.4f, 0.3f, 0.5f)));
    const std::vector<ContactManifold> cut = contactsOf(floor, over);
    REQUIRE(cut.size() == 1u);
    REQUIRE(cut[0].count == 4);
    for (const glm::vec3& corner : {glm::vec3(0, 0, 0), glm::vec3(0.5f, 0, 0), glm::vec3(0, 0, 0.7f), glm::vec3(0.5f, 0, 0.7f)}) {
        CHECK(holds(cut[0], corner, 1e-3f));
    }

    // A rod across the border at any angle. Its contacts are the two corners of its far end and the two points where its long sides cross the border, and none where a seam between triangles crosses its sides.
    for (int turn = 0; turn < 24; ++turn) {
        const float yaw = 0.6f + 0.08f * static_cast<float>(turn);
        const glm::vec3 along(std::sin(yaw), 0.0f, std::cos(yaw));
        const glm::vec3 aside(std::cos(yaw), 0.0f, -std::sin(yaw));
        const glm::vec3 at(0.4f, 0.0f, 2.0f);
        const SupportShape rod = supportOf(boxShape(at + glm::vec3(0.0f, 0.0495f, 0.0f), glm::vec3(0.05f, 0.05f, 1.0f), glm::angleAxis(yaw, glm::vec3(0.0f, 1.0f, 0.0f))));
        const std::vector<ContactManifold> cutRod = contactsOf(floor, rod);
        REQUIRE(cutRod.size() == 1u);
        CHECK(cutRod[0].count == 4);
        for (const float side : {-0.05f, 0.05f}) {
            const glm::vec3 edge = at + aside * side;
            CHECK(holds(cutRod[0], edge + along, 1e-3f));
            CHECK(holds(cutRod[0], edge - along * (edge.x / along.x), 1e-3f));
        }
    }

    // Tilted so that the near side of its face is off the floor. Nothing takes the place of the corners there.
    const glm::quat tilt = glm::angleAxis(0.01f, glm::vec3(0.0f, 0.0f, 1.0f));
    const std::vector<ContactManifold> tilted = contactsOf(floor, supportOf(boxShape(glm::vec3(2.0f, 0.302f, 2.0f), glm::vec3(0.4f, 0.3f, 0.45f), tilt)));
    REQUIRE(tilted.size() == 1u);
    REQUIRE(tilted[0].count == 2);
    for (int c = 0; c < 2; ++c) CHECK(tilted[0].contacts[c].point.x < 1.61f);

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
    const SupportShape across = supportOf(boxShape(glm::vec3(2.0f, 0.2995f, 2.0f), glm::vec3(0.4f, 0.3f, 0.45f)));
    const std::vector<ContactManifold> round = contactsOf(without(1.75f, 2.25f), across);
    REQUIRE(round.size() == 1u);
    REQUIRE(round[0].count == 4);
    for (const float x : {1.6f, 2.4f}) {
        for (const float z : {1.55f, 2.45f}) CHECK(holds(round[0], glm::vec3(x, 0.0f, z), 1e-3f));
    }
    const std::vector<ContactManifold> notched = contactsOf(without(2.25f, 3.0f), across);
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

TEST("an awake body on a flat mesh or height grid lies still, held by one manifold") {
    for (const bool grid : {false, true}) {
        World world;
        const std::vector<float> heights(81u * 81u, 0.0f);
        const HeightGrid field(heights, 81, 0.1f);
        if (grid) addGround(world, field);
        else world.meshFloor(0.0f, 8.0f, 80);
        const uint32_t crate  = world.box(glm::vec3(0.03f, 0.3f, 0.07f), glm::vec3(0.4f, 0.3f, 0.5f));
        const uint32_t rolled = world.capsule(glm::vec3(2.0f, 0.2f, 0.0f), 0.2f, 0.6f);
        world[crate].rotation  = glm::angleAxis(0.41f, glm::vec3(0.0f, 1.0f, 0.0f));
        world[rolled].rotation = glm::angleAxis(glm::half_pi<float>(), glm::vec3(1.0f, 0.0f, 0.0f));
        world[crate].canSleep = world[rolled].canSleep = false;
        world.step(120);
        float fastest = 0.0f;
        for (int i = 0; i < 240; ++i) {
            world.step();
            CHECK(world.stepper.manifolds().size() == 2u);
            for (const uint32_t body : {crate, rolled}) fastest = std::max(fastest, glm::length(world[body].linearVelocity));
        }
        // With a manifold for each triangle, both bodies would come loose and be caught again, at 0.16 m/s.
        CHECK(fastest < STILL_SPEED);
    }
}

TEST("a crate lying awake across a seam of the ground, flat or in a valley, stays where it lies, held by the planes it lies on") {
    skipSanitized();
    // A seam along x = 0 of a grid and of a mesh of the same triangles, flat or with both sides rising at 5 degrees. The crate lies across it at three offsets and four yaws. Once it has settled it is held for a minute, slower than STILL_SPEED.
    const uint32_t side = 9;
    const float spacing = 0.5f;
    const glm::vec3 half(0.4f, 0.3f, 0.5f);
    for (const float slope : {0.0f, 0.0875f}) {
        std::vector<float> heights;
        for (uint32_t j = 0; j < side; ++j) {
            for (uint32_t i = 0; i < side; ++i) heights.push_back(slope * std::fabs(static_cast<float>(i) * spacing - 2.0f));
        }
        const HeightGrid field(heights, side, spacing);
        for (const bool mesh : {false, true}) {
            for (int place = 0; place < 12; ++place) {
                World world;
                addGround(world, field, mesh);
                const float offset = 0.2f * static_cast<float>(place % 3) * half.x;
                const float reach  = glm::length(glm::vec2(half.x, half.z));
                const uint32_t crate = world.box(glm::vec3(offset, half.y + slope * (offset + reach) + 0.01f, 0.1f), half);
                world[crate].rotation = glm::angleAxis(glm::quarter_pi<float>() * 0.5f * static_cast<float>(place / 3), glm::vec3(0.0f, 1.0f, 0.0f));
                world[crate].canSleep = false;
                world.step(600);
                float fastest = 0.0f;
                for (int i = 0; i < 3600; ++i) {
                    world.step();
                    CHECK(world.stepper.manifolds().size() <= (slope > 0.0f ? 2u : 1u));
                    fastest = std::max(fastest, glm::length(world[crate].linearVelocity));
                }
                CHECK(fastest < STILL_SPEED);
            }
        }
    }
}

TEST("a crate or a plate lying awake on ground that bends at every triangle stays where it lies") {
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

TEST("a plank or a log lying across two sharp ridges rests on them, no deeper than a body at rest sinks, and does not rock") {
    // Two ridges along z, 1 m apart, whose faces rise 2 in 1. A plank or a log lies across both, its middle a little off the middle between them, dropped from a millimeter over them. The side of it that faces the inner face of a ridge lies above that face, so the ridge holds it from past the face's edge. Once it has settled it is held slower than STILL_SPEED.
    const uint32_t side = 9;
    const float spacing = 0.5f;
    std::vector<float> heights(side * side, 0.0f);
    for (uint32_t j = 0; j < side; ++j) heights[j * side + 3] = heights[j * side + 5] = 1.0f;
    const HeightGrid field(heights, side, spacing);
    for (const bool mesh : {false, true}) {
        for (const bool log : {false, true}) {
            World world;
            addGround(world, field, mesh);
            const glm::vec3 start(0.05f, 1.101f, 0.25f);
            uint32_t body = 0;
            if (log) {
                body = world.capsule(start, 0.1f, 0.7f);
                world[body].rotation = glm::angleAxis(glm::half_pi<float>(), glm::vec3(0.0f, 0.0f, 1.0f));
            } else {
                body = world.box(start, glm::vec3(0.8f, 0.1f, 0.2f));
            }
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

TEST("a box or a lying capsule across a sharp ridge is held at the ridge, as deep as the ridge reaches in, and rests on it") {
    // A ridge along z whose faces rise 2 in 1, and a box or a capsule lying across it with its center over the ridge. Each face meets it from the side: its center lies beyond the face's edge, and it reaches past that edge by less than it lies below the face's plane. Placed at a depth, one step holds it at the ridge; dropped from a millimeter over the ridge, it rests there, slower than STILL_SPEED.
    const uint32_t side = 5;
    std::vector<float> heights(side * side, 0.0f);
    for (uint32_t j = 0; j < side; ++j) heights[j * side + 2] = 1.0f;
    const HeightGrid field(heights, side, 0.5f);
    for (const bool mesh : {false, true}) {
        for (const bool capsule : {false, true}) {
            const auto place = [&](World& world, float sink) {
                addGround(world, field, mesh);
                const glm::vec3 at(0.0f, 1.1f - sink, 0.25f);
                if (!capsule) return world.box(at, glm::vec3(0.3f, 0.1f, 0.2f));
                const uint32_t body = world.capsule(at, 0.1f, 0.3f);
                world[body].rotation = glm::angleAxis(glm::half_pi<float>(), glm::vec3(0.0f, 0.0f, 1.0f));
                return body;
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
                        CHECK(std::fabs(contact.point.x) <= sink);
                        CHECK(std::fabs(contact.point.y - 1.0f) <= sink);
                    }
                }
            }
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

TEST("boxes and capsules rest on a kinematic mesh, but two meshes never touch") {
    World world;
    world.floor();
    world.meshes.push_back(cubeMesh(0.5f));
    Part hull;
    hull.shape = Shape::Triangles;
    hull.mesh  = &world.meshes.back();

    Body lift;
    lift.motion   = Motion::Kinematic;
    lift.position = glm::vec3(0.0f, 0.5f, 0.0f);
    const uint32_t block = world.add(lift, {hull});
    // A trigger made of the same triangles, over the side of the block and the floor beside it.
    lift.position = glm::vec3(0.0f, 0.5f, 0.95f);
    lift.trigger  = true;
    const uint32_t sensor = world.add(lift, {hull});

    const uint32_t ball   = world.capsule(glm::vec3(-0.25f, 3.0f, -0.2f), 0.3f, 0.0f);
    const uint32_t crate  = world.box(glm::vec3(0.25f, 4.0f, 0.2f), glm::vec3(0.2f));
    const uint32_t beside = world.box(glm::vec3(0.0f, 3.0f, 1.2f), glm::vec3(0.2f));
    world.step(240);

    // The ball and the crate lie on top of the block, the other box beside it on the floor, inside the trigger.
    CHECK_NEAR(world[ball].position.y, 1.3f, 0.05f);
    CHECK_NEAR(world[crate].position.y, 1.2f, 0.05f);
    CHECK(manifoldOf(world, ball, block) != nullptr);
    CHECK(manifoldOf(world, crate, block) != nullptr);
    CHECK_NEAR(world[beside].position.y, 0.2f, 0.05f);
    CHECK(touches(world, sensor, beside));
    CHECK(!touches(world, sensor, block));
}

TEST("GJK tells overlapping shapes from separate ones") {
    const auto overlap = [](const SupportShape& a, const SupportShape& b) {
        glm::vec3 onA(0.0f);
        glm::vec3 onB(0.0f);
        return !gjkNearest(a, b, onA, onB);
    };
    const SupportShape box = supportOf(boxShape(glm::vec3(0.0f), glm::vec3(0.5f)));
    CHECK(overlap(box, supportOf(boxShape(glm::vec3(1.0f, 0.2f, 0.0f), glm::vec3(0.5f)))));
    CHECK(!overlap(box, supportOf(boxShape(glm::vec3(1.01f, 0.2f, 0.0f), glm::vec3(0.5f)))));
    CHECK(overlap(box, supportOf(boxShape(glm::vec3(0.1f), glm::vec3(0.1f)))));
    CHECK(overlap(supportOf(boxShape(glm::vec3(0.1f), glm::vec3(0.1f))), box));

    const glm::quat turned = glm::angleAxis(glm::radians(45.0f), glm::vec3(0.0f, 1.0f, 0.0f));
    // The corner of a box turned by 45 degrees reaches sqrt(2) / 2 along x.
    CHECK(overlap(box, supportOf(boxShape(glm::vec3(1.2f, 0.0f, 0.0f), glm::vec3(0.5f), turned))));
    CHECK(!overlap(box, supportOf(boxShape(glm::vec3(1.22f, 0.0f, 0.0f), glm::vec3(0.5f), turned))));

    CHECK(overlap(box, supportOf(capsuleShape(glm::vec3(0.0f, 0.99f, 0.0f), 0.5f, 0.0f))));
    CHECK(!overlap(box, supportOf(capsuleShape(glm::vec3(0.0f, 1.01f, 0.0f), 0.5f, 0.0f))));
    CHECK(!overlap(box, supportOf(capsuleShape(glm::vec3(0.9f, 0.9f, 0.0f), 0.5f, 0.0f))));

    const glm::vec3 triangle[3] = {{-1, 0.6f, -1}, {-1, 0.6f, 1}, {1, 0.6f, -1}};
    CHECK(!overlap(box, supportOfPoints(triangle, 3)));
    const glm::vec3 lower[3] = {{-1, 0.4f, -1}, {-1, 0.4f, 1}, {1, 0.4f, -1}};
    CHECK(overlap(box, supportOfPoints(lower, 3)));
}

TEST("GJK keeps the nearest points it has found when its next step leads it further away") {
    // From a random search: the capsules are 1.3 cm and 13 cm deep. GJK gets near the answer, takes one of its corners a second time, and is left with an edge ten times as far away; it must return the nearer point it already had.
    struct Case {
        glm::vec3 triangle[3];
        glm::vec3 a;
        glm::vec3 b;
        float     radius;
        float     gap;
    };
    const Case cases[] = {
        {{{-1.05539441f, -8.12948513f, -9.32867146f},
          {-2.82505703f, -10.2842407f, -12.6624851f},
          {-2.8546505f, -11.2494879f, -11.7612123f}},
         {-1.57653463f, -8.92099953f, -10.0438566f},
         {-1.59763682f, -9.07417679f, -10.0562429f},
         0.0158563145f,
         0.002606f},
        {{{3.87173533f, -6.55398464f, 9.40541649f},
          {30.1664028f, 3.29101276f, 33.6790161f},
          {-19.5931072f, -23.3150177f, -13.961441f}},
         {0.617304683f, -8.70244217f, 6.17947865f},
         {1.13141847f, -9.4103775f, 6.00528812f},
         0.205682293f,
         0.0748f},
    };
    for (const Case& drawn : cases) {
        const glm::vec3 center   = (drawn.a + drawn.b) * 0.5f;
        const glm::vec3 about[3] = {
            drawn.triangle[0] - center,
            drawn.triangle[1] - center,
            drawn.triangle[2] - center
        };
        const SupportShape segment = supportOf(CapsuleShape{drawn.a - center, drawn.b - center, 0.0f});
        glm::vec3 onSegment(0.0f);
        glm::vec3 onFace(0.0f);
        REQUIRE(gjkNearest(segment, supportOfPoints(about, 3), onSegment, onFace));
        CHECK_NEAR(glm::length(onSegment - onFace), drawn.gap, 1e-4f);
        Contact out[MAX_CONTACTS_PER_MANIFOLD];
        const SupportShape round = supportOf(CapsuleShape{drawn.a, drawn.b, drawn.radius});
        CHECK(contactTriangle(drawn.triangle, round, out) > 0);
    }
}

TEST("GJK is right about shapes that are only a few centimeters across") {
    const auto overlap = [](const SupportShape& a, const SupportShape& b) {
        glm::vec3 onA(0.0f);
        glm::vec3 onB(0.0f);
        return !gjkNearest(a, b, onA, onB);
    };
    // A box of 4 cm beside the edge at z = -0.05 of a triangle of 10 cm: 1.5 cm above the triangle, then 1 mm below and inside it.
    const glm::vec3 triangle[3] = {{-0.05f, 0, -0.05f}, {-0.05f, 0, 0.05f}, {0.05f, 0, -0.05f}};
    const SupportShape face     = supportOfPoints(triangle, 3);
    CHECK(!overlap(face, supportOf(boxShape(glm::vec3(-0.02f, 0.035f, -0.07f), glm::vec3(0.02f)))));
    CHECK(overlap(face, supportOf(boxShape(glm::vec3(-0.02f, 0.019f, -0.069f), glm::vec3(0.02f)))));

    // A ball of 4 cm in front of an edge of a box of 4 cm: 1.5 cm away, then 1 mm deep.
    const SupportShape box  = supportOf(boxShape(glm::vec3(0.0f), glm::vec3(0.02f)));
    const glm::vec3    edge = glm::vec3(0.0f, -0.02f, 0.02f);
    const glm::vec3    out  = glm::normalize(glm::vec3(0.0f, -1.0f, 1.0f));
    const SupportShape off  = supportOf(capsuleShape(edge + out * 0.035f, 0.02f, 0.0f));
    CHECK(!overlap(box, off));
    CHECK(!overlap(off, box));
    CHECK(overlap(box, supportOf(capsuleShape(edge + out * 0.019f, 0.02f, 0.0f))));
}

TEST("shapes less than a millimeter across are pushed apart in the right direction") {
    // The nearest points of shapes this small are less than a millimeter apart, and the direction between them must still be used.
    Contact out[MAX_CONTACTS_PER_MANIFOLD];
    const float r = 0.0004f;
    const CapsuleShape left  = capsuleShape(glm::vec3(0.0f), r, 0.0f);
    const CapsuleShape right = capsuleShape(glm::vec3(1.9f * r, 0.0f, 0.0f), r, 0.0f);
    REQUIRE(contactCapsuleCapsule(left, right, out) == 1);
    CHECK_NEAR(out[0].normal, glm::vec3(1, 0, 0), 1e-4f);
    CHECK_NEAR(out[0].penetration, 0.1f * r, 1e-7f);

    // Both lie along Z, side by side.
    const glm::quat lying  = glm::angleAxis(glm::radians(90.0f), glm::vec3(1, 0, 0));
    const CapsuleShape one = capsuleShape(glm::vec3(0.0f), r, 4.0f * r, lying);
    const CapsuleShape two = capsuleShape(glm::vec3(1.9f * r, 0.0f, 0.0f), r, 4.0f * r, lying);
    REQUIRE(contactCapsuleCapsule(one, two, out) >= 1);
    CHECK_NEAR(out[0].normal, glm::vec3(1, 0, 0), 1e-4f);

    // Over an edge of the box, a tenth of its radius deep along the diagonal.
    const glm::vec3 diagonal = glm::normalize(glm::vec3(1, 1, 0));
    const CapsuleShape ball  = capsuleShape(glm::vec3(1, 1, 0) + diagonal * (0.9f * r), r, 0.0f);
    REQUIRE(contactCapsuleBox(ball, boxShape(glm::vec3(0.0f), glm::vec3(1.0f)), out) >= 1);
    CHECK_NEAR(out[0].normal, -diagonal, 1e-3f);
    CHECK_NEAR(out[0].penetration, 0.1f * r, 1e-6f);
}

TEST("a new contact starts from the nearest old one of its pair, the first of two as near, however many the pair has") {
    // Old contacts on a grid finer than the match radius, and new ones on them, between two, amid four, and anywhere. B has moved since, so the two bodies measure differently.
    constexpr float SPACING = 0x1p-8f;
    constexpr int   SIDE    = 24;
    StepContacts last;
    StepPair before;
    for (int i = 0; i < SIDE * SIDE; ++i) {
        if (i % MAX_CONTACTS_PER_MANIFOLD == 0) {
            last.manifolds.emplace_back();
            last.held.emplace_back();
        }
        ContactManifold& manifold = last.manifolds.back();
        manifold.contacts[manifold.count].point = glm::vec3(SPACING * (i % SIDE), 0.0f, SPACING * (i / SIDE));
        last.held.back().contacts[manifold.count].normalImpulse = static_cast<float>(i);
        ++manifold.count;
    }
    before.manifoldCount = static_cast<uint32_t>(last.manifolds.size());

    StepPair now;
    now.positionB = glm::vec3(3.0f * SPACING, 0.0f, -SPACING);
    std::mt19937 random(5);
    std::uniform_real_distribution<float> across(-SPACING, SPACING * (SIDE + 1));
    std::vector<ContactManifold> manifolds;
    for (int i = 0; i < 400; ++i) {
        if (i % MAX_CONTACTS_PER_MANIFOLD == 0) manifolds.emplace_back();
        ContactManifold& manifold = manifolds.back();
        const float x = SPACING * static_cast<float>(random() % SIDE);
        const float z = SPACING * static_cast<float>(random() % SIDE);
        const glm::vec3 places[4] = {
            {x, 0.0f, z},
            {x + 0.5f * SPACING, 0.0f, z},
            {x + 0.5f * SPACING, 0.0f, z + 0.5f * SPACING},
            {across(random), 0.0f, across(random)},
        };
        manifold.contacts[manifold.count++].point = places[i % 4];
    }
    now.manifoldCount = static_cast<uint32_t>(manifolds.size());
    std::vector<HeldManifold> held(manifolds.size());
    for (HeldManifold& entry : held) {
        for (HeldContact& contact : entry.contacts) contact.normalImpulse = -1.0f;
    }
    std::vector<HeldManifold> expected = held;

    HeldPoints points;
    startFrom(last, before, now, manifolds.data(), held.data(), points);

    // Every old contact against every new one, in order.
    for (size_t m = 0; m < manifolds.size(); ++m) {
        for (int c = 0; c < manifolds[m].count; ++c) {
            const glm::vec3 offsetA = manifolds[m].contacts[c].point - now.positionA;
            const glm::vec3 offsetB = manifolds[m].contacts[c].point - now.positionB;
            float best = MIN_SIZE * MIN_SIZE;
            for (size_t k = 0; k < last.manifolds.size(); ++k) {
                for (int o = 0; o < last.manifolds[k].count; ++o) {
                    const glm::vec3 deltaA = (last.manifolds[k].contacts[o].point - before.positionA) - offsetA;
                    const glm::vec3 deltaB = (last.manifolds[k].contacts[o].point - before.positionB) - offsetB;
                    const float distanceSq = std::min(glm::dot(deltaA, deltaA), glm::dot(deltaB, deltaB));
                    if (distanceSq >= best) continue;
                    best = distanceSq;
                    expected[m].contacts[c] = last.held[k].contacts[o];
                }
            }
        }
    }
    int same = 0;
    int matched = 0;
    for (size_t m = 0; m < manifolds.size(); ++m) {
        for (int c = 0; c < manifolds[m].count; ++c) {
            same    += held[m].contacts[c].normalImpulse == expected[m].contacts[c].normalImpulse;
            matched += expected[m].contacts[c].normalImpulse >= 0.0f;
        }
    }
    CHECK(same == 400);
    CHECK(matched > 300);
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
    world.step();

    CHECK(touches(world, mutualA, mutualB));
    CHECK(!touches(world, oneWayA, oneWayB));
    CHECK(!touches(world, senseA, onStatic));
    CHECK(!touches(world, staticFirst, senseD));
    CHECK(touches(world, senseB, onDynamic));
    CHECK(touches(world, senseC, onKinematic));
    CHECK(!touches(world, heldA, heldB));
    CHECK(touches(world, toldA, toldB));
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

TEST("a body asleep on a mesh wakes and falls when the mesh is built again with a hole or a pit") {
    for (const bool hole : {false, true}) {
        World world;
        world.meshFloor(0.0f, 10.0f, 8);
        const uint32_t box = world.box(glm::vec3(0.0f, 0.495f, 0.0f));
        world[box].sleeping = true;
        world.step(5);
        REQUIRE(world[box].sleeping);

        // The floor's part still points at this mesh object, which is built again under the box with a pit, whose bound still meets the box's, or with a hole, with the bound as before.
        const TriangleMesh* const at = &world.meshes.back();
        world.meshes.back() = hole ? holed(world.meshes.back()) : pitted(world.meshes.back());
        REQUIRE(&world.meshes.back() == at);

        world.step(30);
        CHECK(!world[box].sleeping);
        CHECK(world[box].position.y < 0.0f);
    }
}

TEST("a body asleep on a floor wakes and falls when its caller takes the floor away from under it") {
    // The mesh is moved within the floor's body so that a pit comes to lie under the box. Two posts far off keep the body's bound, and with it its center, where they were.
    World moved;
    moved.meshes.push_back(pitted(gridMesh(10.0f, 8)));
    Body level;
    level.motion = Motion::Static;
    Part pit;
    pit.shape = Shape::Triangles;
    pit.mesh  = &moved.meshes.back();
    const glm::vec3 post(0.1f, 0.5f, 5.0f);
    const uint32_t mesh = moved.add(
        level,
        {pit, boxPart(post, glm::vec3(-20.0f, -0.5f, 0.0f)), boxPart(post, glm::vec3(20.0f, -0.5f, 0.0f))}
    );
    const uint32_t over = moved.box(glm::vec3(4.0f, 0.495f, 0.0f));
    moved[over].sleeping = true;
    moved.step(5);
    REQUIRE(moved[over].sleeping);
    moved.parts[moved[mesh].firstPart].center.x = 4.0f;
    moved.step(30);
    CHECK(!moved[over].sleeping);
    CHECK(moved[over].position.y < 0.0f);

    // Only the rotation of the mesh floor changes.
    World turned;
    const uint32_t tilted = turned.meshFloor(0.0f, 10.0f, 8);
    const uint32_t above  = turned.box(glm::vec3(4.0f, 0.495f, 0.0f));
    turned[above].sleeping = true;
    turned.step(5);
    REQUIRE(turned[above].sleeping);
    turned[tilted].rotation = glm::angleAxis(glm::radians(-30.0f), glm::vec3(0.0f, 0.0f, 1.0f));
    turned.step(30);
    CHECK(!turned[above].sleeping);
    CHECK(turned[above].position.y < 0.0f);

    // The floor is kinematic, because a trigger does not sense a static body.
    World made;
    const uint32_t floor = made.floor();
    const uint32_t on    = made.box(glm::vec3(0.0f, 0.495f, 0.0f));
    made[floor].motion = Motion::Kinematic;
    made[on].sleeping  = true;
    made.step(5);
    REQUIRE(made[on].sleeping);
    made[floor].trigger = true;
    made.step(30);
    CHECK(!made[on].sleeping);
    CHECK(made[on].position.y < 0.0f);
}

TEST("a write to a height grid wakes each body whose ground it changes, dug or raised, and no other") {
    // Level except for a hill at one corner and a pit at another, so that no write below changes the grid's bound.
    const uint32_t side = 65;
    std::vector<float> heights(side * side, 0.0f);
    heights.front() = 2.0f;
    heights.back()  = -2.0f;
    HeightGrid written(heights, side, 0.5f);
    const HeightGrid left(heights, side, 0.5f);

    World worlds[2];
    addGround(worlds[0], written);
    addGround(worlds[1], left);
    uint32_t dug = 0, buried = 0, asleep = 0, awake = 0;
    for (World& world : worlds) {
        dug    = world.box(glm::vec3(-10.0f, 0.3f, 0.0f), glm::vec3(0.3f));
        buried = world.box(glm::vec3(0.0f, 0.3f, 0.0f), glm::vec3(0.3f));
        asleep = world.box(glm::vec3(10.0f, 0.3f, -5.0f), glm::vec3(0.3f));
        awake  = world.box(glm::vec3(10.0f, 0.3f, 5.0f), glm::vec3(0.3f));
        world[awake].canSleep = false;
        world.step(120);
        REQUIRE(world[dug].sleeping);
        REQUIRE(world[buried].sleeping);
        REQUIRE(world[asleep].sleeping);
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
}

TEST("a plank asleep on a post and on the only hill of a height grid tips over the post when the hill is dug away") {
    // Without its hill the grid's bound no longer reaches up to the plank.
    const uint32_t side = 5;
    const std::vector<float> level(side * side, 0.0f);
    std::vector<float> heights = level;
    for (uint32_t z = 1; z <= 3; ++z) {
        for (uint32_t x = 1; x <= 3; ++x) heights[z * side + x] = 1.0f;
    }
    HeightGrid hill(heights, side, 0.5f);
    World world;
    addGround(world, hill, false, glm::vec3(1.2f, 0.0f, 0.0f));
    const uint32_t post = world.floor(1.0f, glm::vec3(0.2f, 0.5f, 0.3f));
    world[post].position.x = -1.2f;
    const uint32_t plank = world.box(glm::vec3(0.0f, 1.0998f, 0.0f), glm::vec3(1.5f, 0.1f, 0.3f));
    world.step(120);
    REQUIRE(world[plank].sleeping);
    hill.write(level, {{glm::uvec2(0u), glm::uvec2(side - 1)}});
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

TEST("a write to a height grid collides a resting body again only when it changes the ground under it") {
    std::vector<float> heights(65 * 65, 0.0f);
    HeightGrid grid(heights, 65, 0.5f);
    std::vector<Part> parts(2);
    parts[0].shape = Shape::HeightGrid;
    parts[0].grid  = &grid;
    parts[1]       = boxPart(glm::vec3(0.3f));

    // Off the origin, so that a corner placed from the center of the grid's bound would be rounded as that center moves.
    glm::vec3 at(0.37f, -1.13f, 0.71f);
    const glm::vec3 rest = at + glm::vec3(5.0f, 0.299f, 5.0f);
    Workers workers;
    // Collide the pair as a step prepares it, with both bodies still. It tells whether the pair was collided at all.
    const auto collide = [&](StepContacts& last, std::vector<ContactManifold>& found) {
        std::vector<Body> bodies(2);
        bodies[0].position = at;
        bodies[1].position = rest;
        Tick tick;
        tick.bodies = bodies.data();
        tick.parts  = parts.data();
        tick.ids    = {1, 2};
        tick.bodyFrames.resize(2);
        tick.solverBodies.resize(2);
        tick.sweeps.resize(2);
        const AABB ground = partBounds(parts[0]);
        tick.bodyFrames[0].position   = at;
        tick.bodyFrames[0].model      = MassModel::of(&parts[0], 1, ground);
        tick.solverBodies[0].position = at + tick.bodyFrames[0].model.center;
        tick.bodyFrames[1].position   = rest;
        tick.solverBodies[1].position = rest;
        tick.shapeBoxes     = {boxShape(rest, glm::vec3(0.3f))};
        tick.shapeBoxBounds = {AABB{rest - glm::vec3(0.3f), rest + glm::vec3(0.3f)}};
        tick.proxies.resize(2);
        for (uint32_t body = 0; body < 2; ++body) {
            tick.proxies[body].body      = body;
            tick.proxies[body].firstPart = body;
            tick.proxies[body].partCount = 1;
        }
        tick.proxies[0].bounds       = AABB{at + ground.min, at + ground.max};
        tick.proxies[0].hasTriangles = true;
        tick.proxies[1].bounds       = tick.shapeBoxBounds[0];
        tick.proxies[1].boxCount     = 1;
        tick.pairs = {{0u, 1u}};
        narrowphase(tick, last, workers);
        found = tick.contacts.manifolds;
        last  = tick.contacts;
        return !tick.colliding.empty();
    };
    StepContacts last;
    const auto collided = [&] {
        StepContacts none;
        std::vector<ContactManifold> found;
        std::vector<ContactManifold> fresh;
        const bool again = collide(last, found);
        REQUIRE(collide(none, fresh));
        REQUIRE(!fresh.empty());
        CHECK(std::equal(found.begin(), found.end(), fresh.begin(), fresh.end(), sameGeometry));
        return again;
    };
    const auto write = [&](uint32_t i, uint32_t j, float height) {
        heights[j * 65 + i] = height;
        grid.write(heights, {{glm::uvec2(i, j), glm::uvec2(i, j)}});
    };
    CHECK(collided());
    CHECK(!collided());
    for (const float peak : {0.0f, 7.0f, 5.3f, 3.1f, 0.9f, -4.7f, 0.0f}) {
        write(60, 4, peak);
        CHECK(!collided());
    }
    // A point under the box, written with the height it has, and then with another.
    write(42, 42, 0.0f);
    CHECK(!collided());
    write(42, 42, 0.0005f);
    CHECK(collided());
    CHECK(!collided());
    at.y += 0.001f;
    CHECK(collided());
    CHECK(!collided());
    grid = HeightGrid(heights, 65, 0.5f);
    CHECK(collided());
}

TEST("a step reports a touch once, with the speed at which the two came together") {
    World          world;
    const uint32_t ground = world.floor();
    const uint32_t box    = world.box(glm::vec3(0.0f, 0.49f, 0.0f));

    world.params.gravity      = glm::vec3(0.0f);
    world[box].id             = 7;
    world[ground].id          = 9;
    world[box].linearVelocity = glm::vec3(0.0f, -3.0f, 0.0f);
    world[box].restitution    = 0.0f;
    world[ground].restitution = 0.0f;
    world.step();

    REQUIRE(world.stepper.touching().size() == 1u);
    const Touch& touch = world.stepper.touching()[0];
    CHECK(touch.a == box);
    CHECK(touch.b == ground);
    CHECK_NEAR(touch.speed, 3.0f, 1e-5f);
    REQUIRE(world.stepper.manifolds().size() == 1u);
    CHECK(touch.point == world.stepper.manifolds()[0].contacts[0].point);
    CHECK(touch.normal == world.stepper.manifolds()[0].contacts[0].normal);
    CHECK_NEAR(touch.normal, glm::vec3(0.0f, -1.0f, 0.0f), 1e-5f);

    // The box is inside the floor but rises out of it, so the two meet at a speed of zero.
    World          parting;
    const uint32_t rising = parting.box(glm::vec3(0.0f, 0.49f, 0.0f));
    parting.floor();
    parting.params.gravity         = glm::vec3(0.0f);
    parting[rising].linearVelocity = glm::vec3(0.0f, 3.0f, 0.0f);
    parting.step();
    REQUIRE(parting.stepper.touching().size() == 1u);
    CHECK(parting.stepper.touching()[0].speed == 0.0f);
}

TEST("a touch tells of the corner that struck hardest, whichever end of a board it is on") {
    // The board lies flat on the floor as the step begins, with one end at rest and the other coming down at 7 m/s.
    for (const float spin : {-3.5f, 3.5f}) {
        World world;
        world.floor();
        const uint32_t board = world.box(glm::vec3(0.0f, 0.019f, 0.0f), glm::vec3(1.0f, 0.02f, 0.2f));
        world[board].linearVelocity  = glm::vec3(0.0f, -3.5f, 0.0f);
        world[board].angularVelocity = glm::vec3(0.0f, 0.0f, spin);
        world.step();
        REQUIRE(world.stepper.touching().size() == 1u);
        const Touch& touch = world.stepper.touching()[0];
        CHECK_NEAR(touch.speed, 7.0f, 1e-3f);
        CHECK_NEAR(touch.point.x, spin < 0.0f ? 1.0f : -1.0f, 1e-3f);
    }
}

TEST("a body that hangs just over the ground touches nothing") {
    // Its pull would close the gap within a step, so the pair keeps a contact there. While the body does not come down onto it, that contact must not name the pair or be handed out.
    for (const bool upright : {false, true}) {
        World world;
        world.floor();
        const glm::vec3 at(0.0f, upright ? 0.902f : 0.502f, 0.0f);
        const uint32_t body = upright ? world.capsule(at, 0.3f, 0.6f) : world.box(at);
        world[body].canSleep = false;
        Joint hook;
        hook.bodyA         = body;
        hook.fixedPosition = at;
        world.joints.push_back(hook);
        for (int i = 0; i < 60; ++i) {
            world.step();
            CHECK(world.stepper.touching().empty());
            CHECK(world.stepper.manifolds().empty());
        }
    }
}

TEST("a body just over the ground touches it in the step that it lands, and not in one that it rises") {
    // The two lie apart as the step begins, so only the push of the solve says that they touched.
    for (const bool rising : {false, true}) {
        World world;
        world.floor();
        const uint32_t box = world.box(glm::vec3(0.0f, 0.501f, 0.0f));
        if (rising) world[box].linearVelocity = glm::vec3(0.0f, 1.0f, 0.0f);
        world.step();
        CHECK(world.stepper.touching().size() == (rising ? 0u : 1u));
        CHECK(world.stepper.manifolds().size() == (rising ? 0u : 1u));
        CHECK(world[box].held == !rising);
    }
}

TEST("a step names a touch by a contact that touched") {
    // A body of two boxes comes down on one of them. The other hangs just over the floor and rises, within the reach of its pull, so the pair keeps a contact there too and finds it first, but that one must not name the touch.
    World world;
    world.floor();
    Body body;
    body.position = glm::vec3(0.0f, 0.4999f, 0.0f);
    body.angularVelocity = glm::vec3(0.0f, 0.0f, -2.0f);
    world.add(body, {boxPart(glm::vec3(0.5f), glm::vec3(-1.0f, 0.0021f, 0.0f)), boxPart(glm::vec3(0.5f), glm::vec3(1.0f, 0.0f, 0.0f))});
    world.step();
    REQUIRE(world.stepper.touching().size() == 1u);
    bool named = false;
    for (const ContactManifold& manifold : world.stepper.manifolds()) {
        for (int c = 0; c < manifold.count; ++c) named = named || manifold.contacts[c].point == world.stepper.touching()[0].point;
    }
    CHECK(named);
    CHECK_NEAR(world.stepper.touching()[0].speed, 3.0f, 1e-2f);
}

TEST("a replayed step reports no touch, but still finds the contact") {
    World world;
    world.floor();
    world.box(glm::vec3(0.0f, 0.49f, 0.0f));
    world.step();
    CHECK(world.stepper.touching().size() == 1u);

    world.params.replaying = true;
    world.step();
    CHECK(world.stepper.touching().empty());
    CHECK(world.stepper.manifolds().size() == 1u);

    world.params.replaying = false;
    world.step();
    CHECK(world.stepper.touching().size() == 1u);
}

TEST("a trigger reports the body that it overlaps, and neither of the two is pushed") {
    World world;
    const uint32_t trigger = world.box(glm::vec3(0.0f));
    const uint32_t visitor = world.box(glm::vec3(0.5f, 0.0f, 0.0f));
    world.params.gravity   = glm::vec3(0.0f);
    world[trigger].trigger = true;
    world.step();
    CHECK(touches(world, trigger, visitor));
    CHECK(world.stepper.manifolds().empty());
    CHECK(world[trigger].position == glm::vec3(0.0f));
    CHECK(world[visitor].position == glm::vec3(0.5f, 0.0f, 0.0f));
}

TEST("a body rests on a height grid where it rests on a mesh of the same triangles") {
    const HeightGrid grid(hills(41, 0.5f), 41, 0.5f);
    glm::vec3 rested[2];
    for (const bool asGrid : {true, false}) {
        World world;
        addGround(world, grid, !asGrid, glm::vec3(0.0f, -1.0f, 0.0f));
        const uint32_t box = world.box(glm::vec3(1.3f, 0.5f, -2.1f), glm::vec3(0.2f));
        world.step(240);
        CHECK(world[box].sleeping);
        rested[asGrid ? 0 : 1] = world[box].position;
    }
    // The order of the triangles may move where a box that slides down a slope stops, but only by millimeters.
    CHECK_NEAR(rested[0], rested[1], 0.02f);
}

TEST("a box rests on each of the two meshes that one body is made of") {
    World world;
    world.meshes.push_back(gridMesh(2.0f, 2));
    Body floors;
    floors.motion = Motion::Static;
    Part left;
    left.shape  = Shape::Triangles;
    left.mesh   = &world.meshes.back();
    left.center = glm::vec3(-2.0f, 0.0f, 0.0f);

    Part right = left;
    right.center = glm::vec3(2.0f, 0.5f, 0.0f);
    world.add(floors, {left, right});
    const uint32_t onLeft  = world.box(glm::vec3(-2.0f, 1.0f, 0.0f), glm::vec3(0.25f));
    const uint32_t onRight = world.box(glm::vec3(2.0f, 1.5f, 0.0f), glm::vec3(0.25f));
    world.step(120);
    CHECK_NEAR(world[onLeft].position.y, 0.25f, 1e-3f);
    CHECK_NEAR(world[onRight].position.y, 0.75f, 1e-3f);
}

TEST("a contact starts from the push that the nearest contact of its pair held in the last step") {
    // Two points as close together as two corners of a face can be, each with a push of its own.
    StepContacts last;
    last.manifolds.resize(1);
    last.held.resize(1);
    last.manifolds[0].count = 2;
    last.manifolds[0].contacts[0].point = glm::vec3(1.0f, 0.0f, 0.0f);
    last.manifolds[0].contacts[1].point = glm::vec3(1.0f + 2.0f * MIN_SIZE, 0.0f, 0.0f);
    last.held[0].contacts[0].normalImpulse = 1.0f;
    last.held[0].contacts[1].normalImpulse = 2.0f;
    StepPair before;
    before.manifoldCount = 1;
    before.positionA     = glm::vec3(1.0f, 1.0f, 0.0f);
    before.positionB     = glm::vec3(0.0f, -1.0f, 0.0f);

    // What the two new contacts start from, after A, B and the points have each moved by a pose of their own.
    const auto startOf = [&](const Pose& a, const Pose& b, const Pose& points, bool swapped) {
        StepPair now  = before;
        now.positionA = a.position + a.basis * before.positionA;
        now.positionB = b.position + b.basis * before.positionB;
        now.rotationA = glm::quat_cast(a.basis);
        now.rotationB = glm::quat_cast(b.basis);
        ContactManifold found = last.manifolds[0];
        for (int c = 0; c < 2; ++c) {
            const glm::vec3& was = last.manifolds[0].contacts[swapped ? 1 - c : c].point;
            found.contacts[c].point = points.position + points.basis * was;
        }
        HeldManifold held;
        HeldPoints   scratch;
        startFrom(last, before, now, &found, &held, scratch);
        return glm::vec2(held.contacts[0].normalImpulse, held.contacts[1].normalImpulse);
    };
    const Pose stays;
    const Pose moves{glm::vec3(0.1f, 0.0f, 0.2f), glm::mat3_cast(glm::angleAxis(0.4f, glm::vec3(0.0f, 1.0f, 0.0f)))};
    const glm::vec2 both(1.0f, 2.0f);
    CHECK(startOf(moves, stays, moves, false) == both);
    CHECK(startOf(stays, moves, moves, false) == both);
    CHECK(startOf(moves, moves, moves, false) == both);
    CHECK(startOf(moves, stays, stays, true) == glm::vec2(2.0f, 1.0f));
    CHECK(startOf(stays, stays, moves, false) == glm::vec2(0.0f));

    // A little less than half the way to the other point, and a little more.
    const auto along = [&](float by) { return Pose{glm::vec3(by * MIN_SIZE, 0.0f, 0.0f), glm::mat3(1.0f)}; };
    CHECK(startOf(stays, stays, along(0.9f), false) == both);
    CHECK(startOf(stays, stays, along(1.1f), false) == glm::vec2(2.0f, 0.0f));

    // When both old points lie at one spot, the first counts.
    last.manifolds[0].contacts[1].point = last.manifolds[0].contacts[0].point;
    CHECK(startOf(stays, stays, stays, false) == glm::vec2(1.0f));
}
