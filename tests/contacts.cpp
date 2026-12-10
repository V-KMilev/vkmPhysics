// Contacts and pairs: the pair routines, which pairs a step collides, what a still pair keeps, and what a step says of who touched whom.

#include <algorithm>
#include <cmath>
#include <memory>
#include <random>
#include <set>
#include <utility>
#include <vector>

#include <glm/gtc/constants.hpp>

#include "vkm_physics/detail/gjk.h"
#include "vkm_physics/detail/narrowphase.h"
#include "vkm_physics/detail/support.h"
#include "vkm_physics/tolerance.h"

#include "vkm_test/check.h"
#include "world.h"

using namespace Vkm::Physics;
using namespace Vkm::PhysicsTest;

namespace {

const glm::quat NONE(1.0f, 0.0f, 0.0f, 0.0f);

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
            // Counter-clockwise about n: u then v turns toward n.
            for (const int i : {0, 1, 2, 0, 2, 3}) points.push_back(corners[i]);
        }
    }
    return TriangleMesh(std::move(points));
}

// Under a body resting at a floor's middle.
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

// Without the triangles wholly at its middle: its bound as it was.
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

std::set<std::pair<uint32_t, uint32_t>> touchedIds(const World& world) {
    std::set<std::pair<uint32_t, uint32_t>> touched;
    for (const Touch& touch : world.stepper.touching()) {
        touched.insert({world.bodies[touch.a].id, world.bodies[touch.b].id});
    }
    return touched;
}

} // namespace

TEST("the box and capsule pair routines give unit normals from A to B, positive depth, and at most MAX_CONTACTS_PER_MANIFOLD points") {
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

TEST("a box resting on a box keeps four points on its face, and an edge wins only when it clearly does") {
    Contact out[MAX_CONTACTS_PER_MANIFOLD];
    const BoxShape below = boxShape(glm::vec3(0.0f), glm::vec3(0.5f));

    REQUIRE(contactBoxes(below, boxShape(glm::vec3(0.1f, 0.99f, 0.0f), glm::vec3(0.5f)), out) == 4);
    for (const Contact& contact : out) {
        CHECK_NEAR(contact.normal, glm::vec3(0.0f, 1.0f, 0.0f), 1e-5f);
        CHECK_NEAR(contact.penetration, 0.01f, 1e-4f);
    }

    // Tilted a little on its face: still the face, at two points or more.
    const glm::quat tilt = glm::angleAxis(glm::radians(0.5f), glm::vec3(1.0f, 0.0f, 0.0f));
    const int n = contactBoxes(below, boxShape(glm::vec3(0.0f, 0.995f, 0.0f), glm::vec3(0.5f), tilt), out);
    CHECK(n >= 2);
    CHECK(glm::dot(out[0].normal, glm::vec3(0.0f, 1.0f, 0.0f)) > std::cos(glm::radians(0.6f)));

    // Two edges crossing at right angles, 1 cm into each other: one point, the edges' common normal.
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

TEST("two boxes just into each other along an edge cross touch, though the face that nearly ties keeps no point") {
    // Found by a search of random pairs: the edge's overlap is under the face's by less than the margin that prefers a face, and B reaches past that face only where A's face does not lie.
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

TEST("a capsule lying on a box touches at two points and standing on it or in it at one, its normals from capsule to box") {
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

    // Its segment's end a centimeter into the face: out through it, a radius and a centimeter deep.
    REQUIRE(contactCapsuleBox(capsuleShape(glm::vec3(0.0f, 0.89f, 0.0f), 0.3f, 0.4f), table, out) == 1);
    CHECK_NEAR(out[0].normal, glm::vec3(0.0f, -1.0f, 0.0f), 1e-5f);
    CHECK_NEAR(out[0].penetration, 0.31f, 1e-4f);
}

TEST("a capsule lying over a box's edge touches at two points where more than a tenth of a millimeter of it is over the face, however long, and where its axis is past the side, on the edge alone at each end of its stretch beside it") {
    Contact         out[MAX_CONTACTS_PER_MANIFOLD];
    const BoxShape  box   = boxShape(glm::vec3(0.0f), glm::vec3(0.5f));
    const glm::quat lying = glm::angleAxis(glm::radians(90.0f), glm::vec3(0.0f, 0.0f, 1.0f));
    // Its axis 1 mm over the top face, a radius of 2 mm; `over` of its segment over the face, the rest out past the +X edge.
    const auto overEdge = [&](float halfHeight, float over) {
        return capsuleShape(glm::vec3(0.5f - over + halfHeight, 0.501f, 0.0f), 0.002f, halfHeight, lying);
    };
    // A millimeter long, 0.05 mm of it over: one point. Ten meters long, 0.5 mm over: two.
    CHECK(contactCapsuleBox(overEdge(0.0005f, 0.00005f), box, out) == 1);
    CHECK(contactCapsuleBox(overEdge(5.0f, 0.0005f), box, out) == 2);

    // Along the +Z edge, its axis 9 cm over the top and 1 mm past the side, a radius of 10 cm: square enough to the top to name it, and no point of it over the top. One point would be a pivot it rocks on, as a rod lying in a narrow groove.
    const CapsuleShape alongEdge = capsuleShape(glm::vec3(0.0f, 0.59f, 0.501f), 0.1f, 0.2f, lying);
    const int n = contactCapsuleBox(alongEdge, box, out);
    REQUIRE(n >= 2);
    CHECK(std::fabs(std::fabs(out[0].point.x) - 0.2f) < 1e-5f);
    CHECK(std::fabs(out[0].point.x + out[1].point.x) < 1e-5f);
    for (int i = 0; i < n; ++i) CHECK(out[i].point.z <= 0.5f + 1e-5f);
}

TEST("a capsule lying along a box's edge, longer than it, touches at each end of where it runs beside it that it reaches, though turned a hair its nearest point lies at a corner, and where it comes nearest between those ends too, the deepest") {
    Contact         out[MAX_CONTACTS_PER_MANIFOLD];
    const BoxShape  box   = boxShape(glm::vec3(0.0f), glm::vec3(0.5f));
    const glm::quat lying = glm::angleAxis(glm::half_pi<float>(), glm::vec3(0.0f, 0.0f, 1.0f));
    // Along the +X edge between the top and the +Z side, 4 m long: its axis 5 cm over the top and 5 cm past the side, 7.1 cm from the edge, a radius of 10 cm.
    const glm::vec3 middle(0.0f, 0.55f, 0.55f);
    // Turned about upright, it comes nearest the edge at one of its ends.
    for (const float degrees : {1e-4f, 1e-3f, 0.01f, 0.5f, 2.0f}) {
        const glm::quat turned = glm::angleAxis(glm::radians(degrees), glm::vec3(0.0f, 1.0f, 0.0f)) * lying;
        const int n = contactCapsuleBox(capsuleShape(middle, 0.1f, 2.0f, turned), box, out);
        REQUIRE(n >= 2);
        CHECK_NEAR(std::fabs(out[0].point.x), 0.5f, 1e-3f);
        CHECK_NEAR(out[0].point.x + out[1].point.x, 0.0f, 1e-3f);
    }
    // Turned six degrees about the line square to the edge and to the way out to its axis, one end of where it runs beside the edge dips to 1.8 cm from it and the other rises to 12.3 cm, past its reach: one point.
    const glm::vec3 across  = glm::normalize(glm::vec3(0.0f, 1.0f, -1.0f));
    const glm::quat dipping = glm::angleAxis(glm::radians(6.0f), across) * lying;
    CHECK(contactCapsuleBox(capsuleShape(middle, 0.1f, 2.0f, dipping), box, out) == 1);
    // A box as short as the engine's least, laid on a log turned past three degrees: both ends of its edge reach the log, 1.5 mm either side of 2.9 mm deep, so it rests on both, not rocking end to end on one.
    const BoxShape brick = boxShape(glm::vec3(0.0f), glm::vec3(0.04f, 0.02f, 0.02f));
    for (const float degrees : {3.1f, 4.5f}) {
        const glm::quat log = glm::angleAxis(glm::radians(degrees), glm::vec3(0.0f, 1.0f, 0.0f)) * lying;
        const CapsuleShape under = capsuleShape(glm::vec3(0.0f, -0.025f, 0.025f), 0.01f, 1.0f, log);
        REQUIRE(contactCapsuleBox(under, brick, out) >= 2);
        CHECK_NEAR(out[0].point.x + out[1].point.x, 0.0f, 0.01f);
    }
    // Turned two degrees about the line from the edge to its axis, it comes nearest at its middle.
    const glm::vec3 toAxis = glm::normalize(glm::vec3(0.0f, 1.0f, 1.0f));
    const glm::quat tilted = glm::angleAxis(glm::radians(2.0f), toAxis) * lying;
    REQUIRE(contactCapsuleBox(capsuleShape(middle, 0.1f, 2.0f, tilted), box, out) == 3);
    CHECK(out[2].penetration > std::max(out[0].penetration, out[1].penetration));
    CHECK(std::fabs(out[2].point.x) < 1e-3f);
}

TEST("a log whose axis crosses inside a box rolled about its length pushes it out across an edge, not along the length") {
    // A rod 2 cm thick and 60 cm long sunk past the axis of a log crossing under it, rolled 30 degrees: the way out is up, about 2 cm, where through its end faces it is 20 cm.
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

TEST("a box's face lying on a log turned a hair off it rests on both ends of where the log runs under it, each as deep as the face lies there, however wide the log") {
    // A plank 40 cm long sunk 2 mm into a 1 cm log along its length, turned a thousandth of a radian, and 5 mm into a log of 50 m turned half a degree: its nearest point is the face's lower end, and one point there would rock it end to end down into the log.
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
        // Each end of the face under the log: as deep as the log's radius reaches past its distance from the axis.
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

TEST("a box's face lying on a log far wider than it, leaning across the log, rests on the corners the log holds, at both of its ends") {
    // A 12 by 4 cm face 5 mm into a 50 m log, at 60 degrees to it, leaning half a degree across it: seen along the face, the log's segment runs 44 cm to its side, and the two corners of one end at a time rocked it down into the log to its center.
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
        // Each a corner of the face, as deep as the log reaches past its distance from the axis.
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

TEST("a log through a box, reaching from far, is inside it wherever rounding puts its nearest point, and pushes it out across its length, never along it") {
    // A log 2 km long through a 21 cm stick, 289 m from the log's end, as a stick sunk past the axes of two logs far out lies: the stretch of the log inside the stick begins at a slab crossing, which rounding puts 30 micrometers outside the stick's end.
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

TEST("a capsule up to 200 m long lying over a box touches it as deep as it reaches") {
    // Its segment's distance to the box, to compare, by a search in double.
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
        // Clearly touching, its axis clearly outside the box.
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

TEST("a capsule and a box touch with normals from the lower id to the higher, whichever is the capsule") {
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

TEST("a capsule of radius under a millimeter touches a box only where it reaches it, never at a negative depth") {
    Contact         out[MAX_CONTACTS_PER_MANIFOLD];
    const BoxShape  box   = boxShape(glm::vec3(0.0f), glm::vec3(0.5f));
    const glm::quat lying = glm::angleAxis(glm::radians(90.0f), glm::vec3(0.0f, 0.0f, 1.0f));
    const glm::quat along = glm::angleAxis(glm::radians(90.0f), glm::vec3(1.0f, 0.0f, 0.0f));

    // Its axis 0.9 mm over the top face, and 0.85 mm off an edge: a radius of 0.1 mm reaches neither.
    const glm::vec3 overFace = glm::vec3(0.0f, 0.5009f, 0.0f);
    const glm::vec3 outward  = glm::normalize(glm::vec3(1.0f, 1.0f, 0.0f));
    const glm::vec3 offEdge  = glm::vec3(0.5f, 0.5f, 0.0f) + outward * 0.00085f;
    CHECK(contactCapsuleBox(capsuleShape(overFace, 0.0001f, 0.01f, lying), box, out) == 0);
    CHECK(contactCapsuleBox(capsuleShape(offEdge, 0.0001f, 0.01f, along), box, out) == 0);

    // A radius of 0.5 mm, 0.3 mm over the face, reaches it.
    const glm::vec3 nearFace = glm::vec3(0.0f, 0.5003f, 0.0f);
    const int count = contactCapsuleBox(capsuleShape(nearFace, 0.0005f, 0.01f, lying), box, out);
    CHECK(count > 0);
    for (int i = 0; i < count; ++i) CHECK_NEAR(out[i].penetration, 0.0002f, 1e-5f);
}

TEST("a capsule under a millimeter long meets another capsule along its segment, not at one end as a ball would") {
    Contact out[MAX_CONTACTS_PER_MANIFOLD];
    // 0.8 mm long along X, and a ball over its far end.
    const CapsuleShape shortOne = {glm::vec3(0.0f), glm::vec3(0.0008f, 0.0f, 0.0f), 0.001f};
    const CapsuleShape ball     = capsuleShape(glm::vec3(0.0008f, 0.0015f, 0.0f), 0.001f, 0.0f);
    REQUIRE(contactCapsuleCapsule(shortOne, ball, out) == 1);
    CHECK_NEAR(out[0].normal, glm::vec3(0.0f, 1.0f, 0.0f), 1e-4f);
    CHECK_NEAR(out[0].penetration, 0.0005f, 1e-6f);
}

TEST("a capsule under a millimeter long meets a box at its nearer end, whichever end its segment starts at, and standing in its face at one point") {
    Contact        out[MAX_CONTACTS_PER_MANIFOLD];
    const BoxShape box = boxShape(glm::vec3(0.0f), glm::vec3(0.5f));
    // 0.3 mm long, pointing away from the box's +X face, its near end 0.05 mm off it; a radius of 0.1 mm.
    const glm::vec3 nearEnd(0.50005f, 0.0f, 0.0f);
    const glm::vec3 farEnd(0.50035f, 0.0f, 0.0f);
    const CapsuleShape nearFirst{nearEnd, farEnd, 0.0001f};
    const CapsuleShape farFirst{farEnd, nearEnd, 0.0001f};
    for (const CapsuleShape& capsule : {nearFirst, farFirst}) {
        REQUIRE(contactCapsuleBox(capsule, box, out) == 1);
        CHECK_NEAR(out[0].penetration, 0.00005f, 1e-6f);
    }

    // 0.2 mm long, upright on the +Y face with a radius of 1 cm, both ends' spheres in it: one point, the near end's.
    const CapsuleShape standing{glm::vec3(0.0f, 0.509f, 0.0f), glm::vec3(0.0f, 0.5092f, 0.0f), 0.01f};
    REQUIRE(contactCapsuleBox(standing, box, out) == 1);
    CHECK_NEAR(out[0].penetration, 0.001f, 1e-6f);
}

TEST("two capsules touch at one point, and a capsule of no length is a sphere") {
    Contact out[MAX_CONTACTS_PER_MANIFOLD];
    // Crossed at right angles, 2 cm into each other.
    const glm::quat    alongX = glm::angleAxis(glm::radians(90.0f), glm::vec3(0, 0, 1));
    const glm::quat    alongZ = glm::angleAxis(glm::radians(90.0f), glm::vec3(1, 0, 0));
    const CapsuleShape across = capsuleShape(glm::vec3(0.0f), 0.3f, 1.0f, alongX);
    const CapsuleShape along  = capsuleShape(glm::vec3(0.0f, 0.5f, 0.0f), 0.22f, 1.0f, alongZ);
    REQUIRE(contactCapsuleCapsule(across, along, out) == 1);
    CHECK_NEAR(out[0].normal, glm::vec3(0.0f, 1.0f, 0.0f), 1e-5f);
    CHECK_NEAR(out[0].penetration, 0.02f, 1e-5f);
    CHECK_NEAR(out[0].point, glm::vec3(0.0f, 0.29f, 0.0f), 1e-5f);

    // Two balls: along the line between their centers, as deep as their radii overlap.
    const CapsuleShape ballA = capsuleShape(glm::vec3(0.0f), 0.5f, 0.0f);
    const CapsuleShape ballB = capsuleShape(glm::vec3(0.6f, 0.8f, 0.0f), 0.6f, 0.0f);
    REQUIRE(contactCapsuleCapsule(ballA, ballB, out) == 1);
    CHECK_NEAR(out[0].normal, glm::vec3(0.6f, 0.8f, 0.0f), 1e-5f);
    CHECK_NEAR(out[0].penetration, 0.1f, 1e-5f);
    CHECK(contactCapsuleCapsule(ballA, capsuleShape(glm::vec3(0.6f, 0.81f, 0.0f), 0.49f, 0.0f), out) == 0);
}

TEST("a log lying along another, turned under a thousandth of a radian, touches it where it lies deepest, the end that reaches it") {
    // A 40 m log of radius 2 m beside one of 5 cm, turned 5e-4 rad off it either way: its ends 1 cm either side of 5 mm in, so one end is 1.5 cm deep and the other 5 mm clear. Taken in float, the nearest points of so near parallel a pair fell at an end of one, the clear end where that was the one, and the pair did not touch.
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

TEST("two capsules lying along each other touch at both ends of their overlap they reach and where they cross, the deepest, however short") {
    // Along X, and 2 degrees off it about Y, 19 cm apart over a reach of 20: 1 cm deep where they cross, 7 mm at the ends.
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
    // Two 4 cm capsules 1 cm thick, one laid on the other turned 10 degrees: each end of their overlap reaches, so it rests on both.
    const glm::quat aside    = glm::angleAxis(glm::radians(10.0f), glm::vec3(0, 1, 0)) * alongX;
    const CapsuleShape under = capsuleShape(glm::vec3(0.0f), 0.01f, 0.02f, alongX);
    const CapsuleShape over  = capsuleShape(glm::vec3(0.0f, 0.019f, 0.0f), 0.01f, 0.02f, aside);
    CHECK(contactCapsuleCapsule(under, over, out) >= 2);
}

TEST("two capsules whose axes all but meet part across both axes, and parallel ones from A to B") {
    Contact out[MAX_CONTACTS_PER_MANIFOLD];
    // Along X and Y, their axes half a millimeter apart in Z: across both is Z, not along either.
    const glm::quat    alongX  = glm::angleAxis(glm::radians(90.0f), glm::vec3(0, 0, 1));
    const CapsuleShape lying   = capsuleShape(glm::vec3(0.0f), 0.3f, 1.0f, alongX);
    const CapsuleShape upright = capsuleShape(glm::vec3(0.0f, 0.0f, 0.0005f), 0.3f, 1.0f);
    REQUIRE(contactCapsuleCapsule(lying, upright, out) == 1);
    CHECK_NEAR(out[0].normal, glm::vec3(0.0f, 0.0f, 1.0f), 1e-5f);
    CHECK_NEAR(out[0].penetration, 0.5995f, 1e-4f);

    // Side by side 0.9 mm apart, on either side: at each end of where they overlap, across their axes, from A's middle to B's.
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

    // A ball as A, its center on the post's axis but for 0.3 mm: across the post, never along it.
    const CapsuleShape ball = capsuleShape(glm::vec3(0.0f, 0.0f, 0.0003f), 0.1f, 0.0f);
    REQUIRE(contactCapsuleCapsule(ball, capsuleShape(glm::vec3(0.0f), 0.2f, 1.0f), out) == 1);
    CHECK(std::abs(out[0].normal.y) < 1e-5f);
}

TEST("a capsule laid along another, or in a cradle of two, either way round, rests on both ends of them and sleeps") {
    // Each pair touches along a stretch: met at one point, the laid one rocked from end to end down into them.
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

TEST("a triangle meets a shape on its front, by its winding, and pushes a sunk one out of the front") {
    Contact         out[MAX_CONTACTS_PER_MANIFOLD];
    const glm::vec3 up[3]   = {{-5, 0, -5}, {-5, 0, 5}, {5, 0, -5}};
    const glm::vec3 down[3] = {{-5, 0, -5}, {5, 0, -5}, {-5, 0, 5}};

    // A box 1 cm into the face from above.
    const SupportShape resting = supportOf(boxShape(glm::vec3(-1.0f, 0.49f, -1.0f), glm::vec3(0.5f)));
    const int n = contactTriangle(up, resting, out);
    REQUIRE(n == 4);
    for (int i = 0; i < n; ++i) {
        CHECK_NEAR(out[i].normal, glm::vec3(0.0f, 1.0f, 0.0f), 1e-5f);
        CHECK_NEAR(out[i].penetration, 0.01f, 1e-4f);
    }
    // Wound the other way, the face is below and the box is behind it: out of the front, all the way.
    REQUIRE(contactTriangle(down, resting, out) > 0);
    CHECK_NEAR(out[0].normal, glm::vec3(0.0f, -1.0f, 0.0f), 1e-5f);
    CHECK_NEAR(out[0].penetration, 0.99f, 1e-4f);

    // Sunk most of the way through: still out of the front, by its whole depth below it.
    const SupportShape sunk = supportOf(capsuleShape(glm::vec3(-1.0f, -0.2f, -1.0f), 0.3f, 0.0f));
    REQUIRE(contactTriangle(up, sunk, out) > 0);
    CHECK_NEAR(out[0].normal, glm::vec3(0.0f, 1.0f, 0.0f), 1e-5f);
    CHECK_NEAR(out[0].penetration, 0.5f, 1e-3f);
}

TEST("a long thin triangle meets a shape whichever corner comes first, and one whose corners all but line up meets none") {
    Contact out[MAX_CONTACTS_PER_MANIFOLD];
    // 20 m long and 1.5 cm wide at its square end, its front up; a 1 cm box 1 mm into it near that end.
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

    // Its middle corner a tenth of a millimeter off the line of the other two, under the box: its face is rounding.
    const glm::vec3 line[3] = {{-10.0f, 0.0f, 0.0f}, {10.0f, 0.0f, 0.0f}, {0.0f, 0.0f, -0.0001f}};
    const SupportShape over = supportOf(boxShape(glm::vec3(0.0f, 0.004f, -0.00005f), glm::vec3(0.005f)));
    CHECK(contactTriangle(line, over, out) == 0);
}

TEST("a capsule touches a triangle at each end that reaches below its face, however it leans") {
    Contact         out[MAX_CONTACTS_PER_MANIFOLD];
    const glm::vec3 up[3] = {{-5, 0, -5}, {-5, 0, 5}, {5, 0, -5}};

    // 4 cm long and 2 cm thick, its axis 20 degrees off the face and its middle 5 mm up: both ends' spheres reach below, 1.6 mm and 8.4 mm.
    const glm::quat leaning = glm::angleAxis(glm::radians(70.0f), glm::vec3(0.0f, 0.0f, 1.0f));
    const glm::vec3 low(-1.0f, 0.005f, -1.0f);
    const SupportShape both = supportOf(capsuleShape(low, 0.01f, 0.01f, leaning));
    REQUIRE(contactTriangle(up, both, out) == 2);
    const float shallow = std::min(out[0].penetration, out[1].penetration);
    const float deep    = std::max(out[0].penetration, out[1].penetration);
    CHECK_NEAR(shallow, 0.01f - 0.005f - 0.01f * std::sin(glm::radians(20.0f)), 1e-5f);
    CHECK_NEAR(deep, 0.01f - 0.005f + 0.01f * std::sin(glm::radians(20.0f)), 1e-5f);

    // Leaning 60 degrees, the high end's sphere clears the face: the low end alone.
    const glm::quat steep = glm::angleAxis(glm::radians(30.0f), glm::vec3(0.0f, 0.0f, 1.0f));
    const glm::vec3 high(-1.0f, 0.015f, -1.0f);
    const SupportShape one = supportOf(capsuleShape(high, 0.01f, 0.01f, steep));
    REQUIRE(contactTriangle(up, one, out) == 1);
    CHECK_NEAR(out[0].penetration, 0.01f - 0.015f + 0.01f * std::cos(glm::radians(30.0f)), 1e-5f);
}

TEST("a capsule as thin as unfit takes or more, tipping over onto a triangle or a box floor, lies down on it") {
    // Half as thick as it is long, standing 10 degrees off upright on its lower end.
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

TEST("a shape beside a triangle, reaching in past its edge less than it is below the face, gets nothing from it") {
    Contact         out[MAX_CONTACTS_PER_MANIFOLD];
    // Its edge of interest along x = 1, the face at x < 1.
    const glm::vec3 ledge[3] = {{-5, 0, -5}, {1, 0, 5}, {1, 0, -5}};

    // Low beside the edge: 20 cm in past it, 90 cm below the face.
    const SupportShape low = supportOf(boxShape(glm::vec3(1.3f, -0.4f, 0.0f), glm::vec3(0.5f)));
    CHECK(contactTriangle(ledge, low, out) == 0);

    // As far in, resting on top: it stands on the face.
    const SupportShape high = supportOf(boxShape(glm::vec3(1.3f, 0.49f, 0.0f), glm::vec3(0.5f)));
    REQUIRE(contactTriangle(ledge, high, out) > 0);
    CHECK_NEAR(out[0].normal, glm::vec3(0.0f, 1.0f, 0.0f), 1e-5f);
    CHECK_NEAR(out[0].penetration, 0.01f, 1e-4f);
}

TEST("a kinematic mesh meets boxes and capsules, and a mesh never meets a mesh") {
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
    // A sensor made of the same triangles, over the block's side and the floor beside it.
    lift.position = glm::vec3(0.0f, 0.5f, 0.95f);
    lift.trigger  = true;
    const uint32_t sensor = world.add(lift, {hull});

    const uint32_t ball   = world.capsule(glm::vec3(-0.25f, 3.0f, -0.2f), 0.3f, 0.0f);
    const uint32_t crate  = world.box(glm::vec3(0.25f, 4.0f, 0.2f), glm::vec3(0.2f));
    const uint32_t beside = world.box(glm::vec3(0.0f, 3.0f, 1.2f), glm::vec3(0.2f));
    world.step(240);

    // On the block's top; the crate beside it on the floor, in the sensor.
    CHECK_NEAR(world[ball].position.y, 1.3f, 0.05f);
    CHECK_NEAR(world[crate].position.y, 1.2f, 0.05f);
    CHECK(manifoldOf(world, ball, block) != nullptr);
    CHECK(manifoldOf(world, crate, block) != nullptr);
    CHECK_NEAR(world[beside].position.y, 0.2f, 0.05f);
    CHECK(touches(world, sensor, beside));
    CHECK(!touches(world, sensor, block));
}

TEST("GJK finds touching and contained shapes overlapping, and separated ones not") {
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
    // A turned box's corner reaches sqrt(2)/2 along x.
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

TEST("GJK answers the nearest points it found: a capsule into a triangle, where a corner taken twice cuts the simplex to an edge far off, still meets it") {
    // Two drawn near touches: each segment's true gap to its triangle (a dense search in double) is under its radius, 1.3 cm and 13 cm in. The search reached it, took one of its corners again, fell to an edge ten times as far and stopped there, and the capsule was found clear.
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

TEST("GJK finds shapes of a few centimeters apart a centimeter and a half off, and overlapping a millimeter in") {
    const auto overlap = [](const SupportShape& a, const SupportShape& b) {
        glm::vec3 onA(0.0f);
        glm::vec3 onB(0.0f);
        return !gjkNearest(a, b, onA, onB);
    };
    // A 4 cm box beside a 10 cm triangle's edge z = -0.05, a face in line with it: 1.5 cm up, then 1 mm down and in.
    const glm::vec3 triangle[3] = {{-0.05f, 0, -0.05f}, {-0.05f, 0, 0.05f}, {0.05f, 0, -0.05f}};
    const SupportShape face     = supportOfPoints(triangle, 3);
    CHECK(!overlap(face, supportOf(boxShape(glm::vec3(-0.02f, 0.035f, -0.07f), glm::vec3(0.02f)))));
    CHECK(overlap(face, supportOf(boxShape(glm::vec3(-0.02f, 0.019f, -0.069f), glm::vec3(0.02f)))));

    // A 4 cm ball off a 4 cm box's edge, square to it: 1.5 cm off, then 1 mm in.
    const SupportShape box  = supportOf(boxShape(glm::vec3(0.0f), glm::vec3(0.02f)));
    const glm::vec3    edge = glm::vec3(0.0f, -0.02f, 0.02f);
    const glm::vec3    out  = glm::normalize(glm::vec3(0.0f, -1.0f, 1.0f));
    const SupportShape off  = supportOf(capsuleShape(edge + out * 0.035f, 0.02f, 0.0f));
    CHECK(!overlap(box, off));
    CHECK(!overlap(off, box));
    CHECK(overlap(box, supportOf(capsuleShape(edge + out * 0.019f, 0.02f, 0.0f))));
}

TEST("two balls or two capsules under a millimeter across meet along the line between them, and a ball at a box's edge out of the edge") {
    // However such shapes touch, their closest points are under a millimeter apart: the direction between them still parts them.
    Contact out[MAX_CONTACTS_PER_MANIFOLD];
    const float r = 0.0004f;
    const CapsuleShape left  = capsuleShape(glm::vec3(0.0f), r, 0.0f);
    const CapsuleShape right = capsuleShape(glm::vec3(1.9f * r, 0.0f, 0.0f), r, 0.0f);
    REQUIRE(contactCapsuleCapsule(left, right, out) == 1);
    CHECK_NEAR(out[0].normal, glm::vec3(1, 0, 0), 1e-4f);
    CHECK_NEAR(out[0].penetration, 0.1f * r, 1e-7f);

    // Lying along Z, side by side.
    const glm::quat lying  = glm::angleAxis(glm::radians(90.0f), glm::vec3(1, 0, 0));
    const CapsuleShape one = capsuleShape(glm::vec3(0.0f), r, 4.0f * r, lying);
    const CapsuleShape two = capsuleShape(glm::vec3(1.9f * r, 0.0f, 0.0f), r, 4.0f * r, lying);
    REQUIRE(contactCapsuleCapsule(one, two, out) >= 1);
    CHECK_NEAR(out[0].normal, glm::vec3(1, 0, 0), 1e-4f);

    // Over a box's edge, sunk a tenth of its radius along the diagonal.
    const glm::vec3 diagonal = glm::normalize(glm::vec3(1, 1, 0));
    const CapsuleShape ball  = capsuleShape(glm::vec3(1, 1, 0) + diagonal * (0.9f * r), r, 0.0f);
    REQUIRE(contactCapsuleBox(ball, boxShape(glm::vec3(0.0f), glm::vec3(1.0f)), out) >= 1);
    CHECK_NEAR(out[0].normal, -diagonal, 1e-3f);
    CHECK_NEAR(out[0].penetration, 0.1f * r, 1e-6f);
}

TEST("a step collides exactly the pairs that touch, each once, the lower id first") {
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

    // Every pair, tried by hand on the shapes where the step found them.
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

TEST("a pair collides by its layers both ways, a trigger never against a static body, whichever sorts first, and jointed bodies only when told") {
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

TEST("a pair that held still keeps what it found, as colliding it again would, and a moved one is collided again") {
    World kept;
    kept.floor();
    const uint32_t box = kept.box(glm::vec3(0.3f, 0.495f, -0.2f));
    kept[box].rotation = glm::angleAxis(0.3f, glm::vec3(0.0f, 1.0f, 0.0f));
    kept[box].sleeping = true;
    kept.step(5);
    REQUIRE(kept[box].sleeping);

    const auto sameGeometry = [](const ContactManifold& a, const ContactManifold& b) {
        if (a.count != b.count) return false;
        for (int i = 0; i < a.count; ++i) {
            if (a.contacts[i].point != b.contacts[i].point || a.contacts[i].normal != b.contacts[i].normal
                || a.contacts[i].penetration != b.contacts[i].penetration) {
                return false;
            }
        }
        return true;
    };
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

    // The floor moved by its caller: the pair is collided where it is now.
    kept[0].position.y -= 0.002f;
    fresh = freshFrom();
    kept.step();
    REQUIRE(kept.stepper.manifolds().size() == 1u);
    CHECK(sameGeometry(kept.stepper.manifolds()[0], fresh->stepper.manifolds()[0]));
    CHECK(kept.stepper.manifolds()[0].contacts[0].penetration < 0.004f);
}

TEST("a mesh built again where the old one was, under a body asleep on it, is collided again: the body wakes and falls") {
    for (const bool hole : {false, true}) {
        World world;
        world.meshFloor(0.0f, 10.0f, 8);
        const uint32_t box = world.box(glm::vec3(0.0f, 0.495f, 0.0f));
        world[box].sleeping = true;
        world.step(5);
        REQUIRE(world[box].sleeping);

        // The same object, which the floor's part still names, built again under the box with a pit a meter deep, its bound still meeting the box's, or with a hole, its bound as it was.
        const TriangleMesh* const at = &world.meshes.back();
        world.meshes.back() = hole ? holed(world.meshes.back()) : pitted(world.meshes.back());
        REQUIRE(&world.meshes.back() == at);

        world.step(30);
        CHECK(!world[box].sleeping);
        CHECK(world[box].position.y < 0.0f);
    }
}

TEST("a body asleep on a floor whose mesh its caller moves, which it turns in place, or which it makes a trigger, is collided again: it wakes and falls") {
    // A pit under it, by the floor's mesh moved within its body: two posts far off keep the body's bound, and so its center, where they were.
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

    // A mesh floor turned in place, 30 degrees down under the body: only its rotation differs.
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

    // A kinematic floor, which a trigger senses, as it does no static one.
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

TEST("every mesh is built under a serial no other has had, and one emptied by a move has none") {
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

TEST("a touch is said once a pair on a live step, the lower id first, with its first contact and how fast they closed, none when parting") {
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

    // A replayed step says none; a trigger's touch is said, and makes nothing to solve.
    world.params.replaying = true;
    world.step();
    CHECK(world.stepper.touching().empty());
    CHECK(world.stepper.manifolds().size() == 1u);

    World          sensing;
    const uint32_t trigger = sensing.box(glm::vec3(0.0f));
    const uint32_t visitor = sensing.box(glm::vec3(0.5f, 0.0f, 0.0f));

    sensing.params.gravity   = glm::vec3(0.0f);
    sensing[trigger].trigger = true;
    sensing.step();
    CHECK(touches(sensing, trigger, visitor));
    CHECK(sensing.stepper.manifolds().empty());
    CHECK(sensing[visitor].position == glm::vec3(0.5f, 0.0f, 0.0f));

    // Still in the floor but rising out of it: they closed at none.
    World          parting;
    const uint32_t rising = parting.box(glm::vec3(0.0f, 0.49f, 0.0f));
    parting.floor();
    parting.params.gravity         = glm::vec3(0.0f);
    parting[rising].linearVelocity = glm::vec3(0.0f, 3.0f, 0.0f);
    parting.step();
    REQUIRE(parting.stepper.touching().size() == 1u);
    CHECK(parting.stepper.touching()[0].speed == 0.0f);
}

TEST("a body rests on a height grid where it rests on the mesh of its triangles, and on either of a body's two meshes") {
    const HeightGrid grid(hills(41, 0.5f), 41, 0.5f);
    glm::vec3 rested[2];
    for (const bool asGrid : {true, false}) {
        World world;
        world.meshes.push_back(meshOf(grid));
        Body ground;
        ground.motion   = Motion::Static;
        ground.position = glm::vec3(0.0f, -1.0f, 0.0f);
        Part part;
        if (asGrid) {
            part.shape = Shape::HeightGrid;
            part.grid  = &grid;
        } else {
            part.shape = Shape::Triangles;
            part.mesh  = &world.meshes.back();
        }
        world.add(ground, {part});
        const uint32_t box = world.box(glm::vec3(1.3f, 0.5f, -2.1f), glm::vec3(0.2f));
        world.step(240);
        CHECK(world[box].sleeping);
        rested[asGrid ? 0 : 1] = world[box].position;
    }
    // The order the triangles come in moves where a box sliding down a slope stops, by millimeters.
    CHECK_NEAR(rested[0], rested[1], 0.02f);

    // One body of two meshes, a floor under each box.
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
