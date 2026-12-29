// A part that moves further in a step than its core's radius is held where its core first meets a surface that would otherwise let its skeleton through (docs/how-it-works.md, "Fast bodies").

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <functional>
#include <iterator>
#include <random>
#include <utility>
#include <vector>

#include <glm/gtc/constants.hpp>

#include "vkm_physics/detail/fast_bodies.h"
#include "vkm_physics/geometry/rotation.h"
#include "vkm_physics/tolerance.h"

#include "vkm_test/check.h"
#include "world.h"

using namespace Vkm::Physics;
using namespace Vkm::PhysicsTest;

namespace {

uint32_t bullet(World& world, const glm::vec3& from, const glm::vec3& velocity, float radius = 0.05f) {
    const uint32_t ball = world.capsule(from, radius, 0.0f);
    world[ball].linearVelocity     = velocity;
    world[ball].linearDamping      = 0.0f;
    world.params.gravity           = glm::vec3(0.0f);
    return ball;
}

uint32_t slab(World& world, float top) { return world.floor(top, glm::vec3(5.0f, 0.01f, 5.0f)); }

uint32_t triangles(World& world, std::vector<glm::vec3> points) {
    world.meshes.emplace_back(std::move(points));
    Body body;
    body.motion = Motion::Static;
    Part part;
    part.shape = Shape::Triangles;
    part.mesh  = &world.meshes.back();
    return world.add(body, {part});
}

void quad(
    std::vector<glm::vec3>& points,
    const glm::vec3& a,
    const glm::vec3& b,
    const glm::vec3& c,
    const glm::vec3& d
) {
    for (const glm::vec3& p : {a, b, c, a, c, d}) points.push_back(p);
}

void fixedBox(World& world, const glm::vec3& at, const glm::vec3& half, uint32_t id = 0) {
    Body box;
    box.id       = id;
    box.motion   = Motion::Static;
    box.position = at;
    world.add(box, {boxPart(half)});
}

void post(World& world) {
    Body body;
    body.motion = Motion::Static;
    world.add(body, {capsulePart(0.1f, 1.0f)});
}

// A triangle of 4 cm that a ball along X reaches in its middle, from behind and almost edge on.
const std::vector<glm::vec3> SLIVER = {{0.4803f, -0.0035f, -0.02f}, {0.5197f, 0.0035f, -0.02f}, {0.5f, 0.0f, 0.02f}};

} // namespace

TEST("a small fast body does not pass through what is in its way, and bounces off it") {
    struct Row {
        const char*                 name;
        std::function<void(World&)> build;
        std::vector<Part>           own;
        glm::vec3                   from;
        glm::vec3                   velocity;
        glm::vec3                   held;    ///< Where its core, three quarters its size, first touches.
        glm::vec3                   normal;  ///< Of the surface there.
    };
    const auto meshFloor = [](World& world) { world.meshFloor(0.0f, 10.0f, 4); };
    const auto thinFloor = [](World& world) { slab(world, 0.0f); };
    const auto riser = [](World& world) {
        std::vector<glm::vec3> points;
        quad(points, {0.5f, 0.0f, -10.0f}, {0.5f, 0.0f, 10.0f}, {0.5f, 0.2f, 10.0f}, {0.5f, 0.2f, -10.0f});
        triangles(world, points);
    };
    const auto corner = [](uint32_t floorId, uint32_t wallId) {
        return [=](World& world) {
            fixedBox(world, glm::vec3(0.0f, -0.5f, 0.0f), glm::vec3(5.0f, 0.5f, 5.0f), floorId);
            fixedBox(world, glm::vec3(0.5f, 0.5f, 0.0f), glm::vec3(0.5f, 0.5f, 5.0f), wallId);
        };
    };
    const auto wallAndSliver = [](bool wallFirst) {
        return [=](World& world) {
            std::vector<glm::vec3> points;
            if (!wallFirst) points = SLIVER;
            quad(points, {0.4f, -1.0f, -1.0f}, {0.4f, -1.0f, 1.0f}, {0.4f, 1.0f, 1.0f}, {0.4f, 1.0f, -1.0f});
            if (wallFirst) points.insert(points.end(), SLIVER.begin(), SLIVER.end());
            triangles(world, points);
        };
    };

    const Part ball = capsulePart(0.05f, 0.0f);
    const Part box  = boxPart(glm::vec3(0.05f));
    const std::vector<Part> bell = {capsulePart(0.05f, 0.0f, glm::vec3(-0.5f, -0.2f, 0.0f)), capsulePart(0.05f, 0.0f, glm::vec3(0.5f, 0.0f, 0.0f))};
    const glm::vec3 up(0.0f, 1.0f, 0.0f);
    const glm::vec3 back(-1.0f, 0.0f, 0.0f);
    std::vector<Row> rows = {
        {"a floor of triangles",             meshFloor,            {ball}, {0.3f, 1.0f, 0.2f},   {4.0f, -300.0f, 0.0f},   {0.3128f, 0.0375f, 0.2f},  up},
        {"a thin floor",                     thinFloor,            {ball}, {0.3f, 1.0f, 0.2f},   {4.0f, -300.0f, 0.0f},   {0.3128f, 0.0375f, 0.2f},  up},
        {"a ball on a seam of triangles",    meshFloor,            {ball}, {0.3f, 0.055f, 0.0f}, {0.0f, -3.375f, 0.0f},   {0.3f, 0.0375f, 0.0f},     up},
        {"a box on a seam of triangles",     meshFloor,            {box},  {0.3f, 0.055f, 0.0f}, {0.0f, -3.375f, 0.0f},   {0.3f, 0.0375f, 0.0f},     up},
        {"the first of two parts",           thinFloor,            bell,   {0.0f, 1.0f, 0.0f},   {0.0f, -300.0f, 0.0f},   {0.0f, 0.2375f, 0.0f},     up},
        {"a post",                           post,                 {ball}, {-1.0f, 0.0f, 0.0f},  {120.0f, 0.0f, 0.0f},    {-0.1375f, 0.0f, 0.0f},    back},
        {"a post that the core grazes",      post,                 {ball}, {-1.0f, 0.0f, 0.12f}, {120.0f, 0.0f, 0.0f},    {-0.0671f, 0.0f, 0.12f},   {-0.488f, 0.0f, 0.873f}},
        {"a floor and a wall at once",       corner(1, 2),         {ball}, {-2.05f, 2.05f, 0.0f}, {200.0f, -200.0f, 0.0f}, {-0.0375f, 0.0375f, 0.0f}, {-1.0f, 1.0f, 0.0f}},
        {"a wall and a floor at once",       corner(2, 1),         {ball}, {-2.05f, 2.05f, 0.0f}, {200.0f, -200.0f, 0.0f}, {-0.0375f, 0.0375f, 0.0f}, {-1.0f, 1.0f, 0.0f}},
        {"a wall, then a triangle behind it", wallAndSliver(true),  {ball}, {0.0f, 0.0f, 0.0f},   {60.0f, 0.0f, 0.0f},     {0.3625f, 0.0f, 0.0f},     back},
        {"a triangle, then a wall before it", wallAndSliver(false), {ball}, {0.0f, 0.0f, 0.0f},   {60.0f, 0.0f, 0.0f},     {0.3625f, 0.0f, 0.0f},     back},
    };
    for (const float radius : {MIN_SIZE, 0.02f, 0.04f}) {
        for (const float y : {0.05f, 0.1f, 0.15f}) {
            for (const float z : {-3.7f, 0.3f, 6.1f}) {
                rows.push_back({"a long thin triangle", riser, {capsulePart(radius, 0.0f)}, {0.0f, y, z}, {100.0f, 0.0f, 0.0f}, {0.5f - 0.75f * radius, y, z}, back});
            }
        }
    }
    for (const Row& row : rows) {
        std::printf("  %s\n", row.name);
        World world;
        world.params.gravity = glm::vec3(0.0f);
        row.build(world);
        Body thrown;
        thrown.position       = row.from;
        thrown.linearVelocity = row.velocity;
        thrown.linearDamping  = 0.0f;
        thrown.friction       = 0.0f;
        thrown.freezeRotation = true;
        const uint32_t body = world.add(thrown, row.own);
        world.step();
        CHECK_NEAR(world[body].position, row.held, 1e-3f);
        CHECK(world[body].linearVelocity == row.velocity);
        world.step(10);
        CHECK(glm::dot(world[body].position - row.held, row.normal) > 0.0f);
        CHECK(glm::dot(world[body].linearVelocity, row.normal) > 0.0f);
    }
}

TEST("a fast body stopped partway through a step is pulled only for the part of the move it made") {
    // From heights at which one step carries the ball's center past the floor. The hold stops it partway through the step. With the speed of the whole step's pull, it would gain up to its weight times the way it falls in a step; held right, it loses at most its weight times g dt^2.
    const float dt     = 1.0f / 64.0f;
    const float pulled = 9.81f * dt;
    for (const bool mesh : {true, false}) {
        for (int k = 0; k < 8; ++k) {
            World world;
            world.params.dt = dt;
            if (mesh) world.meshFloor(0.0f, 10.0f, 4);
            else slab(world, 0.0f);
            const float high    = 0.06f + 0.012f * static_cast<float>(k);
            const uint32_t ball = world.capsule(glm::vec3(0.3f, high, 0.2f), 0.05f, 0.0f);
            world[ball].linearVelocity = glm::vec3(0.0f, -10.0f, 0.0f);
            world[ball].linearDamping  = 0.0f;
            const double before = energyOf(world, ball);
            world.step();
            CHECK_NEAR(world[ball].position.y, 0.0375f, 1e-3f);
            // The share of the step's fall that it made.
            const float share = (high - world[ball].position.y) / (10.0f * dt + 0.5f * pulled * dt);
            CHECK_NEAR(world[ball].linearVelocity.y, -10.0f - pulled * share, 0.05f * pulled);
            CHECK(energyOf(world, ball) <= before + 1e-6 * before);
            CHECK(energyOf(world, ball) >= before - static_cast<double>(world[ball].mass) * pulled * pulled);
        }
    }
    // Up into a box above it. Gravity slowed the ball, and the hold leaves it only the slowing of the share of the move it made.
    for (int k = 0; k < 8; ++k) {
        World world;
        world.params.dt = dt;
        slab(world, 0.02f);
        const float low     = 0.06f + 0.012f * static_cast<float>(k);
        const uint32_t ball = world.capsule(glm::vec3(0.3f, -low, 0.2f), 0.05f, 0.0f);
        world[ball].linearVelocity = glm::vec3(0.0f, 10.0f, 0.0f);
        world[ball].linearDamping  = 0.0f;
        world.step();
        CHECK_NEAR(world[ball].position.y, -0.0375f, 1e-3f);
        const float share = (world[ball].position.y + low) / (10.0f * dt - 0.5f * pulled * dt);
        CHECK_NEAR(world[ball].linearVelocity.y, 10.0f - pulled * share, 0.05f * pulled);
    }
    // A ball resting on a floor is sent into a wall one step's travel away. The floor held it against gravity, so there is no pull to take back, and it leaves the wall without rising off the floor.
    {
        World world;
        world.params.dt = 1.0f / 60.0f;
        world.floor();
        const uint32_t wall = world.floor(0.0f, glm::vec3(MIN_SIZE, 1.0f, 2.0f));
        const uint32_t ball = world.capsule(glm::vec3(0.0f, 0.05f, 0.0f), 0.05f, 0.0f);
        world[wall].position      = glm::vec3(0.5f + MIN_SIZE, 0.5f, 0.0f);
        world[ball].friction      = 0.0f;
        world[ball].linearDamping = 0.0f;
        world.step(30);
        world[ball].linearVelocity = glm::vec3(40.0f, 0.0f, 0.0f);
        world.step();
        CHECK(world[ball].position.x < 0.5f);
        CHECK(world[ball].linearVelocity.y < 0.01f * 9.81f * world.params.dt);
    }
    // A kinematic slab pushes a ball down onto a box. That push is not gravity, so only the pull of the part of the move it did not make is taken back.
    const auto pressed = [&](bool floor) {
        World world;
        world.params.dt = dt;
        if (floor) slab(world, 0.0f);
        const uint32_t ball = world.capsule(glm::vec3(0.3f, 0.3f, 0.2f), 0.05f, 0.0f);
        world[ball].restitution   = 0.0f;
        world[ball].linearDamping = 0.0f;
        // The slab lies on top of the ball and is handed in where the step's move ends.
        Body press;
        press.motion         = Motion::Kinematic;
        press.restitution    = 0.0f;
        press.position       = glm::vec3(0.3f, 0.36f - 1e-4f, 0.2f) + glm::vec3(0.0f, -30.0f * dt, 0.0f);
        press.linearVelocity = glm::vec3(0.0f, -30.0f, 0.0f);
        world.add(press, {boxPart(glm::vec3(0.2f, 0.01f, 0.2f))});
        world.step();
        return world[ball];
    };
    const Body free = pressed(false);
    const Body held = pressed(true);
    CHECK_NEAR(held.position.y, 0.0375f, 1e-3f);
    const float share = (0.3f - held.position.y) / (0.3f - free.position.y);
    CHECK_NEAR(held.linearVelocity.y, free.linearVelocity.y + (1.0f - share) * pulled, 0.05f * pulled);
}

TEST("a turning rod that lands on one end and is held keeps no more energy than it brought, nor other speed along the floor") {
    // Its end bounces off a floor without friction while its middle falls on, so the step's change of velocity hides the pull, and the hold puts it back up. Unpaid, that rise kept up to 1.8 % more energy than 11 of these seeds brought.
    for (uint32_t seed = 0; seed < 256; ++seed) {
        std::mt19937 random(seed * 977u + 3u);
        const auto between = [&](float a, float b) { return a + (b - a) * (static_cast<float>(random()) / 4294967296.0f); };
        World world;
        world.params.dt = seed % 2 == 1 ? 1.0f / 128.0f : 1.0f / 60.0f;
        Body ground;
        ground.motion      = Motion::Static;
        ground.friction    = 0.0f;
        ground.restitution = 1.0f;
        world.add(ground, {boxPart(glm::vec3(20.0f, 1.0f, 20.0f), glm::vec3(0.0f, -1.0f, 0.0f))});
        const glm::vec3 half(0.05f, 0.05f, 0.5f);
        Body rod;
        rod.friction       = 0.0f;
        rod.restitution    = 1.0f;
        rod.canSleep       = false;
        rod.linearDamping  = 0.0f;
        rod.angularDamping = 0.0f;
        const float heading = between(0.0f, glm::two_pi<float>());
        const float tilt    = between(-1.5f, 1.5f);
        const float yaw     = between(0.0f, glm::two_pi<float>());
        rod.rotation = glm::angleAxis(tilt, glm::vec3(std::cos(heading), 0.0f, std::sin(heading))) * glm::angleAxis(yaw, glm::vec3(0.0f, 1.0f, 0.0f));
        float low = 0.0f;
        for (int c = 0; c < 8; ++c) low = std::min(low, (rod.rotation * glm::vec3(c & 1 ? half.x : -half.x, c & 2 ? half.y : -half.y, c & 4 ? half.z : -half.z)).y);
        rod.position = glm::vec3(0.0f, 0.005f - low, 0.0f);
        const float vx = between(-4.0f, 4.0f);
        const float vy = between(-6.0f, -1.0f);
        const float vz = between(-4.0f, 4.0f);
        rod.linearVelocity = glm::vec3(vx, vy, vz);
        const float wx = between(-8.0f, 8.0f);
        const float wy = between(-8.0f, 8.0f);
        const float wz = between(-8.0f, 8.0f);
        rod.angularVelocity = glm::vec3(wx, wy, wz);
        const uint32_t k = world.add(rod, {boxPart(half)});
        const double before = energyOf(world, k);
        double most = before;
        for (int i = 0; i < static_cast<int>(0.5f / world.params.dt); ++i) {
            world.step();
            most = std::max(most, energyOf(world, k));
            CHECK(world[k].linearVelocity.x == vx);
            CHECK(world[k].linearVelocity.z == vz);
        }
        CHECK(most <= before * (1.0 + 1e-5));
    }
}

TEST("a ball or a box as small as a step takes rests on a floor and keeps touching it") {
    // It may rest no deeper than the pull over the square of the contact spring's angular frequency, at 30 Hz.
    for (const float pull : {9.81f, MAX_ACCELERATION}) {
        for (const float size : {2.0f * MIN_SIZE, 3.0f * MIN_SIZE, 0.1f, 1.0f}) {
            for (const bool mesh : {true, false}) {
                for (const bool ball : {true, false}) {
                    World world;
                    world.params.gravity = glm::vec3(0.0f, -pull, 0.0f);
                    const uint32_t ground = mesh ? world.meshFloor() : world.floor();
                    const float half = size * 0.5f;
                    const glm::vec3 at(0.3f, half, 0.2f);
                    const glm::vec3 halves(half);
                    const uint32_t body = ball ? world.capsule(at, half, 0.0f) : world.box(at, halves);
                    world[body].canSleep = false;
                    int touched = 0;
                    for (int i = 0; i < 60; ++i) {
                        world.step();
                        if (touches(world, body, ground)) ++touched;
                    }
                    CHECK(touched >= 59);
                    CHECK(manifoldOf(world, body, ground) != nullptr);
                    const float sink = pull / (4.0f * 9.8696044f * 30.0f * 30.0f);
                    CHECK(world[body].position.y < half);
                    CHECK(world[body].position.y > half - sink * 1.01f);
                }
            }
        }
    }
}

TEST("a fast body is not stopped by what it slides along, leaves or passes beside") {
    struct Row {
        const char*                 name;
        std::function<void(World&)> build;
        glm::vec3                   from;
        glm::vec3                   velocity;
    };
    const auto meshFloor = [](World& world) { world.meshFloor(0.0f, 40.0f, 4); };
    const auto sliver    = [](World& world) { triangles(world, SLIVER); };
    const Row rows[] = {
        {"along a floor",                    meshFloor, {-15.0f, 0.05f, 0.0f}, {120.0f, 0.0f, 0.0f}},
        {"up from a floor",                  meshFloor, {5.0f, 0.04f, 5.0f},   {0.0f, 200.0f, 0.0f}},
        {"through a mesh floor, from below", meshFloor, {0.3f, -0.2f, 0.2f},   {0.0f, 20.0f, 0.0f}},
        {"across a small triangle's plane",  sliver,    {0.0f, 0.0f, 0.0f},    {60.0f, 0.0f, 0.0f}},
        {"beside a post, by 6 cm",           post,      {-1.0f, 0.0f, 0.2f},   {120.0f, 0.0f, 0.0f}},
    };
    for (const Row& row : rows) {
        std::printf("  %s\n", row.name);
        World world;
        row.build(world);
        const uint32_t ball = bullet(world, row.from, row.velocity);
        world.step();
        CHECK_NEAR(world[ball].position, row.from + row.velocity * world.params.dt, 1e-3f);
        CHECK_NEAR(world[ball].linearVelocity, row.velocity, 1e-3f);
    }
}

TEST("a fast ball on a floor is not stopped at a seam, a bend or a very low step") {
    const glm::vec3 side(0.0f, 0.0f, 5.0f);
    const glm::vec3 flat(10.0f, 0.0f, 0.0f);
    const float down = 10.0f * std::tan(glm::radians(15.0f));
    const float up   = 10.0f * std::tan(glm::radians(20.0f));
    // Two quads that meet at x = 0, where the second may lie higher behind a riser.
    const auto folded = [&](World& world, const glm::vec3& first, const glm::vec3& last, float riser) {
        const glm::vec3 lift(0.0f, riser, 0.0f);
        std::vector<glm::vec3> points;
        quad(points, first - side, first + side, side, -side);
        if (riser > 0.0f) quad(points, -side, side, lift + side, lift - side);
        quad(points, lift - side, lift + side, last + lift + side, last + lift - side);
        triangles(world, points);
    };
    struct Row {
        const char*                        name;
        std::function<void(World&, float)> build;   ///< Takes the ball's radius.
        glm::vec3                          along;   ///< The way the floor runs up to x = 0.
        std::vector<float>                 before;  ///< How far before x = 0 the ball lies, meters.
        float                              least;   ///< The share of its way that it goes at least.
    };
    const Row rows[] = {
        {"two triangles", [](World& world, float) { world.meshFloor(0.0f, 20.0f, 20); }, flat, {0.02f, 0.01f, 0.005f, 0.001f}, 0.9f},
        // Two boxes have a real edge between them, on which a fast body can bump.
        {"two boxes", [](World& world, float) { for (const float x : {-5.0f, 5.0f}) fixedBox(world, glm::vec3(x, -0.5f, 0.0f), glm::vec3(5.0f, 0.5f, 5.0f)); }, flat, {0.02f, 0.01f, 0.005f, 0.001f}, 0.5f},
        {"a floor that bends down", [&](World& world, float) { folded(world, -flat, glm::vec3(10.0f, -down, 0.0f), 0.0f); }, flat, {0.3f}, 0.9f},
        {"a ramp up to a floor", [&](World& world, float) { folded(world, glm::vec3(-10.0f, -up, 0.0f), flat, 0.0f); }, glm::vec3(10.0f, up, 0.0f), {0.3f}, 0.9f},
        // Lower than the quarter of the ball's radius that its core leaves out.
        {"a low step", [&](World& world, float radius) { folded(world, -flat, flat, radius / 8.0f); }, flat, {0.3f}, 0.9f},
    };
    for (const Row& row : rows) {
        std::printf("  %s\n", row.name);
        const glm::vec3 along = glm::normalize(row.along);
        const glm::vec3 normal(-along.y, along.x, 0.0f);
        for (const float radius : {MIN_SIZE, 0.02f, 0.05f}) {
            for (const float before : row.before) {
                for (const float speed : {30.0f, 60.0f, 100.0f}) {
                    World world;
                    row.build(world, radius);
                    const uint32_t ball = world.capsule(glm::vec3(0.0f, 0.0f, 0.5f) - along * before + normal * radius, radius, 0.0f);
                    world[ball].canSleep = false;
                    // The ball settles first, so it rests slightly inside the floor. On the ramp there is no gravity, so it stays where it is put.
                    if (along.y > 0.0f) world.params.gravity = glm::vec3(0.0f);
                    world.step(60);
                    const glm::vec3 from = world[ball].position;
                    world[ball].linearVelocity = along * speed;
                    world.step();
                    CHECK(glm::dot(world[ball].position - from, along) > row.least * speed * world.params.dt);
                }
            }
        }
    }
}

TEST("a fast body is stopped only by what it collides with and cannot push") {
    World world;
    const auto lane = [&](float z, Motion motion) {
        Body plate;
        plate.motion       = motion;
        plate.position     = glm::vec3(0.0f, 0.0f, z);
        plate.gravityScale = 0.0f;
        return world.add(plate, {boxPart(glm::vec3(1.0f, 0.01f, 1.0f))});
    };
    const uint32_t fixedPlate   = lane(0.0f, Motion::Static);
    const uint32_t drivenPlate  = lane(3.0f, Motion::Kinematic);
    const uint32_t triggerPlate = lane(6.0f, Motion::Static);
    const uint32_t otherLayer   = lane(9.0f, Motion::Static);
    const uint32_t loosePlate   = lane(12.0f, Motion::Dynamic);
    const uint32_t anotherEnds  = lane(15.0f, Motion::Dynamic);
    const uint32_t sensedPlate  = lane(18.0f, Motion::Kinematic);

    world[triggerPlate].trigger    = true;
    world[otherLayer].layer        = 2;
    world[otherLayer].collidesWith = 2;
    world[anotherEnds].simulated   = false;

    std::vector<uint32_t> balls;
    for (const float z : {0.0f, 3.0f, 6.0f, 9.0f, 12.0f, 15.0f, 18.0f}) {
        balls.push_back(bullet(world, glm::vec3(0.0f, 1.0f, z), glm::vec3(0.0f, -300.0f, 0.0f)));
    }
    world[balls[6]].trigger = true;
    world.step();
    CHECK(world[balls[0]].position.y > 0.0f);
    CHECK(world[balls[1]].position.y > 0.0f);
    CHECK(world[balls[2]].position.y < -1.0f);
    CHECK(world[balls[3]].position.y < -1.0f);
    CHECK(world[balls[4]].position.y < -1.0f);
    CHECK(world[balls[5]].position.y > 0.0f);
    CHECK(world[balls[6]].position.y < -1.0f);
    (void)fixedPlate;
    (void)drivenPlate;
    (void)loosePlate;
    (void)sensedPlate;
}

TEST("a step names a loose body that a fast one crosses once, where and as fast as the two met, and pushes neither") {
    // The crate turns about the way its front looks, so its front stays in one plane. The shot is a capsule that flies askew, spins about its own axis and strikes close to the front's edge.
    const glm::quat leaning = glm::angleAxis(-0.5f, glm::vec3(0.0f, 0.0f, 1.0f));
    const glm::quat askew   = glm::angleAxis(-glm::half_pi<float>(), glm::normalize(glm::vec3(-0.5f, 0.0f, 1.0f)));
    const glm::vec3 front   = leaning * glm::vec3(-1.0f, 0.0f, 0.0f);
    const glm::vec3 along   = askew * glm::vec3(0.0f, 1.0f, 0.0f);
    const glm::vec3 tip(0.0f, 0.1f, 0.46f);
    const glm::vec3 velocity(300.0f, 0.0f, 0.0f);
    for (const uint32_t crateId : {1u, 3u}) {
        World world;
        Body crate;
        crate.id              = crateId;
        crate.position        = glm::vec3(2.0f, 0.0f, 0.0f);
        crate.rotation        = leaning;
        crate.linearVelocity  = glm::vec3(-10.0f, 3.0f, 0.0f);
        crate.angularVelocity = front * 10.0f;
        crate.linearDamping   = 0.0f;

        const uint32_t box  = world.add(crate, {boxPart(glm::vec3(0.5f))});
        const uint32_t shot = bullet(world, tip - along * 0.1f, velocity);

        world.parts.back().halfHeight = 0.1f;
        world[shot].rotation          = askew;
        world[shot].angularVelocity   = along * 200.0f;
        world.step();

        const float closing = glm::dot(crate.linearVelocity - velocity, front);
        const float met     = (glm::dot(tip - crate.position, front) - 0.5f - 0.05f) / closing;
        REQUIRE(world.stepper.touching().size() == 1);
        const Touch& touch = world.stepper.touching()[0];
        CHECK(glm::length(touch.point - (tip + velocity * met - front * 0.05f)) < 0.01f);
        CHECK(glm::length(touch.normal - (touch.b == shot ? front : -front)) < 1e-3f);
        CHECK_NEAR(touch.speed, closing, 0.1f);
        CHECK(world[shot].linearVelocity == velocity);
        CHECK(world[box].linearVelocity == crate.linearVelocity);
        world.step();
        CHECK(world.stepper.touching().empty());
    }
}

TEST("a trigger senses a body that crosses it once, however fast, where the body enters it") {
    struct Row {
        const char* name;
        float       front;           ///< Which way along X the front of its triangles looks, or 0 for a box.
        int         cells  = 4;      ///< Of its triangles, along each side of 4 m.
        float       radius = 0.05f;  ///< The body's, meters.
    };
    for (const Row& row : {
        Row{"a box", 0.0f},
        Row{"triangles, from the front", -1.0f},
        Row{"triangles, from behind", 1.0f},
        Row{"small triangles, and a wide body", -1.0f, 40, 0.4f},
    }) {
        std::printf("  %s\n", row.name);
        const float clear = row.radius + 0.06f;
        for (const float speed : {5.0f, 30.0f, 90.0f, 300.0f}) {
            int unseen = 0;
            int again  = 0;
            int offIt  = 0;
            for (int start = 0; start < 50; ++start) {
                World world;
                if (row.front == 0.0f) fixedBox(world, glm::vec3(0.0f), glm::vec3(0.05f, 1.0f, 1.0f));
                else world.meshFloor(0.0f, 4.0f, row.cells);
                const uint32_t trigger = 0;
                world[trigger].trigger  = true;
                world[trigger].rotation = glm::angleAxis(-row.front * glm::half_pi<float>(), glm::vec3(0.0f, 0.0f, 1.0f));
                const float step = speed * world.params.dt;
                const uint32_t ball = bullet(world, glm::vec3(-1.0f - step * start / 50.0f, 0.2f, 0.3f), glm::vec3(speed, 0.0f, 0.0f), row.radius);

                int  times = 0;
                bool was   = false;
                while (world[ball].position.x < 1.0f) {
                    const float from = world[ball].position.x;
                    world.step();
                    const bool now = touches(world, trigger, ball);
                    times += now && !was;
                    was = now;
                    if (now && from < -clear && world[ball].position.x > clear) {
                        const Touch& touch = world.stepper.touching()[0];
                        offIt += std::fabs(touch.point.x) > 0.051f || std::fabs(touch.point.y - 0.2f) > 0.01f;
                        offIt += touch.a != trigger || std::fabs(touch.speed - speed) > 0.01f * speed || touch.normal.x > -0.99f;
                    }
                }
                unseen += times == 0;
                again  += times > 1;
            }
            CHECK(unseen == 0);
            CHECK(again == 0);
            CHECK(offIt == 0);
        }
    }
}

TEST("a trigger that its caller moves senses each body that it passes once, however fast, and so does one that its caller moves past a trigger") {
    for (const float speed : {5.0f, 30.0f, 90.0f, 300.0f}) {
        int once = 0;
        for (int start = 0; start < 50; ++start) {
            World world;
            const float step = speed * world.params.dt;
            const glm::vec3 velocity(speed, 0.0f, 0.0f);
            const auto driven = [&](float z, bool trigger) {
                Body moved;
                moved.motion         = Motion::Kinematic;
                moved.trigger        = trigger;
                moved.linearVelocity = velocity;
                moved.position       = glm::vec3(-1.0f - step * start / 50.0f, 0.0f, z);
                return world.add(moved, {boxPart(glm::vec3(0.05f, 1.0f, 1.0f))});
            };
            const uint32_t blade = driven(0.0f, true);
            const uint32_t cart  = driven(10.0f, false);
            const uint32_t ball  = bullet(world, glm::vec3(0.0f, 0.2f, 0.0f), glm::vec3(0.0f));
            const uint32_t slept = bullet(world, glm::vec3(0.0f, 0.05f - 1e-4f, 0.0f), glm::vec3(0.0f));
            const uint32_t other = bullet(world, glm::vec3(0.0f, 0.5f, 0.0f), glm::vec3(0.0f));
            world.floor(0.0f, glm::vec3(0.5f, 0.01f, 0.5f));
            world[slept].sleeping  = true;
            world[other].simulated = false;
            Body gate;
            gate.motion   = Motion::Static;
            gate.trigger  = true;
            gate.position = glm::vec3(0.0f, 0.0f, 10.0f);
            const uint32_t line = world.add(gate, {boxPart(glm::vec3(0.01f, 1.0f, 1.0f))});

            const std::pair<uint32_t, uint32_t> met[] = {{blade, ball}, {blade, slept}, {blade, other}, {line, cart}};
            int times[4] = {};
            bool was[4] = {};
            while (world[blade].position.x < 1.0f) {
                world[blade].position += velocity * world.params.dt;
                world[cart].position  += velocity * world.params.dt;
                world.step();
                for (int i = 0; i < 4; ++i) {
                    const bool now = touches(world, met[i].first, met[i].second);
                    times[i] += now && !was[i];
                    was[i] = now;
                }
            }
            once += std::count(std::begin(times), std::end(times), 1) == 4 && world[slept].sleeping;
        }
        CHECK(once == 50);
    }
}

TEST("a fast body names what it crosses once and only where the two may meet, up to where a wall holds it, and never in a replay") {
    World world;
    const auto plate = [&](const glm::vec3& at, const glm::vec3& half, Motion motion, bool trigger) {
        Body body;
        body.motion       = motion;
        body.trigger      = trigger;
        body.position     = at;
        body.gravityScale = 0.0f;
        return world.add(body, {boxPart(half)});
    };
    const auto lane = [&](float z, Motion motion, bool trigger) {
        return plate(glm::vec3(0.0f, 0.0f, z), glm::vec3(1.0f, 0.01f, 1.0f), motion, trigger);
    };
    const uint32_t standing = lane(0.0f, Motion::Static, true);
    const uint32_t driven   = lane(3.0f, Motion::Kinematic, true);
    const uint32_t loose    = lane(6.0f, Motion::Dynamic, true);
    const uint32_t ignoring = lane(9.0f, Motion::Static, true);
    const uint32_t wall     = lane(15.0f, Motion::Static, false);
    const uint32_t shielded = lane(18.0f, Motion::Static, true);
    world[standing].id           = 1000;
    world[ignoring].layer        = 2;
    world[ignoring].collidesWith = 2;
    fixedBox(world, glm::vec3(0.0f, 0.5f, 18.0f), glm::vec3(1.0f, 0.01f, 1.0f));
    // Its ball starts in touch with the upper shelf and crosses the lower one.
    Body shelves;
    shelves.position     = glm::vec3(0.0f, 0.0f, 12.0f);
    shelves.gravityScale = 0.0f;
    const uint32_t crate = world.add(shelves, {
        boxPart(glm::vec3(1.0f, 0.01f, 1.0f)),
        boxPart(glm::vec3(1.0f, 0.01f, 1.0f), glm::vec3(0.0f, 1.0f, 0.0f)),
    });
    // The caller of these two moves one through the other. Neither is a trigger, and no contact pushes them.
    lane(21.0f, Motion::Kinematic, false);
    world[bullet(world, glm::vec3(0.0f, -1.0f, 21.0f), glm::vec3(0.0f, -300.0f, 0.0f))].simulated = false;
    // The caller moves this trigger, a box beside triangles, so that the triangles go through a ball and past a body that is made of triangles alone.
    world.meshes.push_back(gridMesh(0.2f, 1));
    Part mesh;
    mesh.shape = Shape::Triangles;
    mesh.mesh  = &world.meshes.back();
    Body swung;
    swung.motion         = Motion::Kinematic;
    swung.trigger        = true;
    swung.linearVelocity = glm::vec3(0.0f, -300.0f, 0.0f);
    swung.position       = glm::vec3(0.0f, -1.0f, 24.0f);
    const uint32_t blade = world.add(swung, {boxPart(glm::vec3(0.1f), glm::vec3(0.0f, 0.0f, 2.0f)), mesh});
    const uint32_t cut   = bullet(world, glm::vec3(0.0f, 1.0f, 24.0f), glm::vec3(0.0f));
    Body beside;
    beside.motion   = Motion::Kinematic;
    beside.position = glm::vec3(0.0f, 1.0f, 24.5f);
    world.add(beside, {mesh});

    std::vector<uint32_t> balls;
    for (const float z : {0.0f, 3.0f, 6.0f, 9.0f, 12.0f, 15.0f, 18.0f}) {
        balls.push_back(bullet(world, glm::vec3(0.0f, 1.0f, z), glm::vec3(0.0f, -300.0f, 0.0f)));
    }
    // These two sense what they cross themselves: a loose crate, but not a Static wall.
    world[balls[4]].trigger = true;
    world[balls[5]].trigger = true;

    // Forty more balls in a row along X, each over a trigger of its own. A wide trigger starts before its ball on that axis, a narrow one after it.
    std::vector<uint32_t> triggers;
    std::vector<uint32_t> thrown;
    int sensed = 0;
    for (int i = 0; i < 40; ++i) {
        const float x = static_cast<float>(i);
        const bool wide    = i % 4 < 2;
        const bool dynamic = i % 2 == 1;
        const bool both    = i % 3 == 0;
        triggers.push_back(plate(glm::vec3(wide ? x : x + 0.03f, 0.0f, -5.0f), glm::vec3(wide ? 0.4f : 0.01f, 0.01f, 0.4f), dynamic ? Motion::Dynamic : Motion::Static, true));
        thrown.push_back(bullet(world, glm::vec3(x, 1.0f, -5.0f), glm::vec3(0.0f, -300.0f, 0.0f)));
        world[thrown.back()].trigger = both;
        // A ball that is a trigger does not sense a Static one.
        sensed += dynamic || !both;
    }
    const std::vector<Body> start = world.bodies;

    world.params.replaying = true;
    world.step();
    CHECK(world.stepper.touching().empty());

    world.bodies           = start;
    world.params.replaying = false;
    world.step();
    CHECK(touches(world, standing, balls[0]));
    CHECK(touches(world, driven, balls[1]));
    CHECK(touches(world, loose, balls[2]));
    CHECK(!touches(world, ignoring, balls[3]));
    CHECK(touches(world, crate, balls[4]));
    CHECK(!touches(world, wall, balls[5]));
    CHECK(!touches(world, shielded, balls[6]));
    CHECK(touches(world, blade, cut));
    int own = 0;
    for (size_t i = 0; i < thrown.size(); ++i) own += touches(world, triggers[i], thrown[i]);
    CHECK(own == sensed);
    CHECK(world.stepper.touching().size() == 5u + sensed);
    CHECK(world.stepper.manifolds().empty());
    // The pair that started in touch comes first. The others go by id, not by where the bodies stand in their array.
    const std::vector<Touch>& named = world.stepper.touching();
    const auto idsOf = [&](const Touch& touch) { return std::make_pair(world[touch.a].id, world[touch.b].id); };
    CHECK(std::is_sorted(named.begin() + 1, named.end(), [&](const Touch& a, const Touch& b) { return idsOf(a) < idsOf(b); }));
}

TEST("a rod that turns fast is sensed by the triggers that its end reaches, and by none behind the wall that holds its turn") {
    World world;
    world.params.gravity = glm::vec3(0.0f);
    Body rod;
    rod.angularVelocity = glm::vec3(0.0f, 0.0f, MAX_TURN / world.params.dt);
    rod.angularDamping  = 0.0f;
    const uint32_t spun = world.add(rod, {boxPart(glm::vec3(1.0f, 0.05f, 0.05f))});
    const auto onArc = [&](float angle, bool trigger) {
        Body plate;
        plate.motion   = Motion::Static;
        plate.trigger  = trigger;
        plate.position = glm::vec3(std::cos(angle), std::sin(angle), 0.0f) * 0.9f;
        plate.rotation = glm::angleAxis(angle, glm::vec3(0.0f, 0.0f, 1.0f));
        return world.add(plate, {boxPart(glm::vec3(0.05f, 0.01f, 0.5f))});
    };
    const uint32_t before = onArc(0.15f, true);
    const uint32_t wall   = onArc(0.35f, false);
    const uint32_t behind = onArc(0.6f, true);
    const std::vector<Body> start = world.bodies;
    world.step();
    CHECK(turnBetween(world[spun].rotation, start[spun].rotation) < 0.35f);
    CHECK(touches(world, before, spun));
    CHECK(!touches(world, behind, spun));

    world.bodies        = start;
    world[wall].trigger = true;
    world.step();
    CHECK_NEAR(turnBetween(world[spun].rotation, start[spun].rotation), MAX_TURN, 1e-3f);
    CHECK(touches(world, before, spun));
    CHECK(touches(world, behind, spun));
}

namespace {

// Whether @p a and @p b touch where they stand.
bool touchWhere(
    const Body& a,
    const std::vector<Part>& partsOfA,
    const Body& b,
    const std::vector<Part>& partsOfB
) {
    World world;
    world.params.gravity = glm::vec3(0.0f);
    world.add(a, partsOfA);
    world.add(b, partsOfB);
    for (Body& body : world.bodies) {
        body.motion          = Motion::Dynamic;
        body.linearVelocity  = glm::vec3(0.0f);
        body.angularVelocity = glm::vec3(0.0f);
    }
    world.step();
    return !world.stepper.touching().empty();
}

} // namespace

TEST("a step names a trigger and a body, or two loose bodies, exactly when the two start in touch or one goes through the other fast, whichever of them moves") {
    std::mt19937 random(17);
    std::uniform_real_distribution<float> unit(-1.0f, 1.0f);
    const auto point = [&](float size) { return glm::vec3(unit(random), unit(random), unit(random)) * size; };
    const auto turn  = [&]() { return glm::normalize(glm::quat(unit(random), unit(random), unit(random), unit(random))); };
    const auto shape = [&]() {
        const glm::vec3 size = glm::vec3(0.35f) + point(0.3f);
        return unit(random) < 0.0f ? boxPart(size) : capsulePart(size.x, unit(random) < 0.0f ? 0.0f : size.y);
    };

    constexpr int SAMPLES = 200;
    int crossed = 0;
    int cut     = 0;
    int loose   = 0;
    int unseen  = 0;
    int untrue  = 0;
    for (int round = 0; round < 400; ++round) {
        World world;
        world.params.gravity = glm::vec3(0.0f);
        const float kind = unit(random);
        Body sensor;
        sensor.rotation = turn();
        sensor.motion   = kind < -0.3f ? Motion::Static : kind < 0.3f ? Motion::Kinematic : Motion::Dynamic;
        sensor.trigger  = sensor.motion != Motion::Dynamic || round % 2 == 0;
        if (sensor.motion != Motion::Static) sensor.linearVelocity = point(10.0f);
        sensor.angularDamping = 0.0f;
        sensor.linearDamping  = 0.0f;
        // Every other trigger that its caller moves is swung at a slow body, as a blade is by its hilt.
        const bool swung = sensor.motion == Motion::Kinematic && round % 2 == 0;
        std::vector<Part> sensed = {shape()};
        if (swung) sensed[0].center = point(0.6f);
        const uint32_t trigger = world.add(sensor, sensed);

        const glm::vec3 way = glm::normalize(point(1.0f) + glm::vec3(0.0f, 0.0f, 0.01f));
        const float speed = 200.0f + 100.0f * unit(random);
        Body thrown = sensor;
        thrown.motion          = Motion::Dynamic;
        thrown.trigger         = sensor.motion != Motion::Static && round % 4 == 0;
        thrown.rotation        = turn();
        thrown.linearVelocity  = way * speed;
        thrown.angularVelocity = point(8.0f);
        thrown.position        = point(0.8f) - way * (speed * world.params.dt * (0.5f + 0.5f * unit(random)));
        if (swung) {
            thrown.linearVelocity  = point(10.0f);
            thrown.angularVelocity = glm::vec3(0.0f);
            thrown.position        = point(0.8f) + way * (speed * world.params.dt * (0.5f + 0.5f * unit(random)));
            world[trigger].linearVelocity  = -way * speed;
            world[trigger].angularVelocity = point(40.0f);
        }
        // In every other round of two that can turn, it is not the fast one that does.
        if (sensor.motion == Motion::Dynamic && round % 4 > 1) std::swap(world[trigger].angularVelocity, thrown.angularVelocity);
        const std::vector<Part> own = {shape()};
        const uint32_t flying = world.add(thrown, own);
        // A ball may spin at any speed about any axis, and a capsule about its own.
        for (Body& body : world.bodies) {
            const Part& part = world.parts[body.firstPart];
            if (sensor.trigger || part.shape != Shape::Capsule) continue;
            body.angularVelocity = body.rotation * glm::vec3(part.halfHeight > 0.0f ? 0.0f : 1.0f, 1.0f, 0.0f) * 400.0f * unit(random);
        }
        world.step();
        // Two that push each other leave their straight way.
        if (!world.stepper.manifolds().empty()) continue;
        const bool named = touches(world, trigger, flying);

        // The trigger's caller hands in where it ends.
        const auto along = [&](uint32_t body, float share) {
            Body at = world[body];
            at.position -= at.linearVelocity * (world.params.dt * (1.0f - share));
            at.rotation = turned(at.rotation, at.angularVelocity * world.params.dt, share - 1.0f);
            return at;
        };
        const auto touchAt = [&](float share, float larger) {
            std::vector<Part> grown = sensed;
            grown[0].halfExtents += larger;
            grown[0].radius      += larger;
            return touchWhere(along(trigger, share), grown, along(flying, share), own);
        };
        const bool began = touchAt(0.0f, 0.0f);
        const bool ends  = touchAt(1.0f, 0.0f);
        int on     = 0;
        int nearly = 0;
        for (int i = 1; i < SAMPLES; ++i) {
            const float share = static_cast<float>(i) / SAMPLES;
            on     += touchAt(share, 0.0f);
            nearly += touchAt(share, 0.02f);
        }
        // What only grazes it can touch between two samples.
        const bool must = began || (!ends && on > 2);
        const bool may  = began || (!ends && nearly > 0);
        crossed += !began && must;
        cut     += !began && must && swung;
        loose   += !began && must && !sensor.trigger;
        unseen  += must && !named;
        untrue  += named && !may;
    }
    CHECK(crossed > 100);
    CHECK(cut > 10);
    CHECK(loose > 10);
    CHECK(unseen == 0);
    CHECK(untrue == 0);
}

TEST("a fast ball on a floor is stopped at a wall, and at a curb that is lower than its center") {
    enum class Made {
        OneMesh,
        TwoMeshes,
        Boxes,
    };
    // The wall and the curb are 2 cm deep and stand at x = 0.
    const auto build = [](World& world, Made made, float height) {
        if (made == Made::Boxes) {
            fixedBox(world, glm::vec3(0.0f, -0.5f, 0.0f), glm::vec3(10.0f, 0.5f, 5.0f));
            fixedBox(world, glm::vec3(0.01f, 0.5f * height, 0.0f), glm::vec3(0.01f, 0.5f * height, 5.0f));
            return;
        }
        std::vector<glm::vec3> points;
        quad(points, {-10.0f, 0.0f, -5.0f}, {-10.0f, 0.0f, 5.0f}, {10.0f, 0.0f, 5.0f}, {10.0f, 0.0f, -5.0f});
        if (made == Made::TwoMeshes) triangles(world, std::exchange(points, {}));
        quad(points, {0.0f, 0.0f, -5.0f}, {0.0f, 0.0f, 5.0f}, {0.0f, height, 5.0f}, {0.0f, height, -5.0f});
        quad(points, {0.0f, height, -5.0f}, {0.0f, height, 5.0f}, {0.02f, height, 5.0f}, {0.02f, height, -5.0f});
        quad(points, {0.02f, height, -5.0f}, {0.02f, height, 5.0f}, {0.02f, 0.0f, 5.0f}, {0.02f, 0.0f, -5.0f});
        triangles(world, points);
    };
    for (const Made made : {Made::OneMesh, Made::TwoMeshes, Made::Boxes}) {
        for (const float height : {1.0f, 0.03f}) {
            for (const float radius : {0.05f, 0.1f}) {
                std::printf("  made as %d, %g m high, a ball of %g m\n", static_cast<int>(made), height, radius);
                World world;
                build(world, made, height);
                // The ball rests on the floor, so the contact leaves it slightly inside the floor.
                const uint32_t ball = world.capsule(glm::vec3(-0.5f, radius, 0.3f), radius, 0.0f);
                world[ball].canSleep = false;
                world.step(60);
                world[ball].position.x     = -0.5f;
                world[ball].linearVelocity = glm::vec3(100.0f, 0.0f, 0.0f);
                world.step();
                const glm::vec2 at(world[ball].position);
                CHECK_NEAR(glm::length(at - glm::vec2(0.0f, std::min(at.y, height))), 0.75f * radius, 2e-3f);
                CHECK(world[ball].linearVelocity.x > 99.0f);
            }
        }
    }
}

TEST("a ball that drops fast onto a floor keeps as much of its energy in the bounce as the domain promises") {
    // A ball with restitution 0.9 lands at about 10 m/s. From most of the heights its center would cross the floor in the last step. Without loss it would rise to 0.81 of the height it fell; the domain promises 0.9 of what comes back faster than RESTITUTION_THRESHOLD (docs/how-it-works.md, "What a step promises").
    const float radius      = 0.05f;
    const float restitution = 0.9f;
    for (const bool mesh : {true, false}) {
        for (int k = 0; k < 8; ++k) {
            World world;
            world.params.dt = 1.0f / 64.0f;
            if (mesh) {
                world.meshFloor();
            } else {
                world.floor();
            }
            const float fall    = 5.0f + 0.013f * static_cast<float>(k);
            const uint32_t ball = world.capsule(glm::vec3(0.3f, radius + fall, 0.2f), radius, 0.0f);
            world[ball].restitution   = restitution;
            world[ball].linearDamping = 0.0f;
            float apex    = 0.0f;
            bool  rebound = false;
            for (int i = 0; i < 200; ++i) {
                world.step();
                rebound = rebound || world[ball].linearVelocity.y > 0.0f;
                if (rebound) apex = std::max(apex, world[ball].position.y);
            }
            const float slow = RESTITUTION_THRESHOLD * RESTITUTION_THRESHOLD / (2.0f * glm::length(world.params.gravity));
            CHECK(apex - radius >= 0.9f * (restitution * restitution * fall - slow));
        }
    }
}

TEST("a fast ball that rolls over hills is held back in less than one step in twenty, and is not thrown sideways by the edges of triangles") {
    // Hills 5, 10 and 20 cm high over 8 m, in cells of half a meter by one. On the 5 and 20 cm hills the steps that hold a ball back are counted. On the 10 cm hills the balls start from several rows across them.
    struct Hills {
        float              amplitude;
        std::vector<float> rows;
        bool               counted;
    };
    int   steps    = 0;
    int   held     = 0;
    float sideways = 0.0f;
    for (const Hills& hills : {Hills{0.05f, {0.3f}, true}, Hills{0.2f, {0.3f}, true}, Hills{0.1f, {-1.3f, 0.3f, 2.1f}, false}}) {
        const auto height = [&](float x, float z) {
            const float across = std::sin(x * glm::two_pi<float>() / 8.0f);
            const float along  = std::cos(z * glm::two_pi<float>() / 10.4f);
            return hills.amplitude * across * along;
        };
        std::vector<glm::vec3> points;
        for (int i = 0; i < 120; ++i) {
            for (int k = 0; k < 8; ++k) {
                const float x0 = -30.0f + i * 0.5f;
                const float x1 = x0 + 0.5f;
                const float z0 = -4.0f + k * 1.0f;
                const float z1 = z0 + 1.0f;
                const glm::vec3 a(x0, height(x0, z0), z0);
                const glm::vec3 b(x1, height(x1, z0), z0);
                const glm::vec3 c(x1, height(x1, z1), z1);
                const glm::vec3 d(x0, height(x0, z1), z1);
                for (const glm::vec3& p : {a, d, c, a, c, b}) points.push_back(p);
            }
        }
        for (const float z : hills.rows) {
            for (const float radius : {0.01f, 0.05f}) {
                for (const float speed : {15.0f, 40.0f}) {
                    World world;
                    triangles(world, points);
                    const uint32_t ball = world.capsule(
                        glm::vec3(-20.0f, height(-20.0f, z) + radius, z),
                        radius,
                        0.0f
                    );
                    world[ball].canSleep = false;
                    world.step(30);
                    world[ball].linearVelocity = glm::vec3(speed, 0.0f, 0.0f);
                    world[ball].linearDamping  = 0.0f;
                    for (int i = 0; i < 60 && world[ball].position.x < 25.0f; ++i) {
                        const glm::vec3 from = world[ball].position;
                        const float     path = glm::length(world[ball].linearVelocity) * world.params.dt;
                        world.step();
                        sideways = std::max(sideways, std::abs(world[ball].linearVelocity.z));
                        if (!hills.counted) continue;
                        ++steps;
                        held += glm::length(world[ball].position - from) < 0.5f * path;
                    }
                }
            }
        }
    }
    CHECK(held * 20 < steps);
    CHECK(sideways < 3.0f);
}
TEST("a body that a joint pulls down into a floor keeps its center above the floor") {
    // A joint carries each body down at half a centimeter a step, to three radii below the floor. The contacts and the joint share the push, so the surface alone would only slow them.
    const Part shapes[] = {capsulePart(0.1f, 0.0f), capsulePart(0.1f, 0.5f), boxPart(glm::vec3(0.1f))};
    for (const bool mesh : {false, true}) {
        for (const Part& shape : shapes) {
            World world;
            if (mesh) world.meshFloor();
            else world.floor();
            Body body;
            body.position = glm::vec3(0.3f, 0.1f, 0.2f);
            if (shape.halfHeight > 0.0f) body.rotation = glm::angleAxis(glm::half_pi<float>(), glm::vec3(1.0f, 0.0f, 0.0f));
            const uint32_t carried = world.add(body, {shape});
            Joint down;
            down.bodyA         = carried;
            down.fixedPosition = body.position;
            world.joints.push_back(down);
            float lowest = 1.0f;
            for (int i = 0; i < 180; ++i) {
                world.joints[0].fixedPosition.y = std::max(-0.3f, world.joints[0].fixedPosition.y - 0.005f);
                world.step();
                lowest = std::min(lowest, world[carried].position.y);
            }
            CHECK(lowest > 0.0f);
            CHECK(lowest < 0.025f);
        }
    }
}

TEST("a long part that lands fast never sinks deeper into the floor than its thickness") {
    struct Row {
        const char* name;
        Part        part;
        glm::quat   rotation;
        float       height;
        glm::vec3   velocity;
        glm::vec3   spin;
        float       most;         ///< How deep its lowest point may lie, meters.
        float       restitution;  ///< The floor's.
        float       dt;
        int         steps;
    };
    // Two tumbling planks land on one end and swing the other down, which comes in from clear. No corner may lie deeper than its distance from the skeleton.
    const Part plank = boxPart(glm::vec3(0.15f, 0.025f, 1.0f));
    const float cornerOff = std::sqrt(3.0f) * 0.025f;
    std::vector<Row> rows = {
        {"a tumbling plank",        plank, glm::quat(-0.511070132f, 0.59981364f, -0.609218001f, -0.0887933001f), 2.35660124f, {0.853475094f, -1.56187153f, 0.752630234f}, {1.9668957f, 1.52709496f, 3.18056703f}, cornerOff, 0.0f, 1.0f / 60.0f, 180},
        {"a faster tumbling plank", plank, glm::quat(0.850614011f, 0.217327178f, 0.36141336f, -0.314014375f), 1.77515852f, {-0.979905128f, -0.154782534f, 0.745121717f}, {-7.05888033f, -11.3419971f, 5.29342747f}, cornerOff, 0.0f, 1.0f / 60.0f, 180},
    };
    // Seeds 242 and 389 of the fast scenes in domain.cpp: a part 30 to 400 times as long as it is thick lands end first or while turning. Held where its core touches, a corner of a box lies at most 0.98 of its half-thickness deep. When the skeleton already began inside, the hold lets the turn go on, and a square rod rolling on its edge brings a corner a little deeper.
    const std::pair<const char*, Part> rods[] = {
        {"a capsule of 60 cm",  capsulePart(0.01f, 0.29f)},
        {"a square rod",        boxPart(glm::vec3(0.01f, 0.3f, 0.01f))},
        {"a capsule of 7.6 m",  capsulePart(0.01f, 3.8f)},
    };
    for (const auto& [name, rod] : rods) {
        const float half = rod.shape == Shape::Capsule ? rod.halfHeight + rod.radius : rod.halfExtents.y;
        for (const float lean : {0.0f, 0.5f, 1.4f}) {
            rows.push_back({name, rod, glm::angleAxis(lean, glm::vec3(0.0f, 0.0f, 1.0f)), half + 0.3f, {1.0f, -18.0f, 0.0f}, {0.0f, 0.0f, 3.0f}, 0.02f, 0.2f, 1.0f / 64.0f, 64});
        }
    }
    for (const Row& row : rows) {
        std::printf("  %s\n", row.name);
        for (const bool mesh : {false, true}) {
            World world;
            world.params.dt = row.dt;
            const uint32_t ground = mesh ? world.meshFloor(0.0f, 40.0f, 1) : world.floor();
            world[ground].restitution = row.restitution;
            Body body;
            body.position        = glm::vec3(0.0f, row.height, 0.0f);
            body.rotation        = row.rotation;
            body.linearVelocity  = row.velocity;
            body.angularVelocity = row.spin;
            body.restitution     = 0.0f;
            body.canSleep        = false;
            const uint32_t landed = world.add(body, {row.part});
            const bool capsule = row.part.shape == Shape::Capsule;
            const glm::vec3 reach = capsule ? glm::vec3(0.0f, row.part.halfHeight, 0.0f) : row.part.halfExtents;
            float deepest = 0.0f;
            for (int i = 0; i < row.steps; ++i) {
                world.step();
                const glm::mat3 turn = glm::mat3_cast(world[landed].rotation);
                const float low = glm::dot(glm::abs(glm::vec3(turn[0].y, turn[1].y, turn[2].y)), reach) + (capsule ? row.part.radius : 0.0f);
                deepest = std::max(deepest, low - world[landed].position.y);
            }
            CHECK(deepest < row.most);
        }
    }
}

TEST("a rod that falls end first onto a ridge slows down and stays above the ground") {
    // Two faces slope down from a crest along Z, one in five. A capsule stands on end over the crest, and its core reaches both faces from in front, so both push it.
    World world;
    const float w = 2.0f;
    const float l = 2.0f;
    const glm::vec3 a(-w, -0.2f * w, -l), b(0.0f, 0.0f, -l), c(-w, -0.2f * w, l), d(0.0f, 0.0f, l);
    const glm::vec3 e(w, -0.2f * w, -l), f(w, -0.2f * w, l);
    triangles(world, {a, c, b, b, c, d, b, d, e, e, d, f});
    const uint32_t rod = world.capsule(glm::vec3(0.0f, 0.6f, 0.0f), 0.05f, 0.5f);
    world[rod].linearVelocity = glm::vec3(0.0f, -18.0f, 0.0f);
    world[rod].restitution    = 0.0f;
    for (int s = 0; s < 180; ++s) {
        world.step();
        CHECK(world[rod].position.y > -0.2f * std::fabs(world[rod].position.x));
    }
    CHECK(glm::length(world[rod].linearVelocity) < 1.0f);
}

TEST("a kinematic body never passes through what it pushes or carries, however fast it moves") {
    // Handed in where the step's move ends, with the velocity that carries it there, as Motion::Kinematic asks.
    for (const float speed : {3.0f, 30.0f, 300.0f}) {
        World world;
        world.params.gravity = glm::vec3(0.0f);
        Body slab;
        slab.motion         = Motion::Kinematic;
        slab.position       = glm::vec3(1.0f, 0.0f, 0.0f);
        slab.linearVelocity = glm::vec3(-speed, 0.0f, 0.0f);

        const uint32_t s    = world.add(slab, {boxPart(glm::vec3(MIN_SIZE, 1.0f, 1.0f))});
        const uint32_t ball = world.capsule(glm::vec3(0.0f), MIN_SIZE, 0.0f);
        world[ball].restitution = 0.0f;
        for (int i = 0; i < 120; ++i) {
            world[s].position += world[s].linearVelocity * world.params.dt;
            world.step();
            CHECK(world[ball].position.x < world[s].position.x - MIN_SIZE);
        }
    }
    for (const float rate : {1.0f, 10.0f}) {
        World world;
        Body plate;
        plate.motion   = Motion::Kinematic;
        plate.position = glm::vec3(0.0f, -0.5f, 0.0f);
        const uint32_t p   = world.add(plate, {boxPart(glm::vec3(5.0f, 0.5f, 5.0f))});
        const uint32_t box = world.box(glm::vec3(0.0f, 0.1f, 0.0f), glm::vec3(0.1f));
        world.step(60);
        world[p].linearVelocity = glm::vec3(0.0f, rate, 0.0f);
        for (int i = 0; i < 60; ++i) {
            world[p].position += world[p].linearVelocity * world.params.dt;
            world.step();
            CHECK(world[box].position.y > world[p].position.y + 0.5f);
        }
    }
}

TEST("a fast kinematic body wakes a sleeping body in its way and pushes it ahead") {
    // The solver cannot move a sleeping body. The slab is collided where its move began, touches nothing yet there, and must wake the body that its move reaches.
    for (const float speed : {5.0f, 18.0f, 300.0f}) {
        for (const float halfHeight : {0.0f, 0.3f}) {
            World world;
            // Long enough that the fastest slab is still over it after 20 steps.
            world.floor(0.0f, glm::vec3(150.0f, 0.5f, 5.0f));
            const float radius   = 0.04f;
            const uint32_t lying = world.capsule(glm::vec3(0.0f, radius - 2e-4f, 0.0f), radius, halfHeight);
            world[lying].rotation = glm::angleAxis(glm::half_pi<float>(), glm::vec3(0.0f, 0.0f, 1.0f));
            for (int i = 0; i < 600 && !world[lying].sleeping; ++i) world.step();
            REQUIRE(world[lying].sleeping);
            Body slab;
            slab.motion         = Motion::Kinematic;
            slab.position       = glm::vec3(-halfHeight - radius - 0.301f, 0.301f, 0.0f);
            slab.linearVelocity = glm::vec3(speed, 0.0f, 0.0f);
            const uint32_t s = world.add(slab, {boxPart(glm::vec3(0.3f, 0.3f, 1.0f))});
            for (int i = 0; i < 20; ++i) {
                world[s].position += world[s].linearVelocity * world.params.dt;
                world.step();
                // The back end of its segment is ahead of the slab's front, and the body is not pressed into the floor.
                CHECK(world[lying].position.x - halfHeight > world[s].position.x + 0.3f);
                CHECK(world[lying].position.y > 0.5f * radius);
            }
        }
    }
}

TEST("a fast turning paddle hits a ball that its swing reaches, asleep or awake") {
    // The bounds at the start and at the end of the turn leave out the crest of the arc between them, which lies further out by the paddle's reach times 1 - cos(half the turn). MAX_TURN limits only Dynamic bodies.
    for (const float rate : {60.0f, 180.0f}) {
        for (const bool asleep : {true, false}) {
            World world;
            world.floor(0.0f, glm::vec3(40.0f, 0.5f, 40.0f));
            const float radius = 0.02f;
            const float length = 3.0f;
            Body ball;
            ball.position = glm::vec3(0.995f * length, radius - 1e-4f, 0.0f);
            const uint32_t b = world.add(ball, {capsulePart(radius, 0.0f)});
            for (int i = 0; i < 300 && asleep && !world[b].sleeping; ++i) world.step();
            REQUIRE(world[b].sleeping == asleep);
            // A little more than half a step's turn before the ball, clear of it.
            const glm::vec3 spin(0.0f, rate, 0.0f);
            const float turn  = spin.y * world.params.dt;
            const float clear = (radius + 0.06f) / (0.995f * length) + 0.2f * turn;
            const glm::quat level(1.0f, 0.0f, 0.0f, 0.0f);
            Body paddle;
            paddle.motion   = Motion::Kinematic;
            paddle.position = glm::vec3(0.0f, 0.1f + 0.5f * radius, 0.0f);
            paddle.rotation = turned(level, spin, -(0.5f * turn + clear) / spin.y);
            const uint32_t p = world.add(paddle, {boxPart(glm::vec3(length, 0.1f, 0.05f))});
            world.step();
            const glm::vec3 still = world[b].position;
            world[p].rotation        = turned(world[p].rotation, spin, world.params.dt);
            world[p].angularVelocity = spin;
            world.step();
            CHECK(glm::length(world[b].position - still) > 1e-3f);
        }
    }
}
