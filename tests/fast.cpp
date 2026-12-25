// A part that moves further in a step than its core's radius is held where its core first meets a surface that would otherwise let its skeleton through (docs/how-it-works.md, "Fast bodies").

#include <algorithm>
#include <cmath>
#include <random>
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

uint32_t bullet(World& world, const glm::vec3& from, const glm::vec3& velocity) {
    const uint32_t ball = world.capsule(from, 0.05f, 0.0f);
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

} // namespace

TEST("a small fast body does not pass through a thin floor and bounces off it") {
    for (const bool mesh : {true, false}) {
        World          world;
        const uint32_t ground = mesh ? world.meshFloor(0.0f, 10.0f, 4) : slab(world, 0.0f);
        const uint32_t ball   = bullet(world, glm::vec3(0.3f, 1.0f, 0.2f), glm::vec3(4.0f, -300.0f, 0.0f));
        world.step();
        // The core, three quarters the size of the ball, touched the floor there.
        CHECK_NEAR(world[ball].position.y, 0.0375f, 1e-3f);
        CHECK(world[ball].linearVelocity == glm::vec3(4.0f, -300.0f, 0.0f));
        world.step(10);
        CHECK(world[ball].position.y > 0.0f);
        CHECK(world[ball].linearVelocity.y > 0.0f);
        (void)ground;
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

TEST("paying for a rise takes from the speed up or down first, then from the rest, and stops a body too slow to pay") {
    const glm::vec3 down(0.0f, -1.0f, 0.0f);
    const glm::vec3 velocity(3.0f, -2.0f, 4.0f);
    // The vertical part holds 2 of the energy, the rest 12.5.
    glm::vec3 paid = velocity;
    payRise(paid, down, 1.5f);
    CHECK(paid.x == 3.0f);
    CHECK(paid.z == 4.0f);
    CHECK_NEAR(paid.y, -1.0f, 1e-6f);
    paid = velocity;
    payRise(paid, down, 2.0f + 0.5f * 12.5f);
    CHECK(paid.y == 0.0f);
    CHECK_NEAR(0.5f * glm::dot(paid, paid), 0.5f * 12.5f, 1e-5f);
    CHECK_NEAR(paid.x / paid.z, 0.75f, 1e-6f);
    // More than it has: it stops, and keeps the rest of the rise as energy it did not pay for.
    paid = velocity;
    payRise(paid, down, 20.0f);
    CHECK(paid == glm::vec3(0.0f));
}

TEST("a small fast body that rises from below passes through a mesh floor") {
    World world;
    world.meshFloor(0.0f, 10.0f, 4);
    const uint32_t ball = bullet(world, glm::vec3(0.3f, -0.2f, 0.2f), glm::vec3(0.0f, 20.0f, 0.0f));
    world.step();
    CHECK_NEAR(world[ball].position.y, -0.2f + 20.0f * world.params.dt, 1e-3f);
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

TEST("a ball or a box thrown onto the seam between two triangles comes to rest on the floor") {
    // Parts of 10 cm move one and a half core radii a step onto a seam between two triangles. If the center sank past the seam deeper than the part reaches past either triangle's edge, no contact would push it out.
    for (const bool ball : {true, false}) {
        World world;
        world.meshFloor();
        const float half = 0.05f;
        const glm::vec3 at(0.3f, half + 0.001f, 0.0f);
        const uint32_t body = ball ? world.capsule(at, half, 0.0f) : world.box(at, glm::vec3(half));
        world[body].linearVelocity = glm::vec3(0.0f, -1.5f * 0.75f * half / world.params.dt, 0.0f);
        world.step(60);
        CHECK_NEAR(world[body].position.y, half, 1e-3f);
    }
}

TEST("a fast body that slides along a surface or moves away from it is not stopped") {
    World          world;
    world.meshFloor(0.0f, 40.0f, 4);
    const uint32_t sliding = bullet(world, glm::vec3(-15.0f, 0.05f, 0.0f), glm::vec3(120.0f, 0.0f, 0.0f));
    const uint32_t rising  = bullet(world, glm::vec3(5.0f, 0.04f, 5.0f), glm::vec3(0.0f, 200.0f, 0.0f));
    world.step();
    CHECK_NEAR(world[sliding].position.x, -13.0f, 0.01f);
    CHECK_NEAR(world[sliding].linearVelocity.x, 120.0f, 0.5f);
    CHECK(world[rising].position.y > 2.0f);
    CHECK_NEAR(world[rising].linearVelocity.y, 200.0f, 1e-3f);
}

TEST("a fast body that ends a step with its center in front of a wall is not stopped") {
    // Each with its surface at x = 0.
    for (const Shape shape : {Shape::Triangles, Shape::Box, Shape::Capsule}) {
        World world;
        if (shape == Shape::Triangles) {
            // In the plane x = 0 with their fronts toward -X.
            const glm::vec3 a(0.0f, -1.0f, -1.0f);
            const glm::vec3 b(0.0f, -1.0f, 1.0f);
            const glm::vec3 c(0.0f, 1.0f, -1.0f);
            const glm::vec3 d(0.0f, 1.0f, 1.0f);
            triangles(world, {a, b, c, c, b, d});
        } else {
            Body wall;
            wall.motion   = Motion::Static;
            wall.position = glm::vec3(0.5f, 0.0f, 0.0f);
            if (shape == Shape::Box) {
                world.add(wall, {boxPart(glm::vec3(0.5f, 1.0f, 1.0f))});
            } else {
                // The capsule lies along Z.
                wall.rotation = glm::angleAxis(glm::radians(90.0f), glm::vec3(1.0f, 0.0f, 0.0f));
                world.add(wall, {capsulePart(0.5f, 1.0f)});
            }
        }
        // The ball moves one meter in a step toward the wall and ends with its center 2 cm in front of it, closer than its core's radius of 3.75 cm.
        const uint32_t ball = bullet(world, glm::vec3(-1.02f, 0.0f, 0.0f), glm::vec3(60.0f, 0.0f, 0.0f));
        world.step();
        CHECK_NEAR(world[ball].position.x, -0.02f, 1e-4f);
        CHECK_NEAR(world[ball].linearVelocity.x, 60.0f, 1e-3f);
    }
}

TEST("the center of a fast box never passes through a floor that the box starts close to") {
    // Seed 21 of the fast scenes in domain.cpp: a box 11 cm across starts the step with its center 2.7 cm above a slab, closer than its core's 4 cm. The contact at its corner turns the box and does not stop it, and the path of its center crosses the top of the slab.
    World world;
    world.params.gravity = glm::vec3(0.0f, -MAX_ACCELERATION, 0.0f);
    world.params.dt      = 1.0f / 240.0f;
    world.floor(0.0f, glm::vec3(50.0f, 1.0f, 50.0f));
    const uint32_t box = world.box(
        glm::vec3(1.410628f, 0.02716f, 2.722335f),
        glm::vec3(0.0535652f, 0.10713f, 0.0535652f)
    );
    world[box].rotation       = glm::normalize(glm::quat(0.2406519f, -0.4530499f, -0.4423399f, -0.7356412f));
    world[box].linearVelocity = glm::vec3(-21.0663f, -22.3894f, -40.6553f);
    world[box].restitution    = 0.0f;
    world.step();
    CHECK(world[box].position.y > 0.0f);
    CHECK(world[box].position.y <= 0.02716f);
}

TEST("a fast ball on a floor is not stopped at a seam between two triangles or two boxes") {
    // The ball has settled under gravity, so it rests slightly inside the floor. The seam is at x = 0, two centimeters or less ahead.
    for (const bool mesh : {true, false}) {
        for (const float radius : {MIN_SIZE, 0.02f, 0.05f}) {
            for (const float before : {0.02f, 0.01f, 0.005f, 0.001f}) {
                World world;
                if (mesh) {
                    world.meshFloor(0.0f, 20.0f, 20);
                } else {
                    world.floor(0.0f, glm::vec3(5.0f, 0.5f, 5.0f));
                    world.floor(0.0f, glm::vec3(5.0f, 0.5f, 5.0f));
                    world[0].position.x = -5.0f;
                    world[1].position.x = 5.0f;
                }
                const uint32_t ball = world.capsule(glm::vec3(-before, radius, 0.5f), radius, 0.0f);
                world[ball].canSleep = false;
                world.step(60);
                world[ball].position.x     = -before;
                world[ball].linearVelocity = glm::vec3(60.0f, 0.0f, 0.0f);
                world.step();
                // Had the seam stopped the ball, it would be where it started.
                CHECK(world[ball].position.x > 0.5f);
            }
        }
    }
}

TEST("a fast ball on a mesh is not stopped where the floor bends or has a very low step") {
    // Two quads of two triangles each meet at x = 0. The second slopes down, or lies flat after a ramp up, or lies higher behind a riser, by less than the quarter of the ball's radius that its core leaves out.
    const auto quad = [](std::vector<glm::vec3>& points, glm::vec3 a, glm::vec3 b, glm::vec3 c, glm::vec3 d) {
        for (const glm::vec3& p : {a, b, c, a, c, d}) points.push_back(p);
    };
    const float down  = std::tan(glm::radians(15.0f));
    const float up    = std::tan(glm::radians(20.0f));
    const glm::vec3 z = glm::vec3(0.0f, 0.0f, 5.0f);
    for (int bend = 0; bend < 3; ++bend) {
        for (const float radius : {MIN_SIZE, 0.05f}) {
            for (const float speed : {30.0f, 100.0f}) {
                World world;
                std::vector<glm::vec3> points;
                const glm::vec3 flat(10.0f, 0.0f, 0.0f);
                const glm::vec3 before = bend == 1 ? glm::vec3(-10.0f, -10.0f * up, 0.0f) : -flat;
                const glm::vec3 after  = bend == 0 ? glm::vec3(10.0f, -10.0f * down, 0.0f) : flat;
                const glm::vec3 lift   = bend == 2 ? glm::vec3(0.0f, radius / 8.0f, 0.0f) : glm::vec3(0.0f);
                quad(points, before - z, before + z, glm::vec3(0.0f) + z, glm::vec3(0.0f) - z);
                if (bend == 2) quad(points, -z, z, lift + z, lift - z);
                quad(points, lift - z, lift + z, after + lift + z, after + lift - z);
                triangles(world, points);

                // The ball rests on the first quad 30 cm before the bend and is then sent along it. On the ramp there is no gravity, so it stays where it is put.
                const glm::vec3 slope   = glm::normalize(glm::vec3(0.0f) - before);
                const glm::vec3 surface = glm::vec3(-slope.y, slope.x, 0.0f);
                const uint32_t ball     = world.capsule(-slope * 0.3f + surface * radius, radius, 0.0f);
                world[ball].canSleep = false;
                if (bend == 1) world.params.gravity = glm::vec3(0.0f);
                world.step(60);
                const glm::vec3 from = world[ball].position;
                world[ball].linearVelocity = slope * speed;
                world.step();
                CHECK(glm::dot(world[ball].position - from, slope) > 0.9f * speed * world.params.dt);
            }
        }
    }
}

TEST("a small fast ball does not pass through a long thin triangle") {
    // A riser 20 m wide and 20 cm tall stands at x = 0.5 and is made of two triangles.
    for (const float radius : {MIN_SIZE, 0.02f, 0.04f}) {
        for (const float y : {0.05f, 0.1f, 0.15f}) {
            for (const float z : {-3.7f, 0.3f, 6.1f}) {
                World world;
                const glm::vec3 a(0.5f, 0.0f, -10.0f);
                const glm::vec3 b(0.5f, 0.0f, 10.0f);
                const glm::vec3 c(0.5f, 0.2f, 10.0f);
                const glm::vec3 d(0.5f, 0.2f, -10.0f);
                triangles(world, {a, b, c, a, c, d});
                const uint32_t ball = world.capsule(glm::vec3(0.0f, y, z), radius, 0.0f);
                world[ball].linearVelocity = glm::vec3(100.0f, 0.0f, 0.0f);
                world[ball].linearDamping  = 0.0f;
                world.params.gravity       = glm::vec3(0.0f);
                world.step();
                CHECK(world[ball].position.x < 0.5f);
            }
        }
    }
}

TEST("a rod that falls end first into a mesh floor is pushed back out of it") {
    // The end of the rod falls through the floor by one step's fall, further than it reaches past any seam. Its center stays above, so the triangle below the center pushes the rod out.
    World world;
    world.meshFloor(0.0f, 40.0f, 16);
    const uint32_t rod = world.capsule(glm::vec3(0.3f, 0.5379f, 0.2f), 0.05f, 0.5f);
    world[rod].rotation       = glm::quat(
        glm::vec3(0.0f, 1.0f, 0.0f),
        glm::normalize(glm::vec3(0.4214f, -0.8938f, -0.1537f))
    );
    world[rod].linearVelocity = glm::vec3(4.768f, -18.0f, -4.427f);
    world[rod].restitution    = 0.0f;
    world.step(120);
    // The rod lies on the floor and may still roll.
    CHECK(world[rod].position.y > 0.75f * 0.05f);
    CHECK(std::fabs(world[rod].linearVelocity.y) < 0.1f);
}

TEST("a fast body that meets a triangle and a wall ends the same whichever of them comes first") {
    // A triangle of 4 cm, tilted by 10 degrees, stands at x = 0.5 with a wall in front of it: a box, or two triangles of the same mesh.
    const float tilt = glm::radians(10.0f);
    const glm::vec3 along(std::cos(tilt), std::sin(tilt), 0.0f);
    const glm::vec3 across(0.0f, 0.0f, 1.0f);
    const glm::vec3 middle(0.5f, 0.0f, 0.0f);
    const std::vector<glm::vec3> small = {
        middle - 0.02f * along - 0.02f * across,
        middle + 0.02f * along - 0.02f * across,
        middle + 0.02f * across
    };
    const glm::vec3 a(0.4f, -1.0f, -1.0f);
    const glm::vec3 b(0.4f, -1.0f, 1.0f);
    const glm::vec3 c(0.4f, 1.0f, 1.0f);
    const glm::vec3 d(0.4f, 1.0f, -1.0f);
    const std::vector<glm::vec3> wall = {a, b, c, a, c, d};
    for (const bool boxWall : {true, false}) {
        uint64_t ends[2] = {0, 0};
        for (const bool wallFirst : {true, false}) {
            World world;
            if (boxWall) {
                Body box;
                box.id       = 1;
                box.motion   = Motion::Static;
                box.position = glm::vec3(0.35f, 0.0f, 0.0f);
                if (wallFirst) world.add(box, {boxPart(glm::vec3(0.05f, 1.0f, 1.0f))});
                world[triangles(world, small)].id = 2;
                if (!wallFirst) world.add(box, {boxPart(glm::vec3(0.05f, 1.0f, 1.0f))});
            } else {
                std::vector<glm::vec3> points = wallFirst ? wall : small;
                const std::vector<glm::vec3>& rest = wallFirst ? small : wall;
                points.insert(points.end(), rest.begin(), rest.end());
                world[triangles(world, points)].id = 1;
            }
            const uint32_t ball = bullet(world, glm::vec3(0.0f), glm::vec3(60.0f, 0.0f, 0.0f));
            world[ball].id = 3;
            world.step();
            CHECK_NEAR(world[ball].position.x, boxWall ? 0.2625f : 0.3625f, 1e-3f);
            ends[wallFirst ? 0 : 1] = fingerprint(world.bodies);
        }
        CHECK(ends[0] == ends[1]);
    }
}

TEST("a fast body that crosses a triangle's plane beside the triangle is not stopped there") {
    // The same triangle by itself. The ball reaches its plane 30 cm before the triangle, beside it, and must not be stopped there.
    const float tilt = glm::radians(10.0f);
    const glm::vec3 along(std::cos(tilt), std::sin(tilt), 0.0f);
    const glm::vec3 across(0.0f, 0.0f, 1.0f);
    const glm::vec3 middle(0.5f, 0.0f, 0.0f);
    const glm::vec3 a = middle - 0.02f * along - 0.02f * across;
    const glm::vec3 b = middle + 0.02f * along - 0.02f * across;
    const glm::vec3 c = middle + 0.02f * across;
    World world;
    triangles(world, {a, b, c});
    const uint32_t ball = bullet(world, glm::vec3(0.0f), glm::vec3(60.0f, 0.0f, 0.0f));
    world.step();
    CHECK(world[ball].position.x > 0.4f);
}

TEST("a post stops a fast ball only when the ball's core would meet it") {
    // A post with a radius of 10 cm, and balls of 5 cm that move two meters a step. One flies straight at the post, the core of one grazes it, and the core of one passes it by 6 cm.
    for (const float off : {0.0f, 0.12f, 0.2f}) {
        World world;
        Body post;
        post.motion = Motion::Static;
        world.add(post, {capsulePart(0.1f, 1.0f)});
        const uint32_t ball = bullet(world, glm::vec3(-1.0f, 0.0f, off), glm::vec3(120.0f, 0.0f, 0.0f));
        world.step();
        if (off < 0.15f) {
            CHECK(world[ball].position.x < 0.0f);
        } else {
            CHECK(world[ball].position.x > 0.9f);
        }
        CHECK(world[ball].linearVelocity == glm::vec3(120.0f, 0.0f, 0.0f));
    }
}

TEST("a fast body that meets a floor and a wall at once is held there and keeps its velocity") {
    glm::vec3 held[2];
    for (const bool floorFirst : {true, false}) {
        World world;
        Body  ground;
        ground.id       = floorFirst ? 1 : 2;
        ground.motion   = Motion::Static;
        ground.position = glm::vec3(0.0f, -0.5f, 0.0f);
        world.add(ground, {boxPart(glm::vec3(5.0f, 0.5f, 5.0f))});
        Body wall = ground;
        wall.id         = floorFirst ? 2 : 1;
        wall.position   = glm::vec3(0.5f, 0.5f, 0.0f);
        world.add(wall, {boxPart(glm::vec3(0.5f, 0.5f, 5.0f))});
        // Diagonally into the corner, so its core meets the floor and the wall at the same distance.
        const uint32_t ball = bullet(
            world,
            glm::vec3(-2.0f, 2.05f, 0.0f) + glm::vec3(-0.05f, 0.0f, 0.0f),
            glm::vec3(200.0f, -200.0f, 0.0f)
        );
        world.step();
        CHECK(world[ball].linearVelocity == glm::vec3(200.0f, -200.0f, 0.0f));
        CHECK(world[ball].position.x < 0.0f);
        CHECK(world[ball].position.y > 0.0f);
        held[floorFirst ? 0 : 1] = world[ball].position;
    }
    CHECK(held[0] == held[1]);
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

TEST("a trigger senses a body that crosses it once, however fast, where the body enters it") {
    for (const float speed : {5.0f, 30.0f, 90.0f, 300.0f}) {
        int unseen = 0;
        int again  = 0;
        int offIt  = 0;
        for (int start = 0; start < 50; ++start) {
            World world;
            Body plate;
            plate.motion  = Motion::Static;
            plate.trigger = true;
            const uint32_t trigger = world.add(plate, {boxPart(glm::vec3(0.05f, 1.0f, 1.0f))});
            const float step = speed * world.params.dt;
            const uint32_t ball = bullet(world, glm::vec3(-1.0f - step * start / 50.0f, 0.2f, 0.0f), glm::vec3(speed, 0.0f, 0.0f));

            int  times = 0;
            bool was   = false;
            while (world[ball].position.x < 1.0f) {
                const float from = world[ball].position.x;
                world.step();
                const bool now = touches(world, trigger, ball);
                times += now && !was;
                was = now;
                if (now && from < -0.11f && world[ball].position.x > 0.11f) {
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

TEST("a trigger senses a fast body that ends a step in it only when the next step begins") {
    World world;
    Body plate;
    plate.motion  = Motion::Static;
    plate.trigger = true;
    const uint32_t trigger = world.add(plate, {boxPart(glm::vec3(0.05f, 1.0f, 1.0f))});
    const uint32_t ball    = bullet(world, glm::vec3(-1.0f, 0.0f, 0.0f), glm::vec3(60.0f, 0.0f, 0.0f));
    world.step();
    CHECK_NEAR(world[ball].position.x, 0.0f, 1e-4f);
    CHECK(!touches(world, trigger, ball));
    world.step();
    CHECK(touches(world, trigger, ball));
    world.step();
    CHECK(!touches(world, trigger, ball));
}

TEST("a fast body senses and is sensed only where both may, up to where a wall holds it, and never in a replay") {
    World world;
    const auto lane = [&](float z, Motion motion, bool trigger) {
        Body plate;
        plate.motion       = motion;
        plate.trigger      = trigger;
        plate.position     = glm::vec3(0.0f, 0.0f, z);
        plate.gravityScale = 0.0f;
        return world.add(plate, {boxPart(glm::vec3(1.0f, 0.01f, 1.0f))});
    };
    const uint32_t standing = lane(0.0f, Motion::Static, true);
    const uint32_t driven   = lane(3.0f, Motion::Kinematic, true);
    const uint32_t loose    = lane(6.0f, Motion::Dynamic, true);
    const uint32_t ignoring = lane(9.0f, Motion::Static, true);
    const uint32_t crate    = lane(12.0f, Motion::Dynamic, false);
    const uint32_t wall     = lane(15.0f, Motion::Static, false);
    const uint32_t shielded = lane(18.0f, Motion::Static, true);
    world[ignoring].layer        = 2;
    world[ignoring].collidesWith = 2;
    Body shield;
    shield.motion   = Motion::Static;
    shield.position = glm::vec3(0.0f, 0.5f, 18.0f);
    world.add(shield, {boxPart(glm::vec3(1.0f, 0.01f, 1.0f))});

    std::vector<uint32_t> balls;
    for (const float z : {0.0f, 3.0f, 6.0f, 9.0f, 12.0f, 15.0f, 18.0f}) {
        balls.push_back(bullet(world, glm::vec3(0.0f, 1.0f, z), glm::vec3(0.0f, -300.0f, 0.0f)));
    }
    // These two sense what they cross themselves: a loose crate, but not a Static wall.
    world[balls[4]].trigger = true;
    world[balls[5]].trigger = true;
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
    CHECK(world.stepper.touching().size() == 4u);
    CHECK(world.stepper.manifolds().empty());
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

TEST("each fast body is sensed by the triggers on its own way, among many of both, whichever starts first along the way they lie") {
    World world;
    constexpr int LANES = 40;
    std::vector<uint32_t> triggers;
    std::vector<uint32_t> balls;
    for (int lane = 0; lane < LANES; ++lane) {
        const float x = static_cast<float>(lane);
        Body plate;
        plate.motion       = lane % 2 ? Motion::Dynamic : Motion::Static;
        plate.gravityScale = 0.0f;
        plate.trigger      = true;
        // A wide one starts before the ball along x, a narrow one after it.
        plate.position = glm::vec3(lane % 4 < 2 ? x : x + 0.03f, 0.0f, 0.0f);
        triggers.push_back(world.add(plate, {boxPart(glm::vec3(lane % 4 < 2 ? 0.4f : 0.01f, 0.01f, 0.4f))}));
        balls.push_back(bullet(world, glm::vec3(x, 1.0f, 0.0f), glm::vec3(0.0f, -300.0f, 0.0f)));
        // Every third ball senses too.
        world[balls.back()].trigger = lane % 3 == 0;
    }
    world.step();
    int own = 0;
    for (int lane = 0; lane < LANES; ++lane) own += touches(world, triggers[lane], balls[lane]);
    // A ball that is a trigger does not sense a Static one.
    int sensed = 0;
    for (int lane = 0; lane < LANES; ++lane) sensed += lane % 2 == 1 || lane % 3 != 0;
    CHECK(own == sensed);
    CHECK(world.stepper.touching().size() == static_cast<size_t>(sensed));
}

TEST("a trigger made of triangles senses a fast body that crosses its surface from either side") {
    for (const float way : {1.0f, -1.0f}) {
        for (const float speed : {20.0f, 90.0f, 300.0f}) {
            int once = 0;
            for (int start = 0; start < 20; ++start) {
                World world;
                const uint32_t trigger = world.meshFloor(0.0f, 4.0f, 4);
                world[trigger].trigger = true;
                const float step = speed * world.params.dt;
                const uint32_t ball = bullet(world, glm::vec3(0.3f, -way * (1.0f + step * start / 20.0f), 0.2f), glm::vec3(0.0f, way * speed, 0.0f));
                int times = 0;
                bool was = false;
                while (world[ball].position.y * way < 1.0f) {
                    world.step();
                    const bool now = touches(world, trigger, ball);
                    times += now && !was;
                    was = now;
                }
                once += times == 1;
            }
            CHECK(once == 20);
        }
    }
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

TEST("a step names a trigger and a fast body exactly when the body starts in it or touches it on the way through") {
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
    int unseen  = 0;
    int untrue  = 0;
    for (int round = 0; round < 400; ++round) {
        World world;
        world.params.gravity = glm::vec3(0.0f);
        const float kind = unit(random);
        Body sensor;
        sensor.trigger  = true;
        sensor.rotation = turn();
        sensor.motion   = kind < -0.3f ? Motion::Static : kind < 0.3f ? Motion::Kinematic : Motion::Dynamic;
        if (sensor.motion != Motion::Static) sensor.linearVelocity = point(10.0f);
        sensor.angularDamping = 0.0f;
        sensor.linearDamping  = 0.0f;
        const std::vector<Part> sensed = {shape()};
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
        const std::vector<Part> own = {shape()};
        const uint32_t flying = world.add(thrown, own);
        world.step();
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
        unseen  += must && !named;
        untrue  += named && !may;
    }
    CHECK(crossed > 100);
    CHECK(unseen == 0);
    CHECK(untrue == 0);
}

TEST("a fast body that slides on a mesh floor is stopped at a wall of the same mesh, and at one of another") {
    for (const bool sameMesh : {true, false}) {
        World world;
        const TriangleMesh grid = gridMesh(10.0f, 4);
        std::vector<glm::vec3> floor;
        for (uint32_t t = 0; t < grid.triangleCount(); ++t) {
            glm::vec3 corner[3];
            grid.corners(t, corner);
            floor.insert(floor.end(), corner, corner + 3);
        }
        // The wall stands at x = 0.5 with its front toward the ball.
        std::vector<glm::vec3> wall;
        const glm::vec3 a(0.5f, -1.0f, -5.0f);
        const glm::vec3 b(0.5f, -1.0f, 5.0f);
        const glm::vec3 c(0.5f, 1.0f, -5.0f);
        const glm::vec3 d(0.5f, 1.0f, 5.0f);
        for (const glm::vec3& p : {a, b, c, c, b, d}) wall.push_back(p);
        if (sameMesh) {
            floor.insert(floor.end(), wall.begin(), wall.end());
            triangles(world, floor);
        } else {
            triangles(world, floor);
            triangles(world, wall);
        }
        // The ball rests on the floor, so the contact leaves it slightly inside the floor.
        const uint32_t ball = world.capsule(glm::vec3(0.0f, 0.05f, 0.2f), 0.05f, 0.0f);
        world[ball].canSleep = false;
        world.step(30);
        world[ball].linearVelocity = glm::vec3(60.0f, 0.0f, 0.0f);
        world.step();
        CHECK_NEAR(world[ball].position.x, 0.4625f, 0.01f);
        CHECK(world[ball].linearVelocity.x > 59.0f);
    }
}

TEST("a fast ball is stopped at a curb that is lower than its center") {
    // A curb 3 cm tall and 2 cm deep stands at x = 0. The balls pass it in one step, their centers never lower than its top.
    const auto quad = [](std::vector<glm::vec3>& points, glm::vec3 a, glm::vec3 b, glm::vec3 c, glm::vec3 d) {
        for (const glm::vec3& p : {a, b, c, a, c, d}) points.push_back(p);
    };
    for (const bool mesh : {true, false}) {
        for (const float radius : {0.05f, 0.1f}) {
            World world;
            if (mesh) {
                std::vector<glm::vec3> points;
                quad(points, {-10.0f, 0.0f, -5.0f}, {-10.0f, 0.0f, 5.0f}, {10.0f, 0.0f, 5.0f}, {10.0f, 0.0f, -5.0f});
                quad(points, {0.0f, 0.0f, -5.0f}, {0.0f, 0.0f, 5.0f}, {0.0f, 0.03f, 5.0f}, {0.0f, 0.03f, -5.0f});
                quad(points, {0.0f, 0.03f, -5.0f}, {0.0f, 0.03f, 5.0f}, {0.02f, 0.03f, 5.0f}, {0.02f, 0.03f, -5.0f});
                quad(points, {0.02f, 0.03f, -5.0f}, {0.02f, 0.03f, 5.0f}, {0.02f, 0.0f, 5.0f}, {0.02f, 0.0f, -5.0f});
                triangles(world, points);
            } else {
                world.floor(0.0f, glm::vec3(10.0f, 0.5f, 5.0f));
                Body curb;
                curb.motion   = Motion::Static;
                curb.position = glm::vec3(0.01f, 0.015f, 0.0f);
                world.add(curb, {boxPart(glm::vec3(0.01f, 0.015f, 5.0f))});
            }
            const uint32_t ball = world.capsule(glm::vec3(-0.5f, radius, 0.3f), radius, 0.0f);
            world[ball].canSleep = false;
            world.step(60);
            world[ball].position.x     = -0.5f;
            world[ball].linearVelocity = glm::vec3(100.0f, 0.0f, 0.0f);
            world.step();
            const glm::vec3& at = world[ball].position;
            CHECK_NEAR(glm::length(glm::vec2(at.x, at.y) - glm::vec2(0.0f, 0.03f)), 0.75f * radius, 2e-3f);
            CHECK(world[ball].linearVelocity.x > 99.0f);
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
TEST("a fast body of two parts stops as a whole when the first of them touches a thin floor") {
    // A dumbbell of two balls, one meter apart along X and the left one lower, falls onto a slab 2 cm thick.
    World world;
    slab(world, 0.0f);
    Body bell;
    bell.position        = glm::vec3(0.0f, 1.0f, 0.0f);
    bell.linearVelocity  = glm::vec3(0.0f, -300.0f, 0.0f);
    bell.linearDamping   = 0.0f;
    bell.freezeRotation  = true;
    world.params.gravity = glm::vec3(0.0f);
    const Part low  = capsulePart(0.05f, 0.0f, glm::vec3(-0.5f, -0.2f, 0.0f));
    const Part high = capsulePart(0.05f, 0.0f, glm::vec3(0.5f, 0.0f, 0.0f));
    const uint32_t body = world.add(bell, {low, high});
    world.step();
    // The core of the lower ball, three quarters its size, lies on the floor. The body stayed rigid and kept its velocity.
    CHECK_NEAR(world[body].position.y - 0.2f, 0.0375f, 1e-3f);
    CHECK(world[body].linearVelocity == glm::vec3(0.0f, -300.0f, 0.0f));
}

TEST("a thin rod that lands almost flat never passes its center through the floor") {
    // Seed 435 of the drop scenes in domain.cpp: a rod 1 cm thick and 7.6 m long lands a thousandth of a radian off flat. The contact at its lower end turns the rod and does not stop it, and its center then moves less than its core's radius a step.
    for (const bool mesh : {false, true}) {
        World world;
        world.params.dt = 0.001f;
        if (mesh) world.meshFloor(0.0f, 40.0f, 8);
        else world.floor();
        const uint32_t rod = world.capsule(glm::vec3(0.3f, 0.05f, 0.2f), 0.01f, 3.8f);
        world[rod].rotation       = glm::angleAxis(
            glm::half_pi<float>() + 0.001f,
            glm::vec3(0.0f, 0.0f, 1.0f)
        );
        world[rod].linearVelocity = glm::vec3(0.0f, -18.5f, 0.0f);
        world[rod].restitution    = 0.0f;
        float lowest = 1.0f;
        for (int i = 0; i < 1500; ++i) {
            world.step();
            lowest = std::min(lowest, world[rod].position.y);
        }
        CHECK(lowest > 0.0f);
        CHECK(world[rod].position.y > 0.75f * 0.01f);
        CHECK(world[rod].position.y < 0.01f);
        CHECK(glm::length(world[rod].linearVelocity) < 0.01f);
    }
}

TEST("a plank that lands on one end is held by the other as it swings down, on a box and on triangles") {
    // Two tumbling planks of 2 m that land on one end and swing the other down. The resting end touches the floor, the swinging end comes in from clear, and no corner may lie deeper than its distance from the skeleton.
    struct Drop {
        glm::quat rotation;
        float     height;
        glm::vec3 velocity;
        glm::vec3 spin;
    };
    const Drop drops[] = {
        {glm::quat(-0.511070132f, 0.59981364f, -0.609218001f, -0.0887933001f), 2.35660124f, {0.853475094f, -1.56187153f, 0.752630234f}, {1.9668957f, 1.52709496f, 3.18056703f}},
        {glm::quat(0.850614011f, 0.217327178f, 0.36141336f, -0.314014375f), 1.77515852f, {-0.979905128f, -0.154782534f, 0.745121717f}, {-7.05888033f, -11.3419971f, 5.29342747f}},
    };
    const glm::vec3 half(0.15f, 0.025f, 1.0f);
    for (const bool mesh : {false, true}) {
        for (const Drop& drop : drops) {
            World world;
            world.params.dt = 1.0f / 60.0f;
            Body ground;
            ground.motion      = Motion::Static;
            ground.friction    = 0.5f;
            ground.restitution = 0.0f;
            if (mesh) {
                world.meshes.push_back(gridMesh(40.0f, 1));
                Part triangles;
                triangles.shape = Shape::Triangles;
                triangles.mesh  = &world.meshes.back();
                world.add(ground, {triangles});
            } else {
                world.add(ground, {boxPart(glm::vec3(20.0f, 1.0f, 20.0f), glm::vec3(0.0f, -1.0f, 0.0f))});
            }
            Body plank;
            plank.friction        = 0.5f;
            plank.restitution     = 0.0f;
            plank.canSleep        = false;
            plank.rotation        = drop.rotation;
            plank.position        = glm::vec3(0.0f, drop.height, 0.0f);
            plank.linearVelocity  = drop.velocity;
            plank.angularVelocity = drop.spin;
            const uint32_t k = world.add(plank, {boxPart(half)});
            float deepest = 0.0f;
            for (int i = 0; i < 180; ++i) {
                world.step();
                for (int c = 0; c < 8; ++c) {
                    const glm::vec3 corner(c & 1 ? half.x : -half.x, c & 2 ? half.y : -half.y, c & 4 ? half.z : -half.z);
                    deepest = std::max(deepest, -(world[k].position + world[k].rotation * corner).y);
                }
            }
            CHECK(deepest < std::sqrt(3.0f) * half.y);
        }
    }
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
    // Seeds 242 and 389 of the fast scenes in domain.cpp: a part 30 to 400 times as long as it is thick lands on a floor end first or while turning. Held where its core touches, a corner of a box lies at most 0.98 of its half-thickness deep. When the skeleton already began inside, the hold lets the turn go on, and a square rod rolling on its edge brings a corner a little deeper. The bound tested is the full thickness.
    const std::vector<Part> longParts = {
        capsulePart(0.01f, 0.29f),
        boxPart(glm::vec3(0.01f, 0.3f, 0.01f)),
        capsulePart(0.01f, 3.8f)
    };
    for (const Part& part : longParts) {
        for (const bool mesh : {false, true}) {
            for (const float lean : {0.0f, 0.5f, 1.4f}) {
                World world;
                world.params.dt = 1.0f / 64.0f;
                if (mesh) world.meshFloor(0.0f, 40.0f, 8);
                else world.floor();
                const bool capsule = part.shape == Shape::Capsule;
                const float high   = (capsule ? part.halfHeight + part.radius : part.halfExtents.y) + 0.3f;
                Body body;
                body.position        = glm::vec3(0.3f, high, 0.2f);
                body.rotation        = glm::angleAxis(lean, glm::vec3(0.0f, 0.0f, 1.0f));
                body.linearVelocity  = glm::vec3(1.0f, -18.0f, 0.0f);
                body.angularVelocity = glm::vec3(0.0f, 0.0f, 3.0f);
                body.restitution     = 0.0f;
                const uint32_t rod = world.add(body, {part});
                const float thick = part.shape == Shape::Capsule ? part.radius : part.halfExtents.x;
                float deepest = 0.0f;
                for (int i = 0; i < 64; ++i) {
                    world.step();
                    const glm::mat3 turn = glm::mat3_cast(world[rod].rotation);
                    const float length = part.shape == Shape::Capsule ? part.halfHeight : part.halfExtents.y;
                    const glm::vec3 axis = turn[1] * length;
                    const float tilt   = std::fabs(turn[0].y) + std::fabs(turn[2].y);
                    const float across = part.shape == Shape::Capsule ? part.radius : thick * tilt;
                    deepest = std::max(deepest, std::fabs(axis.y) + across - world[rod].position.y);
                }
                CHECK(deepest < thick * 2.0f);
            }
        }
    }
}

TEST("a long rod that tips over far from the world's origin is not held above the ground, and gains no energy") {
    // Seed 450 of the drop scenes in domain.cpp: a rod 8 m long and 2 cm thick falls flat about its foot onto a grid. Its far end passes close beside one triangle as it falls onto the next, where a search by a safe distance at a time would stall short of the touch.
    World world;
    world.params.dt      = 1.0f / 64.0f;
    world.params.gravity = glm::vec3(0.0f, -20.0f, 0.0f);
    const HeightGrid grid(std::vector<float>(65 * 65, 0.0f), 65, 0.508522f);
    Body floor;
    floor.motion   = Motion::Static;
    floor.position = glm::vec3(-0x1.e9d45ep+9f, 0.0f, 0x1.e9d45ep+9f);
    Part face;
    face.shape = Shape::HeightGrid;
    face.grid  = &grid;
    const uint32_t ground = world.add(floor, {face});
    Body body;
    body.mass     = 1e9f;
    body.position = glm::vec3(-0x1.e9ceb2p+9f, 0x1.042314p+2f, 0x1.ea1576p+9f);
    body.rotation = glm::quat(0x1.2a845p-1f, 0x1.43bd46p-8f, 0x1.9fcf56p-1f, -0x1.69415ap-6f);
    const float radius     = 0x1.58106p-7f;
    const float halfHeight = 0x1.03b0ecp+2f;
    const uint32_t rod     = world.add(body, {capsulePart(radius, halfHeight)});
    for (const uint32_t index : {ground, rod}) {
        world[index].friction    = 0.9f;
        world[index].restitution = 1.0f;
    }
    world[rod].linearDamping  = 0.0f;
    world[rod].angularDamping = 0.0f;
    const double start = energyOf(world, rod);
    double most = start;
    // From the rod's center to the higher of its two ends.
    const auto toHigher = [&] {
        const glm::vec3 axis = world[rod].rotation * glm::vec3(0.0f, halfHeight, 0.0f);
        return axis.y > 0.0f ? axis : -axis;
    };
    bool landed = false;
    for (int s = 0; s < 160; ++s) {
        const glm::vec3 end      = toHigher();
        const glm::vec3 velocity = world[rod].linearVelocity + glm::cross(world[rod].angularVelocity, end);
        const bool lands = world[rod].position.y + end.y + velocity.y * world.params.dt <= radius;
        world.step();
        most = std::max(most, energyOf(world, rod));
        // The first step whose move carries the higher end to the ground must leave it there, and not hold it above.
        if (lands && !landed) CHECK(world[rod].position.y + toHigher().y <= radius + CONTACT_TOLERANCE);
        landed = landed || lands;
    }
    CHECK(landed);
    CHECK(most <= start * (1.0 + 1e-4));
}

TEST("a thin capsule whose ends move at MAX_SPEED is held where it first meets the ground") {
    // The search for where a core meets a surface is limited by how far the part moves and not by a fixed count. Here the ends of the thinnest part sweep 3 m in a step of MAX_DT, all that MAX_TURN allows, at the edge of the world.
    const float radius     = MIN_SIZE;
    const float halfHeight = 3.8f;
    // The shares of the height from which an end still reaches the ground.
    for (const float share : {0.15f, 0.6f, 0.97f}) {
        const float height = share * halfHeight * std::sin(MAX_TURN);
        for (const float yaw : {0.0f, 0.3f, 0.7854f}) {
            World world;
            world.params.dt      = MAX_DT;
            world.params.gravity = glm::vec3(0.0f);
            const HeightGrid grid(std::vector<float>(65 * 65, 0.0f), 65, 0.5f);
            Body floor;
            floor.motion   = Motion::Static;
            floor.position = glm::vec3(982.0f, 0.0f, 982.0f);
            Part face;
            face.shape = Shape::HeightGrid;
            face.grid  = &grid;
            world.add(floor, {face});
            // Along X, turned about Y by yaw, and spinning about the level axis across its length.
            const glm::quat turn = glm::angleAxis(yaw, glm::vec3(0.0f, 1.0f, 0.0f));
            Body body;
            body.position        = glm::vec3(982.13f, height, 982.07f);
            body.rotation        = turn * glm::angleAxis(glm::half_pi<float>(), glm::vec3(0.0f, 0.0f, 1.0f));
            body.angularVelocity = turn * glm::vec3(0.0f, 0.0f, 0.99f * MAX_SPEED / (halfHeight + radius));
            const uint32_t rod = world.add(body, {capsulePart(radius, halfHeight)});
            REQUIRE(unfit(world[rod], world.parts, world.params) == Unfit::None);
            world.step();
            const glm::vec3 axis = world[rod].rotation * glm::vec3(0.0f, halfHeight, 0.0f);
            const float lowest   = std::min((world[rod].position + axis).y, (world[rod].position - axis).y);
            // Its core, three quarters of its radius around its segment, touches the grid.
            CHECK_NEAR(lowest, 0.75f * radius, 0.5f * CONTACT_TOLERANCE);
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

TEST("a fast body that starts a step on a surface is stopped when it moves into it but not when it leaves") {
    // A face at y = 0, made of a mesh's triangles and of a grid's. A core of 2 cm starts 1 cm above it and heads down into it at 30 degrees, and then up and out of it.
    std::vector<Part> faces(2);
    TriangleMesh mesh = gridMesh(4.0f, 2);
    HeightGrid grid(std::vector<float>(9, 0.0f), 3, 2.0f);
    faces[0].shape = Shape::Triangles;
    faces[0].mesh  = &mesh;
    faces[1].shape = Shape::HeightGrid;
    faces[1].grid  = &grid;
    const Pose at{glm::vec3(0.0f), glm::mat3(1.0f)};
    for (const Part& face : faces) {
        for (const glm::vec3& start : {glm::vec3(0.3f, 0.01f, 0.2f), glm::vec3(-0.7f, 0.01f, 0.6f)}) {
            const glm::vec3 slope(1.0f, -std::tan(glm::radians(30.0f)), 0.0f);
            const glm::vec3 down = glm::normalize(slope) * 0.5f;
            const Part ball = capsulePart(0.02f / CORE_SIZE, 0.0f);
            Hold hold;
            std::vector<uint32_t> triangles;
            REQUIRE(meetCore(ball, glm::vec3(0.0f), Move{start, down}, true, face, at, hold, triangles));
            CHECK((start + down * hold.share).y > 0.0f);
            hold = Hold{};
            CHECK(
                !meetCore(
                    ball,
                    glm::vec3(0.0f),
                    Move{start, glm::vec3(down.x, -down.y, down.z)},
                    true,
                    face,
                    at,
                    hold,
                    triangles
                )
            );
        }
    }
}

TEST("a fast body that grazes a surface keeps its center in front of it, also far from the origin") {
    // The margin that keeps the center in front of the top must be measured across the path. Measured along a path that only grazes the top, it would be rounded away and let the next step carry the center through.
    for (const float far : {0.0f, 500.0f, 995.0f}) {
        const glm::vec3 middle(far, -far, far);
        const Part slab = boxPart(glm::vec3(4.0f, 1.0f, 4.0f));
        const Pose at{middle - glm::vec3(0.0f, 1.0f, 0.0f), glm::mat3(1.0f)};
        for (const float radius : {0.0075f, 0.075f, 0.75f}) {
            for (const float degrees : {0.2f, 0.5f, 1.0f, 2.0f, 5.0f, 20.0f}) {
                for (const float over : {0.25f, 0.5f, 0.95f}) {
                    const float slant = glm::radians(degrees);
                    const glm::vec3 way   = glm::vec3(std::cos(slant), -std::sin(slant), 0.0f);
                    const glm::vec3 start = middle + glm::vec3(-1.0f, over * radius, 0.3f);
                    const float path = std::min(2.0f * over * radius / std::sin(slant), 2.5f);
                    // On this path the center would not reach the top.
                    if (path * std::sin(slant) <= over * radius) continue;
                    Hold hold;
                    std::vector<uint32_t> triangles;
                    REQUIRE(
                        meetCore(
                            capsulePart(radius / CORE_SIZE, 0.0f),
                            glm::vec3(0.0f),
                            Move{start, way * path},
                            true,
                            slab,
                            at,
                            hold,
                            triangles
                        )
                    );
                    CHECK((start + way * path * hold.share).y > middle.y);
                }
            }
        }
    }
}
