// Fast bodies: a body whose part moves more than its core's radius a step is held where that core first meets what it would carry its skeleton through out of its front, of what it collides with and cannot push; its velocity is kept, but the pull of the share of its move it did not make.

#include <algorithm>
#include <cmath>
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

TEST("a small fast body is held at a thin floor, a mesh's or a box's, its velocity kept, and bounces off it") {
    for (const bool mesh : {true, false}) {
        World          world;
        const uint32_t ground = mesh ? world.meshFloor(0.0f, 10.0f, 4) : slab(world, 0.0f);
        const uint32_t ball   = bullet(world, glm::vec3(0.3f, 1.0f, 0.2f), glm::vec3(4.0f, -300.0f, 0.0f));
        world.step();
        // Where its core, three quarters its size, touched the floor.
        CHECK_NEAR(world[ball].position.y, 0.0375f, 1e-3f);
        CHECK(world[ball].linearVelocity == glm::vec3(4.0f, -300.0f, 0.0f));
        world.step(10);
        CHECK(world[ball].position.y > 0.0f);
        CHECK(world[ball].linearVelocity.y > 0.0f);
        (void)ground;
    }
}

TEST("a fast body held short of where the solve put it keeps the pull of only the share of its move it made: a ball falling onto a thin floor, a mesh's or a box's, leaves the held step with the energy it came in with, one rising into a thin ceiling with the speed it rose at less that share's pull, one sliding on a floor into a wall with no speed off it, and one pushed onto a thin floor with the speed of its push") {
    // 10 m/s down at 64 steps a second, from heights a step's fall carries its center past the floor: held where its core touches, a share of the way along that varies with the height. Kept at the speed the whole step's pull left, it gained up to its weight times the step's travel; held, it loses no more than its weight times g dt^2.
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
            // The share it moved, from where it began to where it is held, of the step's fall at its speed.
            const float share = (high - world[ball].position.y) / (10.0f * dt + 0.5f * pulled * dt);
            CHECK_NEAR(world[ball].linearVelocity.y, -10.0f - pulled * share, 0.05f * pulled);
            CHECK(energyOf(world, ball) <= before + 1e-6 * before);
            CHECK(energyOf(world, ball) >= before - static_cast<double>(world[ball].mass) * pulled * pulled);
        }
    }
    // 10 m/s up into a box's slab overhead: the pull slowed it, and held a share of the way it kept that share's slowing alone.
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
    // A ball resting on a floor, sent at 40 m/s into a wall a step's travel ahead: its floor held the step's pull, so none is taken back, and it leaves the wall with no speed off the floor.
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
    // A ball pushed down at 30 m/s by a kinematic slab its caller carries, onto a box's slab: the push is no pull, so only the share of a step's pull it did not travel is taken back, and it leaves the held step at the speed the press gave it, as the same push with no floor leaves it, less that.
    const auto pressed = [&](bool floor) {
        World world;
        world.params.dt = dt;
        if (floor) slab(world, 0.0f);
        const uint32_t ball = world.capsule(glm::vec3(0.3f, 0.3f, 0.2f), 0.05f, 0.0f);
        world[ball].restitution   = 0.0f;
        world[ball].linearDamping = 0.0f;
        // On the ball's top, handed where the step's move ends.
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

TEST("a small fast body rising through a mesh floor from below passes it, as its contacts let it") {
    World world;
    world.meshFloor(0.0f, 10.0f, 4);
    const uint32_t ball = bullet(world, glm::vec3(0.3f, -0.2f, 0.2f), glm::vec3(0.0f, 20.0f, 0.0f));
    world.step();
    CHECK_NEAR(world[ball].position.y, -0.2f + 20.0f * world.params.dt, 1e-3f);
}

TEST("a ball or a box as small as unfit takes or more rests on a mesh's or a box's floor touching it, at any pull") {
    // It rests no deeper than the pull over the contact's spring, 30 Hz, less on more than one triangle.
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

TEST("a ball or a box thrown down onto a seam of a mesh floor a little further than its core's radius a step is held on it and rests there") {
    // 10 cm across at one and a half core radii a step, 3.4 m/s, onto a seam: sunk past its center there, deeper than it reaches past either triangle's edge, no contact would push it.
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

TEST("a fast body sliding along a floor slides on, and one leaving a face it touches leaves it") {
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

TEST("a fast body whose core reaches a wall but whose center ends in front of it is not held: it ends where the solve put it") {
    // A mesh's, a box's or a capsule's, its surface at x = 0.
    for (const Shape shape : {Shape::Triangles, Shape::Box, Shape::Capsule}) {
        World world;
        if (shape == Shape::Triangles) {
            // In the plane x = 0, their fronts toward -X.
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
                // Lying along Z.
                wall.rotation = glm::angleAxis(glm::radians(90.0f), glm::vec3(1.0f, 0.0f, 0.0f));
                world.add(wall, {capsulePart(0.5f, 1.0f)});
            }
        }
        // A meter a step at the wall at x = 0, its center ending 2 cm in front of it: inside its core's 3.75 cm.
        const uint32_t ball = bullet(world, glm::vec3(-1.02f, 0.0f, 0.0f), glm::vec3(60.0f, 0.0f, 0.0f));
        world.step();
        CHECK_NEAR(world[ball].position.x, -0.02f, 1e-4f);
        CHECK_NEAR(world[ball].linearVelocity.x, 60.0f, 1e-3f);
    }
}

TEST("a fast box whose core already touches a floor as a step begins is held short of where its center would pass in, struck on a corner: its center never passes the floor's front") {
    // The domain's sweep, seed 21 of its fast scenes: a box 11 cm across at 48 m/s, 16 degrees down, its center a step before ending 2.7 cm over a slab, inside its core's 4 cm. The contact at its corner turns it rather than stopping it, and its center's path crosses the slab's top.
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

TEST("a fast ball as small as unfit takes or more, resting on a floor, is not stopped at a seam between its triangles or two boxes") {
    // Settled under gravity, so it rests a little into the floor; a seam at x = 0, met from two centimeters or less before it.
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
                // A meter a step: stopped, it would be where it began.
                CHECK(world[ball].position.x > 0.5f);
            }
        }
    }
}

TEST("a fast body sliding on a mesh is not stopped short where the floor falls away or steps up: over a crest, onto a plateau, up a step an eighth of its radius") {
    // Quads of two triangles meeting at x = 0: the second sloping 15 degrees down, flat after a 20 degree ramp up, or higher past a riser, under the quarter of its radius its core keeps clear.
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

                // Resting on the first quad 30 cm before the bend, then sent along it; on the ramp with no gravity, so it rests where it is put.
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

TEST("a fast body rolling over a mesh terrain is never thrown sideways by its triangles' edges") {
    // Rolling hills of cells half a meter by one, slopes of a few degrees; balls of 1 and 5 cm radius at 15 and 40 m/s, along X from rows across the hills.
    const auto height = [](float x, float z) {
        return 0.1f * std::sin(x * glm::two_pi<float>() / 8.0f) * std::cos(z * glm::two_pi<float>() / 10.4f);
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
    float sideways = 0.0f;
    for (const float z : {-1.3f, 0.3f, 2.1f}) {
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
                for (int i = 0; i < 60; ++i) {
                    world.step();
                    sideways = std::max(sideways, std::abs(world[ball].linearVelocity.z));
                }
            }
        }
    }
    CHECK(sideways < 3.0f);
}

TEST("a small fast body is held by a long thin triangle its center would pass through") {
    // A riser 20 m wide and 20 cm tall at x = 0.5, two triangles; balls of 1 to 4 cm radius at 100 m/s.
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

TEST("a rod falling end first into a mesh beside its seams, its end through the floor and its center not, is pushed back out, neither let through nor held there") {
    // Its end goes a step's fall through, past every seam's reach; its center never passes, so the triangle it stands over pushes it out.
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
    // Lying on the floor, rolling on as it may: its core clear of it, and not falling.
    CHECK(world[rod].position.y > 0.75f * 0.05f);
    CHECK(std::fabs(world[rod].linearVelocity.y) < 0.1f);
}

TEST("a fast body meeting a triangle and a wall ends alike whichever is handed in first, or comes first in their mesh") {
    // A 4 cm triangle tilted 10 degrees at x = 0.5, and in front of it a wall: a box, or two triangles of the same mesh.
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

TEST("a fast body is not stopped short of a triangle it would pass through where the sphere reaches its plane off it") {
    // The same 4 cm triangle, alone: the sphere reaches its plane 30 cm before it, beside it.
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

TEST("a fast body is held by a post its core would meet, and passes one its core misses") {
    // A post 10 cm in radius, and balls 5 cm in radius at 120 m/s, two meters a step: one straight at it, one whose core grazes it, one whose core passes 6 cm off it.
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

TEST("a fast body meeting two faces at once is held there, its velocity kept, whichever id each has") {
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
        // Diagonally into the corner, so its core meets the floor and the wall at one distance.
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

TEST("only what a fast body would collide with and does not push stops it: static, kinematic or another end's, and never a trigger") {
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

TEST("a fast body sliding on a mesh's floor is held at a wall of the same mesh, as at a wall of its own") {
    for (const bool sameMesh : {true, false}) {
        World world;
        const TriangleMesh grid = gridMesh(10.0f, 4);
        std::vector<glm::vec3> floor;
        for (uint32_t t = 0; t < grid.triangleCount(); ++t) {
            glm::vec3 corner[3];
            grid.corners(t, corner);
            floor.insert(floor.end(), corner, corner + 3);
        }
        // At x = 0.5, its front toward the ball.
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
        // Resting on the floor, so its contact holds it a little into it.
        const uint32_t ball = world.capsule(glm::vec3(0.0f, 0.05f, 0.2f), 0.05f, 0.0f);
        world[ball].canSleep = false;
        world.step(30);
        world[ball].linearVelocity = glm::vec3(60.0f, 0.0f, 0.0f);
        world.step();
        CHECK_NEAR(world[ball].position.x, 0.4625f, 0.01f);
        CHECK(world[ball].linearVelocity.x > 59.0f);
    }
}

TEST("a fast body is held at a curb lower than its center, a mesh's or a box's, where its core meets the curb's edge") {
    // A curb 3 cm tall and 2 cm deep at x = 0; balls of 5 and 10 cm resting at x = -0.5, sent at 100 m/s: past it in a step, its center never lower than its top.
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

TEST("a fast bouncy ball dropped on a floor, a mesh's or a box's, bounces as its restitution says") {
    // A 5 cm ball with restitution 0.9 from 5 m, at 64 steps a second, about 10 m/s when it lands: its center crosses the floor in its last step from most heights, the case the hold meets.
    for (const bool mesh : {true, false}) {
        for (int k = 0; k < 8; ++k) {
            World world;
            world.params.dt = 1.0f / 64.0f;
            if (mesh) {
                world.meshFloor();
            } else {
                world.floor();
            }
            const uint32_t ball = world.capsule(
                glm::vec3(0.3f, 5.0f + 0.013f * static_cast<float>(k), 0.2f),
                0.05f,
                0.0f
            );
            world[ball].restitution   = 0.9f;
            world[ball].linearDamping = 0.0f;
            float apex    = 0.0f;
            bool  rebound = false;
            for (int i = 0; i < 200; ++i) {
                world.step();
                rebound = rebound || world[ball].linearVelocity.y > 0.0f;
                if (rebound) apex = std::max(apex, world[ball].position.y);
            }
            CHECK(apex > 3.0f);
        }
    }
}

TEST("a fast ball rolling over hills keeps its pace: under one step in twenty held to under half its path") {
    // Rolling hills of cells half a meter by one, 5 and 20 cm high over 8 m; balls of 1 and 5 cm at 15 and 40 m/s, along X.
    int steps = 0;
    int held  = 0;
    for (const float amplitude : {0.05f, 0.2f}) {
        const auto height = [&](float x, float z) {
            const float across = std::sin(x * glm::two_pi<float>() / 8.0f);
            const float along  = std::cos(z * glm::two_pi<float>() / 10.4f);
            return amplitude * across * along;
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
        for (const float radius : {0.01f, 0.05f}) {
            for (const float speed : {15.0f, 40.0f}) {
                World world;
                triangles(world, points);
                const uint32_t ball = world.capsule(
                    glm::vec3(-20.0f, height(-20.0f, 0.3f) + radius, 0.3f),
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
                    ++steps;
                    held += glm::length(world[ball].position - from) < 0.5f * path;
                }
            }
        }
    }
    CHECK(held * 20 < steps);
}

TEST("a fast body of two parts is held where the first of its cores to touch a thin floor touches it, the other part held with it") {
    // A dumbbell: two balls of 5 cm a meter apart along X, the left one lower, falling at 300 m/s onto a 2 cm slab.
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
    // The lower ball's core, three quarters its size, on the floor; the body kept rigid and its velocity kept.
    CHECK_NEAR(world[body].position.y - 0.2f, 0.0375f, 1e-3f);
    CHECK(world[body].linearVelocity == glm::vec3(0.0f, -300.0f, 0.0f));
}

TEST("a thin rod landing all but flat on one end, faster than its core's radius a step, never passes its center through the floor: held on, it is swept while its contacts reach past its core") {
    // The domain's sweep, seed 435 of its drop scenes: a rod 1 cm thick and 7.6 m long at 18.5 m/s, a thousandth of a radian off flat. Its core held on the floor, the contact at its lower end turns it rather than stops it, and its center moves in less than its core's radius a step.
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

TEST("a long part landing end first or tumbling, faster than its thickness a step, on a floor of triangles or a box, never ends deeper in it than its thickness: held where its core first meets the floor") {
    // The domain's sweep, seeds 242 and 389 of its fast scenes: a part 30 to 400 times as long as it is thick, end first or turning onto a floor. A core about its center alone left its end to land as deep as its speed carried it, 0.2 m to 3.4 m here, and its contact threw it back out faster than it came. Held where its core touches, a box's corner lies up to 0.98 of its half-thickness in (its corner sqrt 3 of it from its skeleton, its core three quarters); where its skeleton began already in, the hold keeps the center alone and lets its turn go on, which a square rod rolling on its edge carries a corner a little further in: 1.28 of its half-thickness here, so the bound is its thickness, twice that.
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

TEST("a long rod tipping over onto a grid far out is held where its far end meets the grid, not short of it, and makes no energy") {
    // The domain's sweep, seed 450 of its drop scenes: an 8 m rod 2 cm thick, standing a twentieth of a radian off upright 980 m out, falls flat about its foot onto a grid of half-meter cells. Its far end passes beside one triangle as it falls onto the next, and the search for where its core meets that triangle crawls: cut off at Box2D's 20 steps, it held the rod 9 cm short three steps running, and the speed each hold kept made 7 % of its energy.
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
    const uint32_t rod = world.add(body, {capsulePart(0x1.58106p-7f, 0x1.03b0ecp+2f)});
    for (const uint32_t index : {ground, rod}) {
        world[index].friction    = 0.9f;
        world[index].restitution = 1.0f;
    }
    world[rod].linearDamping  = 0.0f;
    world[rod].angularDamping = 0.0f;
    const double start = energyOf(world, rod);
    double most = start;
    for (int s = 0; s < 160; ++s) {
        world.step();
        most = std::max(most, energyOf(world, rod));
    }
    CHECK(most <= start * (1.0 + 1e-4));
}

TEST("a capsule as thin as unfit takes, its ends spun at MAX_SPEED onto a grid at the world's edge, is held where its core first meets the grid, neither short nor past") {
    // The search for where a core meets a surface is bound by what it searches, the move over the slack, not by a count: at the domain's corners, the thinnest part's ends swept 4.2 m in a step at MAX_DT, all the turn MAX_TURN lets the spin make, it still meets the touch, at any height that turn reaches and over any seam.
    const float radius     = MIN_SIZE;
    const float halfHeight = 3.8f;
    for (const float height : {0.5f, 2.0f, 3.3f}) {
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
            // Lying along x turned about y by yaw, spun about the level axis across it.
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
            // Its core, three quarters of its radius about its segment, touching the grid.
            CHECK_NEAR(lowest, 0.75f * radius, 0.5f * CONTACT_TOLERANCE);
        }
    }
}

TEST("a rod falling end first onto a mesh's crest, its center over neither face, is pushed off it and lies down, never held there gaining speed") {
    // Two faces sloping one in five down from a crest along Z; a capsule 5 cm thick and 1.1 m long standing on end over the crest, at 18 m/s: its core reaches both faces from in front, so they push it.
    World world;
    const float w = 2.0f;
    const float l = 2.0f;
    const glm::vec3 a(-w, -0.2f * w, -l), b(0.0f, 0.0f, -l), c(-w, -0.2f * w, l), d(0.0f, 0.0f, l);
    const glm::vec3 e(w, -0.2f * w, -l), f(w, -0.2f * w, l);
    triangles(world, {a, c, b, b, c, d, b, d, e, e, d, f});
    const uint32_t rod = world.capsule(glm::vec3(0.0f, 0.6f, 0.0f), 0.05f, 0.5f);
    world[rod].linearVelocity = glm::vec3(0.0f, -18.0f, 0.0f);
    world[rod].restitution    = 0.0f;
    world.step(180);
    CHECK(glm::length(world[rod].linearVelocity) < 1.0f);
    CHECK(world[rod].position.y > -0.2f * std::fabs(world[rod].position.x));
}

TEST("a body its caller carries meets what it reaches as the step carries it: a 1 cm ball before a kinematic slab moved at it is pushed, never passed through, and a box on a rising platform stays on it") {
    // Handed where the step's move ends, with the velocity that carries it there, as Motion::Kinematic asks.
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

TEST("a body its caller carries wakes what its move reaches: a ball or a capsule asleep on a floor, a kinematic slab driven into it at up to 300 m/s, is pushed ahead, never passed into") {
    // Asleep, a wall to the solve: the slab, found where its move began, touched nothing yet, and woke nothing.
    for (const float speed : {5.0f, 18.0f, 300.0f}) {
        for (const float halfHeight : {0.0f, 0.3f}) {
            World world;
            // Long enough that the fastest slab's 20 steps keep it over the floor.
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
                // Its segment's back end ahead of the slab's front, and lying on the floor, not pressed into it.
                CHECK(world[lying].position.x - halfHeight > world[s].position.x + 0.3f);
                CHECK(world[lying].position.y > 0.5f * radius);
            }
        }
    }
}

TEST("a body its caller turns fast meets what the crest of its arc reaches, asleep or awake: a paddle turned one or three radians a step through a ball near its tip") {
    // Its bound where it began and where it ended leaves the crest of its arc out by its reach times one less the half turn's cosine: 37 cm of a paddle reaching 3 m turned a radian. Three is past MAX_TURN, which holds only a Dynamic body.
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
            // Half a step's turn short of the ball, and clear of it.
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

TEST("a fast body's core touching a mesh's or a grid's face as it starts is met short of where its center would pass in, and one leaving the face is not") {
    // A face at y = 0, as a mesh's triangles and as a grid's; a core of 2 cm, its center 1 cm over it, headed down into it at 30 degrees, then up out of it.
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

TEST("a fast body's core grazing a slab's top as it starts, far out, is met with its center still in front of the top, not on it") {
    // Its hair short of the top is across the path, not along it: along a grazing path it would round away and leave the center on the top's plane, which the next step's touching start lets through.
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
                    // Its center would not reach the top.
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
