// The solver and how it moves bodies: gravity and damping, resting and stacking, bouncing, being pushed out of an overlap, friction, mass, and the bodies that do not move.

#include <algorithm>
#include <cmath>
#include <limits>
#include <random>
#include <vector>

#include <glm/gtc/constants.hpp>

#include "vkm_physics/detail/mass_model.h"
#include "vkm_physics/detail/solver.h"
#include "vkm_physics/tolerance.h"

#include "vkm_test/check.h"
#include "world.h"

using namespace Vkm::Physics;
using namespace Vkm::PhysicsTest;

namespace {

Body flown(Body body, float seconds, float hertz) {
    World world;
    world.params.dt = 1.0f / hertz;
    const uint32_t index = world.add(body, {boxPart(glm::vec3(0.5f))});
    world.step(static_cast<int>(std::lround(seconds * hertz)));
    return world[index];
}

uint32_t slope(World& world, float degrees, const glm::vec3& axis) {
    Body body;
    body.motion   = Motion::Static;
    body.rotation = glm::angleAxis(glm::radians(degrees), glm::normalize(axis));
    body.position = body.rotation * glm::vec3(0.0f, -0.5f, 0.0f);
    return world.add(body, {boxPart(glm::vec3(20.0f, 0.5f, 20.0f))});
}

float slid(float degrees, const glm::vec3& axis, float boxFriction = 0.5f, float slopeFriction = 0.5f) {
    World           world;
    const uint32_t  ground = slope(world, degrees, axis);
    const glm::quat tilt   = world[ground].rotation;
    const uint32_t  box    = world.box(tilt * glm::vec3(0.0f, 0.5f, 0.0f));
    world[box].rotation    = tilt;
    world[box].canSleep    = false;
    world[box].friction    = boxFriction;
    world[ground].friction = slopeFriction;
    const glm::vec3 start = world[box].position;
    world.step(120);
    return glm::length(world[box].position - start);
}

float rebound(float dropSpeed, float ballRestitution, float floorRestitution, float above = 0.01f) {
    World          world;
    const uint32_t ground = world.floor();
    const uint32_t ball   = world.capsule(glm::vec3(0.0f, 0.5f + above, 0.0f), 0.5f, 0.0f);

    world[ground].restitution      = floorRestitution;
    world[ball].restitution        = ballRestitution;
    world[ball].linearVelocity     = glm::vec3(0.0f, -dropSpeed, 0.0f);
    world[ball].linearDamping      = 0.0f;
    float fastest = 0.0f;
    for (int i = 0; i < 30; ++i) {
        world.step();
        fastest = std::max(fastest, world[ball].linearVelocity.y);
    }
    return fastest;
}

} // namespace

TEST("gravity and damping act the same at any step length") {
    Body falling;
    falling.linearDamping = 0.0f;
    for (const float hertz : {60.0f, 120.0f, 240.0f}) {
        CHECK_NEAR(flown(falling, 1.0f, hertz).linearVelocity.y, -9.81f, 1e-3f);
    }
    falling.gravityScale = 0.5f;
    CHECK_NEAR(flown(falling, 1.0f, 60.0f).linearVelocity.y, -4.905f, 1e-3f);
    falling.gravityScale = 0.0f;
    CHECK(flown(falling, 1.0f, 60.0f).linearVelocity == glm::vec3(0.0f));

    // With a damping of 0.5 per second, e^-0.5 of the speed is left after one second, at any step length.
    Body drifting;
    drifting.gravityScale    = 0.0f;
    drifting.linearDamping   = 0.5f;
    drifting.angularDamping  = 0.5f;
    drifting.linearVelocity  = glm::vec3(10.0f, 0.0f, 0.0f);
    drifting.angularVelocity = glm::vec3(0.0f, 10.0f, 0.0f);
    for (const float hertz : {60.0f, 120.0f, 240.0f}) {
        const Body after = flown(drifting, 1.0f, hertz);
        CHECK_NEAR(after.linearVelocity.x, 10.0f * std::exp(-0.5f), 0.1f);
        CHECK_NEAR(glm::length(after.angularVelocity), 10.0f * std::exp(-0.5f), 0.1f);
    }
}

TEST("a body's acceleration speeds it up as gravity does: against gravity it stays still, and sideways it goes a t^2 / 2") {
    Body body;
    body.linearDamping = 0.0f;
    body.acceleration  = glm::vec3(0.0f, 9.81f, 0.0f);
    const Body still = flown(body, 1.0f, 60.0f);
    CHECK(still.position == body.position);
    CHECK(still.linearVelocity == glm::vec3(0.0f));

    // The same to the bit as a body that gravity pulls that way, which sub-steps of h take a t h / 2 past a t^2 / 2 in a second.
    const float a = 3.0f;
    body.acceleration.x = a;
    const Body pushed = flown(body, 1.0f, 60.0f);
    World pulled;
    pulled.params.gravity = glm::vec3(a, 0.0f, 0.0f);
    Body loose = body;
    loose.acceleration = glm::vec3(0.0f);
    const uint32_t fallen = pulled.add(loose, {boxPart(glm::vec3(0.5f))});
    pulled.step(60);
    CHECK(pushed.position == pulled[fallen].position);
    CHECK(pushed.linearVelocity == pulled[fallen].linearVelocity);
    const float h = pulled.params.dt / static_cast<float>(pulled.params.subSteps);
    CHECK_NEAR(pushed.position.x, 0.5f * a, a * h);
}

TEST("a box rests on a floor without drifting or shaking") {
    World          world;
    world.floor();
    const uint32_t box = world.box(glm::vec3(0.0f, 0.5f, 0.0f));
    world[box].canSleep = false;
    world.step(60);
    const Body settled = world[box];
    world.step(120);
    // No deeper than the contact's spring gives.
    CHECK_NEAR(world[box].position, settled.position, 1e-6f);
    CHECK_NEAR(world[box].position.y, 0.5f, 0.001f);
    CHECK(tiltDegrees(world[box]) < 0.05f);
    CHECK(glm::length(world[box].linearVelocity) < 1e-5f);
}

TEST("a square stack of crates does not move while it stands awake for a minute") {
    for (int place = 0; place < 4; ++place) {
        World world;
        world.params.dt = place % 2 == 0 ? 1.0f / 60.0f : 1.0f / 128.0f;
        world.floor(0.0f, glm::vec3(100.0f, 1.0f, 100.0f));
        const float at = static_cast<float>(place);
        std::vector<uint32_t> tower;
        for (int i = 0; i < 8; ++i) {
            const uint32_t crate = world.box(glm::vec3(0.07f * at, 0.5f + static_cast<float>(i) + 0.0005f * static_cast<float>(i + 1), 0.11f * at));
            world[crate].rotation = glm::angleAxis(0.3f * at, glm::vec3(0.0f, 1.0f, 0.0f));
            world[crate].canSleep = false;
            tower.push_back(crate);
        }
        const int second = place % 2 == 0 ? 60 : 128;
        world.step(5 * second);
        std::vector<glm::vec3> set;
        for (const uint32_t crate : tower) set.push_back(world[crate].position);
        world.step(60 * second);
        for (size_t c = 0; c < tower.size(); ++c) CHECK(glm::length(world[tower[c]].position - set[c]) < CONTACT_TOLERANCE);
    }
}

TEST("a tall stack of boxes stands without sliding or leaning") {
    for (const float turn : {0.0f, 45.0f}) {
        World                 world;
        world.floor();
        std::vector<uint32_t> tower;
        for (int i = 0; i < 8; ++i) {
            const uint32_t box = world.box(glm::vec3(0.0f, 0.5f + i * 1.0f, 0.0f));
            world[box].rotation = glm::angleAxis(glm::radians(turn * i), glm::vec3(0.0f, 1.0f, 0.0f));
            world[box].canSleep = false;
            tower.push_back(box);
        }
        world.step(300);
        float drift = 0.0f;
        float tilt  = 0.0f;
        for (const uint32_t box : tower) {
            drift = std::max(drift, glm::length(glm::vec2(world[box].position.x, world[box].position.z)));
            tilt  = std::max(tilt, tiltDegrees(world[box]));
        }
        CHECK(drift < 0.02f);
        CHECK(tilt < 1.0f);
        CHECK_NEAR(world[tower.back()].position.y, 7.5f, 0.05f);
    }
}

TEST("the top of a stack placed with gaps between its crates never falls below where it comes to rest, alone or against a wall") {
    // A contact found only once its gap was crossed let each crate fall into the one below for a step, and the top fell past its rest by all of their falls. A wall that the crates touch at their sides bears none of them.
    for (const bool wall : {false, true}) {
        for (const float gap : {0.0f, 0.0005f, 0.002f}) {
            World world;
            world.floor();
            if (wall) {
                Body side;
                side.motion   = Motion::Static;
                side.position = glm::vec3(0.1999f, 1.0f, 0.0f);
                world.add(side, {boxPart(glm::vec3(0.1f, 1.0f, 0.5f))});
            }
            uint32_t top = 0;
            for (int i = 0; i < 8; ++i) {
                const float y = 0.1f + (0.2f + gap) * static_cast<float>(i) + gap;
                top = world.box(glm::vec3(0.0f, y, 0.0f), glm::vec3(0.1f));
            }
            float lowest = world[top].position.y;
            for (int i = 0; i < 120 && !world[top].sleeping; ++i) {
                world.step();
                lowest = std::min(lowest, world[top].position.y);
            }
            REQUIRE(world[top].sleeping);
            CHECK(world[top].position.y - lowest < CONTACT_TOLERANCE);
        }
    }
}

TEST("a contact bounces by the larger restitution of its two bodies, and only when it came in faster than RESTITUTION_THRESHOLD") {
    const float fast = 6.0f;
    CHECK(rebound(fast, 0.8f, 0.0f) > 0.7f * fast);
    CHECK(rebound(fast, 0.8f, 0.0f) < 0.9f * fast);
    CHECK(rebound(fast, 0.0f, 0.8f) > 0.7f * fast);
    CHECK(rebound(fast, 0.0f, 0.0f) < 0.1f);
    CHECK(rebound(RESTITUTION_THRESHOLD * 0.5f, 1.0f, 1.0f) < 0.1f);
    // The ball touches as the step begins and came in under the threshold. The speed that one step of gravity adds must not turn that into a bounce.
    CHECK(rebound(RESTITUTION_THRESHOLD * 0.9f, 1.0f, 1.0f, -CONTACT_TOLERANCE) < 0.1f);
}

TEST("a rod that lands on one end while the other end rises gains no energy") {
    // By Poisson's law this leaves (1 - e^2) / 2 P^T A P less energy than came in. If each point bounced back its own approach instead, a uniform rod whose ends come in at -a and +c would leave with m c (a - c) / 6 more.
    const float landing = 4.0f;
    for (const bool box : {false, true}) {
        for (const float restitution : {1.0f, 0.95f, 0.5f}) {
            for (const float rising : {0.0f, 1.0f, 2.0f, 3.0f, 3.9f}) {
                World world;
                world.params.gravity = glm::vec3(0.0f);
                const uint32_t ground = world.floor();
                // The rod lies along X, a tenth of a millimeter inside the floor, so both ends touch as the step begins.
                const float radius = 0.05f;
                const float half   = 0.5f;
                const glm::vec3 at(0.0f, radius - 1e-4f, 0.0f);
                const glm::vec3 sides(half, radius, radius);
                const uint32_t rod    = box ? world.box(at, sides) : world.capsule(at, radius, half);
                const glm::quat lying = glm::angleAxis(glm::half_pi<float>(), glm::vec3(0.0f, 0.0f, 1.0f));
                if (!box) world[rod].rotation = lying;
                for (const uint32_t index : {ground, rod}) {
                    world[index].friction    = 0.0f;
                    world[index].restitution = restitution;
                }
                // Its end at -X comes in at the landing speed, and its end at +X rises at the other speed.
                world[rod].linearVelocity  = glm::vec3(0.0f, 0.5f * (rising - landing), 0.0f);
                world[rod].angularVelocity = glm::vec3(0.0f, 0.0f, 0.5f * (rising + landing) / half);
                const double start = energyOf(world, rod);
                double most = 0.0;
                for (int s = 0; s < 10; ++s) {
                    world.step();
                    most = std::max(most, energyOf(world, rod));
                }
                CHECK(most <= start * (1.0 + 1e-5));
            }
        }
    }
}

TEST("a rod hundreds of times longer than it is thick gains no energy when it bounces on its end") {
    // The rod turns 1e5 times more easily about its length than across it, so a push at one corner changes the approach at the others. Solved one point at a time, the passes left it more energy than came in.
    const glm::vec3 half(0.0105f, 4.64f, 0.0105f);
    struct Landing {
        float lean;
        float across;
        int   points;
    };
    for (const Landing landing : {Landing{0.0f, 0.0f, 4}, Landing{1e-3f, 3e-4f, 4}, Landing{0.05f, 0.0f, 2}, Landing{0.117f, 0.0f, 2}}) {
        World world;
        world.params.gravity = glm::vec3(0.0f);
        const uint32_t ground = world.floor();
        // The rod leans about Z, so the corners of its end at -X touch first, and leans about X by across. It starts a tenth of a millimeter inside the floor.
        const glm::quat leaning = glm::angleAxis(landing.lean, glm::vec3(0.0f, 0.0f, 1.0f));
        const glm::quat turn    = leaning * glm::angleAxis(landing.across, glm::vec3(1.0f, 0.0f, 0.0f));
        float lowest = 0.0f;
        for (const float x : {-half.x, half.x}) {
            for (const float z : {-half.z, half.z}) {
                lowest = std::min(lowest, (turn * glm::vec3(x, -half.y, z)).y);
            }
        }
        const uint32_t rod = world.box(glm::vec3(0.0f, -lowest - 1e-4f, 0.0f), half);
        world[rod].rotation = turn;
        for (const uint32_t index : {ground, rod}) {
            world[index].friction    = 0.0f;
            world[index].restitution = 1.0f;
        }
        // Without damping, which would hide any energy made.
        world[rod].linearDamping  = 0.0f;
        world[rod].angularDamping = 0.0f;
        world[rod].linearVelocity = glm::vec3(0.0f, -5.0f, 0.0f);
        const double start = energyOf(world, rod);
        world.step();
        const ContactManifold* touching = manifoldOf(world, ground, rod);
        REQUIRE(touching != nullptr);
        CHECK(touching->count == landing.points);
        double most = energyOf(world, rod);
        for (int s = 0; s < 9; ++s) {
            world.step();
            most = std::max(most, energyOf(world, rod));
        }
        CHECK(most <= start * (1.0 + 1e-5));
    }
}

TEST("a capsule almost as long as the limit gains no energy as it bounces from end to end") {
    // Seed 959 of the drop scenes in domain.cpp: a capsule 47 m long with a radius of 6 cm, near MAX_INERTIA_SPREAD. With one inertia matrix in world space, rounding lost part of the inertia across its length, and its bounces made energy.
    World world;
    world.params.dt      = 0.001f;
    world.params.gravity = glm::vec3(0.0f, -20.0f, 0.0f);
    const uint32_t ground = world.floor(0.0f, glm::vec3(0x1.79738ap+6f, 0x1.47ae14p-7f, 0x1.79738ap+6f));
    const uint32_t pole   = world.capsule(
        glm::vec3(0.0f, 0x1.da1ab2p+2f, -0x1.e839fp-8f),
        0x1.f7882cp-5f,
        0x1.7877c6p+4f
    );
    world[pole].rotation = glm::quat(-0x1.f350a8p-2f, 0x1.ad7a0ap-4f, 0x1.625f46p-2f, -0x1.96dd24p-1f);
    for (const uint32_t index : {ground, pole}) {
        world[index].friction    = 0.0f;
        world[index].restitution = 1.0f;
    }
    world[pole].linearDamping  = 0.0f;
    world[pole].angularDamping = 0.0f;
    const double start = energyOf(world, pole);
    double most = start;
    for (int s = 0; s < 3000; ++s) {
        world.step();
        most = std::max(most, energyOf(world, pole));
    }
    CHECK(most <= start * (1.0 + 1e-4));
}

TEST("a crate that a kinematic slab strikes leaves it no faster than the two came together") {
    // Seed 1650 of the struck scenes in domain.cpp. A pass changes the crate's velocity by less than the spacing of a float at that speed: in float the change was rounded away while its impulse was kept, so the next pass pushed again. The bound is sixteen roundings of the speed, 2^-20 of it.
    World world;
    world.params.gravity = glm::vec3(0.0f);
    world.params.dt      = 0.001f;
    // To the last bit, because the test is about rounding.
    const glm::vec3 half(0x1.34e278p-2f, 0x1.34e278p-3f, 0x1.34e278p-2f);
    const float small    = 0x1.0d2ffap-3f;
    const uint32_t crate = world.box(glm::vec3(0.0f, 0x1.ed73bep-9f, -0x1.b8774ep-10f), half, 0x1.d86714p-1f);
    world[crate].restitution    = 1.0f;
    world[crate].linearDamping  = 0.0f;
    world[crate].angularDamping = 0.0f;
    Body driven;
    driven.motion         = Motion::Kinematic;
    driven.position       = glm::vec3(-half.x - small - 1e-4f, 0.0f, 0.0f);
    driven.linearVelocity = glm::vec3(2.0f, 0.0f, 0.0f);
    const uint32_t slab = world.add(driven, {boxPart(glm::vec3(small, 2.0f * half.x, 2.0f * half.x))});
    for (int s = 0; s < 4; ++s) {
        world[slab].position += world[slab].linearVelocity * world.params.dt;
        world.step();
    }
    const float leaving = world[crate].linearVelocity.x - world[slab].linearVelocity.x;
    CHECK(leaving > 1.9f);
    CHECK(leaving <= 2.0f * (1.0f + 0x1p-20f));
}

TEST("a body that strikes again right after it landed gains no energy") {
    // Seed 2046 of the fast scenes in domain.cpp: a cube of 2 cm and 1e9 kg lands at 977 m/s on a log. In the step after its bounce, its turn brings a point on another edge into the log at 3.3 m/s. Started from the push carried from the landing, the contact threw the point out at 68 m/s. Rounding a speed changes its energy by up to a float's epsilon of it a sub-step, so a gain of more than 1e-5 in a step counts as energy made.
    for (const bool bouncing : {true, false}) {
        World world;
        world.params.gravity = glm::vec3(0.0f);
        world.params.dt      = 0x1.111112p-9f;
        // To the last bit, as they were one step before it lands.
        Body log;
        log.motion      = Motion::Static;
        log.position    = glm::vec3(0.0f, -0x1.47ae14p-7f, 0.0f);
        log.rotation    = glm::quat(0x1.6a09e6p-1f, 0x1.180788p-1f, 0.0f, 0x1.caef9ap-2f);
        log.restitution = bouncing ? 0.2f : 0.0f;
        world.add(log, {capsulePart(0x1.47ae14p-7f, 0x1.f2feb8p+9f)});
        Body cube;
        cube.mass            = 1e9f;
        cube.friction        = 2.0f;
        cube.restitution     = 0.95f;
        cube.position        = glm::vec3(0x1.e890bp-26f, 0x1.3b967p-2f, 0x1.8e43ap-26f);
        cube.rotation        = glm::quat(0x1.a728acp-1f, -0x1.0a90aep-2f, 0x1.e149fep-3f, 0x1.c2f326p-2f);
        cube.linearVelocity  = glm::vec3(-0x1.7a0d7cp-14f, -0x1.e8c5p+9f, -0x1.35cbd6p-14f);
        cube.angularVelocity = glm::vec3(-0x1.79c57p-8f, -0x1.09ebb4p-7f, -0x1.2ffd3p-11f);
        const uint32_t index = world.add(cube, {boxPart(glm::vec3(0x1.58106p-7f))});
        for (int s = 0; s < 6; ++s) {
            // The landing bounces. The strike after it has the cube's restitution, or none.
            if (s == 2 && !bouncing) world[index].restitution = 0.0f;
            const double before = energyOf(world, index);
            world.step();
            CHECK(energyOf(world, index) <= before * (1.0 + 1e-5));
        }
    }
}

TEST("a cube that bounces on a corner keeps most of its energy, unless that spins it past MAX_TURN") {
    // In the first group of scenes no bounce can spin the cube past MAX_TURN, even if all its speed became spin about its easiest axis: each cube must keep at least 0.9 of its energy, less what comes back slower than RESTITUTION_THRESHOLD. In the second group bounces do spin it past: no step may turn it further than MAX_TURN, and the cut may only take energy out. A gain of more than 1e-5 counts as energy made: rounding a speed changes its energy by up to a float's epsilon of it a sub-step.
    uint32_t state = 12345u;
    const auto draw = [&]() {
        state = state * 1664525u + 1013904223u;
        return static_cast<float>(state >> 8) / 8388608.0f - 1.0f;
    };
    std::vector<glm::quat> turns;
    for (int i = 0; i < 48; ++i) {
        const float w = draw();
        const float x = draw();
        const float y = draw();
        const float z = draw();
        turns.push_back(glm::normalize(glm::quat(w, x, y, z)));
    }
    const float half  = 0.02f;
    const float reach = half * std::sqrt(2.0f / 3.0f);
    struct Run {
        float hertz;
        float speed;
        bool  inside;
    };
    std::vector<Run> runs;
    for (const float hertz : {120.0f, 240.0f}) {
        for (const float share : {0.75f, 1.0f}) {
            runs.push_back({hertz, share * MAX_TURN * hertz * reach, true});
        }
    }
    runs.push_back({60.0f, 5.0f, false});
    runs.push_back({60.0f, 10.0f, false});
    runs.push_back({240.0f, 30.0f, false});
    for (const bool log : {false, true}) {
        for (const Run& run : runs) {
            double least = 1.0;
            double most  = 1.0;
            float turnedMost = 0.0f;
            for (const glm::quat& turn : turns) {
                World world;
                world.params.gravity = glm::vec3(0.0f);
                world.params.dt      = 1.0f / run.hertz;
                uint32_t ground = 0;
                if (log) {
                    // The log lies along Z with its top at y = 0.
                    Body body;
                    body.motion   = Motion::Static;
                    body.position = glm::vec3(0.0f, -0.02f, 0.0f);
                    body.rotation = glm::angleAxis(glm::half_pi<float>(), glm::vec3(1.0f, 0.0f, 0.0f));
                    ground        = world.add(body, {capsulePart(0.02f, 5.0f)});
                } else {
                    ground = world.floor(0.0f);
                }
                // The lowest corner of the cube starts a tenth of a millimeter above the surface, at x = 0.
                glm::vec3 lowest(0.0f, std::numeric_limits<float>::max(), 0.0f);
                for (int c = 0; c < 8; ++c) {
                    const glm::vec3 side(c & 1 ? half : -half, c & 2 ? half : -half, c & 4 ? half : -half);
                    const glm::vec3 corner = turn * side;
                    if (corner.y < lowest.y) lowest = corner;
                }
                const glm::vec3 placed(-lowest.x, 1e-4f - lowest.y, 0.0f);
                const uint32_t cube = world.box(placed, glm::vec3(half));
                world[cube].rotation = turn;
                for (const uint32_t index : {ground, cube}) {
                    world[index].friction    = 0.0f;
                    world[index].restitution = 1.0f;
                }
                world[cube].linearDamping  = 0.0f;
                world[cube].angularDamping = 0.0f;
                world[cube].linearVelocity = glm::vec3(0.0f, -run.speed, 0.0f);
                const double start = energyOf(world, cube);
                for (int s = 0; s < 3; ++s) {
                    const glm::quat was = world[cube].rotation;
                    world.step();
                    least      = std::min(least, energyOf(world, cube) / start);
                    most       = std::max(most, energyOf(world, cube) / start);
                    turnedMost = std::max(turnedMost, turnBetween(was, world[cube].rotation));
                }
            }
            const double slow = RESTITUTION_THRESHOLD / run.speed;
            if (run.inside) CHECK(least >= 0.9 * (1.0 - slow * slow));
            CHECK(most <= 1.0 + 1e-5);
            CHECK(turnedMost <= MAX_TURN * (1.0f + 1e-4f));
        }
    }
}

TEST("a ball bounces off a crate that rests on a floor as its restitution says") {
    // The crate weighs as much as the ball, so the floor has to hold through the crate.
    World world;
    world.params.gravity = glm::vec3(0.0f);
    world.floor();
    const uint32_t crate = world.box(glm::vec3(0.0f, 0.5f - 1e-4f, 0.0f), glm::vec3(0.5f));
    const uint32_t ball  = world.capsule(glm::vec3(0.0f, 1.1f - 1e-4f, 0.0f), 0.1f, 0.0f);
    world[crate].canSleep      = false;
    world[ball].restitution    = 0.5f;
    world[ball].linearDamping  = 0.0f;
    world[ball].linearVelocity = glm::vec3(0.0f, -5.0f, 0.0f);
    float fastest = 0.0f;
    for (int i = 0; i < 10; ++i) {
        world.step();
        fastest = std::max(fastest, world[ball].linearVelocity.y);
    }
    CHECK_NEAR(fastest, 2.5f, 0.01f);
}

TEST("a bounce does not give back the speed that damping took") {
    // Found from the speed before damping, the bounce would give back what the damping took.
    World world;
    world.params.gravity = glm::vec3(0.0f);
    world.floor();
    const uint32_t ball = world.capsule(glm::vec3(0.0f, 0.1f - 1e-4f, 0.0f), 0.1f, 0.0f);
    world[ball].restitution    = 1.0f;
    world[ball].linearDamping  = 1.0f;
    world[ball].linearVelocity = glm::vec3(0.0f, -5.0f, 0.0f);
    world.step();
    const int   subSteps = world.params.subSteps;
    const float h        = world.params.dt / static_cast<float>(subSteps);
    const float kept     = std::pow(1.0f / (1.0f + h), static_cast<float>(subSteps));
    CHECK_NEAR(world[ball].linearVelocity.y, 5.0f * kept, 1e-3f);
}

TEST("a ball bounces off a stack or a jointed body at almost the speed at which it came in") {
    // The ball bounces off six crates that rest on a floor, once alone and then while a heavy box lands 20 m away, in an island of its own, which must not change the bounce. The passes reach 4.71 of the 5 m/s in steps of MAX_DT and of 1 ms, and may never exceed it. Then it bounces off a bob pinned at its center, and off one that hangs on a rod and is struck along it, where the joint must hold through the bounce.
    for (const float dt : {MAX_DT, 1e-3f}) {
        float alone = 0.0f;
        for (const float heavy : {0.0f, 1e4f, 1e6f}) {
            World world;
            world.params.gravity = glm::vec3(0.0f);
            world.params.dt      = dt;
            world.floor();
            float top = 0.0f;
            for (int k = 0; k < 6; ++k) {
                const uint32_t crate = world.box(glm::vec3(0.0f, top + 0.5f - 1e-4f, 0.0f), glm::vec3(0.5f));
                world[crate].canSleep = false;
                top += 1.0f - 1e-4f;
            }
            const uint32_t ball = world.capsule(glm::vec3(0.0f, top + 0.25f - 1e-4f, 0.0f), 0.25f, 0.0f);
            world[ball].restitution    = 1.0f;
            world[ball].linearDamping  = 0.0f;
            world[ball].linearVelocity = glm::vec3(0.0f, -5.0f, 0.0f);
            if (heavy > 0.0f) {
                const uint32_t box = world.box(glm::vec3(20.0f, 0.5f - 1e-4f, 0.0f), glm::vec3(0.5f), heavy);
                world[box].restitution    = 1.0f;
                world[box].linearVelocity = glm::vec3(0.0f, -5.0f, 0.0f);
            }
            float fastest = 0.0f;
            for (int i = 0; i < 10; ++i) {
                world.step();
                fastest = std::max(fastest, world[ball].linearVelocity.y);
            }
            if (heavy == 0.0f) alone = fastest;
            CHECK(fastest > 4.7f);
            CHECK(fastest <= 5.0f);
            CHECK_NEAR(fastest, alone, 1e-4f);
        }
    }
    for (const JointType type : {JointType::Point, JointType::Distance}) {
        for (const float mass : {1.0f, 10.0f}) {
            World world;
            world.params.gravity = glm::vec3(0.0f);
            const uint32_t bob  = world.box(glm::vec3(0.0f), glm::vec3(0.1f), mass);
            const uint32_t ball = world.capsule(glm::vec3(0.0f, -0.2002f, 0.0f), 0.1f, 0.0f);
            for (const uint32_t body : {bob, ball}) {
                world[body].restitution    = 1.0f;
                world[body].friction       = 0.0f;
                world[body].linearDamping  = 0.0f;
                world[body].angularDamping = 0.0f;
                world[body].canSleep       = false;
            }
            world[ball].linearVelocity = glm::vec3(0.0f, 5.0f, 0.0f);
            Joint hold;
            hold.type  = type;
            hold.bodyA = bob;
            // A Point joint at the bob's center, or a rod from its top to a point one meter up.
            hold.anchor        = type == JointType::Point ? glm::vec3(0.0f) : glm::vec3(0.0f, 0.1f, 0.0f);
            hold.fixedPosition = type == JointType::Point ? glm::vec3(0.0f) : glm::vec3(0.0f, 1.0f, 0.0f);
            world.joints.push_back(hold);
            float fastest = 0.0f;
            for (int i = 0; i < 10; ++i) {
                world.step();
                fastest = std::max(fastest, -world[ball].linearVelocity.y);
            }
            CHECK_NEAR(fastest, 5.0f, 0.01f);
        }
    }
}

TEST("a bounce whose passes end before they settle makes no energy") {
    // Crates of restitution 1 stand on a floor, and a capsule or a ball strikes the top one. In a tall stack under a heavy striker, or with few passes, they run out while some contacts are pushed too far, and others still approach.
    for (const int passes : {1, 2, 4, 8, 16, StepParams{}.bouncePasses}) {
        for (const int crates : {2, 6, 12, 30}) {
            for (const float mass : {0.1f, 1.0f, 30.0f}) {
                for (const float halfHeight : {0.0f, 0.3f}) {
                    World world;
                    world.params.gravity      = glm::vec3(0.0f);
                    world.params.bouncePasses = passes;
                    world.floor();
                    std::vector<uint32_t> moving;
                    float top = 0.0f;
                    for (int k = 0; k < crates; ++k) {
                        moving.push_back(world.box(glm::vec3(0.0f, top + 0.5f - 1e-4f, 0.0f), glm::vec3(0.5f)));
                        top += 1.0f - 1e-4f;
                    }
                    // Off the middle, so that the crates turn too.
                    const uint32_t striker = world.capsule(glm::vec3(0.2f, top + 0.25f - 1e-4f, 0.1f), 0.25f, halfHeight, mass);
                    world[striker].rotation       = glm::angleAxis(glm::half_pi<float>(), glm::vec3(0.0f, 0.0f, 1.0f));
                    world[striker].linearVelocity = glm::vec3(0.0f, -5.0f, 0.0f);
                    moving.push_back(striker);
                    for (Body& body : world.bodies) {
                        body.restitution    = 1.0f;
                        body.friction       = 0.0f;
                        body.linearDamping  = 0.0f;
                        body.angularDamping = 0.0f;
                    }
                    const auto carried = [&] {
                        double sum = 0.0;
                        for (const uint32_t body : moving) sum += energyOf(world, body);
                        return sum;
                    };
                    const double start = carried();
                    world.step();
                    CHECK(carried() <= start * (1.0 + 1e-5));
                }
            }
        }
    }
}

TEST("a bounce through a plank makes no energy at one or two passes, free or on posts") {
    // Two or three bodies strike a plank at once, all free; the plank lies on two posts or on nothing. One or two passes push some contacts past their stop: when the second ball's push drives the plank on, the first one's contact opens. The raise would grow that overshoot unless it is first cut back (docs/how-it-works.md, "A bounce").
    for (const bool posts : {false, true}) {
        for (const int passes : {1, 2}) {
            for (const int strikers : {2, 3}) {
                for (const float mass : {0.1f, 1.0f, 10.0f}) {
                    for (const float restitution : {0.5f, 1.0f}) {
                        World world;
                        world.params.gravity      = glm::vec3(0.0f);
                        world.params.bouncePasses = passes;
                        std::vector<uint32_t> moving;
                        if (posts) {
                            for (const float x : {-0.8f, 0.8f}) moving.push_back(world.box(glm::vec3(x, 0.5f - 1e-4f, 0.0f), glm::vec3(0.1f, 0.5f, 0.1f)));
                        }
                        moving.push_back(world.box(glm::vec3(0.0f, 1.05f - 2e-4f, 0.0f), glm::vec3(1.0f, 0.05f, 0.2f)));
                        const float xs[] = {-0.5f, 0.5f, 0.0f};
                        for (int k = 0; k < strikers; ++k) {
                            const uint32_t striker = world.capsule(glm::vec3(xs[k], 1.1f + 0.15f - 3e-4f, 0.0f), 0.15f, 0.0f, mass);
                            world[striker].linearVelocity = glm::vec3(0.0f, -5.0f, 0.0f);
                            moving.push_back(striker);
                        }
                        for (Body& body : world.bodies) {
                            body.restitution    = restitution;
                            body.friction       = 0.0f;
                            body.linearDamping  = 0.0f;
                            body.angularDamping = 0.0f;
                        }
                        const auto carried = [&] {
                            double sum = 0.0;
                            for (const uint32_t body : moving) sum += energyOf(world, body);
                            return sum;
                        };
                        const double start = carried();
                        world.step();
                        CHECK(carried() <= start * (1.0 + 1e-5));
                    }
                }
            }
        }
    }
}

TEST("a ball, or a capsule lying on its side, of restitution 0 never leaves a floor it strikes sliding and spinning, at any friction") {
    // Neither can tip over a corner, so only a bounce could lift it off. A box can: a corner that sticks turns it over itself, and it may leave the floor as a rigid body does.
    for (const float friction : {0.0f, 0.5f, 2.0f}) {
        for (const bool lying : {false, true}) {
            for (int seed = 0; seed < 32; ++seed) {
                std::mt19937 random(static_cast<uint32_t>(seed * 977 + 3));
                const auto between = [&](float a, float b) { return a + (b - a) * (static_cast<float>(random()) / 4294967296.0f); };
                World world;
                world.params.dt = seed % 2 == 1 ? 1.0f / 128.0f : 1.0f / 60.0f;
                const uint32_t floor = world.floor();
                const float radius   = lying ? 0.2f : 0.3f;
                const uint32_t body  = world.capsule(glm::vec3(0.0f, radius + 0.005f, 0.0f), radius, lying ? 0.4f : 0.0f);
                for (const uint32_t index : {floor, body}) {
                    world[index].friction    = friction;
                    world[index].restitution = 0.0f;
                }
                Body& thrown = world[body];
                thrown.canSleep       = false;
                thrown.linearDamping  = 0.0f;
                thrown.angularDamping = 0.0f;
                thrown.linearVelocity = glm::vec3(between(-4.0f, 4.0f), between(-6.0f, -1.0f), between(-4.0f, 4.0f));
                if (lying) {
                    // Lying along z, rolling about it.
                    thrown.rotation        = glm::angleAxis(glm::half_pi<float>(), glm::vec3(1.0f, 0.0f, 0.0f));
                    thrown.angularVelocity = glm::vec3(0.0f, 0.0f, between(-8.0f, 8.0f));
                } else {
                    thrown.angularVelocity = glm::vec3(between(-8.0f, 8.0f), between(-8.0f, 8.0f), between(-8.0f, 8.0f));
                }
                bool touched = false;
                float leaves = 0.0f;
                const int steps = seed % 2 == 1 ? 64 : 30;
                for (int i = 0; i < steps; ++i) {
                    world.step();
                    touched = touched || !world.stepper.manifolds().empty();
                    if (touched && world.stepper.manifolds().empty()) leaves = std::max(leaves, thrown.linearVelocity.y);
                }
                CHECK(touched);
                CHECK(leaves <= 0.0f);
            }
        }
    }
}

TEST("a box that slides too slowly to tip over its leading edge ends flat on the floor and falls asleep") {
    // It brings half the energy that lifting its center over its nearest edge takes, so a corner that sticks may lift it but cannot turn it over. It must not rock on, nor be left tilted.
    const glm::vec3 half(0.4f, 0.3f, 0.5f);
    const float rise = std::sqrt(half.x * half.x + half.y * half.y) - half.y;
    for (const float friction : {0.5f, 2.0f}) {
        for (int place = 0; place < 8; ++place) {
            World world;
            world.params.dt = place % 2 == 1 ? 1.0f / 128.0f : 1.0f / 60.0f;
            const uint32_t floor = world.floor();
            const uint32_t box   = world.box(glm::vec3(0.0f, half.y + 0.002f, 0.0f), half);
            for (const uint32_t index : {floor, box}) {
                world[index].friction    = friction;
                world[index].restitution = 0.0f;
            }
            const float heading = glm::quarter_pi<float>() * static_cast<float>(place);
            const float speed   = std::sqrt(glm::length(world.params.gravity) * rise);
            world[box].linearVelocity = speed * glm::vec3(std::cos(heading), 0.0f, std::sin(heading));
            const int second = place % 2 == 1 ? 128 : 60;
            world.step(5 * second);
            CHECK(world[box].sleeping);
            // Flat, but for its sink: one edge MAX_SINK deeper than the other at most.
            CHECK(tiltDegrees(world[box]) <= glm::degrees(std::atan(MAX_SINK / half.x)));
        }
    }
}

TEST("a body that does not bounce stays down beside one that does") {
    // A ball of restitution 1 and a box of restitution 0 strike the two ends of one plank at once, on a floor or free. All pushes of an island are raised by its largest restitution first, and the passes let the box's down to its own. Where they end before they settle, the box keeps part of the ball's bounce, but never all of it (StepParams::bouncePasses).
    for (const bool onFloor : {true, false}) {
        for (const float ballMass : {0.1f, 1.0f, 10.0f}) {
            for (const float boxMass : {0.1f, 1.0f, 10.0f}) {
                World world;
                world.params.gravity = glm::vec3(0.0f);
                if (onFloor) world.floor();
                const uint32_t plank = world.box(glm::vec3(0.0f, 0.1f - 1e-4f, 0.0f), glm::vec3(1.0f, 0.1f, 0.3f));
                const uint32_t ball  = world.capsule(glm::vec3(-0.8f, 0.3f - 2e-4f, 0.0f), 0.1f, 0.0f, ballMass);
                const uint32_t box   = world.box(glm::vec3(0.8f, 0.3f - 2e-4f, 0.0f), glm::vec3(0.1f), boxMass);
                for (Body& body : world.bodies) {
                    body.restitution    = 0.0f;
                    body.friction       = 0.0f;
                    body.linearDamping  = 0.0f;
                    body.angularDamping = 0.0f;
                }
                world[ball].restitution    = 1.0f;
                world[ball].linearVelocity = glm::vec3(0.0f, -5.0f, 0.0f);
                world[box].linearVelocity  = glm::vec3(0.0f, -5.0f, 0.0f);
                const double start = energyOf(world, ball) + energyOf(world, box);
                world.step();
                CHECK(energyOf(world, ball) + energyOf(world, box) + energyOf(world, plank) <= start * (1.0 + 1e-5));
                // How fast the box leaves the plank at the corner that leaves it slowest. Where the plank turns under it, the corner on the side that falls away may leave by Poisson's law, but the box must stay on the other.
                const Body& top  = world[box];
                const Body& base = world[plank];
                const glm::vec3 up = base.rotation * glm::vec3(0.0f, 1.0f, 0.0f);
                float slowest = std::numeric_limits<float>::max();
                for (const float x : {-0.1f, 0.1f}) {
                    for (const float z : {-0.1f, 0.1f}) {
                        const glm::vec3 corner = top.position + top.rotation * glm::vec3(x, -0.1f, z);
                        const glm::vec3 at   = top.linearVelocity + glm::cross(top.angularVelocity, corner - top.position);
                        const glm::vec3 under = base.linearVelocity + glm::cross(base.angularVelocity, corner - base.position);
                        slowest = std::min(slowest, glm::dot(at - under, up));
                    }
                }
                const glm::vec3 below = base.linearVelocity + glm::cross(base.angularVelocity, world[ball].position - base.position);
                CHECK(slowest < glm::dot(world[ball].linearVelocity - below, up));
            }
        }
    }
}

TEST("a ball that strikes a chain along its line leaves with no more energy than it brought") {
    // Links in a line, the last one held to the world. The links behind the struck one reach it only through their joints, over several passes.
    for (const JointType type : {JointType::Point, JointType::Distance}) {
        for (const float mass : {0.1f, 1.0f, 10.0f}) {
            for (const int links : {2, 3, 5}) {
                World world;
                world.params.gravity = glm::vec3(0.0f);
                for (int k = 0; k < links; ++k) world.box(glm::vec3(0.0f, 0.3f * static_cast<float>(k), 0.0f), glm::vec3(0.1f), mass);
                const uint32_t ball = world.capsule(glm::vec3(0.0f, -0.2002f, 0.0f), 0.1f, 0.0f);
                for (Body& body : world.bodies) {
                    body.restitution    = 1.0f;
                    body.friction       = 0.0f;
                    body.linearDamping  = 0.0f;
                    body.angularDamping = 0.0f;
                    body.canSleep       = false;
                }
                world[ball].linearVelocity = glm::vec3(0.0f, 5.0f, 0.0f);
                // Point joints halfway between the links, or rods from center to center.
                const float way = type == JointType::Point ? 0.15f : 0.0f;
                for (int k = 0; k < links; ++k) {
                    Joint hold;
                    hold.type   = type;
                    hold.bodyA  = static_cast<uint32_t>(k);
                    hold.anchor = glm::vec3(0.0f, way, 0.0f);
                    if (k + 1 < links) {
                        hold.bodyB           = hold.bodyA + 1;
                        hold.connectedAnchor = glm::vec3(0.0f, -way, 0.0f);
                    } else {
                        hold.fixedPosition = glm::vec3(0.0f, 0.3f * static_cast<float>(links) - way, 0.0f);
                    }
                    world.joints.push_back(hold);
                }
                const auto carried = [&] {
                    double sum = 0.0;
                    for (uint32_t k = 0; k <= ball; ++k) sum += energyOf(world, k);
                    return sum;
                };
                const double start = carried();
                double most = 0.0;
                for (int i = 0; i < 30; ++i) {
                    world.step();
                    most = std::max(most, carried());
                }
                CHECK(world[ball].linearVelocity.y < 0.0f);
                CHECK(most <= start * (1.0 + 1e-5));
            }
        }
    }
}

TEST("a step turns a body by at most MAX_TURN, unless the spin does not move its surface") {
    World world;
    world.params.gravity = glm::vec3(0.0f);
    const float most = MAX_TURN / world.params.dt;

    const uint32_t box     = world.box(glm::vec3(-5.0f, 0.0f, 0.0f), glm::vec3(0.1f));
    const uint32_t ball    = world.capsule(glm::vec3(0.0f), 0.1f, 0.0f);
    const uint32_t capsule = world.capsule(glm::vec3(5.0f, 0.0f, 0.0f), 0.1f, 0.3f);
    const uint32_t half    = world.capsule(glm::vec3(0.0f, 0.0f, 5.0f), 0.5f, 0.0f);
    for (const uint32_t index : {box, ball, capsule, half}) world[index].angularDamping = 0.0f;
    world[box].angularVelocity = glm::vec3(0.0f, 3.0f * most, 0.0f);
    // Across its part's Y axis, where a capsule's spin would be limited.
    world[ball].angularVelocity = glm::vec3(2.0f * most, 0.0f, 0.0f);
    // The capsule stands along Y, so its spin about Y is free and the one across it is limited.
    world[capsule].angularVelocity = glm::vec3(3.0f * most, 3.0f * most, 0.0f);
    world[half].angularVelocity    = glm::vec3(0.0f, glm::pi<float>() / world.params.dt, 0.0f);
    const double boxSpun     = energyOf(world, box);
    const double ballSpun    = energyOf(world, ball);
    const double capsuleSpun = energyOf(world, capsule);
    world.step();
    const glm::quat still(1.0f, 0.0f, 0.0f, 0.0f);
    CHECK_NEAR(turnBetween(still, world[box].rotation), MAX_TURN, 1e-5f);
    CHECK_NEAR(world[box].angularVelocity, glm::vec3(0.0f, most, 0.0f), 1e-3f * most);
    CHECK_NEAR(energyOf(world, box), boxSpun / 9.0, boxSpun * 1e-5);
    CHECK_NEAR(turnBetween(still, world[ball].rotation), 2.0f * MAX_TURN, 1e-5f);
    CHECK_NEAR(world[ball].angularVelocity, glm::vec3(2.0f * most, 0.0f, 0.0f), 1e-3f * most);
    CHECK_NEAR(energyOf(world, ball), ballSpun, ballSpun * 1e-6);
    // Half a turn about Y, of either sign. A first-order update would turn it by only 115 degrees.
    CHECK(std::fabs(world[half].rotation.y) > 1.0f - 1e-6f);
    // Along its axis, wherever that points now, the capsule keeps its spin, and across it the spin is no more than the limit.
    const glm::vec3 axis = world[capsule].rotation * glm::vec3(0.0f, 1.0f, 0.0f);
    const float along    = glm::dot(world[capsule].angularVelocity, axis);
    CHECK_NEAR(along, 3.0f * most, 1e-3f * most);
    CHECK_NEAR(glm::length(world[capsule].angularVelocity - axis * along), most, 1e-3f * most);
    CHECK(energyOf(world, capsule) < capsuleSpun);
}

TEST("a spinning capsule that nothing touches tips as a top does and keeps its energy") {
    World world;
    world.params.gravity = glm::vec3(0.0f);
    const float half = glm::pi<float>() / world.params.dt;
    // The capsules stand along Y. They spin five half turns a step about that axis, and slowly about X across it.
    const uint32_t thin  = world.capsule(glm::vec3(5.0f, 0.0f, 0.0f), 0.01f, 1.0f);
    const uint32_t squat = world.capsule(glm::vec3(0.0f, 0.0f, 5.0f), 0.5f, 0.05f);
    for (const uint32_t index : {thin, squat}) world[index].angularDamping = 0.0f;
    const float across = 2.0f;
    world[thin].angularVelocity  = glm::vec3(across, 5.0f * half, 0.0f);
    world[squat].angularVelocity = glm::vec3(5.0f, 5.0f, 0.0f);
    const Part squatPart    = world.parts[world[squat].firstPart];
    const glm::vec3 moments = MassModel::of(&squatPart, 1, partBounds(squatPart)).inertia(world[squat].mass);
    const auto momentumOf = [&](const Body& body) {
        const glm::mat3 turn = glm::mat3_cast(body.rotation);
        return turn * (moments * (glm::transpose(turn) * body.angularVelocity));
    };
    const glm::vec3 momentum = momentumOf(world[squat]);
    const double thinSpun    = energyOf(world, thin);
    const double squatSpun   = energyOf(world, squat);
    world.step();
    // The slow turn tips the axis toward Z. If the capsule turned about its whole spin at once, its axis would only circle around the direction of that spin.
    const float tip = across * world.params.dt;
    const glm::vec3 axis = world[thin].rotation * glm::vec3(0.0f, 1.0f, 0.0f);
    CHECK_NEAR(axis, glm::vec3(0.0f, std::cos(tip), std::sin(tip)), 1e-4f);
    CHECK_NEAR(glm::dot(world[thin].angularVelocity, axis), 5.0f * half, 0.5f);
    CHECK_NEAR(energyOf(world, thin), thinSpun, thinSpun * 1e-5);
    // Two seconds later, with nothing pushing it, its angular momentum must be what it was.
    for (int s = 1; s < 120; ++s) world.step();
    CHECK(glm::length(momentumOf(world[squat]) - momentum) < 1e-4f * glm::length(momentum));
    CHECK_NEAR(energyOf(world, squat), squatSpun, squatSpun * 1e-5);
}

TEST("a contact lifts a sunken body at the same rate at any step length and number of sub-steps") {
    // The contact's spring (solver.cpp) closes a gap at its slower rate, w (zeta - sqrt(zeta^2 - 1)), which is 9.45 per second, whatever the sub-step. A sub-step of length h solves it as u' = s b x + (1 - s) u and x' = x - h u', where x is the gap, b the spring's bias rate and s the share of the soft mass: at the longest sub-step that is 1.9 % slower.
    const float omega  = glm::two_pi<float>() * 30.0f;
    const float zeta   = 10.0f;
    const float slower = omega * (zeta - std::sqrt(zeta * zeta - 1.0f));
    const float pull   = 9.81f;
    const float sink   = pull / (omega * omega);
    const double longest = MAX_DT / static_cast<double>(MIN_SUB_STEPS);
    const double a1      = 2.0 * zeta + longest * omega;
    const double share   = longest * omega * a1 / (1.0 + longest * omega * a1);
    const double trace   = 1.0 - longest * (omega / a1) * share + (1.0 - share);
    const double mode    = 0.5 * (trace + std::sqrt(trace * trace - 4.0 * (1.0 - share)));
    const float least    = static_cast<float>(-std::log(mode) / longest);
    for (const float hertz : {60.0f, 240.0f, 1000.0f}) {
        for (const int subSteps : {MIN_SUB_STEPS, 16, 64}) {
            World world;
            world.params.dt       = 1.0f / hertz;
            world.params.subSteps = subSteps;
            world.floor();
            const uint32_t ball = world.capsule(glm::vec3(0.0f, 0.45f, 0.0f), 0.5f, 0.0f);
            world[ball].canSleep = false;
            const auto past  = [&]() { return 0.5f - world[ball].position.y - sink; };
            const auto until = [&](float time) { world.step(static_cast<int>(std::lround(time * hertz))); };
            until(0.2f);
            const float early = past();
            until(0.3f);
            const float rate = static_cast<float>(std::log(early / past()) / 0.3);
            CHECK(rate >= least * (1.0f - 1e-3f));
            CHECK(rate <= slower * (1.0f + 1e-3f));
            // The depth may differ from the sink by what a step's closing of the gap rounds away at this height.
            until(2.5f);
            const float spacing = std::nextafter(0.5f, 1.0f) - 0.5f;
            CHECK_NEAR(0.5f - world[ball].position.y, sink, spacing / (2.0f * (1.0f - std::exp(-least * world.params.dt))));
        }
    }
}

TEST("a body sunk deep is pushed out no faster than MAX_RECOVERY_SPEED, and keeps none of that speed") {
    World          world;
    world.floor();
    const uint32_t box = world.box(glm::vec3(0.0f, 0.1f, 0.0f));
    world.params.gravity = glm::vec3(0.0f);
    world[box].canSleep  = false;
    float rise = 0.0f;
    for (int i = 0; i < 90; ++i) {
        const float before = world[box].position.y;
        world.step();
        rise = std::max(rise, world[box].position.y - before);
    }
    // No pass lifts faster than MAX_RECOVERY_SPEED, and each step takes the speed of the lift back out of the body.
    CHECK(rise > 0.0f);
    CHECK(rise <= Vkm::Physics::MAX_RECOVERY_SPEED * world.params.dt * 1.01f);
    CHECK(glm::length(world[box].linearVelocity) < 0.05f);
    CHECK_NEAR(world[box].position.y, 0.5f, 0.02f);
}

TEST("a spinning body gains no energy when a contact lifts and turns it") {
    // A capsule of 4 cm spins on one end on a floor of triangles without gravity, very slightly inside the floor. Each step's lift turns it a little. If its spin stayed where it was in the world, it would gain energy in every step.
    World world;
    world.params.gravity = glm::vec3(0.0f);
    world.params.dt      = 1.0f / 64.0f;
    world.meshFloor();
    const glm::vec3 standing(0.000949291f, 0.0418613f, -0.000503443f);
    const uint32_t body = world.capsule(standing, 0.02f, 0.04f);
    world[body].rotation        = glm::quat(0.379237324f, 0.496484041f, -0.203960538f, 0.753712714f);
    world[body].linearVelocity  = glm::vec3(0.054955f, -0.037931f, -0.031673f);
    world[body].angularVelocity = glm::vec3(-2.1266f, -2.1667f, -1.0593f);
    world[body].friction        = 0.5f;
    world[body].restitution     = 0.0f;
    world[body].canSleep        = false;
    const double start = energyOf(world, body);
    double most = start;
    for (int s = 0; s < 60; ++s) {
        world.step();
        most = std::max(most, energyOf(world, body));
    }
    CHECK(most <= start * (1.0 + 1e-5));
}

TEST("a box holds on a slope that is shallower than its friction allows and slides on a steeper one") {
    // Friction 0.5 holds up to about 26.6 degrees. Sloping about Z, the box slides along one of the two friction directions that a contact takes from its normal; about the diagonal, between them.
    const glm::vec3 straight(0.0f, 0.0f, 1.0f);
    const glm::vec3 diagonal(1.0f, 0.0f, 1.0f);
    CHECK(slid(20.0f, straight) < 0.01f);
    CHECK(slid(20.0f, diagonal) < 0.01f);
    const float along   = slid(35.0f, straight);
    const float between = slid(35.0f, diagonal);
    CHECK(along > 1.0f);
    CHECK_NEAR(between, along, along * 0.05f);

    // 1.0 on 0.16 makes 0.4 together, which holds up to about 21.8 degrees.
    CHECK(slid(20.0f, straight, 1.0f, 0.16f) < 0.01f);
    CHECK(slid(25.0f, straight, 1.0f, 0.16f) > 0.5f);
}

TEST("a body that leaves a floor keeps its sideways speed, however high the friction is") {
    // The product of these two frictions does not fit a float. A contact without a push must still have no friction.
    for (const float friction : {1.0f, std::numeric_limits<float>::max()}) {
        World world;
        const uint32_t ground = world.floor();
        const uint32_t box    = world.box(glm::vec3(0.0f, 0.4999f, 0.0f));
        world[ground].friction     = friction;
        world[box].friction        = friction;
        world[box].linearVelocity  = glm::vec3(4.0f, 3.0f, 0.0f);
        world.step();
        CHECK_NEAR(world[box].linearVelocity.x, 4.0f, 1e-3f);
    }
}

TEST("a belt carries what lies on it by friction up to its own speed and no faster, wakes it, and keeps it awake against a stop") {
    // Friction 0.5 on 0.5 pulls the box on at half of g until it runs with the belt.
    constexpr float BELT = 2.0f;
    World world;
    const uint32_t belt = world.floor();
    world[belt].surfaceVelocity = glm::vec3(BELT, 0.0f, 0.0f);
    Body stop;
    stop.motion   = Motion::Static;
    stop.position = glm::vec3(5.5f, 1.0f, 0.0f);
    world.add(stop, {boxPart(glm::vec3(0.5f, 1.0f, 2.0f))});
    const uint32_t box  = world.box(glm::vec3(0.0f, 0.5f, 0.0f));
    world[box].sleeping = true;

    // Friction holds the box's bottom. The box rocks for a step as it stops slipping, so its middle may run past.
    const float pull = 0.5f * glm::length(world.params.gravity);
    float fastest = 0.0f;
    for (int i = 1; i <= 300; ++i) {
        world.step();
        const float t = i * world.params.dt;
        const Body& carried = world[box];
        const glm::vec3 bottom = carried.linearVelocity + glm::cross(carried.angularVelocity, carried.rotation * glm::vec3(0.0f, -0.5f, 0.0f));
        fastest = std::max(fastest, bottom.x);
        if (i == 6) CHECK_NEAR(world[box].linearVelocity.x, pull * t, 0.02f * pull * t);
        if (i == 90) CHECK_NEAR(world[box].linearVelocity.x, BELT, 1e-3f);
    }
    CHECK(fastest <= BELT * (1.0f + 1e-4f));
    CHECK(!world[box].sleeping);
    CHECK_NEAR(world[box].position.x, 4.5f, 0.01f);
    CHECK(std::fabs(world[box].linearVelocity.x) < 0.01f);
}

TEST("a body whose surface runs back as fast as it walks leaves the plank on ice it walks on still, which friction alone drags along") {
    // The plank is as heavy as the walker, so that it hardly tilts under it: what tilt is left pushes the walker on along the slope. The walker has no damping, so that it keeps the pace its surface runs back at.
    constexpr float WALK = 1.0f;
    const auto dragged = [](bool runs) {
        World world;
        const uint32_t ice = world.floor();
        world[ice].friction = 0.0f;
        const uint32_t plank  = world.box(glm::vec3(0.0f, 0.05f, 0.0f), glm::vec3(2.0f, 0.05f, 0.5f), 70.0f);
        const uint32_t walker = world.capsule(glm::vec3(-1.5f, 1.0f, 0.0f), 0.3f, 0.6f, 70.0f);
        world[walker].freezeRotation = true;
        world[walker].canSleep       = false;
        world[walker].linearDamping  = 0.0f;
        for (int i = 0; i < 60; ++i) {
            world[walker].linearVelocity.x = WALK;
            world[walker].surfaceVelocity  = runs ? glm::vec3(-WALK, 0.0f, 0.0f) : glm::vec3(0.0f);
            world.step();
        }
        CHECK(world[walker].position.x > -1.5f + 0.9f * WALK);
        return world[plank].position.x;
    };
    const float alone = dragged(false);
    CHECK(alone > 0.5f * WALK);
    CHECK(std::fabs(dragged(true)) < 1e-3f * alone);
}

TEST("a light body carries one that is thirty times as heavy") {
    for (const float ratio : {10.0f, 30.0f}) {
        World          world;
        world.floor();
        const uint32_t light  = world.box(glm::vec3(0.0f, 0.5f, 0.0f), glm::vec3(0.5f), 1.0f);
        const uint32_t heavy  = world.box(glm::vec3(0.0f, 1.5f, 0.0f), glm::vec3(0.5f), ratio);
        world[light].canSleep = false;
        world[heavy].canSleep = false;
        world.step(180);
        // Each contact gives way a little under its load, as a spring does.
        CHECK_NEAR(world[light].position.y, 0.5f, 0.012f);
        CHECK_NEAR(world[heavy].position.y, 1.5f, 0.025f);
        CHECK(tiltDegrees(world[heavy]) < 1.0f);
    }
}

TEST("a light deck that a heavy body stands on off its middle reports how its pose moves, and neither of them wanders") {
    // The deck tilts until its far edge rests on a gap. There it rocked and reported a fall its pose never made, and the load walked off.
    for (const float deckMass : {5.0f, 2.5f}) {
        for (const float offset : {0.2f, 0.4f}) {
            World          world;
            world.floor();
            const glm::vec3 half(0.5f, 0.1f, 0.5f);
            const uint32_t deck = world.box(glm::vec3(0.0f, half.y, 0.0f), half, deckMass);
            const uint32_t load = world.capsule(glm::vec3(offset, 2.0f * half.y + 0.9f, 0.0f), 0.3f, 0.6f, 70.0f);
            world[deck].canSleep       = false;
            world[load].canSleep       = false;
            world[load].freezeRotation = true;
            const int second = static_cast<int>(std::lround(1.0f / world.params.dt));
            world.step(5 * second);
            const glm::vec3 stood = world[load].position;
            float most = 0.0f;
            for (int step = 0; step < 10 * second; ++step) {
                const Body was = world[deck];
                world.step();
                const Body& now = world[deck];
                // What the pose did in the step, against what the step reports, at the corner where they differ most.
                const glm::vec3 moved = (now.position - was.position) / world.params.dt;
                const glm::quat turn  = now.rotation * glm::conjugate(was.rotation);
                const glm::vec3 spun  = 2.0f * glm::vec3(turn.x, turn.y, turn.z) / world.params.dt;
                for (int corner = 0; corner < 8; ++corner) {
                    const glm::vec3 arm = now.rotation * (half * glm::vec3(corner & 1 ? 1.0f : -1.0f, corner & 2 ? 1.0f : -1.0f, corner & 4 ? 1.0f : -1.0f));
                    const glm::vec3 apart = now.linearVelocity - moved + glm::cross(now.angularVelocity - spun, arm);
                    most = std::max(most, glm::length(apart));
                }
            }
            // A step would show neither by as much as CONTACT_TOLERANCE.
            CHECK(most * world.params.dt < CONTACT_TOLERANCE);
            CHECK(glm::length(world[load].position - stood) < CONTACT_TOLERANCE);
        }
    }
}

TEST("kinematic and static bodies are never pushed, and freezeRotation keeps a body from turning") {
    World world;
    world.floor();
    // A static body's velocities are never read, and they do not wake it.
    world[0].linearVelocity  = glm::vec3(0.0f, 0.0f, 3.0f);
    world[0].angularVelocity = glm::vec3(0.0f, 1.0f, 0.0f);
    world[0].sleeping        = true;
    const uint32_t rider = world.box(glm::vec3(6.0f, 0.5f, 0.0f));
    Body  wall;
    wall.motion         = Motion::Kinematic;
    wall.position       = glm::vec3(-1.0f, 0.5f, 0.0f);
    wall.linearVelocity = glm::vec3(2.0f, 0.0f, 0.0f);
    const uint32_t pusher = world.add(wall, {boxPart(glm::vec3(0.2f, 0.5f, 2.0f))});
    // Struck off its center, so it would turn if it could.
    const uint32_t frozen = world.box(glm::vec3(0.0f, 0.5f, 2.2f));
    world[frozen].freezeRotation = true;
    // It also comes in with a spin, which is dropped.
    world[frozen].angularVelocity = glm::vec3(0.0f, 2.0f, 0.0f);
    const uint32_t free = world.box(glm::vec3(0.0f, 0.5f, -2.2f));

    for (int i = 0; i < 60; ++i) {
        world[pusher].position += world[pusher].linearVelocity * world.params.dt;
        const glm::vec3 placed = world[pusher].position;
        world.step();
        CHECK(world[pusher].position == placed);
    }
    CHECK(world[frozen].position.x > 0.8f);

    CHECK(world[frozen].rotation == glm::quat(1.0f, 0.0f, 0.0f, 0.0f));
    CHECK(world[frozen].angularVelocity == glm::vec3(0.0f));
    CHECK(glm::degrees(glm::angle(world[free].rotation)) > 5.0f);
    CHECK(world[0].position == glm::vec3(0.0f, -0.5f, 0.0f));
    CHECK(world[0].sleeping);
    CHECK(glm::length(world[rider].position - glm::vec3(6.0f, 0.5f, 0.0f)) < 0.01f);
}

TEST("the smallest and lightest body that a step takes rests on a floor") {
    // The product of its three moments of inertia is smaller than the least normal float.
    for (const float mass : {MIN_MASS, 1e-9f}) {
        World world;
        world.floor();
        const uint32_t grain = world.box(glm::vec3(0.0f, MIN_SIZE, 0.0f), glm::vec3(MIN_SIZE), mass);
        world[grain].rotation = glm::angleAxis(glm::radians(5.0f), glm::vec3(0.0f, 0.0f, 1.0f));
        world.step(30);
        const Body& body = world[grain];
        CHECK(std::isfinite(glm::length(body.position)));
        CHECK(std::isfinite(glm::length(body.angularVelocity)));
        CHECK_NEAR(body.position.y, MIN_SIZE, 3e-4f);
    }
}

TEST("a very long thin rod that is laid on a floor comes to rest there") {
    // Each of these turns far more easily about its length than across it. In world axes, rounding made one of their contacts' masses negative.
    struct Rod {
        float radius;
        float halfLength;
        bool  box;
    };
    // The first and the last are nearly as long as MAX_INERTIA_SPREAD allows.
    const Rod rods[] = {{MIN_SIZE, 380.0f * MIN_SIZE, false}, {MIN_SIZE, 1.0f, false}, {MIN_SIZE, 440.0f * MIN_SIZE, true}};
    for (const Rod& rod : rods) {
        World world;
        world.floor();
        const glm::quat alongX = glm::angleAxis(glm::radians(90.0f), glm::vec3(0, 0, 1));
        const glm::quat laid   = glm::angleAxis(0.6f, glm::vec3(0, 1, 0)) * alongX;
        const glm::vec3 at(0.0f, rod.radius, 0.0f);
        const uint32_t body = rod.box ? world.box(at, glm::vec3(rod.radius, rod.halfLength, rod.radius))
                                      : world.capsule(at, rod.radius, rod.halfLength);
        world[body].rotation = laid;
        REQUIRE(unfit(world[body], world.parts, world.params) == Unfit::None);
        world.step(300);
        CHECK(glm::length(world[body].linearVelocity) < 0.01f);
        CHECK(glm::length(world[body].angularVelocity) < 0.01f);
        CHECK(std::abs(world[body].position.y - rod.radius) < 0.001f);
    }
}

TEST("a single capsule has an inertia of its own, and other bodies that of the box around their parts") {
    const Part capsule = capsulePart(0.3f, 0.6f);
    const AABB bounds = bodyBounds(&capsule, 1);
    const Part box = boxPart(bounds.halfExtent());
    const glm::vec3 asCapsule = MassModel::of(&capsule, 1, bounds).inertia(10.0f);
    const glm::vec3 asBox     = MassModel::of(&box, 1, bounds).inertia(10.0f);
    CHECK(asCapsule.y < 0.8f * asBox.y);
    CHECK(asCapsule.x < asBox.x);
    // Between that of a ball, 2/5 m r^2, and that of a cylinder, 1/2 m r^2.
    CHECK(asCapsule.y > 0.4f * 10.0f * 0.09f);
    CHECK(asCapsule.y < 0.5f * 10.0f * 0.09f);

    // Two boxes side by side count as one box around both, with its center between them.
    const Part pair[] = {
        boxPart(glm::vec3(0.5f), glm::vec3(-1.0f, 0.0f, 0.0f)),
        boxPart(glm::vec3(0.5f), glm::vec3(2.0f, 1.0f, 0.0f)),
    };
    const MassModel model = MassModel::of(pair, 2, bodyBounds(pair, 2));
    CHECK(model.center == glm::vec3(0.5f, 0.5f, 0.0f));
    CHECK(model.halfExtents == glm::vec3(2.0f, 1.0f, 0.5f));
    CHECK(MassModel::of(nullptr, 0, AABB{}).inertia(1.0f) == glm::vec3(0.0f));
}

TEST("a long thin capsule rolls down a slope as fast as a solid cylinder does") {
    // From rest at friction 1 on a slope of 10 degrees, a solid cylinder gains g sin(a) / (1 + 1/2) of speed each second.
    const float slope  = glm::radians(10.0f);
    const float radius = 0.01f;
    World world;
    Body ground;
    ground.motion   = Motion::Static;
    ground.rotation = glm::angleAxis(slope, glm::vec3(0, 0, 1));
    ground.position = ground.rotation * glm::vec3(0.0f, -0.5f, 0.0f);
    ground.friction = 1.0f;
    world.add(ground, {boxPart(glm::vec3(200.0f, 0.5f, 200.0f))});
    Body rod;
    rod.rotation       = glm::angleAxis(glm::half_pi<float>(), glm::vec3(1, 0, 0));
    rod.position       = ground.rotation * glm::vec3(0.0f, radius - 1e-4f, 0.0f);
    rod.friction       = 1.0f;
    rod.linearDamping  = 0.0f;
    rod.angularDamping = 0.0f;
    rod.canSleep       = false;
    const uint32_t body = world.add(rod, {capsulePart(radius, 380.0f * radius)});
    world.step(60);
    const float rolling = -world.params.gravity.y * std::sin(slope) / 1.5f;
    CHECK_NEAR(glm::length(world[body].linearVelocity), rolling, 0.1f * rolling);
}

TEST("a thin rod that strikes a floor gains no energy") {
    // Friction at the surface turns the rod about its length. If its lever arm ended inside the rod, short of the surface by the contact's depth, the rod would spin faster than it rolls.
    for (const bool mesh : {false, true}) {
        for (const bool box : {false, true}) {
            for (const float aspect : {10.0f, 100.0f, 380.0f}) {
                for (const float lean : {0.05f, 0.3f, 1.0f}) {
                    World world;
                    if (mesh) world.meshFloor(0.0f, 40.0f, 16);
                    else world.floor(0.0f, glm::vec3(500.0f, 1.0f, 500.0f));
                    const float radius   = 0.0101f;
                    const float half     = radius * aspect;
                    const glm::vec3 axis = glm::normalize(
                        glm::vec3(std::cos(lean), 0.2f * lean, std::sin(lean))
                    );
                    const glm::quat turn(glm::vec3(0.0f, 1.0f, 0.0f), axis);
                    const glm::vec3 at(0.3f, axis.y * half + 2.0f * radius, 0.2f);
                    const glm::vec3 sides(radius, half, radius);
                    const uint32_t rod = box ? world.box(at, sides) : world.capsule(at, radius, half);
                    world[rod].rotation       = turn;
                    world[rod].linearVelocity = glm::vec3(0.4f, -1.0f, 0.3f) * 18.0f;
                    world[rod].restitution    = 0.0f;
                    const double start = energyOf(world, rod);
                    // The energy of one step's fall at about the speed of the strike, more than the fast-body hold can leave it (docs/how-it-works.md, "Fast bodies").
                    const double held = 18.0 * 1.2 * world.params.dt * 9.81;
                    double most = 0.0;
                    for (int s = 0; s < 120; ++s) {
                        world.step();
                        most = std::max(most, energyOf(world, rod) - start);
                    }
                    CHECK(most <= held);
                }
            }
        }
    }
}

TEST("linearVelocity is the velocity of a body's origin and not of its center of mass") {
    World world;
    world.params.gravity = glm::vec3(0.0f);
    Body spun;
    spun.motion          = Motion::Kinematic;
    spun.linearDamping   = 0.0f;
    spun.angularDamping  = 0.0f;
    spun.angularVelocity = glm::vec3(0.0f, 10.0f, 0.0f);
    const glm::vec3 arm(1.0f, 0.0f, 0.0f);
    const uint32_t body = world.add(spun, {boxPart(glm::vec3(0.2f), arm)});
    world.step();

    // The part, one meter from the body's origin, moves at ten meters a second. Let go, it keeps that speed.
    world[body].motion = Motion::Dynamic;
    const glm::vec3 partSpeed = glm::cross(spun.angularVelocity, arm);
    world.step();
    const Body& now = world[body];
    const glm::vec3 part = now.position + now.rotation * arm;
    CHECK(glm::length(part - (arm + partSpeed * world.params.dt)) < 1e-4f);
    const glm::vec3 partVelocity = now.linearVelocity + glm::cross(now.angularVelocity, now.rotation * arm);
    CHECK(glm::length(partVelocity - partSpeed) < 1e-4f);

    // Its part lies one meter from its origin, and it comes in with a spin that is dropped. Its origin must stay as still as it was.
    World frozen;
    Body still = spun;
    frozen.params.gravity = glm::vec3(0.0f);
    still.motion          = Motion::Dynamic;
    still.freezeRotation  = true;
    const uint32_t held = frozen.add(still, {boxPart(glm::vec3(0.2f), arm)});
    frozen.step();
    CHECK(frozen[held].linearVelocity == glm::vec3(0.0f));
    CHECK(frozen[held].position == glm::vec3(0.0f));
}

TEST("a body turns about its center of mass, wherever its origin is") {
    // The body's only part lies one meter above its origin. The body spins in the air with its part standing still, so the origin must circle the part.
    const glm::vec3 up(0.0f, 1.0f, 0.0f);
    const Part parts[] = {boxPart(glm::vec3(0.2f), up), capsulePart(0.2f, 0.3f, up)};
    for (const Part& part : parts) {
        World world;
        world.params.gravity = glm::vec3(0.0f);
        Body  body;
        body.angularDamping  = 0.0f;
        body.angularVelocity = glm::vec3(0.0f, 0.0f, 3.0f);
        body.linearVelocity  = -glm::cross(body.angularVelocity, up);
        const uint32_t offset = world.add(body, {part});
        float wander = 0.0f;
        for (int i = 0; i < 60; ++i) {
            world.step();
            const glm::vec3 center = world[offset].position + world[offset].rotation * up;
            wander = std::max(wander, glm::length(center - up));
        }
        CHECK(wander < 1e-3f);
        CHECK(glm::length(world[offset].position) > 0.5f);
    }

    // Tilted by 20 degrees, a tall box falls over and a squat one rights itself, whether the body's origin is at the center or at the base.
    for (const bool atBase : {false, true}) {
        for (const bool tall : {true, false}) {
            World           tilted;
            tilted.floor();
            const glm::vec3 half = tall ? glm::vec3(0.2f, 1.0f, 0.2f) : glm::vec3(1.0f, 0.2f, 1.0f);
            const glm::quat lean = glm::angleAxis(glm::radians(20.0f), glm::vec3(0.0f, 0.0f, 1.0f));
            // On the bottom edge it leans over, just touching the floor.
            const glm::vec3 edge(-half.x, -half.y, 0.0f);
            const glm::vec3 middle = glm::vec3(0.0f, 0.001f, 0.0f) - lean * edge;
            Body            box;
            box.rotation = lean;
            box.position = atBase ? middle - lean * glm::vec3(0.0f, half.y, 0.0f) : middle;
            const glm::vec3 partAt = atBase ? glm::vec3(0.0f, half.y, 0.0f) : glm::vec3(0.0f);
            const uint32_t  index  = tilted.add(box, {boxPart(half, partAt)});
            tilted.step(240);
            if (tall) CHECK(tiltDegrees(tilted[index]) > 80.0f);
            else CHECK(tiltDegrees(tilted[index]) < 1.0f);
        }
    }
}
