// Integration and the solver: gravity and damping, resting and stacking, bouncing, recovery, friction, mass, and the bodies that do not move.

#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <utility>
#include <vector>

#include <glm/gtc/constants.hpp>

#include "vkm_physics/detail/mass_model.h"
#include "vkm_physics/detail/solver.h"
#include "vkm_physics/geometry/rotation.h"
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

// Whether @p a and @p b stand and move alike to the bit: their poses and velocities.
bool sameMotion(const Body& a, const Body& b) {
    return std::memcmp(&a.position, &b.position, sizeof(a.position)) == 0
        && std::memcmp(&a.rotation, &b.rotation, sizeof(a.rotation)) == 0
        && std::memcmp(&a.linearVelocity, &b.linearVelocity, sizeof(a.linearVelocity)) == 0
        && std::memcmp(&a.angularVelocity, &b.angularVelocity, sizeof(a.angularVelocity)) == 0;
}

} // namespace

TEST("gravity, its scale, and damping act per second, alike at any step length") {
    Body falling;
    falling.linearDamping = 0.0f;
    for (const float hertz : {60.0f, 120.0f, 240.0f}) {
        CHECK_NEAR(flown(falling, 1.0f, hertz).linearVelocity.y, -9.81f, 1e-3f);
    }
    falling.gravityScale = 0.5f;
    CHECK_NEAR(flown(falling, 1.0f, 60.0f).linearVelocity.y, -4.905f, 1e-3f);
    falling.gravityScale = 0.0f;
    CHECK(flown(falling, 1.0f, 60.0f).linearVelocity == glm::vec3(0.0f));

    // A damping of 0.5 a second leaves about e^-0.5 of a speed after a second, at any rate.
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

TEST("a box rests on a floor without drift or jitter") {
    World          world;
    world.floor();
    const uint32_t box = world.box(glm::vec3(0.0f, 0.5f, 0.0f));
    world[box].canSleep = false;
    world.step(60);
    const Body settled = world[box];
    world.step(120);
    // Settled, it stays to a thousandth of a millimeter, as deep as its contact gives and no deeper.
    CHECK_NEAR(world[box].position, settled.position, 1e-6f);
    CHECK_NEAR(world[box].position.y, 0.5f, 0.001f);
    CHECK(tiltDegrees(world[box]) < 0.05f);
    CHECK(glm::length(world[box].linearVelocity) < 1e-5f);
}

TEST("a tall stack stands, turned or square, without walking or leaning") {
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

TEST("a contact slower than RESTITUTION_THRESHOLD as it came in does not bounce, whatever a step's pull adds, and a faster one does, by the larger restitution") {
    const float fast = 6.0f;
    CHECK(rebound(fast, 0.8f, 0.0f) > 0.7f * fast);
    CHECK(rebound(fast, 0.8f, 0.0f) < 0.9f * fast);
    CHECK(rebound(fast, 0.0f, 0.8f) > 0.7f * fast);
    CHECK(rebound(fast, 0.0f, 0.0f) < 0.1f);
    CHECK(rebound(RESTITUTION_THRESHOLD * 0.5f, 1.0f, 1.0f) < 0.1f);
    // Touching as the step begins, under its pull's 0.16 m/s a step: a bounce from 1.06 m/s would leave faster than it came.
    CHECK(rebound(RESTITUTION_THRESHOLD * 0.9f, 1.0f, 1.0f, -CONTACT_TOLERANCE) < 0.1f);
}

TEST("a bounce returns no more than came in: a rod lying on a frictionless floor, one end landing as the other rises, at any restitution") {
    // Poisson's law: each point's impulse is the one that stopped its approach and restitution's share again, which ends with (1 - e^2) / 2 P^T A P less than came in; per point, each bouncing its own approach, a uniform rod whose ends come in at -a and +c leaves with m c (a - c) / 6 more.
    const float landing = 4.0f;
    for (const bool box : {false, true}) {
        for (const float restitution : {1.0f, 0.95f, 0.5f}) {
            for (const float rising : {0.0f, 1.0f, 2.0f, 3.0f, 3.9f}) {
                World world;
                world.params.gravity = glm::vec3(0.0f);
                const uint32_t ground = world.floor();
                // Along x, a tenth of a millimeter into the floor, so both ends touch as the step begins.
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
                // Its end at -x comes in at the landing speed, its end at +x rises at the other.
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

TEST("a bounce returns no more than came in: a rod 442 times as long as it is thick, landing at restitution 1 on its end's face or on two corners of it") {
    // Its spin about its length is 1e5 times freer than across it, so each corner's push moves the others' approach: stopped a point at a time, the passes left it 1.5 % more than came in on two corners, 0.03 % on four.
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
        // Leaning about z, so its end's corners at -x touch first, and about x by across, a tenth of a millimeter in.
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
        // Undamped, so damping hides no energy made.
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

TEST("a bounce returns no more than came in: a capsule as long as unfit takes, see-sawing on its ends at restitution 1 for three seconds") {
    // The domain's sweep, seed 959 of its drop scenes: 47 m long and 6 cm in radius, near MAX_INERTIA_SPREAD. Its inverse inertia turned into the world as one tensor kept the hard axes' share only to a float's spacing of the easy one's: struck on an end, it moved 0.17 % off what its response there said, and its bounces made 0.76 % over the three seconds.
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

TEST("a bounce returns no more than came in, however many passes find it: a crate struck at restitution 1 by a kinematic slab leaves it at the speed it came in at") {
    // The domain's struck 1650. Each of the bounce's passes found the approach from the crate's float velocity less the impulses so far; a pass's correction under that velocity's spacing rounded away while its impulse was kept, so the next pushed again for it, and the crate left 5e-6 faster than it came in, more with every pass. Its bound is sixteen of a float's roundings of the speed, 2^-20 of it; in float the passes left it 92 over.
    World world;
    world.params.gravity = glm::vec3(0.0f);
    world.params.dt      = 0.001f;
    // Its numbers to the bit, as a float's rounding is the story.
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

TEST("a body struck again the step after it landed returns no more than came in, bouncing or not: a pair coming in fast starts from its floor, not the push it carried") {
    // The domain's fast 2046: a cube 2 cm across of 1e9 kg landing at 977 m/s on a log 1 cm in radius, at friction 2 and restitution 0.95, whose turn brings a point on another edge into the log the step after it bounced off it, at 3.3 m/s. Started from its share of the push the cache carried of the landing, ten times its floor, the contact threw that point out at 68 m/s for one pass of each kind to take back, and it left with 2.4 times the energy it came in with; struck at restitution 0, which no floor holds, 2.1 times. A step may round the energy by ROUNDING_SHARE of it (domain.cpp), 3.2e-6: past 1e-5, about three times that, it is made.
    for (const bool bouncing : {true, false}) {
        World world;
        world.params.gravity = glm::vec3(0.0f);
        world.params.dt      = 0x1.111112p-9f;
        // Its numbers to the bit, the step before it lands.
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
            // Its landing bounces; the strike after it, at the cube's restitution or none.
            if (s == 2 && !bouncing) world[index].restitution = 0.0f;
            const double before = energyOf(world, index);
            world.step();
            CHECK(energyOf(world, index) <= before * (1.0 + 1e-5));
        }
    }
}

TEST("a cube its bounce spins less than MAX_TURN a step keeps the bounce, and one spun past it is held to it and only loses: a frictionless cube 4 cm across struck corner first at restitution 1 on a slab or a log 2 cm in radius") {
    // Past 0.48 rad a step at a cube's corner, the bounce's own turn can bring a point of what it struck back in, which the passes stop as a contact at rest (MAX_TURN). Inside: no bounce spins the cube past MAX_TURN a step where all that came in, spun into its least moment, would not (its speed times the step over the root of its moment over its mass, (2/3) of its half-size squared), at three quarters and all of that speed at 120 and 240 Hz, at four sub-steps; each keeps at least 0.9 of what came in but what comes back slower than RESTITUTION_THRESHOLD (the corner probes, 512 turns at speeds up to that, kept 0.956 of it). Outside, at 60 Hz at 5 and 10 m/s and 240 Hz at 30: no step turns the cube past MAX_TURN, and the cut only takes energy; a step may round the energy by ROUNDING_SHARE of it (domain.cpp), 3.2e-6: past 1e-5 it is made.
    // Turned every way, by a generator whose draws are the same in every build.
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
                    // Along z, its top at y = 0.
                    Body body;
                    body.motion   = Motion::Static;
                    body.position = glm::vec3(0.0f, -0.02f, 0.0f);
                    body.rotation = glm::angleAxis(glm::half_pi<float>(), glm::vec3(1.0f, 0.0f, 0.0f));
                    ground        = world.add(body, {capsulePart(0.02f, 5.0f)});
                } else {
                    ground = world.floor(0.0f);
                }
                // Its lowest corner a tenth of a millimeter over x = 0.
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

TEST("a bounce meets what holds the body it strikes: a ball dropped on a crate resting on a floor leaves at its restitution of the speed it came in at") {
    // A crate of its own mass, so what holds it must reach through the crate: a compression pass to a biased pass left it at 2.47 m/s.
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

TEST("a bounce meets what holds the body it strikes through a stack and a joint, whatever bounces elsewhere that step: a ball leaves at the speed it came in at off a bob, and at what the passes reach off six crates") {
    // Off six crates resting on a floor, alone and as a box of 10 tonnes or a million kilograms lands 20 m away, in its own island: once judged by the heavy box's impulses, a tolerance loop over every island at once stopped the stack's passes at 4.64 and 1.25 m/s. The bounce's COMPRESSION_PASSES reach 4.71 of the 5 through six crates, never past it. Then off a bob pinned at its center, and one hung by a rod struck along it: worked as if the joint were not there, the ball kept a sixtieth of its speed off the 1 kg bob, 82 % off the 10 kg one.
    float alone = 0.0f;
    for (const float heavy : {0.0f, 1e4f, 1e6f}) {
        World world;
        world.params.gravity = glm::vec3(0.0f);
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
            // A point joint at the bob's center; a rod from its top to a meter up.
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

TEST("a step turns a lone ball by all its spin's angle: one spun half a turn a step turns half a turn") {
    World world;
    world.params.gravity = glm::vec3(0.0f);
    const uint32_t ball = world.capsule(glm::vec3(0.0f), 0.5f, 0.0f);
    world[ball].angularDamping  = 0.0f;
    world[ball].angularVelocity = glm::vec3(0.0f, glm::pi<float>() / world.params.dt, 0.0f);
    world.step();
    // Half a turn about y, either sign; to first order it would turn 115 degrees.
    CHECK(std::fabs(world[ball].rotation.y) > 1.0f - 1e-6f);
}

TEST("a step turns a Dynamic body at most MAX_TURN by a spin that moves its surface, cut to it at a loss of energy, never a gain: a lone ball, and a lone capsule about its own axis, spin as fast as they are handed") {
    World world;
    world.params.gravity = glm::vec3(0.0f);
    const float most = MAX_TURN / world.params.dt;

    const uint32_t box     = world.box(glm::vec3(-5.0f, 0.0f, 0.0f), glm::vec3(0.1f));
    const uint32_t ball    = world.capsule(glm::vec3(0.0f), 0.1f, 0.0f);
    const uint32_t capsule = world.capsule(glm::vec3(5.0f, 0.0f, 0.0f), 0.1f, 0.3f);
    for (const uint32_t index : {box, ball, capsule}) world[index].angularDamping = 0.0f;
    world[box].angularVelocity = glm::vec3(0.0f, 3.0f * most, 0.0f);
    // Across the axis it was made with, which a capsule would hold.
    world[ball].angularVelocity = glm::vec3(2.0f * most, 0.0f, 0.0f);
    // Standing, its axis is y: the spin about it is free, the one across it held.
    world[capsule].angularVelocity = glm::vec3(3.0f * most, 3.0f * most, 0.0f);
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
    // Turning as a top, its spin along its axis wherever the axis went, and across it no more than the bound.
    const glm::vec3 axis = world[capsule].rotation * glm::vec3(0.0f, 1.0f, 0.0f);
    const float along    = glm::dot(world[capsule].angularVelocity, axis);
    CHECK_NEAR(along, 3.0f * most, 1e-3f * most);
    CHECK_NEAR(glm::length(world[capsule].angularVelocity - axis * along), most, 1e-3f * most);
    CHECK(energyOf(world, capsule) < capsuleSpun);
}

TEST("a lone capsule turns as a top without torque, however fast about its axis: a thin one tips by its spin across its axis, a squat one keeps its angular momentum") {
    World world;
    world.params.gravity = glm::vec3(0.0f);
    const float half = glm::pi<float>() / world.params.dt;
    // Standing, its axis is y: spun five half turns a step about it, slowly across it about x.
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
    // Tipped toward z by its turn across: turned about its whole spin at once, its axis would only cone about it.
    const float tip = across * world.params.dt;
    const glm::vec3 axis = world[thin].rotation * glm::vec3(0.0f, 1.0f, 0.0f);
    CHECK_NEAR(axis, glm::vec3(0.0f, std::cos(tip), std::sin(tip)), 1e-4f);
    CHECK_NEAR(glm::dot(world[thin].angularVelocity, axis), 5.0f * half, 0.5f);
    CHECK_NEAR(energyOf(world, thin), thinSpun, thinSpun * 1e-5);
    // Two seconds on, with no torque, its momentum where it was: a thin top's rule moved this one's by 1.3 times its size.
    for (int s = 1; s < 120; ++s) world.step();
    CHECK(glm::length(momentumOf(world[squat]) - momentum) < 1e-4f * glm::length(momentum));
    CHECK_NEAR(energyOf(world, squat), squatSpun, squatSpun * 1e-5);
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
    // No pass asks more than MAX_RECOVERY_SPEED, and what it asked is taken back each step.
    CHECK(rise > 0.0f);
    CHECK(rise <= Vkm::Physics::MAX_RECOVERY_SPEED * world.params.dt * 1.01f);
    CHECK(glm::length(world[box].linearVelocity) < 0.05f);
    CHECK_NEAR(world[box].position.y, 0.5f, 0.02f);
}

TEST("a spinning body its contact's recovery turns keeps its spin's energy: a lone capsule's spin along its axis turns with the axis") {
    // A 4 cm capsule spinning on one end on a triangle floor with no pull, a hair into it: each step's recovery turns it a little, and a spin left where it was in the world would find the body's inertia turned under it, a tenth of a percent more energy a step.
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

TEST("friction is a cone, the two bodies' geometric mean: a box holds on a slope shallower than its friction and slides on a steeper one, any way down") {
    // Friction 0.5 holds up to about 26.6 degrees. Down the slope about z the slide runs along one of the friction axes a contact takes from its normal; about the diagonal, between them.
    const glm::vec3 straight(0.0f, 0.0f, 1.0f);
    const glm::vec3 diagonal(1.0f, 0.0f, 1.0f);
    CHECK(slid(20.0f, straight) < 0.01f);
    CHECK(slid(20.0f, diagonal) < 0.01f);
    const float along   = slid(35.0f, straight);
    const float between = slid(35.0f, diagonal);
    CHECK(along > 1.0f);
    CHECK_NEAR(between, along, along * 0.05f);

    // Rubber, 1.0, on a slope of 0.16: 0.4 together, which holds up to about 21.8 degrees.
    CHECK(slid(20.0f, straight, 1.0f, 0.16f) < 0.01f);
    CHECK(slid(25.0f, straight, 1.0f, 0.16f) > 0.5f);
}

TEST("a contact parting from a floor keeps its slide, however great the two frictions") {
    // Two frictions whose product passes a float's range: the contact has no push, so it has no friction either.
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

TEST("a heavy body rests on a light one, ten and thirty times its mass") {
    for (const float ratio : {10.0f, 30.0f}) {
        World          world;
        world.floor();
        const uint32_t light  = world.box(glm::vec3(0.0f, 0.5f, 0.0f), glm::vec3(0.5f), 1.0f);
        const uint32_t heavy  = world.box(glm::vec3(0.0f, 1.5f, 0.0f), glm::vec3(0.5f), ratio);
        world[light].canSleep = false;
        world[heavy].canSleep = false;
        world.step(180);
        // Each contact gives a little under the load, by its spring.
        CHECK_NEAR(world[light].position.y, 0.5f, 0.012f);
        CHECK_NEAR(world[heavy].position.y, 1.5f, 0.025f);
        CHECK(tiltDegrees(world[heavy]) < 1.0f);
    }
}

TEST("a kinematic body pushes by its velocities and is never pushed, a static one never moves nor carries what it touches, and freezeRotation turns nothing, a spin handed in dropped") {
    World world;
    world.floor();
    // Handed velocities, which a static body's are not read: nor do they wake it.
    world[0].linearVelocity  = glm::vec3(0.0f, 0.0f, 3.0f);
    world[0].angularVelocity = glm::vec3(0.0f, 1.0f, 0.0f);
    world[0].sleeping        = true;
    const uint32_t rider = world.box(glm::vec3(6.0f, 0.5f, 0.0f));
    Body  wall;
    wall.motion         = Motion::Kinematic;
    wall.position       = glm::vec3(-1.0f, 0.5f, 0.0f);
    wall.linearVelocity = glm::vec3(2.0f, 0.0f, 0.0f);
    const uint32_t pusher = world.add(wall, {boxPart(glm::vec3(0.2f, 0.5f, 2.0f))});
    // Struck off its center, so a free box would turn.
    const uint32_t frozen = world.box(glm::vec3(0.0f, 0.5f, 2.2f));
    world[frozen].freezeRotation = true;
    // And handed a spin, which it drops.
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

TEST("a body as small and as light as unfit takes rests on a floor, its position and spin finite") {
    // Its inertia's three axes multiply to below the least normal float.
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

TEST("a lone capsule spins about its axis more freely than its box, and the box model is the parts' bound") {
    const Part capsule = capsulePart(0.3f, 0.6f);
    const AABB bounds = bodyBounds(&capsule, 1);
    const Part box = boxPart(bounds.halfExtent());
    const glm::vec3 asCapsule = MassModel::of(&capsule, 1, bounds).inertia(10.0f);
    const glm::vec3 asBox     = MassModel::of(&box, 1, bounds).inertia(10.0f);
    CHECK(asCapsule.y < 0.8f * asBox.y);
    CHECK(asCapsule.x < asBox.x);
    // Solid cylinder and caps: 1/2 m r^2 is the cylinder's own, a ball's 2/5 m r^2.
    CHECK(asCapsule.y > 0.4f * 10.0f * 0.09f);
    CHECK(asCapsule.y < 0.5f * 10.0f * 0.09f);

    // Two boxes side by side: one box over both, centered between them.
    const Part pair[] = {
        boxPart(glm::vec3(0.5f), glm::vec3(-1.0f, 0.0f, 0.0f)),
        boxPart(glm::vec3(0.5f), glm::vec3(2.0f, 1.0f, 0.0f)),
    };
    const MassModel model = MassModel::of(pair, 2, bodyBounds(pair, 2));
    CHECK(model.center == glm::vec3(0.5f, 0.5f, 0.0f));
    CHECK(model.halfExtents == glm::vec3(2.0f, 1.0f, 0.5f));
    CHECK(MassModel::of(nullptr, 0, AABB{}).inertia(1.0f) == glm::vec3(0.0f));
}

TEST("a capsule as long and thin as MAX_INERTIA_SPREAD lets it be, lying across a slope, rolls down it as fast as its shape says") {
    // From rest, friction 1, on 10 degrees: a solid cylinder's g sin(a) t / (1 + 1/2) a second on, its caps too small to count.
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

TEST("a thin rod struck on a floor of a box or of triangles turns about its length as its surface rolls, making no energy") {
    // Friction turns a rod about its length by its arm to where it meets the floor: an arm short of its surface, inside it by the depth, spins it the faster as its radius is thin against that depth.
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
                    // A fast body's hold keeps one step's fall at the speed it struck at (docs/how-it-works.md, "Fast bodies").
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

TEST("a body's linear velocity is its origin's, whatever moves it: a kinematic spun about its origin, made Dynamic, carries its part on as it moved, and one frozen in rotation drops a spin, not its velocity") {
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

    // The part a meter out moves at ten meters a second; let go, it keeps that.
    world[body].motion = Motion::Dynamic;
    const glm::vec3 partSpeed = glm::cross(spun.angularVelocity, arm);
    world.step();
    const Body& now = world[body];
    const glm::vec3 part = now.position + now.rotation * arm;
    CHECK(glm::length(part - (arm + partSpeed * world.params.dt)) < 1e-4f);
    const glm::vec3 partVelocity = now.linearVelocity + glm::cross(now.angularVelocity, now.rotation * arm);
    CHECK(glm::length(partVelocity - partSpeed) < 1e-4f);

    // Its part a meter from its origin, handed a spin it drops: its origin stays as still as it was.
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

TEST("a body turns about its center of mass, wherever its origin is, and topples as its shape says") {
    // Its only part, a box or a capsule, a meter above its origin: spun in the air, its origin moving as the part's spin carries it, the part stays put and the origin circles it.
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

    // Tilted 20 degrees on its edge: a tall box falls over, a squat one rights itself. Its origin at its base, as a model's often is, changes neither.
    for (const bool atBase : {false, true}) {
        for (const bool tall : {true, false}) {
            World           tilted;
            tilted.floor();
            const glm::vec3 half = tall ? glm::vec3(0.2f, 1.0f, 0.2f) : glm::vec3(1.0f, 0.2f, 1.0f);
            const glm::quat lean = glm::angleAxis(glm::radians(20.0f), glm::vec3(0.0f, 0.0f, 1.0f));
            // Standing on the bottom edge it leans over, just touching the floor.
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

TEST("coasted through a whole step lands where a step under no gravity leaves a body nothing reaches, to the bit, whatever gravity it is handed: however it turns, at the domain's corner, at any rate and sub-steps, and a body the step does not move as handed") {
    const glm::vec3 off(0.7f, -0.4f, 1.1f);
    Body spun;
    spun.rotation        = glm::normalize(glm::quat(0.9f, 0.1f, -0.3f, 0.2f));
    spun.linearVelocity  = glm::vec3(3.0f, 1.0f, -2.0f);
    spun.angularVelocity = glm::vec3(4.0f, -9.0f, 2.0f);
    spun.linearDamping   = 0.3f;
    spun.angularDamping  = 0.6f;

    Body fast      = spun;
    Body frozen    = spun;
    Body launched  = spun;
    Body edge      = spun;
    Body fixed     = spun;
    Body kinematic = spun;
    Body remote    = spun;

    fast.angularVelocity  = glm::vec3(0.0f, 0.0f, 3.0f * MAX_TURN / MAX_DT);
    frozen.freezeRotation = true;
    launched.sleeping     = true;
    fixed.motion          = Motion::Static;
    kinematic.motion      = Motion::Kinematic;
    remote.simulated      = false;

    // As near the world's edge and its speed limit as a step takes, and pulled near the most it takes.
    edge.position        = glm::vec3(990.0f, -990.0f, 990.0f);
    edge.linearVelocity  = glm::vec3(-500.0f, 400.0f, 300.0f);
    edge.angularVelocity = glm::vec3(30.0f, 0.0f, -20.0f);
    edge.gravityScale    = 2.0f;

    const Part box = boxPart(glm::vec3(0.3f, 0.1f, 0.5f), off);
    const std::vector<std::pair<Body, std::vector<Part>>> cases = {
        {spun, {box}},
        {spun, {boxPart(glm::vec3(0.2f), off), capsulePart(0.1f, 0.4f, -off)}},
        {spun, {capsulePart(0.1f, 0.6f, off)}},
        {spun, {capsulePart(0.3f, 0.0f, off)}},
        {fast, {box}},
        {frozen, {box}},
        {launched, {box}},
        {edge, {box}},
        {fixed, {box}},
        {kinematic, {box}},
        {remote, {box}},
    };
    const std::pair<float, int> rates[] = {{MAX_DT, 4}, {1.0f / 64.0f, 1}, {1.0f / 240.0f, 7}};
    for (const auto& [handed, own] : cases) {
        for (const auto& [dt, subSteps] : rates) {
            const StepParams pulled{glm::vec3(0.0f, -9.81f, 0.0f), subSteps, dt, false};

            World world;
            world.params.gravity  = glm::vec3(0.0f);
            world.params.dt       = dt;
            world.params.subSteps = subSteps;
            const uint32_t index = world.add(handed, own);
            const Body ahead     = coasted(world[index], world.parts, pulled, 1.0f);
            world.step();
            CHECK(sameMotion(ahead, world[index]));
        }
    }
}

TEST("coasted part way through a step takes the step's own sub-steps: half of four is a step under no gravity of half the time in two, and a share of a sub-step meets each end of it") {
    Body body;
    body.linearVelocity  = glm::vec3(2.0f, 5.0f, -1.0f);
    body.angularVelocity = glm::vec3(3.0f, -6.0f, 1.0f);
    const std::vector<Part> own = {boxPart(glm::vec3(0.3f, 0.1f, 0.5f), glm::vec3(0.7f, -0.4f, 1.1f))};
    const float dt = 1.0f / 64.0f;

    World world;
    world.params.dt       = dt;
    world.params.subSteps = 4;
    const uint32_t index = world.add(body, own);
    const auto at = [&](float share) { return coasted(world[index], world.parts, world.params, share); };
    const auto stepped = [&](int subSteps) {
        World shorter;
        shorter.params.gravity  = glm::vec3(0.0f);
        shorter.params.dt       = dt * 0.25f * static_cast<float>(subSteps);
        shorter.params.subSteps = subSteps;
        const uint32_t moved = shorter.add(body, own);
        shorter.step();
        return shorter[moved];
    };
    CHECK(sameMotion(at(0.25f), stepped(1)));
    CHECK(sameMotion(at(0.5f), stepped(2)));
    CHECK(sameMotion(at(0.75f), stepped(3)));

    // No jump where a sub-step ends, from either side.
    const glm::vec3 arm(1.0f, 0.0f, 0.0f);
    for (const float share : {0.25f, 0.5f, 0.75f, 1.0f}) {
        const Body end = at(share);
        for (const float beside : {std::nextafter(share, 0.0f), std::nextafter(share, 2.0f)}) {
            if (beside > 1.0f) continue;
            const Body by = at(beside);
            CHECK(glm::length(by.position - end.position) < 1e-5f);
            CHECK(glm::length(by.rotation * arm - end.rotation * arm) < 1e-5f);
        }
    }

    // Spun past MAX_TURN a step, undamped, it turns by the share of MAX_TURN, as the step cuts it.
    Body fast;
    fast.gravityScale    = 0.0f;
    fast.angularDamping  = 0.0f;
    fast.angularVelocity = glm::vec3(0.0f, 0.0f, 3.0f * MAX_TURN / dt);
    const uint32_t spun = world.add(fast, {boxPart(glm::vec3(0.2f))});
    for (const float share : {0.25f, 0.5f, 0.75f}) {
        const glm::vec3 turnedArm = coasted(world[spun], world.parts, world.params, share).rotation * arm;
        CHECK_NEAR(std::atan2(turnedArm.y, turnedArm.x), share * MAX_TURN, 1e-5f);
    }
}

TEST("coasted takes no gravity, which a body's contacts answer: an awake box resting on a floor and a ball rolling on it are drawn on it at every share, not sinking into it") {
    World world;
    world.floor();
    const uint32_t box  = world.box(glm::vec3(0.0f, 0.5f, 0.0f));
    const uint32_t ball = world.capsule(glm::vec3(3.0f, 0.5f, 0.0f), 0.5f, 0.0f);
    world[box].canSleep         = false;
    world[ball].canSleep        = false;
    world[ball].linearVelocity  = glm::vec3(2.0f, 0.0f, 0.0f);
    world[ball].angularVelocity = glm::vec3(0.0f, 0.0f, -4.0f);
    world.step(30);
    CHECK(!world[box].sleeping);
    CHECK(world[ball].linearVelocity.x > 1.0f);

    // Pulled, the box would be drawn a step's fall into the floor by a share of 1: 1.7 mm at 60 Hz.
    for (const uint32_t index : {box, ball}) {
        for (const float share : {0.25f, 0.5f, 0.75f, 1.0f}) {
            const Body drawn = coasted(world[index], world.parts, world.params, share);
            CHECK(std::fabs(drawn.position.y - world[index].position.y) < 5e-5f);
        }
    }
}

TEST("coasted turns a body about its mass's center, which carries its origin on an arc: a part a meter off its origin, spun at 20 rad/s with its center still, stays put through a 64 Hz step, and its origin is 49 mm off its velocity's straight line") {
    World world;
    world.params.gravity = glm::vec3(0.0f);
    world.params.dt      = 1.0f / 64.0f;
    const glm::vec3 arm(1.0f, 0.0f, 0.0f);
    Body body;
    body.linearDamping   = 0.0f;
    body.angularDamping  = 0.0f;
    body.angularVelocity = glm::vec3(0.0f, 0.0f, 20.0f);
    body.linearVelocity  = -glm::cross(body.angularVelocity, arm);
    const uint32_t index = world.add(body, {boxPart(glm::vec3(0.2f), arm)});

    for (const float share : {0.25f, 0.5f, 0.75f, 1.0f}) {
        const Body ahead     = coasted(world[index], world.parts, world.params, share);
        const float seconds  = share * world.params.dt;
        const glm::quat turn = turned(body.rotation, body.angularVelocity, seconds);
        CHECK(glm::length(ahead.position + ahead.rotation * arm - arm) < 1e-6f);
        CHECK(glm::length(ahead.rotation * arm - turn * arm) < 1e-6f);
        CHECK(glm::length(ahead.position - (arm - turn * arm)) < 1e-6f);
    }
    const Body whole = coasted(world[index], world.parts, world.params, 1.0f);
    const glm::vec3 straight = body.position + body.linearVelocity * world.params.dt;
    CHECK_NEAR(glm::length(whole.position - straight), 0.0487f, 1e-4f);
}

TEST("coasted through no time hands the body back to the bit, not rounded through its center, and a sleeper only once a velocity handed it wakes it") {
    World world;
    Body body;
    body.position        = glm::vec3(0.1f, 0.2f, 0.3f);
    body.linearVelocity  = glm::vec3(1.0f, 2.0f, 3.0f);
    body.angularVelocity = glm::vec3(0.0f, 2.0f, 0.0f);
    body.sleepTimer      = 0.25f;
    const uint32_t index = world.add(body, {boxPart(glm::vec3(0.5f), glm::vec3(100.37f, 0.0f, 0.0f))});
    CHECK(sameMotion(coasted(world[index], world.parts, world.params, 0.0f), world[index]));
    const Body awake = coasted(world[index], world.parts, world.params, 0.5f);
    CHECK(!sameMotion(awake, world[index]));
    CHECK(awake.sleepTimer == 0.25f);

    world[index].sleeping = true;
    const Body still = coasted(world[index], world.parts, world.params, 0.0f);
    CHECK(still.sleeping);
    CHECK(still.sleepTimer == 0.25f);
    const Body woken = coasted(world[index], world.parts, world.params, 0.5f);
    CHECK(sameMotion(woken, awake));
    CHECK(!woken.sleeping);
    CHECK(woken.sleepTimer == 0.0f);

    world[index].linearVelocity  = glm::vec3(0.0f);
    world[index].angularVelocity = glm::vec3(0.0f);
    const Body asleep = coasted(world[index], world.parts, world.params, 0.5f);
    CHECK(sameMotion(asleep, world[index]));
    CHECK(asleep.sleeping);
}
