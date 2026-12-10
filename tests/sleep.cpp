// Islands and sleep, and the replay flag: what rests, what wakes it, and what a step taken again leaves as it was.

#include <algorithm>
#include <cmath>
#include <vector>

#include <glm/gtc/constants.hpp>
#include <glm/gtc/quaternion.hpp>

#include "vkm_physics/detail/islands.h"

#include "vkm_test/check.h"
#include "world.h"

using namespace Vkm::Physics;
using namespace Vkm::PhysicsTest;

namespace {

uint32_t restingBox(World& world, const glm::vec3& at = glm::vec3(0.0f, 0.4999f, 0.0f)) {
    return world.box(at);
}

int stepsToSleep(World& world, uint32_t body, int limit) {
    for (int i = 1; i <= limit; ++i) {
        world.step();
        if (world[body].sleeping) return i;
    }
    return -1;
}

int restSteps(const World& world) { return static_cast<int>(Vkm::Physics::SLEEP_DELAY / world.params.dt); }

} // namespace

TEST("a body sleeps after SLEEP_DELAY at rest, measured at its fastest point, not its center or its origin") {
    World          world;
    world.floor();
    const uint32_t box = restingBox(world);
    // SLEEP_DELAY of rest, give or take the step it settles in.
    const int steps = stepsToSleep(world, box, 120);
    CHECK(steps >= restSteps(world));
    CHECK(steps <= restSteps(world) + 3);

    // Turning slowly about their centers on a floor with no friction: a plank's ends move faster than resting allows, a small box's corners do not, nor do they where the box lies 3 m off its origin, which sweeps an arc around it at 0.12 m/s. Their centers move alike, not at all.
    for (const int shape : {0, 1, 2}) {
        World spinning;
        const bool plank = shape == 0;
        const glm::vec3 half = plank ? glm::vec3(2.0f, 0.1f, 0.1f) : glm::vec3(0.2f, 0.1f, 0.2f);
        const glm::vec3 off  = shape == 2 ? glm::vec3(3.0f, 0.0f, 0.0f) : glm::vec3(0.0f);
        const uint32_t ground = spinning.floor();
        Body body;
        body.position = glm::vec3(0.0f, 0.0999f, 0.0f) - off;
        const uint32_t turning = spinning.add(body, {boxPart(half, off)});

        spinning[ground].friction         = 0.0f;
        spinning[turning].friction        = 0.0f;
        spinning[turning].angularDamping  = 0.0f;
        spinning[turning].angularVelocity = glm::vec3(0.0f, 0.04f, 0.0f);
        spinning[turning].linearVelocity  = glm::cross(spinning[turning].angularVelocity, -off);
        const int took = stepsToSleep(spinning, turning, 240);
        if (plank) CHECK(took == -1);
        else CHECK(took > 0);
    }
}

TEST("a body sleeps only once the recovery has lifted it out of what it sank into: its move counts, which the relax pass leaves out of its velocity") {
    // A cube set 20 cm into a floor at 1 ms steps, the shortest the sweep draws, where its recovery lifts slowly.
    World world;
    world.params.dt = 1e-3f;
    world.floor();
    const uint32_t box = world.box(glm::vec3(0.0f, 0.3f, 0.0f));
    std::vector<float> rises;
    for (int i = 0; i < 10 * restSteps(world) && !world[box].sleeping; ++i) {
        const float before = world[box].position.y;
        world.step();
        rises.push_back((world[box].position.y - before) / world.params.dt);
    }
    REQUIRE(world[box].sleeping);
    // Through the delay it rested, it rose slower than resting allows.
    float fastest = 0.0f;
    const size_t rested = std::min(rises.size(), static_cast<size_t>(restSteps(world)));
    for (size_t i = rises.size() - rested; i < rises.size(); ++i) fastest = std::max(fastest, std::fabs(rises[i]));
    CHECK(fastest < SLEEP_SPEED);
}

TEST("a body resting far out, where its recovery's push rounds away, sleeps: its rest is the move its pose took, not the solve's") {
    // A cube set 5 cm into a floor facing (1, 1, 1), 900 m out along each axis and pulled straight into it, at 1 ms steps: the recovery lifts it until each axis' share of what it asks a step rounds away there, some 12 mm deep.
    World world;
    world.params.dt         = 1e-3f;
    const glm::vec3 up = glm::normalize(glm::vec3(1.0f));
    world.params.gravity    = -9.81f * up;
    const glm::vec3 across  = glm::cross(glm::vec3(0.0f, 1.0f, 0.0f), up);
    const glm::quat facing  = glm::angleAxis(std::acos(up.y), glm::normalize(across));
    Body ground;
    ground.motion   = Motion::Static;
    ground.position = glm::vec3(900.0f) - 0.5f * up;
    ground.rotation = facing;
    world.add(ground, {boxPart(glm::vec3(5.0f, 0.5f, 5.0f))});
    const uint32_t cube = world.box(glm::vec3(900.0f) + 0.45f * up);
    world[cube].rotation = facing;
    CHECK(stepsToSleep(world, cube, 20 * restSteps(world)) > 0);
}

TEST("a body pushed before SLEEP_DELAY is up rests the whole delay again") {
    World          world;
    world.floor();
    const uint32_t box = restingBox(world);
    for (int i = 0; i < restSteps(world) - 5; ++i) world.step();
    REQUIRE(!world[box].sleeping);

    world[box].linearVelocity = glm::vec3(0.5f, 0.0f, 0.0f);
    CHECK(stepsToSleep(world, box, 120) >= restSteps(world));
}

TEST("an island sleeps whole, and only while something outside it holds it") {
    World                 world;
    world.floor();
    std::vector<uint32_t> stack;
    for (int i = 0; i < 3; ++i) {
        stack.push_back(restingBox(world, glm::vec3(0.0f, 0.4999f + i * 0.9999f, 0.0f)));
    }
    int asleep    = 0;
    bool together = true;
    for (int i = 0; i < 180; ++i) {
        world.step();
        const int count = world[stack[0]].sleeping + world[stack[1]].sleeping + world[stack[2]].sleeping;
        together        = together && (count == 0 || count == 3);
        asleep          = count;
    }
    CHECK(asleep == 3);
    CHECK(together);

    // Nothing holds two boxes resting against each other in the air: they never sleep.
    World floating;
    floating.params.gravity = glm::vec3(0.0f);
    const uint32_t a = floating.box(glm::vec3(0.0f));
    const uint32_t b = floating.box(glm::vec3(0.999f, 0.0f, 0.0f));
    floating.step(180);
    CHECK(!floating[a].sleeping);
    CHECK(!floating[b].sleeping);
}

TEST("bodies a joint holds apart are one island: they sleep together, and a push to one wakes the other") {
    World world;
    world.floor();
    // B dropped from a few centimeters, so alone it would come to rest after A.
    const uint32_t a = restingBox(world, glm::vec3(-1.0f, 0.4999f, 0.0f));
    const uint32_t b = restingBox(world, glm::vec3(1.0f, 0.53f, 0.0f));
    Joint rod;
    rod.type  = JointType::Distance;
    rod.bodyA = a;
    rod.bodyB = b;
    world.joints.push_back(rod);
    bool together = true;
    for (int i = 0; i < 180; ++i) {
        world.step();
        together = together && world[a].sleeping == world[b].sleeping;
    }
    REQUIRE(world[a].sleeping);
    CHECK(together);

    world[a].linearVelocity = glm::vec3(0.5f, 0.0f, 0.0f);
    world.step();
    CHECK(!world[a].sleeping);
    CHECK(!world[b].sleeping);
}

TEST("a sleeper is woken by an awake body or a driven kinematic one touching it, never by a static or a still one") {
    World world;
    world.floor();
    const uint32_t hit    = restingBox(world, glm::vec3(0.0f, 0.4999f, 0.0f));
    const uint32_t pushed = restingBox(world, glm::vec3(5.0f, 0.4999f, 0.0f));
    const uint32_t idle   = restingBox(world, glm::vec3(10.0f, 0.4999f, 0.0f));
    for (const uint32_t box : {hit, pushed, idle}) world[box].sleeping = true;

    const uint32_t ball = world.capsule(glm::vec3(-3.0f, 0.3f, 0.0f), 0.3f, 0.0f);
    world[ball].linearVelocity = glm::vec3(6.0f, 0.0f, 0.0f);

    Body paddle;
    paddle.motion         = Motion::Kinematic;
    paddle.position       = glm::vec3(5.7f, 0.5f, 0.0f);
    paddle.linearVelocity = glm::vec3(-0.5f, 0.0f, 0.0f);
    const uint32_t driven = world.add(paddle, {boxPart(glm::vec3(0.2f, 0.5f, 0.5f))});

    // Another, beside the idle box, standing still.
    paddle.position       = glm::vec3(10.69f, 0.5f, 0.0f);
    paddle.linearVelocity = glm::vec3(0.0f);
    world.add(paddle, {boxPart(glm::vec3(0.2f, 0.5f, 0.5f))});

    bool hitWoke    = false;
    bool pushedWoke = false;
    bool idleWoke   = false;
    for (int i = 0; i < 40; ++i) {
        world[driven].position += world[driven].linearVelocity * world.params.dt;
        world.step();
        hitWoke    = hitWoke || !world[hit].sleeping;
        pushedWoke = pushedWoke || !world[pushed].sleeping;
        idleWoke   = idleWoke || !world[idle].sleeping;
    }
    CHECK(hitWoke);
    CHECK(pushedWoke);
    CHECK(!idleWoke);
}

TEST("a trigger its caller carries over a sleeping body leaves it asleep: a trigger pushes nothing") {
    World world;
    world.floor();
    const uint32_t crate = world.box(glm::vec3(0.0f, 0.5f, 0.0f));
    for (int i = 0; i < 600 && !world[crate].sleeping; ++i) world.step();
    REQUIRE(world[crate].sleeping);
    // Reaching 5 cm into the crate's top, carried across it at a walk.
    Body sensor;
    sensor.motion         = Motion::Kinematic;
    sensor.trigger        = true;
    sensor.position       = glm::vec3(-2.0f, 1.75f, 0.0f);
    sensor.linearVelocity = glm::vec3(0.5f, 0.0f, 0.0f);
    const uint32_t s = world.add(sensor, {boxPart(glm::vec3(0.8f))});
    for (int i = 0; i < 240; ++i) {
        world[s].position += world[s].linearVelocity * world.params.dt;
        world.step();
        CHECK(world[crate].sleeping);
    }
}

TEST("a sleeper handed a velocity wakes, and one whose support has gone wakes and falls that step") {
    World          world;
    world.floor();
    const uint32_t thrown = restingBox(world);
    const uint32_t other  = restingBox(world, glm::vec3(5.0f, 0.4999f, 0.0f));
    world[thrown].sleeping = true;
    world[other].sleeping  = true;
    world.step();
    REQUIRE(world[thrown].sleeping);

    world[thrown].linearVelocity = glm::vec3(0.0f, 4.0f, 0.0f);
    world.step();
    CHECK(!world[thrown].sleeping);
    CHECK(world[thrown].position.y > 0.5f);

    // The floor taken away.
    world.bodies.erase(world.bodies.begin());
    const uint32_t falling = other - 1;
    REQUIRE(world[falling].sleeping);
    world.step();
    CHECK(!world[falling].sleeping);
    CHECK(world[falling].linearVelocity.y < -0.1f);
}

TEST("a sleeper woken by a strike takes it in its own axes: a rod asleep across the world's axes, struck on its side near an end at restitution 1, returns no more than came in") {
    World world;
    world.params.gravity = glm::vec3(0.0f);
    // Lying along X, so the world's Y, about which the strike turns it, is across its length, not along it as its own Y is.
    const uint32_t rod = world.capsule(glm::vec3(0.0f), 0.05f, 1.0f);
    world[rod].rotation = glm::angleAxis(glm::half_pi<float>(), glm::vec3(0.0f, 0.0f, 1.0f));
    world[rod].sleeping = true;
    const uint32_t ball = world.capsule(glm::vec3(0.9f, 0.0f, 0.149f), 0.1f, 0.0f);
    world[ball].linearVelocity = glm::vec3(0.0f, 0.0f, -2.0f);
    for (const uint32_t body : {rod, ball}) {
        world[body].restitution = 1.0f;
        world[body].friction    = 0.0f;
    }
    const double before = energyOf(world, rod) + energyOf(world, ball);
    world.step(3);
    CHECK(!world[rod].sleeping);
    CHECK(glm::length(world[rod].angularVelocity) > 0.1f);
    CHECK(energyOf(world, rod) + energyOf(world, ball) <= before * (1.0 + 1e-4));
}

TEST("a body that may not sleep keeps its whole island awake, though it slept before") {
    World          world;
    world.floor();
    const uint32_t below = restingBox(world);
    const uint32_t above = restingBox(world, glm::vec3(0.0f, 1.4998f, 0.0f));
    world[above].canSleep = false;
    world.step(240);
    CHECK(!world[below].sleeping);
    CHECK(!world[above].sleeping);

    // One asleep, woken by its caller and told it may not sleep: the rest it counted before is no rest now.
    World          woken;
    woken.floor();
    const uint32_t box = restingBox(woken);
    REQUIRE(stepsToSleep(woken, box, 4 * restSteps(woken)) > 0);
    woken[box].sleeping = false;
    woken[box].canSleep = false;
    woken.step(240);
    CHECK(!woken[box].sleeping);
}

TEST("a replayed step counts no rest and puts nothing to sleep, and the live steps after it go on as before") {
    World          world;
    world.floor();
    const uint32_t box = restingBox(world);
    world.params.replaying = true;
    world.step(120);
    CHECK(!world[box].sleeping);
    CHECK(world[box].sleepTimer == 0.0f);

    // Handed a rest long past SLEEP_DELAY, as a caller restoring a step does: still not put to sleep.
    world[box].sleepTimer = 10.0f;
    world.step();
    CHECK(!world[box].sleeping);
    world[box].sleepTimer = 0.0f;

    world.params.replaying = false;
    const int steps = stepsToSleep(world, box, 120);
    CHECK(steps >= restSteps(world));
    CHECK(steps <= restSteps(world) + 3);
}

TEST("a body this end does not simulate is never moved, and in a replay is a wall that pairs with nothing still") {
    for (const bool replaying : {false, true}) {
        World          world;
        const uint32_t ground  = world.floor();
        const uint32_t remote  = world.box(glm::vec3(0.0f, 0.4999f, 0.0f));
        const uint32_t hanging = world.box(glm::vec3(5.0f, 3.0f, 0.0f));
        const uint32_t ball    = world.capsule(glm::vec3(-2.0f, 0.4f, 0.0f), 0.4f, 0.0f);

        world.params.replaying     = replaying;
        world[remote].simulated    = false;
        world[hanging].simulated   = false;
        world[ball].linearVelocity = glm::vec3(6.0f, 0.0f, 0.0f);
        // Another end's velocity is its own to keep, and this end moves it nowhere by it.
        world[hanging].linearVelocity = glm::vec3(0.0f, -1.0f, 0.0f);
        const std::vector<Body> start = world.bodies;

        // Once the ball touches it, the ball does not press on into it, as it would into a box that gave.
        bool groundPaired = false;
        bool met          = false;
        float pressing = 0.0f;
        for (int i = 0; i < 40; ++i) {
            world.step();
            for (const ContactManifold& manifold : world.stepper.manifolds()) {
                groundPaired = groundPaired || (manifold.bodyA == remote && manifold.bodyB == ground)
                    || (manifold.bodyA == ground && manifold.bodyB == remote);
            }
            met = met || manifoldOf(world, ball, remote) != nullptr;
            if (met) pressing = std::max(pressing, world[ball].linearVelocity.x);
        }
        CHECK(met);
        CHECK(pressing < 0.5f);
        for (const uint32_t still : {remote, hanging}) {
            CHECK(world[still].position == start[still].position);
            CHECK(world[still].rotation == start[still].rotation);
            CHECK(!world[still].moved);
        }
        CHECK(world[hanging].linearVelocity == glm::vec3(0.0f, -1.0f, 0.0f));
        // The ball met it as a wall and came back.
        CHECK(world[ball].position.x < -0.5f);
        CHECK(groundPaired == !replaying);
    }
}

TEST("a replayed step of a world this end decides carries its contacts and joints on as a live one does") {
    const auto build = [](World& world) {
        world.floor();
        for (int i = 0; i < 4; ++i) {
            const uint32_t box = world.box(glm::vec3(0.1f * i, 0.5f + i * 1.0f, 0.0f));
            world[box].canSleep = false;
        }
        const uint32_t lamp = world.box(glm::vec3(4.0f, 3.0f, 0.0f), glm::vec3(0.2f));
        world[lamp].canSleep       = false;
        world[lamp].linearVelocity = glm::vec3(2.0f, 0.0f, 0.0f);
        Joint chain;
        chain.bodyA         = lamp;
        chain.anchor        = glm::vec3(0.0f, 0.2f, 0.0f);
        chain.fixedPosition = glm::vec3(4.0f, 4.0f, 0.0f);
        chain.type          = JointType::Distance;
        chain.holdTorque    = 5.0f;
        world.joints.push_back(chain);
    };
    World lived;
    World replayed;
    build(lived);
    build(replayed);
    lived.step(60);
    replayed.step(60);
    replayed.params.replaying = true;
    replayed.step(3);
    replayed.params.replaying = false;
    lived.step(3);
    lived.step(60);
    replayed.step(60);
    CHECK(fingerprint(lived.bodies, lived.joints) == fingerprint(replayed.bodies, replayed.joints));
}
