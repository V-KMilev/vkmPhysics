// What comes to rest, what wakes it, and what a repeated step must leave as it was.

#include <algorithm>
#include <cmath>
#include <cstring>
#include <utility>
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

// A plank, body 0, across two posts, bodies 1 and 2, over a floor. Without either post it tips over the other.
constexpr uint32_t PLANK = 0;
constexpr uint32_t POST  = 2;

void plankOnPosts(World& world, Motion posts) {
    world.box(glm::vec3(0.0f, 1.0998f, 0.0f), glm::vec3(1.5f, 0.1f, 0.3f));
    for (const float side : {-1.2f, 1.2f}) {
        Body post;
        post.motion   = posts;
        post.mass     = 50.0f;
        post.position = glm::vec3(side, 0.4999f, 0.0f);
        world.add(post, {boxPart(glm::vec3(0.2f, 0.5f, 0.3f))});
    }
    world.floor();
}

} // namespace

TEST("a body falls asleep once every point of it has been at rest for SLEEP_DELAY") {
    World          world;
    world.floor();
    const uint32_t box = restingBox(world);
    // SLEEP_DELAY of rest, plus a few steps at most for settling.
    const int steps = stepsToSleep(world, box, 120);
    CHECK(steps >= restSteps(world));
    CHECK(steps <= restSteps(world) + 3);

    // Three bodies turn slowly about their centers on a floor without friction. The ends of the plank move faster than rest allows. The corners of the two boxes do not, although the origin of the one that lies 3 m off it moves at 0.12 m/s.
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

TEST("a body that turns slowly about its length falls asleep, wherever its origin lies") {
    // A capsule 2 m long spins about its length on a floor without friction. Its surface moves at 2.5 cm/s, though its spin times its reach comes to ten times rest. The origin of the second lies 3 m off it and moves at 1.5 m/s.
    for (const float off : {0.0f, 3.0f}) {
        World world;
        const uint32_t ground = world.floor();
        Body body;
        // A capsule runs along its own y, which the turn lays along x.
        body.rotation = glm::angleAxis(glm::half_pi<float>(), glm::vec3(0.0f, 0.0f, 1.0f));
        body.position = glm::vec3(0.0f, 0.0499f, -off);
        const uint32_t rod = world.add(body, {capsulePart(0.05f, 0.95f, glm::vec3(0.0f, 0.0f, off))});

        world[ground].friction      = 0.0f;
        world[rod].friction         = 0.0f;
        world[rod].angularDamping   = 0.0f;
        world[rod].angularVelocity  = glm::vec3(0.5f, 0.0f, 0.0f);
        world[rod].linearVelocity   = glm::cross(world[rod].angularVelocity, glm::vec3(0.0f, 0.0f, -off));
        CHECK(stepsToSleep(world, rod, 240) > 0);
    }
}

TEST("a rod lying across a fold in the ground falls asleep, though the fold rolls it a little now and then") {
    // Flat ground meets a slope of 15 degrees along x = 0, and a rod 2 m long falls with one end onto the fold. There a contact runs out every 20 steps, and the rod rolls about its length for a step: its points stay under SLEEP_SPEED, its spin times its reach does not.
    const uint32_t side = 25;
    const float spacing = 0.5f;
    std::vector<float> heights;
    for (uint32_t j = 0; j < side; ++j) {
        for (uint32_t i = 0; i < side; ++i) heights.push_back(0.268f * std::max(0.0f, static_cast<float>(i) * spacing - 6.0f));
    }
    const HeightGrid field(heights, side, spacing);
    World world;
    world.params.dt = 1.0f / 128.0f;
    Body ground;
    ground.motion = Motion::Static;
    Part part;
    part.shape = Shape::HeightGrid;
    part.grid  = &field;
    world.add(ground, {part});
    Body body;
    body.position    = glm::vec3(-0.213111088f, 0.249486312f, 0.81443727f);
    body.rotation    = glm::angleAxis(0.215954274f, glm::vec3(0.0f, 1.0f, 0.0f));
    body.friction    = 0.8f;
    body.restitution = 0.0f;
    const uint32_t rod = world.add(body, {boxPart(glm::vec3(0.05f, 0.05f, 1.0f))});
    CHECK(stepsToSleep(world, rod, 4 * 128) > 0);
}

TEST("a body without parts that swings on a rod does not fall asleep") {
    // It has no corners to ask, so its center is all that moves.
    World world;
    Body bob;
    bob.position = glm::vec3(1.0f, 2.0f, 0.0f);
    const uint32_t swinging = world.add(bob, {});
    Joint rod;
    rod.type            = JointType::Distance;
    rod.bodyA           = swinging;
    rod.connectedAnchor = glm::vec3(0.0f, 2.0f, 0.0f);
    world.joints.push_back(rod);
    CHECK(stepsToSleep(world, swinging, 4 * restSteps(world)) == -1);
}

TEST("a body that is still being lifted out of a floor does not count as at rest") {
    // Set 20 cm deep into a floor. At steps of 1 ms, the shortest that the sweeps in domain.cpp draw, it is lifted out slowly.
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
    // While it counted as resting, it must have risen slower than rest allows.
    float fastest = 0.0f;
    const size_t rested = std::min(rises.size(), static_cast<size_t>(restSteps(world)));
    for (size_t i = rises.size() - rested; i < rises.size(); ++i) fastest = std::max(fastest, std::fabs(rises[i]));
    CHECK(fastest < SLEEP_SPEED);
}

TEST("a body far out falls asleep even where rounding stops the floor from lifting it out") {
    // Set 5 cm deep into a floor that faces (1, 1, 1), 900 m out along each axis. The solver lifts it until the lift of a step is too small to change a float position that far out.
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

TEST("a body that is pushed before it falls asleep must rest the whole delay again") {
    World          world;
    world.floor();
    const uint32_t box = restingBox(world);
    for (int i = 0; i < restSteps(world) - 5; ++i) world.step();
    REQUIRE(!world[box].sleeping);

    world[box].linearVelocity = glm::vec3(0.5f, 0.0f, 0.0f);
    CHECK(stepsToSleep(world, box, 120) >= restSteps(world));
}

TEST("a body that starts to slide in the step it would have fallen asleep in stays awake") {
    World          world;
    const uint32_t ground = world.floor();
    const uint32_t box    = restingBox(world);
    world[ground].friction = 0.0f;
    world[box].friction    = 0.0f;
    for (int i = 0; i < 2 * restSteps(world) && world[box].sleepTimer + world.params.dt < SLEEP_DELAY; ++i) world.step();
    REQUIRE(world[box].sleepTimer + world.params.dt >= SLEEP_DELAY);
    REQUIRE(!world[box].sleeping);

    // A pull of its own sets in, so that the box ends the step a quarter faster than rest allows. Speeding up from rest, it covers less than that in the step, so only its speed shows that it no longer rests.
    world[box].acceleration.x = 1.25f * SLEEP_SPEED / world.params.dt;
    world.step();
    CHECK(!world[box].sleeping);
}

TEST("bodies that touch fall asleep together, and only when something outside holds them") {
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

    // Two boxes rest against each other in the air. Nothing outside holds them, so they never sleep.
    World floating;
    floating.params.gravity = glm::vec3(0.0f);
    const uint32_t a = floating.box(glm::vec3(0.0f));
    const uint32_t b = floating.box(glm::vec3(0.999f, 0.0f, 0.0f));
    floating.step(180);
    CHECK(!floating[a].sleeping);
    CHECK(!floating[b].sleeping);
}

TEST("two bodies on a joint fall asleep together and wake together") {
    World world;
    world.floor();
    // B falls a few centimeters, so by itself it would come to rest later than A.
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

TEST("a sleeping body is woken by a moving body that touches it and not by one that stands still") {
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

    // A second paddle beside the idle box, which does not move.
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

TEST("a sleeping body that hangs just over an awake one sleeps on") {
    // A body the solve does not move has no pull, so the pair keeps no contact in the gap, which would join the two into one island.
    World world;
    world.floor();
    const uint32_t below = world.box(glm::vec3(0.0f, 0.5f, 0.0f));
    const uint32_t lamp  = world.box(glm::vec3(0.0f, 1.251f, 0.0f), glm::vec3(0.25f));
    world[below].canSleep = false;
    world[lamp].sleeping  = true;
    Joint hook;
    hook.bodyA         = lamp;
    hook.anchor        = glm::vec3(0.0f, 0.25f, 0.0f);
    hook.fixedPosition = glm::vec3(0.0f, 1.501f, 0.0f);
    world.joints.push_back(hook);
    world.step(60);
    CHECK(world[lamp].sleeping);
}

TEST("a trigger that passes through a sleeping body leaves it asleep") {
    World world;
    world.floor();
    const uint32_t crate = world.box(glm::vec3(0.0f, 0.5f, 0.0f));
    for (int i = 0; i < 600 && !world[crate].sleeping; ++i) world.step();
    REQUIRE(world[crate].sleeping);
    // A moving trigger that reaches 5 cm into the top of the crate.
    Body sensor;
    sensor.motion         = Motion::Kinematic;
    sensor.trigger        = true;
    sensor.position       = glm::vec3(-2.0f, 1.75f, 0.0f);
    sensor.linearVelocity = glm::vec3(0.5f, 0.0f, 0.0f);
    const uint32_t s = world.add(sensor, {boxPart(glm::vec3(0.8f))});
    sensor.motion         = Motion::Dynamic;
    sensor.position       = glm::vec3(0.0f, 4.0f, 0.0f);
    sensor.linearVelocity = glm::vec3(0.0f);
    const uint32_t falling = world.add(sensor, {boxPart(glm::vec3(0.8f))});

    bool through = false;
    for (int i = 0; i < 240; ++i) {
        world[s].position += world[s].linearVelocity * world.params.dt;
        world.step();
        CHECK(world[crate].sleeping);
        for (const Touch& touch : world.stepper.touching()) {
            through = through || (touch.a == crate && touch.b == falling);
        }
    }
    CHECK(through);
}

TEST("a sleeping body wakes when it is given a velocity or when its support is gone") {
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

    // The floor is taken away.
    world.bodies.erase(world.bodies.begin());
    const uint32_t falling = other - 1;
    REQUIRE(world[falling].sleeping);
    world.step();
    CHECK(!world[falling].sleeping);
    CHECK(world[falling].linearVelocity.y < -0.1f);
}

TEST("a body asleep on two supports wakes when one of them goes, moves or changes, and tips over the other") {
    struct Case {
        Motion posts;
        void (*change)(World& world);
    };
    const auto taken  = [](World& world) { world.bodies.erase(world.bodies.begin() + POST); };
    const auto sensed = [](World& world) { world[POST].trigger = true; };
    const Case cases[] = {
        {Motion::Static,  taken},
        {Motion::Static,  sensed},
        {Motion::Static,  [](World& world) { world[POST].position.y -= 0.3f; }},
        // Only the sign of its height changes, of the body's and of its box's alike.
        {Motion::Static,  [](World& world) { world[POST].position.y *= -1.0f; }},
        {Motion::Static,  [](World& world) { world[POST].position.x += 2.0f; }},
        {Motion::Static,  [](World& world) { world[POST].collides = false; }},
        {Motion::Static,  [](World& world) { world[POST].collidesWith = 0; }},
        {Motion::Static,  [](World& world) { world.parts[world[POST].firstPart].halfExtents.y -= 0.3f; }},
        {Motion::Dynamic, taken},
        {Motion::Dynamic, sensed},
        {Motion::Dynamic, [](World& world) {
            world[POST].position.x += 5.0f;
            world[POST].sleeping = false;
        }},
        // Its sleeping, still set, says nothing of a static body.
        {Motion::Dynamic, [](World& world) {
            world[POST].position.x += 5.0f;
            world[POST].motion = Motion::Static;
        }}
    };
    for (const Case& now : cases) {
        // In the step after it fell asleep, and some steps later.
        for (const int later : {0, 5}) {
            World world;
            plankOnPosts(world, now.posts);
            REQUIRE(stepsToSleep(world, PLANK, 240) > 0);
            world.step(later);
            REQUIRE(world[PLANK].sleeping);
            now.change(world);
            world.step();
            CHECK(!world[PLANK].sleeping);
            world.step(30);
            CHECK(tiltDegrees(world[PLANK]) > 5.0f);
        }
    }
}

TEST("a body asleep on a block wakes whatever height the block is raised to") {
    // Heights half a meter apart, as a game that builds with blocks has them, differ in a few high bits of a float alone.
    const glm::vec3 half(5.0f);
    const auto height = [](int step) { return 0.5f * static_cast<float>(step); };
    for (int from = -8; from <= 8; ++from) {
        for (int to = from + 1; to <= 8; ++to) {
            World world;
            const uint32_t block = world.floor(height(from) + half.y, half);
            const uint32_t crate = restingBox(world, glm::vec3(0.0f, height(from) + half.y + 0.4999f, 0.0f));
            world[crate].sleeping = true;
            world.step(2);
            REQUIRE(world[crate].sleeping);
            world[block].position.y = height(to);
            world.step();
            CHECK(!world[crate].sleeping);
        }
    }
}

TEST("a body that is put elsewhere asleep sleeps on, and so does the one that lay on it and something else") {
    World world;
    plankOnPosts(world, Motion::Dynamic);
    REQUIRE(stepsToSleep(world, PLANK, 240) > 0);
    world.step(5);
    world[POST].position.x += 5.0f;
    world.step(3);
    CHECK(world[POST].sleeping);
    CHECK(world[PLANK].sleeping);
}

TEST("a body does not fall asleep on ground that rises, on a rod that is shortened or under gravity that turns, too slowly to keep it awake") {
    World world;
    const uint32_t ground = world.floor();
    const uint32_t box    = restingBox(world);
    const uint32_t load   = world.box(glm::vec3(5.0f, 3.0f, 0.0f));
    Joint rod;
    rod.type          = JointType::Distance;
    rod.bodyA         = load;
    rod.fixedPosition = glm::vec3(5.0f, 5.0f, 0.0f);
    rod.distance      = 2.0f;
    world.joints.push_back(rod);
    const float start = world[box].position.y;
    for (int i = 0; i < 90; ++i) {
        world[ground].position.y += 2e-4f;
        world.joints[0].distance -= 2e-4f;
        world.step();
        CHECK(!world[box].sleeping);
        CHECK(!world[load].sleeping);
    }
    CHECK_NEAR(world[box].position.y, start + 90.0f * 2e-4f, 2e-3f);

    // Friction holds the box while gravity leans over it.
    World leaning;
    leaning.floor();
    const uint32_t held = restingBox(leaning);
    for (int i = 0; i < 90; ++i) {
        leaning.params.gravity.x += 2e-4f;
        leaning.step();
        CHECK(!leaning[held].sleeping);
    }
}

TEST("a sleeping body wakes when a joint of it is taken away or set anew, when it is given another, and when what it hangs from is moved") {
    constexpr uint32_t BEAM = 0;
    constexpr uint32_t HOOK = 1;
    using Change = void (*)(World& world);
    const Change changes[] = {
        [](World& world) { world.joints.pop_back(); },
        [](World& world) { world.joints[1].distance = 0.7f; },
        [](World& world) { world.joints[0].resolvedDistance = 0.7f; },
        [](World& world) { world.joints[0].fixedPosition.y += 0.3f; },
        [](World& world) { world[HOOK].position.y += 0.3f; },
        [](World& world) { world[HOOK].rotation = glm::angleAxis(1.0f, glm::vec3(0.0f, 0.0f, 1.0f)); },
        [](World& world) {
            Joint pull = world.joints[0];
            pull.id            = 2;
            pull.fixedPosition = glm::vec3(1.8f, 0.0f, 0.0f);
            pull.distance      = 0.9f;
            world.joints.push_back(pull);
        }
    };
    for (const Motion hooked : {Motion::Static, Motion::Kinematic}) {
        for (const Change change : changes) {
            // A beam hangs level from two rods, each as long as it is at first: one from the world, one from the arm of a hook.
            World world;
            world.box(glm::vec3(0.0f), glm::vec3(1.0f, 0.1f, 0.1f));
            Body hook;
            hook.motion   = hooked;
            hook.position = glm::vec3(0.4f, 1.0f, 0.0f);
            world.add(hook, {});
            for (const float side : {-0.8f, 0.8f}) {
                Joint rod;
                rod.id            = static_cast<uint32_t>(world.joints.size());
                rod.type          = JointType::Distance;
                rod.anchor        = glm::vec3(side, 0.0f, 0.0f);
                rod.fixedPosition = glm::vec3(side, 1.0f, 0.0f);
                world.joints.push_back(rod);
            }
            world.joints[1].bodyB           = HOOK;
            world.joints[1].connectedAnchor = glm::vec3(0.4f, 0.0f, 0.0f);
            REQUIRE(stepsToSleep(world, BEAM, 600) > 0);
            world.step(5);
            REQUIRE(world[BEAM].sleeping);
            const glm::vec3 slept = world[BEAM].position;
            change(world);
            world.step();
            CHECK(!world[BEAM].sleeping);
            world.step(10);
            CHECK(glm::length(world[BEAM].position - slept) > 1e-2f);
        }
    }
}

TEST("a body asleep on a slope wakes and slides when the slope loses its friction") {
    World world;
    const uint32_t slope = world.floor();
    const glm::quat lean = glm::angleAxis(glm::radians(15.0f), glm::vec3(0.0f, 0.0f, 1.0f));
    world[slope].rotation = lean;
    world[slope].position = lean * glm::vec3(0.0f, -0.5f, 0.0f);
    const uint32_t box = world.box(lean * glm::vec3(0.0f, 0.4999f, 0.0f));
    world[box].rotation = lean;
    REQUIRE(stepsToSleep(world, box, 240) > 0);
    world.step(5);
    REQUIRE(world[box].sleeping);
    world[slope].friction = 0.0f;
    world.step(30);
    CHECK(!world[box].sleeping);
    CHECK(world[box].position.x < -0.1f);
}

TEST("a sleeping body wakes in the first step with another gravity that is no replay, and goes where it pulls") {
    for (const int replays : {0, 3}) {
        World world;
        world.floor();
        const uint32_t box = restingBox(world);
        REQUIRE(stepsToSleep(world, box, 240) > 0);
        world.step(5);
        world.params.gravity   = -world.params.gravity;
        world.params.replaying = true;
        world.step(replays);
        REQUIRE(world[box].sleeping);
        world.params.replaying = false;
        world.step();
        CHECK(!world[box].sleeping);
        world.step(30);
        CHECK(world[box].position.y > 1.0f);
    }
}

TEST("a still body set down against a sleeping one wakes it, and one that was there from the first step does not") {
    World world;
    world.floor();
    const uint32_t box = restingBox(world);
    world[box].sleeping = true;
    world.step(3);
    REQUIRE(world[box].sleeping);

    // It reaches 1 cm into the side of the box, which it pushes out.
    Body block;
    block.motion   = Motion::Static;
    block.position = glm::vec3(0.99f, 0.5f, 0.0f);
    world.add(block, {boxPart(glm::vec3(0.5f))});
    world.step();
    CHECK(!world[box].sleeping);
    REQUIRE(stepsToSleep(world, box, 240) > 0);
    CHECK(world[box].position.x < -0.005f);

    // So does a crate that lay on it asleep, once it is made static and put a little lower.
    const uint32_t above = restingBox(world, glm::vec3(world[box].position.x, 1.4998f, 0.0f));
    REQUIRE(stepsToSleep(world, above, 240) > 0);
    world[above].motion = Motion::Static;
    world[above].position.y -= 0.02f;
    world.step();
    CHECK(!world[box].sleeping);
    REQUIRE(stepsToSleep(world, box, 240) > 0);

    // To a Stepper that forgot its last step everything is new, and so nothing is.
    world.step();
    world.stepper.forget();
    world.step(3);
    CHECK(world[box].sleeping);
}

TEST("a change under a sleeping body that a replay meets first wakes it in the next step that is no replay") {
    World world;
    plankOnPosts(world, Motion::Static);
    REQUIRE(stepsToSleep(world, PLANK, 240) > 0);
    world.bodies.erase(world.bodies.begin() + POST);
    world.params.replaying = true;
    world.step(3);
    CHECK(world[PLANK].sleeping);
    world.params.replaying = false;
    world.step();
    CHECK(!world[PLANK].sleeping);
    world.step(30);
    CHECK(tiltDegrees(world[PLANK]) > 5.0f);
}

TEST("a spin given to a sleeping body wakes it unless freezeRotation is set") {
    for (const bool frozen : {true, false}) {
        World world;
        world.floor();
        const uint32_t box = restingBox(world);
        world[box].freezeRotation = frozen;
        world[box].sleeping       = true;
        world.step();
        REQUIRE(world[box].sleeping);

        world[box].angularVelocity = glm::vec3(0.0f, 2.0f, 0.0f);
        CHECK(coasted(world[box], world.parts, world.params, 1.0f).sleeping == frozen);
        world.step();
        CHECK(world[box].sleeping == frozen);
        CHECK((world[box].angularVelocity == glm::vec3(0.0f)) == frozen);

        // A velocity of its origin wakes either.
        world[box].linearVelocity = glm::vec3(0.0f, 4.0f, 0.0f);
        world.step();
        CHECK(!world[box].sleeping);
    }
}

TEST("a sleeping rod that is struck near its end wakes without gaining energy") {
    World world;
    world.params.gravity = glm::vec3(0.0f);
    // The capsule lies along X, so the strike turns it about the world's Y axis, across its length.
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

TEST("bodies wake held as firmly as they fell asleep, however long they slept") {
    // Both leaning, so that each contact carries friction in both directions.
    const glm::quat lean = glm::angleAxis(0.25f, glm::normalize(glm::vec3(1.0f, 0.3f, 0.7f)));
    World worlds[2];
    for (World& world : worlds) {
        const uint32_t triangles = world.meshFloor();
        const uint32_t slab      = world.floor(0.0f, glm::vec3(5.0f, 0.5f, 5.0f));
        world[triangles].rotation = lean;
        world[slab].position      = glm::vec3(30.0f, 0.0f, 0.0f);
        world[slab].rotation      = lean;
        const glm::vec3 up = lean * glm::vec3(0.0f, 1.0f, 0.0f);
        for (const glm::vec3& ground : {world[triangles].position, world[slab].position + 0.5f * up}) {
            for (int turn = 0; turn < 3; ++turn) {
                const glm::vec3 across = lean * glm::vec3(2.1f * static_cast<float>(turn) - 2.0f, 0.0f, 0.3f);
                const glm::vec3 half(0.4f, 0.25f, 0.3f);
                const uint32_t box = world.box(ground + across + 0.251f * up, half);
                world[box].rotation = lean * glm::angleAxis(0.5f * static_cast<float>(turn), glm::vec3(0.0f, 1.0f, 0.0f));
            }
        }
        for (Body& body : world.bodies) body.friction = 0.8f;
        world.step(120);
        for (const Body& body : world.bodies) {
            if (body.motion == Motion::Dynamic) REQUIRE(body.sleeping);
        }
    }
    worlds[0].step(60);
    worlds[1].step(60 * 60);
    for (int step = 0; step < 40; ++step) {
        for (World& world : worlds) {
            for (Body& body : world.bodies) body.sleeping = false;
            world.step();
        }
        REQUIRE(fingerprint(worlds[0].bodies) == fingerprint(worlds[1].bodies));
    }

    // How far the top of a stack of eight moves as the stack wakes, with its impulses kept through the sleep or forgotten.
    const auto woken = [](bool forget) {
        World world;
        world.floor();
        uint32_t top = 0;
        for (int i = 0; i < 8; ++i) top = world.box(glm::vec3(0.0f, 0.3f + 0.6f * static_cast<float>(i), 0.0f), glm::vec3(0.3f));
        world.step(300);
        REQUIRE(world[top].sleeping);
        const float slept = world[top].position.y;
        if (forget) world.stepper.forget();
        for (Body& body : world.bodies) body.sleeping = false;
        float most = 0.0f;
        for (int step = 0; step < 20; ++step) {
            world.step();
            most = std::max(most, std::abs(world[top].position.y - slept));
        }
        return most;
    };
    const float carried = woken(false);
    const float cold    = woken(true);
    CHECK(carried < 0.1f * cold);
}

TEST("a step of a sleeping world gives its workers nothing to do and reports the same contacts as before") {
    // Counts how many indices it was asked to run.
    struct Counted : Workers {
        void forEach(size_t count, const Job& job) override {
            asked += count;
            Workers::forEach(count, job);
        }
        size_t asked = 0;
    };
    // Two meshes meet under the bodies, so most pairs have several manifolds.
    World world;
    world.meshes.push_back(gridMesh(20.0f, 8));
    Body ground;
    ground.motion = Motion::Static;
    Part ahead;
    ahead.shape = Shape::Triangles;
    ahead.mesh  = &world.meshes.back();
    Part behind = ahead;
    ahead.center.z  = 10.3f;
    behind.center.z = -9.7f;
    world.add(ground, {ahead, behind});
    for (int i = 0; i < 5; ++i) world.box(glm::vec3(2.0f * static_cast<float>(i) - 4.0f, 0.299f, 0.3f), glm::vec3(0.3f));
    world.box(glm::vec3(0.0f, 0.898f, 0.3f), glm::vec3(0.3f));
    Counted workers;
    world.step(1, workers);
    CHECK(workers.asked > 0);
    world.step(120);

    // Each contact under the ids of its two bodies, with its place in their pair.
    const auto said = [&] {
        std::vector<std::pair<uint32_t, uint32_t>> pairs;
        std::vector<Contact> contacts;
        for (const ContactManifold& manifold : world.stepper.manifolds()) {
            pairs.emplace_back(world[manifold.bodyA].id, world[manifold.bodyB].id);
            contacts.insert(contacts.end(), manifold.contacts, manifold.contacts + manifold.count);
        }
        return std::pair(pairs, contacts);
    };
    const auto before  = said();
    const auto touched = world.stepper.touching().size();
    REQUIRE(before.first.size() > 6);
    workers.asked = 0;
    for (int step = 0; step < 4; ++step) {
        std::reverse(world.bodies.begin() + step, world.bodies.end());
        world.step(1, workers);
        const auto now = said();
        CHECK(now.first == before.first);
        REQUIRE(now.second.size() == before.second.size());
        CHECK(std::memcmp(now.second.data(), before.second.data(), now.second.size() * sizeof(Contact)) == 0);
        CHECK(world.stepper.touching().size() == touched);
        for (const Touch& touch : world.stepper.touching()) {
            const std::vector<ContactManifold>& manifolds = world.stepper.manifolds();
            const auto first = std::find_if(manifolds.begin(), manifolds.end(), [&](const ContactManifold& m) {
                return m.bodyA == touch.a && m.bodyB == touch.b;
            });
            REQUIRE(first != manifolds.end());
            CHECK(touch.point == first->contacts[0].point);
            CHECK(touch.normal == first->contacts[0].normal);
        }
    }
    CHECK(workers.asked == 0);
    for (const Body& body : world.bodies) CHECK(body.held);
}

TEST("a body that may not sleep keeps the bodies that it touches awake") {
    World          world;
    world.floor();
    const uint32_t below = restingBox(world);
    const uint32_t above = restingBox(world, glm::vec3(0.0f, 1.4998f, 0.0f));
    world[above].canSleep = false;
    world.step(240);
    CHECK(!world[below].sleeping);
    CHECK(!world[above].sleeping);

    // Woken by its caller and no longer allowed to sleep, so the rest it had counted before means nothing.
    World          woken;
    woken.floor();
    const uint32_t box = restingBox(woken);
    REQUIRE(stepsToSleep(woken, box, 4 * restSteps(woken)) > 0);
    woken[box].sleeping = false;
    woken[box].canSleep = false;
    woken.step(240);
    CHECK(!woken[box].sleeping);
}

TEST("a replayed step puts nothing to sleep and counts no time at rest") {
    World          world;
    world.floor();
    const uint32_t box = restingBox(world);
    world.params.replaying = true;
    world.step(120);
    CHECK(!world[box].sleeping);
    CHECK(world[box].sleepTimer == 0.0f);

    // The body comes in with a rest long past SLEEP_DELAY, as from a caller that restored an older step.
    world[box].sleepTimer = 10.0f;
    world.step();
    CHECK(!world[box].sleeping);
    world[box].sleepTimer = 0.0f;

    world.params.replaying = false;
    const int steps = stepsToSleep(world, box, 120);
    CHECK(steps >= restSteps(world));
    CHECK(steps <= restSteps(world) + 3);
}

TEST("a body that another program simulates is never moved here and stops what hits it as a wall does") {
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
        // The body belongs to another program, so this step keeps its velocity and does not move it by that.
        world[hanging].linearVelocity = glm::vec3(0.0f, -1.0f, 0.0f);
        const std::vector<Body> start = world.bodies;

        // From the moment the ball touches it, the ball must not press on into it, as it would into a box that gives way.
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
        // The ball came back as off a wall.
        CHECK(world[ball].position.x < -0.5f);
        CHECK(groundPaired == !replaying);
    }
}

TEST("replayed steps carry contacts and joints on exactly as live steps do") {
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
