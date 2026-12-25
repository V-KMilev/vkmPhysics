// coasted() moves a body on between two steps as a step moves one that nothing touches.

#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <utility>
#include <vector>

#include <glm/glm.hpp>
#include <glm/gtc/quaternion.hpp>

#include "vkm_log/assert.h"

#include "vkm_physics/geometry/rotation.h"

#include "vkm_test/check.h"
#include "vkm_test/scratch.h"
#include "world.h"

using namespace Vkm::Physics;
using namespace Vkm::PhysicsTest;
using Vkm::Test::Ended;
using Vkm::Test::inChild;
using Vkm::Test::skip;

namespace {

// To the bit.
bool sameMotion(const Body& a, const Body& b) {
    return std::memcmp(&a.position, &b.position, sizeof(a.position)) == 0
        && std::memcmp(&a.rotation, &b.rotation, sizeof(a.rotation)) == 0
        && std::memcmp(&a.linearVelocity, &b.linearVelocity, sizeof(a.linearVelocity)) == 0
        && std::memcmp(&a.angularVelocity, &b.angularVelocity, sizeof(a.angularVelocity)) == 0;
}

// The steps in which a program advances its world each tick: fifteen at 4 Hz, one at 64 and 480 Hz.
struct Rate {
    float dt       = MAX_DT;
    int   subSteps = MIN_SUB_STEPS;
    int   steps    = 1;
};

constexpr Rate RATES[] = {{MAX_DT, MIN_SUB_STEPS, 15}, {1.0f / 64.0f, 16, 1}, {1.0f / 480.0f, 7, 1}};

// The distance from a float of the size of @p value to the next larger one.
float spacingAt(float value) {
    const float size = std::fabs(value);
    return std::nextafter(size, std::numeric_limits<float>::infinity()) - size;
}

} // namespace

TEST("coasted over whole steps lands exactly where those steps take a body that nothing touches") {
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

    // Near the edge of the world, fast, and under almost the strongest pull, yet inside the domain through all the steps of a 4 Hz tick.
    edge.position        = glm::vec3(990.0f, -990.0f, 990.0f);
    edge.linearVelocity  = glm::vec3(-500.0f, 400.0f, -300.0f);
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
    for (const auto& [handed, own] : cases) {
        for (const Rate& rate : RATES) {
            for (const bool held : {false, true}) {
                StepParams pulled;
                pulled.gravity  = glm::vec3(0.0f, -9.81f, 0.0f);
                pulled.subSteps = rate.subSteps;
                pulled.dt       = rate.dt;
                World world;
                world.params = pulled;
                // A body that something held is not pulled, so it lands where steps without gravity leave it.
                if (held) world.params.gravity = glm::vec3(0.0f);
                Body body = handed;
                body.held = held;
                const uint32_t index = world.add(body, own);
                const Body ahead     = coasted(world[index], world.parts, pulled, static_cast<float>(rate.steps));
                world.step(rate.steps);
                CHECK(sameMotion(ahead, world[index]));
            }
        }
    }
}

TEST("coasted over part of a step lands where a step of that shorter time would, and turns a body about its center of mass") {
    const glm::vec3 off(0.7f, -0.4f, 1.1f);
    Body body;
    body.linearVelocity  = glm::vec3(2.0f, 5.0f, -1.0f);
    body.angularVelocity = glm::vec3(3.0f, -6.0f, 1.0f);
    const float dt = 1.0f / 64.0f;
    // The most one turn can round, radians: up to eight float spacings near one in each component of the quaternion. A step turns the body once in each sub-step and a coast once in all, so the two may differ by that much for each turn.
    const float perTurn = 0x1p-20f;

    for (const bool held : {true, false}) {
        for (const bool capsule : {true, false}) {
            const std::vector<Part> own = {capsule ? capsulePart(0.1f, 0.6f, off) : boxPart(glm::vec3(0.3f, 0.1f, 0.5f), off)};
            World world;
            world.params.dt       = dt;
            world.params.subSteps = 8;
            body.held             = held;
            const uint32_t index = world.add(body, own);
            const auto at = [&](float share) { return coasted(world[index], world.parts, world.params, share); };
            const auto stepped = [&](int subSteps) {
                World shorter;
                shorter.params.dt       = dt * 0.125f * static_cast<float>(subSteps);
                shorter.params.subSteps = subSteps;
                if (held) shorter.params.gravity = glm::vec3(0.0f);
                const uint32_t moved = shorter.add(body, own);
                shorter.step();
                return shorter[moved];
            };
            for (int subSteps = MIN_SUB_STEPS; subSteps < 8; ++subSteps) {
                const Body ahead = at(0.125f * static_cast<float>(subSteps));
                const Body step  = stepped(subSteps);
                if (capsule) {
                    CHECK(sameMotion(ahead, step));
                    continue;
                }
                const float turnedOff = perTurn * static_cast<float>(subSteps + 1);
                CHECK(turnBetween(ahead.rotation, step.rotation) <= turnedOff);
                CHECK(glm::length(ahead.position - step.position) <= turnedOff * glm::length(off) + 2.0f * spacingAt(glm::length(step.position)));
            }

            // The pose must not jump where one sub-step ends and the next begins.
            const glm::vec3 arm(1.0f, 0.0f, 0.0f);
            for (const float share : {0.25f, 0.5f, 0.75f, 1.0f}) {
                const Body end = at(share);
                for (const float beside : {std::nextafter(share, 0.0f), std::nextafter(share, 2.0f)}) {
                    const Body by = at(beside);
                    CHECK(glm::length(by.position - end.position) < 1e-5f);
                    CHECK(glm::length(by.rotation * arm - end.rotation * arm) < 1e-5f);
                }
            }
        }
    }

    // A body that spins faster than MAX_TURN a step turns by the asked share of MAX_TURN.
    World world;
    world.params.dt = dt;
    Body fast;
    fast.gravityScale    = 0.0f;
    fast.angularDamping  = 0.0f;
    fast.angularVelocity = glm::vec3(0.0f, 0.0f, 3.0f * MAX_TURN / dt);
    const uint32_t spun = world.add(fast, {boxPart(glm::vec3(0.2f))});
    const glm::vec3 arm(1.0f, 0.0f, 0.0f);
    for (const float share : {0.25f, 0.5f, 0.75f}) {
        const glm::vec3 turnedArm = coasted(world[spun], world.parts, world.params, share).rotation * arm;
        CHECK_NEAR(std::atan2(turnedArm.y, turnedArm.x), share * MAX_TURN, 1e-5f);
    }

    // A body turns about its center of mass and not about its origin: a part one meter off the origin that spins at 20 rad/s stands still, and the origin circles it.
    World circling;
    circling.params.gravity = glm::vec3(0.0f);
    circling.params.dt      = dt;
    Body swung;
    swung.linearDamping   = 0.0f;
    swung.angularDamping  = 0.0f;
    swung.angularVelocity = glm::vec3(0.0f, 0.0f, 20.0f);
    swung.linearVelocity  = -glm::cross(swung.angularVelocity, arm);
    const uint32_t index = circling.add(swung, {boxPart(glm::vec3(0.2f), arm)});
    for (const float share : {0.25f, 0.5f, 0.75f, 1.0f}) {
        const Body ahead     = coasted(circling[index], circling.parts, circling.params, share);
        const glm::quat turn = turned(swung.rotation, swung.angularVelocity, share * dt);
        CHECK(glm::length(ahead.position + ahead.rotation * arm - arm) < 1e-6f);
        CHECK(glm::length(ahead.rotation * arm - turn * arm) < 1e-6f);
        CHECK(glm::length(ahead.position - (arm - turn * arm)) < 1e-6f);
    }
    // After a step the origin is 49 mm off the straight line (docs/how-it-works.md, "Between steps").
    const Body whole = coasted(circling[index], circling.parts, circling.params, 1.0f);
    CHECK_NEAR(glm::length(whole.position - (swung.position + swung.linearVelocity * dt)), 0.0487f, 1e-4f);
}

TEST("a body that a contact or a joint holds never sinks when it is coasted") {
    for (const Rate& rate : RATES) {
        World world;
        world.params.dt       = rate.dt;
        world.params.subSteps = rate.subSteps;
        world.floor();
        const uint32_t box  = world.box(glm::vec3(0.0f, 0.5f, 0.0f));
        const uint32_t ball = world.capsule(glm::vec3(3.0f, 0.5f, 0.0f), 0.5f, 0.0f);
        const uint32_t hung = world.box(glm::vec3(10.0f, 4.0f, 0.0f), glm::vec3(0.25f));
        world[ball].linearVelocity  = glm::vec3(2.0f, 0.0f, 0.0f);
        world[ball].angularVelocity = glm::vec3(0.0f, 0.0f, -4.0f);
        Joint pin;
        pin.bodyA         = hung;
        pin.anchor        = glm::vec3(0.0f, 0.25f, 0.0f);
        pin.fixedPosition = glm::vec3(10.0f, 4.25f, 0.0f);
        world.joints.push_back(pin);
        for (const uint32_t index : {box, ball, hung}) world[index].canSleep = false;
        world.step(static_cast<int>(0.5f / rate.dt));
        CHECK(world[ball].linearVelocity.x > 1.0f);

        // Pulled by gravity, these held bodies would be drawn sinking. Not pulled, a body goes no lower than its own velocity carries it.
        for (const uint32_t index : {box, ball, hung}) {
            const Body& last = world[index];
            CHECK(last.held);
            for (int eighth = 1; eighth <= 8 * rate.steps; ++eighth) {
                const float steps = static_cast<float>(eighth) / 8.0f;
                const Body drawn  = coasted(last, world.parts, world.params, steps);
                const float least = last.position.y + std::min(0.0f, last.linearVelocity.y) * steps * rate.dt;
                CHECK(drawn.position.y >= least - spacingAt(least));
            }
        }
    }
}

TEST("a body that leaves the ground counts as held for that one step and falls freely from the next") {
    for (const Rate& rate : RATES) {
        World world;
        world.params.dt       = rate.dt;
        world.params.subSteps = rate.subSteps;
        world.floor();
        const uint32_t box  = world.box(glm::vec3(0.0f, 0.5f, 0.0f));
        world[box].canSleep = false;
        world.step(static_cast<int>(0.5f / rate.dt));
        CHECK(world[box].held);

        world[box].linearVelocity.y = 3.0f;
        world.step();
        CHECK(world[box].held);
        world.step();
        CHECK(!world[box].held);
        const Body ahead = coasted(world[box], world.parts, world.params, static_cast<float>(rate.steps));
        world.step(rate.steps);
        CHECK(sameMotion(ahead, world[box]));
        CHECK(!world[box].held);
    }
}

TEST("coasted ends at the step that takes the body out of the domain") {
    Body edge;
    edge.position       = glm::vec3(998.0f, 0.0f, 0.0f);
    edge.linearVelocity = glm::vec3(30.0f, 0.0f, 0.0f);
    edge.held           = false;
    Body flung;
    flung.linearDamping  = 0.0f;
    flung.linearVelocity = glm::vec3(0.0f, -999.95f, 0.0f);
    flung.held           = false;
    for (const Body& handed : {edge, flung}) {
        World world;
        const uint32_t index = world.add(handed, {boxPart(glm::vec3(0.5f))});
        const Body start = world[index];
        int steps = 0;
        while (unfit(world[index], world.parts, world.params) == Unfit::None) {
            world.step();
            ++steps;
        }
        CHECK(steps > 0);
        CHECK(steps < 15);
        for (const float ahead : {15.0f, 14.5f}) CHECK(sameMotion(coasted(start, world.parts, world.params, ahead), world[index]));
    }
}

TEST("coasted returns a body unchanged over no time and while it sleeps") {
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

TEST("coasted asserts on a body, a step or a number of steps that breaks its rules") {
    if (!Vkm::Log::ASSERTS) skip("the library's asserts are off in this build (VKM_LOG_ASSERTS)");

    const auto coast = [](float steps, auto&& spoil) {
        return inChild([&] {
            World world;
            const uint32_t index = world.box(glm::vec3(0.0f, 2.0f, 0.0f));
            spoil(world);
            coasted(world[index], world.parts, world.params, steps);
        });
    };
    const auto fit = [](World&) {};
    CHECK(coast(0.0f, fit) == Ended::Returned);
    CHECK(coast(1.0f, fit) == Ended::Returned);
    CHECK(coast(15.5f, fit) == Ended::Returned);
    CHECK(coast(-1e-6f, fit) == Ended::Stopped);
    CHECK(coast(0x1p23f, fit) == Ended::Stopped);
    CHECK(coast(std::numeric_limits<float>::infinity(), fit) == Ended::Stopped);
    CHECK(coast(std::nanf(""), fit) == Ended::Stopped);
    CHECK(coast(0.5f, [](World& world) { world.params.dt = 0.0f; }) == Ended::Stopped);
    CHECK(coast(0.5f, [](World& world) { world[0].mass = 0.0f; }) == Ended::Stopped);
}
