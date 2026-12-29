// pushed() gives a body the velocities that an impulse at a point of the world leaves it with.

#include <glm/glm.hpp>
#include <glm/gtc/quaternion.hpp>

#include "vkm_test/check.h"
#include "world.h"

using namespace Vkm::Physics;
using namespace Vkm::PhysicsTest;

TEST("a push at a crate's side spins it about its middle, however it is turned, and one through its middle does not") {
    // A crate of 1 m and 2 kg turns by 3 rad/s for each N m s. Its middle lies 0.5 m up from its origin.
    for (const glm::quat& turn : {glm::quat(1.0f, 0.0f, 0.0f, 0.0f), glm::angleAxis(1.1f, glm::normalize(glm::vec3(1.0f, -2.0f, 0.5f)))}) {
        World world;
        Body crate;
        crate.position = glm::vec3(4.0f, 5.0f, 6.0f);
        crate.rotation = turn;
        crate.mass     = 2.0f;
        const uint32_t index = world.add(crate, {boxPart(glm::vec3(0.5f), glm::vec3(0.0f, 0.5f, 0.0f))});
        const auto pushedAt = [&](const glm::vec3& point) {
            return pushed(world[index], world.parts, turn * glm::vec3(0.0f, 0.0f, 3.0f), crate.position + turn * point);
        };
        const Body straight = pushedAt(glm::vec3(0.0f, 0.5f, -0.5f));
        CHECK_NEAR(straight.linearVelocity, turn * glm::vec3(0.0f, 0.0f, 1.5f), 1e-5f);
        CHECK_NEAR(straight.angularVelocity, glm::vec3(0.0f), 1e-5f);

        const Body aside = pushedAt(glm::vec3(0.5f, 0.75f, -0.5f));
        const glm::vec3 middle = aside.linearVelocity + glm::cross(aside.angularVelocity, turn * glm::vec3(0.0f, 0.5f, 0.0f));
        CHECK_NEAR(middle, turn * glm::vec3(0.0f, 0.0f, 1.5f), 1e-5f);
        CHECK_NEAR(aside.angularVelocity, turn * glm::vec3(2.25f, -4.5f, 0.0f), 1e-5f);
    }
}

TEST("a push wakes a sleeping crate, turns no body that keeps its rotation, and moves none that is not Dynamic") {
    World world;
    world.floor();
    const uint32_t crate = world.box(glm::vec3(0.0f, 0.5f, 0.0f));
    world.step(90);
    REQUIRE(world[crate].sleeping);
    const glm::vec3 impulse(0.0f, 3.0f, 0.0f);
    const glm::vec3 corner(0.4f, 0.0f, 0.4f);
    world[crate] = pushed(world[crate], world.parts, impulse, corner);
    world.step(10);
    CHECK(world[crate].position.y > 0.6f);
    CHECK(tiltDegrees(world[crate]) > 10.0f);

    Body upright = world[crate];
    upright.freezeRotation = true;
    const Body still = pushed(upright, world.parts, impulse, corner);
    CHECK(still.linearVelocity == upright.linearVelocity + impulse);
    CHECK(still.angularVelocity == upright.angularVelocity);
    for (const Motion motion : {Motion::Static, Motion::Kinematic}) {
        upright.motion = motion;
        CHECK(pushed(upright, world.parts, impulse, corner).linearVelocity == upright.linearVelocity);
    }
}
