// The contract of a step: the same in, the same out, whatever the order and the threads; nothing allocated once warm; and only what the step has something to say about written back.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <random>
#include <set>
#include <string>
#include <thread>
#include <utility>
#include <vector>

#include <glm/gtc/constants.hpp>
#include <glm/gtc/quaternion.hpp>

#include "vkm_log/assert.h"

#include "vkm_physics/detail/tick.h"
#include "vkm_physics/sweep.h"
#include "vkm_physics/tolerance.h"

#include "vkm_test/check.h"
#include "vkm_test/scratch.h"
#include "world.h"

using namespace Vkm::Physics;
using namespace Vkm::PhysicsTest;
using Vkm::Test::allocations;
using Vkm::Test::countInLog;
using Vkm::Test::Ended;
using Vkm::Test::inChild;
using Vkm::Test::skip;

namespace {

constexpr uint32_t MOVER_ID = 1000;

void busyWorld(World& world) {
    // Every stage of a step busy at once: boxes, capsules and balls falling onto a floor and a triangle ramp, a hanging chain, and a kinematic paddle sweeping through.
    world.floor();
    const uint32_t ramp = world.meshFloor(1.5f, 6.0f, 6);
    world[ramp].position = glm::vec3(8.0f, 1.5f, 0.0f);
    world[ramp].rotation = glm::angleAxis(glm::radians(15.0f), glm::vec3(0.0f, 0.0f, 1.0f));

    const glm::vec3 tumble = glm::normalize(glm::vec3(1.0f, 2.0f, 3.0f));
    for (int layer = 0; layer < 5; ++layer) {
        for (int x = 0; x < 4; ++x) {
            for (int z = 0; z < 4; ++z) {
                const glm::vec3 at(x * 0.9f - 1.35f, 0.6f + layer * 1.05f, z * 0.9f - 1.35f);
                const int kind = (x + z + layer) % 3;
                uint32_t body  = 0;
                if (kind == 0) body = world.box(at, glm::vec3(0.4f, 0.4f, 0.45f), 1.0f + layer);
                if (kind == 1) body = world.capsule(at, 0.3f, 0.2f, 2.0f);
                if (kind == 2) body = world.capsule(at, 0.35f, 0.0f, 0.5f);
                world[body].rotation        = glm::angleAxis(0.1f * (x + 2 * z), tumble);
                world[body].angularVelocity = glm::vec3(0.0f, 0.3f * layer, 0.0f);
            }
        }
    }
    for (int i = 0; i < 6; ++i) world.box(glm::vec3(8.0f + 0.3f * i, 4.0f + 0.9f * i, 0.0f), glm::vec3(0.3f));
    // A stack of square boxes, their bounds level on x: ties the order bodies come in must not break.
    for (int i = 0; i < 4; ++i) world.box(glm::vec3(-9.0f, 0.5f + i * 0.999f, 3.0f));

    // A chain of four from a fixed point.
    uint32_t previous = NO_BODY;
    for (int link = 0; link < 4; ++link) {
        const glm::vec3 at(-6.0f, 8.0f - link * 1.0f, 0.0f);
        const uint32_t body = world.box(at, glm::vec3(0.2f, 0.4f, 0.2f));
        Joint          joint;
        joint.bodyA           = body;
        joint.anchor          = glm::vec3(0.0f, 0.5f, 0.0f);
        joint.bodyB           = previous;
        joint.connectedAnchor = previous == NO_BODY ? glm::vec3(0.0f) : glm::vec3(0.0f, -0.5f, 0.0f);
        joint.fixedPosition   = glm::vec3(-6.0f, 8.5f, 0.0f);
        world.joints.push_back(joint);
        world[body].linearVelocity = glm::vec3(1.0f, 0.0f, 0.5f);
        previous                   = body;
    }

    Body paddle;
    paddle.id             = MOVER_ID;
    paddle.motion         = Motion::Kinematic;
    paddle.position       = glm::vec3(-4.0f, 0.6f, 0.0f);
    paddle.linearVelocity = glm::vec3(1.5f, 0.0f, 0.0f);
    world.add(paddle, {boxPart(glm::vec3(0.2f, 0.5f, 3.0f))});
}

size_t run(World& world, int count, Workers& workers) {
    size_t most = 0;
    for (int i = 0; i < count; ++i) {
        for (Body& body : world.bodies) {
            if (body.id == MOVER_ID) body.position += body.linearVelocity * world.params.dt;
        }
        world.step(1, workers);
        most = std::max(most, world.stepper.touching().size());
    }
    return most;
}

void reorder(World& world, uint32_t seed) {
    std::mt19937          random(seed);
    std::vector<uint32_t> order(world.bodies.size());
    for (uint32_t i = 0; i < order.size(); ++i) order[i] = i;
    for (size_t i = order.size(); i > 1; --i) std::swap(order[i - 1], order[random() % i]);

    std::vector<Body>     bodies(world.bodies.size());
    std::vector<uint32_t> placeOf(world.bodies.size());
    for (uint32_t to = 0; to < order.size(); ++to) {
        bodies[to]         = world.bodies[order[to]];
        placeOf[order[to]] = to;
    }
    world.bodies = bodies;
    for (Joint& joint : world.joints) {
        joint.bodyA = placeOf[joint.bodyA];
        if (joint.bodyB != NO_BODY) joint.bodyB = placeOf[joint.bodyB];
    }
    // And the joints themselves, reversed.
    std::reverse(world.joints.begin(), world.joints.end());
}

#if defined(__GNUC__) && (defined(__x86_64__) || defined(__i386__))
__attribute__((target("fma")))
#endif
float multiplyAdd(float a, float b, float c) {
    // Where the target can fuse it: x86's baseline has no fused multiply-add to fuse with.
    return a * b + c;
}

void restingWorld(World& world) {
    world.floor();
    const uint32_t box  = world.box(glm::vec3(0.0f, 0.5f, 0.0f));
    const uint32_t ball = world.capsule(glm::vec3(2.0f, 0.4f, 0.0f), 0.4f, 0.0f);
    world[box].canSleep  = false;
    world[ball].canSleep = false;
    world.step(60);
}

} // namespace

TEST("the same world stepped twice from the same start ends bit-identical, after many busy steps") {
    World first;
    World second;
    busyWorld(first);
    busyWorld(second);
    run(first, 300, first.serial);
    run(second, 300, second.serial);
    CHECK(fingerprint(first.bodies, first.joints) == fingerprint(second.bodies, second.joints));
}

TEST("a busy world lands on the same bits in every build: GCC or Clang, Debug or Release, Linux or Windows") {
    // Recorded: a change that moves where a step lands records it again, and says so (CONTRIBUTING.md).
    constexpr uint64_t LANDS = 0x2d671dbfc084b8ed;
    World world;
    busyWorld(world);
    run(world, 300, world.serial);
    CHECK(fingerprint(world.bodies, world.joints) == LANDS);
}

TEST("the same bodies handed in another order, with the same ids, end bit-identical") {
    World inOrder;
    World shuffled;
    busyWorld(inOrder);
    busyWorld(shuffled);
    reorder(shuffled, 7);
    run(inOrder, 200, inOrder.serial);
    run(shuffled, 200, shuffled.serial);
    CHECK(fingerprint(inOrder.bodies, {}) == fingerprint(shuffled.bodies, {}));
    // Halfway through too, reordered again.
    reorder(shuffled, 11);
    run(inOrder, 100, inOrder.serial);
    run(shuffled, 100, shuffled.serial);
    CHECK(fingerprint(inOrder.bodies, {}) == fingerprint(shuffled.bodies, {}));
}

TEST("a step collided on threads in any order ends bit-identical to one on the calling thread") {
    World           serial;
    World           threaded;
    ShuffledWorkers shuffled(3);
    busyWorld(serial);
    busyWorld(threaded);
    run(serial, 200, serial.serial);
    const size_t most = run(threaded, 200, shuffled);
    // More pairs than two of the narrowphase's chunks hold, so the chunks are many.
    CHECK(most > 2 * NARROWPHASE_CHUNK_PAIRS);
    CHECK(fingerprint(serial.bodies, serial.joints) == fingerprint(threaded.bodies, threaded.joints));
}

TEST("a consumer's arithmetic is not fused, as the library's is not") {
#if defined(__GNUC__) && !defined(__clang__) && !defined(__OPTIMIZE__)
    skip("GCC fuses nothing unoptimized");
#endif
#if defined(__GNUC__) && (defined(__x86_64__) || defined(__i386__))
    if (!__builtin_cpu_supports("fma")) skip("this processor has no fused multiply-add");
#endif
    // a * b rounds to 1 + 2^-11 before c is added, unfused; fused, the 2^-24 it lost survives.
    volatile float a = 1.0f + 0x1p-12f;
    volatile float b = 1.0f + 0x1p-12f;
    volatile float c = -(1.0f + 0x1p-11f);
    CHECK(multiplyAdd(a, b, c) == 0.0f);
}

TEST("once warm, a step of the same world allocates nothing, on any thread: awake and asleep, on a box and a mesh, by a trigger, a joint, a bounce and a fast body's hold") {
    World world;
    restingWorld(world);
    const uint32_t sleeper = world.box(glm::vec3(4.0f, 0.5f, 0.0f));
    world.meshFloor(5.0f, 4.0f, 2);
    const uint32_t onMesh      = world.box(glm::vec3(0.5f, 5.5f, 0.3f));
    const uint32_t awakeOnMesh = world.box(glm::vec3(-0.8f, 5.5f, -0.6f), glm::vec3(0.3f));
    world[awakeOnMesh].canSleep = false;
    // Lying on the mesh, spun about the up axis so fast that its core's sweep, bowed by the turn, reaches the mesh: its hold walks the mesh's triangles every step.
    const uint32_t spun = world.capsule(glm::vec3(1.4f, 5.05f, 1.4f), 0.05f, 0.3f);
    world[spun].rotation        = glm::angleAxis(glm::half_pi<float>(), glm::vec3(0.0f, 0.0f, 1.0f));
    world[spun].angularVelocity = glm::vec3(0.0f, 40.0f, 0.0f);
    world[spun].friction        = 0.0f;
    world[spun].angularDamping  = 0.0f;
    world[spun].canSleep        = false;
    Body sensor;
    sensor.motion   = Motion::Static;
    sensor.trigger  = true;
    sensor.position = glm::vec3(2.0f, 0.4f, 0.0f);
    world.add(sensor, {boxPart(glm::vec3(0.5f))});
    const uint32_t lamp = world.box(glm::vec3(-3.0f, 2.0f, 0.0f), glm::vec3(0.2f));
    Joint          chain;
    chain.bodyA         = lamp;
    chain.anchor        = glm::vec3(0.0f, 0.2f, 0.0f);
    chain.fixedPosition = glm::vec3(-3.0f, 3.0f, 0.0f);
    chain.type          = JointType::Distance;
    world.joints.push_back(chain);
    world[lamp].canSleep = false;
    // Bounced at restitution 1 from 10 cm up as it warms, and struck down onto the floor as the measured steps begin, so a bounce's compression runs in them.
    const uint32_t bouncer = world.capsule(glm::vec3(3.0f, 0.2f, -2.0f), 0.1f, 0.0f);
    world[bouncer].restitution   = 1.0f;
    world[bouncer].linearDamping = 0.0f;
    world[bouncer].canSleep      = false;
    world.step(240);
    REQUIRE(world[sleeper].sleeping);
    REQUIRE(world[onMesh].sleeping);
    REQUIRE(glm::length(world[spun].angularVelocity) > 30.0f);

    world[bouncer].linearVelocity = glm::vec3(0.0f, -3.0f, 0.0f);
    const uint64_t before = allocations();
    world.step(30);
    CHECK(allocations() - before == 0u);
    // A caller's jobs may step it from any thread.
    uint64_t onThread = ~0ull;
    std::thread([&] {
        const uint64_t start = allocations();
        world.step(2);
        onThread = allocations() - start;
    }).join();
    CHECK(onThread == 0u);
}

TEST("a step writes back only what it has something to say about") {
    World world;
    world.floor();
    const uint32_t awake = world.box(glm::vec3(0.0f, 2.0f, 0.0f));

    const uint32_t asleep = world.box(glm::vec3(3.0f, 0.5f, 0.0f));
    world[asleep].sleeping = true;
    world[asleep].rotation = glm::normalize(glm::quat(0.9999f, 0.0001f, 0.0002f, 0.0003f));

    Body kinematic;
    kinematic.motion          = Motion::Kinematic;
    kinematic.position        = glm::vec3(-3.0f, 3.0f, 0.0f);
    kinematic.linearVelocity  = glm::vec3(1.0f, 0.0f, 0.0f);
    kinematic.angularVelocity = glm::vec3(0.0f, 2.0f, 0.0f);
    const uint32_t driven = world.add(kinematic, {boxPart(glm::vec3(0.5f))});

    const uint32_t remote = world.box(glm::vec3(9.0f, 3.0f, 0.0f));
    world[remote].simulated           = false;
    world[remote].linearVelocity      = glm::vec3(0.0f, -1.0f, 0.0f);

    const std::vector<Body> before = world.bodies;
    world.step();

    CHECK(world[awake].moved);
    CHECK(world[awake].position.y < before[awake].position.y);
    for (const uint32_t still : {asleep, driven, remote, 0u}) {
        const Body& now  = world[still];
        const Body& then = before[still];
        CHECK(!now.moved);
        CHECK(std::memcmp(&now.position, &then.position, sizeof(now.position)) == 0);
        CHECK(std::memcmp(&now.rotation, &then.rotation, sizeof(now.rotation)) == 0);
    }
    // Velocities the step has nothing to say about stay what the caller gave.
    CHECK(world[driven].linearVelocity == before[driven].linearVelocity);
    CHECK(world[driven].angularVelocity == before[driven].angularVelocity);
    CHECK(world[remote].linearVelocity == before[remote].linearVelocity);
    CHECK(world[asleep].sleeping);
}

TEST("after forget(), a step is the step a new Stepper takes, not one warm from the last, of its contacts or its joints") {
    // Resting, and a chain of three hanging from a fixed point under a heavy end, which its joints' warm starts hold.
    const auto build = [](World& world) {
        restingWorld(world);
        uint32_t previous = NO_BODY;
        for (int i = 0; i < 3; ++i) {
            const glm::vec3 at(5.0f, 9.5f - i * 1.0f, 0.0f);
            const uint32_t link = world.box(at, glm::vec3(0.1f, 0.5f, 0.1f), i == 2 ? 20.0f : 1.0f);
            world[link].canSleep = false;
            Joint joint;
            joint.bodyA           = link;
            joint.anchor          = glm::vec3(0.0f, 0.5f, 0.0f);
            joint.bodyB           = previous;
            joint.fixedPosition   = glm::vec3(5.0f, 10.0f, 0.0f);
            joint.connectedAnchor = previous == NO_BODY ? glm::vec3(0.0f) : glm::vec3(0.0f, -0.5f, 0.0f);
            world.joints.push_back(joint);
            previous = link;
        }
        world.step(10);
    };
    World forgot;
    build(forgot);
    World kept;
    build(kept);
    World fresh;
    fresh.bodies = forgot.bodies;
    fresh.parts  = forgot.parts;
    fresh.joints = forgot.joints;

    forgot.stepper.forget();
    forgot.step();
    kept.step();
    fresh.step();
    CHECK(fingerprint(forgot.bodies) == fingerprint(fresh.bodies));
    // Warm, the same step ends elsewhere: the carry-over is real.
    CHECK(fingerprint(kept.bodies) != fingerprint(fresh.bodies));
}

TEST("a body given an id another had is stepped right, at most started from the old one's impulses") {
    World world;
    world.floor();
    const uint32_t heavy = world.box(glm::vec3(0.0f, 0.5f, 0.0f), glm::vec3(0.5f), 200.0f);
    world[heavy].canSleep = false;
    world.step(60);

    // Gone, and a light one made in its place under the same id.
    Body light = world[heavy];
    light.mass            = 0.1f;
    light.position        = glm::vec3(0.0f, 0.5f, 0.0f);
    light.rotation        = glm::quat(1.0f, 0.0f, 0.0f, 0.0f);
    light.linearVelocity  = glm::vec3(0.0f);
    light.angularVelocity = glm::vec3(0.0f);
    world[heavy]          = light;

    world.step();
    CHECK(std::abs(world[heavy].linearVelocity.y) < 0.2f);
    CHECK_NEAR(world[heavy].position.y, 0.5f, 0.01f);
    world.step(60);
    CHECK_NEAR(world[heavy].position.y, 0.5f, 0.01f);
    CHECK(tiltDegrees(world[heavy]) < 0.5f);
}

TEST("a step of no bodies runs, and keeps nothing a step before it held") {
    World emptied;
    restingWorld(emptied);
    REQUIRE(!emptied.stepper.manifolds().empty());
    const auto bodies = emptied.bodies;
    const auto parts  = emptied.parts;
    emptied.bodies.clear();
    emptied.parts.clear();
    emptied.step();
    CHECK(emptied.stepper.manifolds().empty());
    CHECK(emptied.stepper.touching().empty());

    // Handed the same bodies again, it takes the step a new Stepper takes.
    World fresh;
    fresh.bodies = emptied.bodies = bodies;
    fresh.parts  = emptied.parts  = parts;
    emptied.step();
    fresh.step();
    CHECK(fingerprint(emptied.bodies) == fingerprint(fresh.bodies));
}

TEST("a step stops on misuse: what unfit refuses of a body or a joint, two bodies under one id, two joints on one pair under one id, no time or more than MAX_DT, no sub-step, gravity not finite or pulling a body past MAX_ACCELERATION") {
    if (!Vkm::Log::ASSERTS) skip("the library's asserts are off in this build (VKM_LOG_ASSERTS)");

    const auto stepped = [](auto&& spoil) {
        return inChild([&] {
            World world;
            world.floor();
            world.box(glm::vec3(0.0f, 0.5f, 0.0f));
            world.box(glm::vec3(2.0f, 0.5f, 0.0f));
            spoil(world);
            world.step();
        });
    };
    CHECK(stepped([](World&) {}) == Ended::Returned);
    CHECK(stepped([](World& world) {
              Joint joint;
              joint.bodyA = 1;
              joint.bodyB = 2;
              world.joints.push_back(joint);
              joint.id = 1;
              world.joints.push_back(joint);
          })
          == Ended::Returned);
    CHECK(stepped([](World& world) { world[2].id = world[1].id; }) == Ended::Stopped);
    CHECK(stepped([](World& world) { world[2].partCount = 2; }) == Ended::Stopped);
    // A span whose end wraps past the largest index into range.
    CHECK(stepped([](World& world) {
              world[2].firstPart = ~0u;
              world[2].partCount = 1;
          })
          == Ended::Stopped);
    CHECK(stepped([](World& world) { world.parts[2].shape = Shape::Triangles; }) == Ended::Stopped);
    CHECK(stepped([](World& world) { world.parts[2].shape = Shape::HeightGrid; }) == Ended::Stopped);
    CHECK(stepped([](World& world) {
              Joint joint;
              joint.bodyA = 1;
              joint.bodyB = 3;
              world.joints.push_back(joint);
          })
          == Ended::Stopped);
    CHECK(stepped([](World& world) {
              Joint joint;
              joint.bodyA = 3;
              world.joints.push_back(joint);
          })
          == Ended::Stopped);
    CHECK(stepped([](World& world) {
              Joint joint;
              joint.bodyA = 1;
              joint.bodyB = 1;
              world.joints.push_back(joint);
          })
          == Ended::Stopped);
    CHECK(stepped([](World& world) {
              Joint joint;
              joint.bodyA    = 1;
              joint.anchor.x = std::nanf("");
              world.joints.push_back(joint);
          })
          == Ended::Stopped);
    CHECK(stepped([](World& world) {
              Joint joint;
              joint.bodyA    = 1;
              joint.anchor.x = 100.0f;
              world.joints.push_back(joint);
          })
          == Ended::Stopped);
    CHECK(stepped([](World& world) {
              Joint joint;
              joint.id    = 7;
              joint.bodyA = 1;
              joint.bodyB = 2;
              world.joints.push_back(joint);
              joint.type = JointType::Distance;
              world.joints.push_back(joint);
          })
          == Ended::Stopped);
    CHECK(stepped([](World& world) { world[1].position.y = std::nanf(""); }) == Ended::Stopped);
    CHECK(stepped([](World& world) { world[1].rotation.w = std::nanf(""); }) == Ended::Stopped);
    CHECK(stepped([](World& world) { world[1].linearVelocity.x = INFINITY; }) == Ended::Stopped);
    CHECK(stepped([](World& world) { world[2].angularVelocity.z = std::nanf(""); }) == Ended::Stopped);
    CHECK(stepped([](World& world) { world.parts[1].halfExtents.x = std::nanf(""); }) == Ended::Stopped);
    CHECK(stepped([](World& world) { world[1].mass = INFINITY; }) == Ended::Stopped);
    // A static body's mass is never read.
    CHECK(stepped([](World& world) { world[0].mass = INFINITY; }) == Ended::Returned);
    CHECK(stepped([](World& world) { world[1].linearDamping = std::nanf(""); }) == Ended::Stopped);
    CHECK(stepped([](World& world) { world[2].gravityScale = std::nanf(""); }) == Ended::Stopped);
    CHECK(stepped([](World& world) { world[2].friction = std::nanf(""); }) == Ended::Stopped);
    CHECK(stepped([](World& world) { world[2].id = NO_BODY; }) == Ended::Stopped);
    CHECK(stepped([](World& world) { world[1].rotation = glm::quat(2.0f, 0.0f, 0.0f, 0.0f); }) == Ended::Stopped);
    CHECK(stepped([](World& world) { world[1].mass = 0.0f; }) == Ended::Stopped);
    CHECK(stepped([](World& world) { world[1].angularDamping = -0.1f; }) == Ended::Stopped);
    CHECK(stepped([](World& world) { world[1].restitution = 1.5f; }) == Ended::Stopped);
    CHECK(stepped([](World& world) { world[1].friction = -0.1f; }) == Ended::Stopped);
    CHECK(stepped([](World& world) { world.parts[1].halfExtents.y = 0.0f; }) == Ended::Stopped);
    CHECK(stepped([](World& world) {
              world.parts[2].shape  = Shape::Capsule;
              world.parts[2].radius = 0.0f;
          })
          == Ended::Stopped);
    CHECK(stepped([](World& world) {
              world.meshes.push_back(gridMesh(2.0f, 1));
              world.parts[2].shape = Shape::Triangles;
              world.parts[2].mesh  = &world.meshes.back();
          })
          == Ended::Stopped);
    CHECK(stepped([](World& world) {
              Joint joint;
              joint.bodyA     = 1;
              joint.stiffness = 2.0f;
              world.joints.push_back(joint);
          })
          == Ended::Stopped);
    // Two meshes to a body are two parts, as two boxes are.
    CHECK(stepped([](World& world) {
              world.meshFloor();
              world.parts.push_back(world.parts.back());
              ++world.bodies.back().partCount;
          })
          == Ended::Returned);
    CHECK(stepped([](World& world) { world.params.dt = 0.0f; }) == Ended::Stopped);
    CHECK(stepped([](World& world) { world.params.dt = std::nanf(""); }) == Ended::Stopped);
    CHECK(stepped([](World& world) { world.params.dt = INFINITY; }) == Ended::Stopped);
    CHECK(stepped([](World& world) { world.params.subSteps = 0; }) == Ended::Stopped);
    CHECK(stepped([](World& world) { world.params.gravity.y = std::nanf(""); }) == Ended::Stopped);
    CHECK(stepped([](World& world) { world.params.gravity = glm::vec3(3e38f); }) == Ended::Stopped);
    // At most MAX_DT, and at most MAX_ACCELERATION on a Dynamic body at its scale: a static one's is not read.
    CHECK(stepped([](World& world) { world.params.dt = MAX_DT; }) == Ended::Returned);
    CHECK(stepped([](World& world) { world.params.dt = MAX_DT * 1.001f; }) == Ended::Stopped);
    CHECK(stepped([](World& world) { world.params.gravity = glm::vec3(0.0f, -MAX_ACCELERATION, 0.0f); }) == Ended::Returned);
    CHECK(stepped([](World& world) { world[1].gravityScale = -MAX_ACCELERATION / 9.81f * 1.001f; }) == Ended::Stopped);
    CHECK(stepped([](World& world) { world[0].gravityScale = 1e30f; }) == Ended::Returned);
}

TEST("with the library's asserts off, a joint's hold or anchors whose mass a float loses, past what unfit takes, are let go that step and say why at Error") {
    if (Vkm::Log::ASSERTS) skip("the library's asserts are on in this build (VKM_LOG_ASSERTS)");

    // Each world steps as the same world without what it lets go, and says why once.
    const auto letGo = [](const char* why, World& world, World& free) {
        const int whys = countInLog(why);
        world.step();
        free.step();
        return countInLog(why) == whys + 1 && fingerprint(world.bodies) == fingerprint(free.bodies);
    };

    // A point joint 100 m off a 1 cm cube: its mass along the arm is under a float's rounding of the rest.
    World pinned;
    World falling;
    for (World* world : {&pinned, &falling}) world->box(glm::vec3(0.0f), glm::vec3(0.01f));
    Joint pin;
    pin.anchor        = glm::vec3(100.0f, 0.0f, 0.0f);
    pin.fixedPosition = pin.anchor;
    pinned.joints.push_back(pin);
    CHECK(unfit(pin, pinned.bodies, pinned.parts) != Unfit::None);
    CHECK(letGo("a joint's mass lost to rounding", pinned, falling));

    // A hold on a rod 10,000 times as long as it is thick: its spin about its length is too free for a float to keep the rest.
    World held;
    World turning;
    for (World* world : {&held, &turning}) {
        world->box(glm::vec3(0.0f), glm::vec3(0.01f, 100.0f, 0.01f));
        world->bodies[0].angularVelocity = glm::vec3(1.0f, 2.0f, 3.0f);
        Joint at;
        at.holdTorque = world == &held ? 10.0f : 0.0f;
        world->joints.push_back(at);
    }
    CHECK(unfit(held.bodies[0], held.parts, held.params) != Unfit::None);
    CHECK(letGo("a hold's mass lost to rounding", held, turning));

    // A distance joint fastened 1e12 m off a light 1 cm cube: its mass along the rod overflows a float. Taken in the body's own axes, rounding no longer loses it short of that.
    World rod;
    World free;
    for (World* world : {&rod, &free}) {
        world->params.gravity = glm::vec3(0.0f);
        world->box(glm::vec3(0.0f), glm::vec3(0.01f), 1e-12f);
        world->bodies[0].angularVelocity = glm::vec3(1.0f, 2.0f, 3.0f);
    }
    Joint end;
    end.type          = JointType::Distance;
    end.anchor        = glm::vec3(1e12f, 0.0f, 0.0f);
    end.fixedPosition = end.anchor + glm::vec3(0.0f, 1e6f, 0.0f);
    rod.joints.push_back(end);
    CHECK(unfit(end, rod.bodies, rod.parts) != Unfit::None);
    CHECK(letGo("a joint's mass lost to rounding", rod, free));
}

TEST("a mesh and a height grid stop on what they cannot hold: a partial triangle, a number not finite, a grid short of its points or of spacing") {
    if (!Vkm::Log::ASSERTS) skip("the library's asserts are off in this build (VKM_LOG_ASSERTS)");

    const glm::vec3 a(0.0f);
    const glm::vec3 b(1.0f, 0.0f, 0.0f);
    const glm::vec3 c(0.0f, 0.0f, 1.0f);
    const glm::vec3 lost(std::nanf(""), 0.0f, 0.0f);
    CHECK(inChild([&] { const TriangleMesh mesh({a, b, c}); }) == Ended::Returned);
    CHECK(inChild([&] { const TriangleMesh mesh({a, b, c, a}); }) == Ended::Stopped);
    CHECK(inChild([&] { const TriangleMesh mesh({a, b, lost}); }) == Ended::Stopped);

    const std::vector<float> flat(9, 0.0f);
    std::vector<float> holed = flat;
    holed[4] = INFINITY;
    CHECK(inChild([&] { const HeightGrid grid(flat, 3, 1.0f); }) == Ended::Returned);
    CHECK(inChild([&] { const HeightGrid grid(std::vector<float>(8, 0.0f), 3, 1.0f); }) == Ended::Stopped);
    CHECK(inChild([&] { const HeightGrid grid(flat, 3, 0.0f); }) == Ended::Stopped);
    CHECK(inChild([&] { const HeightGrid grid(holed, 3, 1.0f); }) == Ended::Stopped);
}

TEST("sweepPart stops on a cast whose direction is not of unit length, or whose radius or limit is below zero") {
    if (!Vkm::Log::ASSERTS) skip("the library's asserts are off in this build (VKM_LOG_ASSERTS)");

    const Part part = boxPart(glm::vec3(1.0f));
    const auto cast = [&](const Cast& at) {
        return inChild([&] {
            Hit hit;
            sweepPart(part, Pose{}, at, hit);
        });
    };
    const glm::vec3 from(0.0f, 10.0f, 0.0f);
    CHECK(cast(Cast{from, glm::vec3(0.0f, -1.0f, 0.0f), 0.5f, 20.0f}) == Ended::Returned);
    CHECK(cast(Cast{from, glm::vec3(0.0f, -2.0f, 0.0f), 0.5f, 20.0f}) == Ended::Stopped);
    // Just past UNIT_SLACK, and just within it.
    CHECK(cast(Cast{from, glm::vec3(0.0f, -1.0006f, 0.0f), 0.5f, 20.0f}) == Ended::Stopped);
    CHECK(cast(Cast{from, glm::vec3(0.0f, -1.0004f, 0.0f), 0.5f, 20.0f}) == Ended::Returned);
    CHECK(cast(Cast{from, glm::vec3(0.0f, -1.0f, 0.0f), -0.5f, 20.0f}) == Ended::Stopped);
    CHECK(cast(Cast{from, glm::vec3(0.0f, -1.0f, 0.0f), 0.5f, -1.0f}) == Ended::Stopped);
}

TEST("coasted stops on misuse: a share below zero, past one or not a number, and what unfit refuses of a body or a step") {
    if (!Vkm::Log::ASSERTS) skip("the library's asserts are off in this build (VKM_LOG_ASSERTS)");

    const auto coast = [](float share, auto&& spoil) {
        return inChild([&] {
            World world;
            const uint32_t index = world.box(glm::vec3(0.0f, 2.0f, 0.0f));
            spoil(world);
            coasted(world[index], world.parts, world.params, share);
        });
    };
    const auto fit = [](World&) {};
    CHECK(coast(0.0f, fit) == Ended::Returned);
    CHECK(coast(1.0f, fit) == Ended::Returned);
    CHECK(coast(-1e-6f, fit) == Ended::Stopped);
    CHECK(coast(std::nextafter(1.0f, 2.0f), fit) == Ended::Stopped);
    CHECK(coast(std::nanf(""), fit) == Ended::Stopped);
    CHECK(coast(0.5f, [](World& world) { world.params.dt = 0.0f; }) == Ended::Stopped);
    CHECK(coast(0.5f, [](World& world) { world.params.subSteps = 0; }) == Ended::Stopped);
    CHECK(coast(0.5f, [](World& world) { world[0].mass = 0.0f; }) == Ended::Stopped);
    CHECK(coast(0.5f, [](World& world) { world[0].linearVelocity.x = 2.0f * MAX_SPEED; }) == Ended::Stopped);
}

TEST("each reason unfit answers has a sentence of its own, to follow the name of what was handed in") {
    std::set<std::string> sentences;
    for (int reason = 0; reason < static_cast<int>(Unfit::Count); ++reason) {
        sentences.insert(said(static_cast<Unfit>(reason)));
    }
    CHECK(sentences.size() == static_cast<size_t>(Unfit::Count));
    CHECK(std::string(said(Unfit::None)) == "nothing");
    CHECK(std::string(said(Unfit::Count)) == "none of Unfit's");
    CHECK(std::string(said(static_cast<Unfit>(200))) == "none of Unfit's");
}

TEST("unfit says why a step cannot take its parameters, a body under them or a joint, and nothing for what it can") {
    World world;
    world.floor();
    const uint32_t box = world.box(glm::vec3(0.0f, 0.5f, 0.0f));
    CHECK(unfit(world[box], world.parts, world.params) == Unfit::None);

    Body past = world[box];
    past.firstPart = ~0u;
    CHECK(unfit(past, world.parts, world.params) == Unfit::PartsPastEnd);
    Body spoiled = world[box];
    spoiled.angularVelocity.y = std::nanf("");
    CHECK(unfit(spoiled, world.parts, world.params) == Unfit::NotFinite);
    std::vector<Part> parts = world.parts;
    parts[box].shape = Shape::Triangles;
    CHECK(unfit(world[box], parts, world.params) == Unfit::NoMesh);
    parts[box].shape = Shape::HeightGrid;
    CHECK(unfit(world[box], parts, world.params) == Unfit::NoGrid);
    const TriangleMesh mesh = gridMesh(2.0f, 1);
    parts[box].shape = Shape::Triangles;
    parts[box].mesh  = &mesh;
    CHECK(unfit(world[box], parts, world.params) == Unfit::DynamicTriangles);
    Body kinematic = world[box];
    kinematic.motion = Motion::Kinematic;
    CHECK(unfit(kinematic, parts, world.params) == Unfit::None);
    parts[box]               = world.parts[box];
    parts[box].halfExtents.z = -0.5f;
    CHECK(unfit(world[box], parts, world.params) == Unfit::BoxSize);
    parts[box].halfExtents.z = MIN_SIZE * 0.5f;
    CHECK(unfit(world[box], parts, world.params) == Unfit::BoxSize);
    parts[box].halfExtents.z = MAX_EXTENT * 2.0f;
    CHECK(unfit(world[box], parts, world.params) == Unfit::BoxSize);
    parts[box].halfExtents = glm::vec3(MIN_SIZE, 0.5f, 0.5f);
    CHECK(unfit(world[box], parts, world.params) == Unfit::None);
    parts[box].shape  = Shape::Capsule;
    parts[box].radius = 0.0f;
    CHECK(unfit(world[box], parts, world.params) == Unfit::CapsuleRadius);
    parts[box].radius = MAX_EXTENT * 2.0f;
    CHECK(unfit(world[box], parts, world.params) == Unfit::CapsuleRadius);
    parts[box].radius     = 0.5f;
    parts[box].halfHeight = -0.1f;
    CHECK(unfit(world[box], parts, world.params) == Unfit::CapsuleHalfHeight);
    parts[box].halfHeight = MAX_EXTENT * 2.0f;
    CHECK(unfit(world[box], parts, world.params) == Unfit::CapsuleHalfHeight);
    // A shape cast from past the enum's end, on a body of any motion.
    parts[box].shape = static_cast<Shape>(7);
    CHECK(unfit(world[box], parts, world.params) == Unfit::NoShape);
    Body fixedBody = world[box];
    fixedBody.motion = Motion::Static;
    CHECK(unfit(fixedBody, parts, world.params) == Unfit::NoShape);

    // Each number in its range, past what finite asks.
    const auto refused = [&](auto&& spoil) {
        Body body = world[box];
        spoil(body);
        return unfit(body, world.parts, world.params);
    };
    CHECK(refused([](Body& body) { body.id = NO_BODY; }) == Unfit::NoId);
    CHECK(refused([](Body& body) { body.rotation *= 1.01f; }) == Unfit::RotationNotUnit);
    CHECK(refused([](Body& body) { body.rotation *= 1.0006f; }) == Unfit::RotationNotUnit);
    CHECK(refused([](Body& body) { body.rotation *= 1.0004f; }) == Unfit::None);
    CHECK(refused([](Body& body) { body.mass = 0.0f; }) == Unfit::MassRange);
    CHECK(refused([](Body& body) { body.mass = MIN_MASS * 0.5f; }) == Unfit::MassRange);
    CHECK(refused([](Body& body) { body.mass = MAX_MASS * 2.0f; }) == Unfit::MassRange);
    CHECK(refused([](Body& body) { body.mass = MIN_MASS; }) == Unfit::None);
    CHECK(refused([](Body& body) { body.mass = MAX_MASS; }) == Unfit::None);
    CHECK(refused([](Body& body) { body.linearDamping = -60.0f; }) == Unfit::DampingBelowZero);
    CHECK(refused([](Body& body) { body.restitution = -0.1f; }) == Unfit::RestitutionRange);
    CHECK(refused([](Body& body) { body.friction = -0.5f; }) == Unfit::FrictionBelowZero);
    // In the world: its origin and every point of its parts, along each axis, however it is turned.
    CHECK(refused([](Body& body) { body.position.x = MAX_EXTENT - 0.5f; }) == Unfit::None);
    CHECK(refused([](Body& body) { body.position.x = MAX_EXTENT - 0.49f; }) == Unfit::PastExtent);
    CHECK(refused([](Body& body) { body.position.y = -MAX_EXTENT + 0.5f; }) == Unfit::None);
    CHECK(refused([](Body& body) {
              body.position.y = -MAX_EXTENT + 0.5f;
              body.rotation   = glm::angleAxis(0.1f, glm::vec3(0, 0, 1));
          })
          == Unfit::PastExtent);
    CHECK(refused([&](Body& body) {
              body.firstPart = static_cast<uint32_t>(world.parts.size());
              body.partCount = 0;
              body.position  = glm::vec3(0.0f, 0.0f, -MAX_EXTENT * 1.001f);
          })
          == Unfit::PastExtent);
    // No point of it faster than MAX_SPEED: its origin alone, a box's corner its spin about the X axis turns, or the two added at a ball's rim. A Static body's velocities are not read, nor a frozen one's spin.
    const float corner = glm::length(glm::vec2(0.5f));
    CHECK(refused([](Body& body) { body.linearVelocity = glm::vec3(0.0f, 0.0f, MAX_SPEED); }) == Unfit::None);
    CHECK(refused([](Body& body) { body.linearVelocity = glm::vec3(0.0f, 0.0f, MAX_SPEED * 1.001f); }) == Unfit::TooFast);
    CHECK(refused([&](Body& body) { body.angularVelocity.x = MAX_SPEED / corner * 0.999f; }) == Unfit::None);
    CHECK(refused([&](Body& body) { body.angularVelocity.x = MAX_SPEED / corner * 1.001f; }) == Unfit::TooFast);
    CHECK(refused([&](Body& body) {
              body.linearVelocity    = glm::vec3(0.0f, 0.0f, MAX_SPEED);
              body.angularVelocity.x = MAX_SPEED / corner * 0.01f;
          })
          == Unfit::TooFast);
    {
        World balls;
        Body ball = balls[balls.capsule(glm::vec3(0.0f), 0.5f, 0.0f)];
        ball.linearVelocity    = glm::vec3(0.0f, 0.0f, 0.5f * MAX_SPEED);
        ball.angularVelocity.x = 0.999f * MAX_SPEED;
        CHECK(unfit(ball, balls.parts, balls.params) == Unfit::None);
        ball.angularVelocity.x = 1.001f * MAX_SPEED;
        CHECK(unfit(ball, balls.parts, balls.params) == Unfit::TooFast);
    }
    CHECK(refused([&](Body& body) {
              body.angularVelocity.x = MAX_SPEED / corner * 1.001f;
              body.freezeRotation    = true;
          }) == Unfit::None);
    CHECK(refused([&](Body& body) {
              body.motion            = Motion::Kinematic;
              body.angularVelocity.x = MAX_SPEED / corner * 1.001f;
          })
          == Unfit::TooFast);
    CHECK(refused([](Body& body) {
              body.motion         = Motion::Static;
              body.linearVelocity = glm::vec3(MAX_SPEED * 2.0f);
          }) == Unfit::None);
    // A Dynamic body pulled at most MAX_ACCELERATION by the step's gravity at its gravityScale, either way; another's pull is not read.
    world.params.gravity = glm::vec3(0.0f, -MAX_ACCELERATION, 0.0f);
    CHECK(refused([](Body& body) { body.gravityScale = 1.0f; }) == Unfit::None);
    CHECK(refused([](Body& body) { body.gravityScale = 1.001f; }) == Unfit::PulledTooHard);
    CHECK(refused([](Body& body) { body.gravityScale = -1.001f; }) == Unfit::PulledTooHard);
    CHECK(refused([](Body& body) {
              body.motion       = Motion::Kinematic;
              body.gravityScale = 1e30f;
          }) == Unfit::None);
    world.params.gravity = glm::vec3(0.0f, -9.81f, 0.0f);
    CHECK(refused([](Body& body) { body.motion = Motion::Count; }) == Unfit::NoMotion);
    CHECK(refused([](Body& body) { body.motion = static_cast<Motion>(9); }) == Unfit::NoMotion);
    CHECK(refused([](Body& body) { body.sleepTimer = std::nanf(""); }) == Unfit::NotFinite);
    // A Static body's mass and velocities are never read.
    CHECK(refused([](Body& body) {
              body.motion            = Motion::Static;
              body.mass              = 0.0f;
              body.linearVelocity.x  = std::nanf("");
              body.angularVelocity.y = INFINITY;
          }) == Unfit::None);
    // No parts, its span empty at the end of the step's.
    const uint32_t end = static_cast<uint32_t>(world.parts.size());
    CHECK(refused([&](Body& body) {
              body.firstPart = end;
              body.partCount = 0;
          }) == Unfit::None);

    // Each of a part's numbers, read for its shape or not.
    const auto partRefused = [&](auto&& spoil) {
        std::vector<Part> own = world.parts;
        spoil(own[box]);
        return unfit(world[box], own, world.params);
    };
    CHECK(partRefused([](Part& part) { part.center.y = std::nanf(""); }) == Unfit::NotFinite);
    CHECK(partRefused([](Part& part) { part.radius = std::nanf(""); }) == Unfit::NotFinite);
    CHECK(partRefused([](Part& part) { part.halfHeight = INFINITY; }) == Unfit::NotFinite);
    // A Dynamic body no longer or flatter than MAX_INERTIA_SPREAD lets it turn: a rod about 447 times as long as it is thick. Any other motion, or one frozen in rotation, at any.
    CHECK(partRefused([](Part& part) { part.halfExtents = glm::vec3(MIN_SIZE, 446.0f * MIN_SIZE, MIN_SIZE); }) == Unfit::None);
    CHECK(partRefused([](Part& part) { part.halfExtents = glm::vec3(MIN_SIZE, 448.0f * MIN_SIZE, MIN_SIZE); }) == Unfit::InertiaSpread);
    {
        std::vector<Part> rod = world.parts;
        rod[box].halfExtents  = glm::vec3(MIN_SIZE, 448.0f * MIN_SIZE, MIN_SIZE);
        Body frozen = world[box];
        frozen.freezeRotation = true;
        CHECK(unfit(frozen, rod, world.params) == Unfit::None);
        Body moved = world[box];
        moved.motion = Motion::Kinematic;
        CHECK(unfit(moved, rod, world.params) == Unfit::None);
        // Turned to lie along Z, it may spin about its length as fast as its corners allow, though not tumble.
        moved.rotation        = glm::angleAxis(glm::two_pi<float>() / 3.0f, glm::normalize(glm::vec3(1.0f)));
        moved.angularVelocity = glm::vec3(0.0f, 0.0f, 0.7f * MAX_SPEED / MIN_SIZE);
        CHECK(unfit(moved, rod, world.params) == Unfit::None);
        moved.angularVelocity = glm::vec3(0.0f, 0.7f * MAX_SPEED / MIN_SIZE, 0.0f);
        CHECK(unfit(moved, rod, world.params) == Unfit::TooFast);
    }

    // The step's own: a time past zero and at most MAX_DT, a sub-step or more, and gravity of a finite length.
    StepParams params = world.params;
    CHECK(unfit(params) == Unfit::None);
    const auto paramsRefused = [&](auto&& spoil) {
        StepParams asked = params;
        spoil(asked);
        return unfit(asked);
    };
    CHECK(paramsRefused([](StepParams& p) { p.dt = MAX_DT; }) == Unfit::None);
    CHECK(paramsRefused([](StepParams& p) { p.dt = MAX_DT * 1.001f; }) == Unfit::DtRange);
    CHECK(paramsRefused([](StepParams& p) { p.dt = 0.0f; }) == Unfit::DtRange);
    CHECK(paramsRefused([](StepParams& p) { p.dt = std::nanf(""); }) == Unfit::DtRange);
    CHECK(paramsRefused([](StepParams& p) { p.subSteps = 0; }) == Unfit::NoSubStep);
    CHECK(paramsRefused([](StepParams& p) { p.gravity.y = std::nanf(""); }) == Unfit::GravityNotFinite);
    CHECK(paramsRefused([](StepParams& p) { p.gravity = glm::vec3(3e38f); }) == Unfit::GravityNotFinite);

    Joint joint;
    joint.bodyA = box;
    CHECK(unfit(joint, world.bodies, world.parts) == Unfit::None);
    joint.bodyB = 2;
    CHECK(unfit(joint, world.bodies, world.parts) == Unfit::NoSuchBody);
    joint.bodyB = box;
    CHECK(unfit(joint, world.bodies, world.parts) == Unfit::SelfHeld);
    joint.bodyB    = NO_BODY;
    joint.distance = INFINITY;
    CHECK(unfit(joint, world.bodies, world.parts) == Unfit::NotFinite);
    joint.distance      = -1.0f;
    joint.fixedRotation = glm::quat(0.0f, 0.0f, 0.0f, 0.0f);
    CHECK(unfit(joint, world.bodies, world.parts) == Unfit::RotationNotUnit);
    joint.fixedRotation = glm::quat(1.0f, 0.0f, 0.0f, 0.0f);
    joint.stiffness     = 1.5f;
    CHECK(unfit(joint, world.bodies, world.parts) == Unfit::StiffnessRange);
    joint.stiffness  = 1.0f;
    joint.holdTorque = -1.0f;
    CHECK(unfit(joint, world.bodies, world.parts) == Unfit::HoldTorqueBelowZero);
    joint.holdTorque = 0.0f;

    // An anchor off a Dynamic body, on A or on B, as far as MAX_ANCHOR_SPREAD lets a float keep the joint's mass: 183 half-sizes from a cube's center. Off the static floor or in the fixed frame, anywhere in the world.
    joint.anchor = glm::vec3(0.0f, 0.0f, 90.0f);
    CHECK(unfit(joint, world.bodies, world.parts) == Unfit::None);
    joint.anchor = glm::vec3(0.0f, 0.0f, 92.0f);
    CHECK(unfit(joint, world.bodies, world.parts) == Unfit::AnchorSpread);
    joint.anchor          = glm::vec3(MAX_EXTENT, 0.0f, -MAX_EXTENT);
    joint.bodyB           = box;
    joint.bodyA           = 0;
    joint.connectedAnchor = glm::vec3(90.0f, 0.0f, 0.0f);
    CHECK(unfit(joint, world.bodies, world.parts) == Unfit::None);
    joint.connectedAnchor = glm::vec3(-92.0f, 0.0f, 0.0f);
    CHECK(unfit(joint, world.bodies, world.parts) == Unfit::AnchorSpread);
    joint.bodyA           = box;
    joint.bodyB           = NO_BODY;
    joint.anchor          = glm::vec3(0.0f);
    joint.connectedAnchor = glm::vec3(MAX_EXTENT);
    CHECK(unfit(joint, world.bodies, world.parts) == Unfit::None);

    // Each anchor where its body or the fixed frame places it, and the fixed frame itself, in the world; a length no longer than the world is across.
    joint.connectedAnchor = glm::vec3(MAX_EXTENT * 1.001f, 0.0f, 0.0f);
    CHECK(unfit(joint, world.bodies, world.parts) == Unfit::AnchorPastExtent);
    joint.connectedAnchor = glm::vec3(0.0f);
    joint.fixedPosition   = glm::vec3(0.0f, -MAX_EXTENT * 1.001f, 0.0f);
    CHECK(unfit(joint, world.bodies, world.parts) == Unfit::AnchorPastExtent);
    joint.fixedPosition   = glm::vec3(0.0f);
    joint.connectedAnchor = glm::vec3(0.0f, MAX_EXTENT, 0.0f);
    CHECK(unfit(joint, world.bodies, world.parts) == Unfit::None);
    joint.connectedAnchor = glm::vec3(0.0f);
    joint.fixedPosition   = glm::vec3(0.0f);
    joint.bodyA           = 0;
    joint.bodyB           = box;
    joint.anchor          = glm::vec3(0.0f, MAX_EXTENT * 1.01f, 0.0f);
    CHECK(unfit(joint, world.bodies, world.parts) == Unfit::AnchorPastExtent);
    joint.bodyA    = box;
    joint.bodyB    = NO_BODY;
    joint.anchor   = glm::vec3(0.0f);
    joint.type     = JointType::Distance;
    joint.distance = 3464.0f;
    CHECK(unfit(joint, world.bodies, world.parts) == Unfit::None);
    joint.distance = 3465.0f;
    CHECK(unfit(joint, world.bodies, world.parts) == Unfit::TooLong);
    joint.distance         = -1.0f;
    joint.resolvedDistance = 3465.0f;
    CHECK(unfit(joint, world.bodies, world.parts) == Unfit::TooLong);

    // A Distance joint fastened within its Dynamic body's bound, to CONTACT_TOLERANCE, on A or on B; anywhere on a body that does not turn.
    joint.resolvedDistance = -1.0f;
    joint.anchor           = glm::vec3(0.5f, -0.5f, 0.5f + 0.5f * CONTACT_TOLERANCE);
    CHECK(unfit(joint, world.bodies, world.parts) == Unfit::None);
    joint.anchor = glm::vec3(0.5f, -0.5f, 0.5f + 2.0f * CONTACT_TOLERANCE);
    CHECK(unfit(joint, world.bodies, world.parts) == Unfit::RodOffBody);
    joint.bodyA           = 0;
    joint.bodyB           = box;
    joint.connectedAnchor = glm::vec3(0.0f, 0.6f, 0.0f);
    CHECK(unfit(joint, world.bodies, world.parts) == Unfit::RodOffBody);
    std::vector<Body> frozen = world.bodies;
    frozen[box].freezeRotation = true;
    CHECK(unfit(joint, frozen, world.parts) == Unfit::None);
    // A kinematic or a static body is moved by its caller, not turned by the rod.
    for (const Motion motion : {Motion::Kinematic, Motion::Static}) {
        std::vector<Body> carried = world.bodies;
        carried[box].motion = motion;
        CHECK(unfit(joint, carried, world.parts) == Unfit::None);
    }
    joint.connectedAnchor = glm::vec3(0.0f);

    // Each of a joint's numbers, read or not, and each in its range.
    const auto jointRefused = [&](auto&& spoil) {
        Joint made;
        made.bodyA = box;
        spoil(made);
        return unfit(made, world.bodies, world.parts);
    };
    CHECK(jointRefused([](Joint& held) { held.heldRotation.x = std::nanf(""); }) == Unfit::NotFinite);
    CHECK(jointRefused([](Joint& held) { held.holdTorque = std::nanf(""); }) == Unfit::NotFinite);
    CHECK(jointRefused([](Joint& held) { held.resolvedDistance = INFINITY; }) == Unfit::NotFinite);
    CHECK(jointRefused([](Joint& held) { held.heldRotation *= 2.0f; }) == Unfit::RotationNotUnit);
    CHECK(jointRefused([](Joint& held) { held.stiffness = -0.5f; }) == Unfit::StiffnessRange);
    CHECK(jointRefused([](Joint& held) { held.type = JointType::Count; }) == Unfit::NoJointType);
    CHECK(jointRefused([](Joint& held) { held.type = static_cast<JointType>(9); }) == Unfit::NoJointType);
}

TEST("a long, thin capsule and box laid turned on a floor come to rest on it") {
    // Each turns about its length far more readily than across it: with every axis's share taken in the world, the easy one's rounding made a contact's mass negative.
    struct Rod {
        float radius;
        float halfLength;
        bool  box;
    };
    // As long as MAX_INERTIA_SPREAD lets each be.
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
