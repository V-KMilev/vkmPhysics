// The same world gives the same result, whatever the order of its arrays and the threads it runs on. A step allocates nothing once its buffers have grown, and writes back only what it decided.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <random>
#include <thread>
#include <utility>
#include <vector>

#include <glm/gtc/constants.hpp>
#include <glm/gtc/quaternion.hpp>

#include "vkm_log/assert.h"

#include "vkm_physics/detail/tick.h"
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

void busyWorld(World& world) {
    // A world that keeps every stage of a step busy: boxes, capsules and balls fall onto a floor and a ramp of triangles, others roll over the seams of a stage of tiles, a chain hangs, and a kinematic paddle sweeps through.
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
    // Their bounds all start at the same x. The broadphase must break that tie by id and not by the order the bodies came in.
    for (int i = 0; i < 4; ++i) world.box(glm::vec3(-9.0f, 0.5f + i * 0.999f, 3.0f));

    for (int x = 0; x < 12; ++x) {
        for (int z = 0; z < 4; ++z) {
            Body tile;
            tile.motion   = Motion::Static;
            tile.position = glm::vec3(-6.0f + x, 0.25f, -20.0f + z);
            world.add(tile, {boxPart(glm::vec3(0.5f, 0.25f, 0.5f))});
        }
    }
    for (int i = 0; i < 6; ++i) {
        const uint32_t body = world.capsule(glm::vec3(-6.0f + i, 0.75f, -19.7f + 0.5f * i), 0.25f, i % 2 * 0.3f);
        world[body].rotation       = glm::angleAxis(glm::half_pi<float>(), glm::vec3(1.0f, 0.0f, 0.0f));
        world[body].linearVelocity = glm::vec3(1.0f + i, 0.0f, 0.1f * i);
    }

    // Four links that hang from a fixed point.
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
    paddle.id             = 1000;
    paddle.motion         = Motion::Kinematic;
    paddle.position       = glm::vec3(-4.0f, 0.6f, 0.0f);
    paddle.linearVelocity = glm::vec3(1.5f, 0.0f, 0.0f);
    world.add(paddle, {boxPart(glm::vec3(0.2f, 0.5f, 3.0f))});
}

uint32_t sharedLift(World& world) {
    // Two stacks stand on one rising kinematic lift, and a ball bounces on each: two islands that share the lift in every step.
    Body lift;
    lift.motion         = Motion::Kinematic;
    lift.position       = glm::vec3(0.0f, 0.25f, 20.0f);
    lift.linearVelocity = glm::vec3(0.0f, 0.5f, 0.0f);
    const uint32_t index = world.add(lift, {boxPart(glm::vec3(4.0f, 0.25f, 1.0f))});
    for (const float side : {-2.5f, 2.5f}) {
        for (int level = 0; level < 3; ++level) world.box(glm::vec3(side, 1.0f + level * 0.95f, 20.0f), glm::vec3(0.45f));
        const uint32_t ball = world.capsule(glm::vec3(side, 5.0f, 20.0f), 0.3f, 0.0f);
        world[ball].restitution = 0.9f;
    }
    return index;
}

void pinnedBoxes(World& world) {
    // The pins of a box have only their own ids to be told apart by.
    for (const float x : {0.0f, 5.0f}) {
        const uint32_t box = world.box(glm::vec3(x, 20.0f, 9.0f));
        world[box].canSleep        = false;
        world[box].angularVelocity = glm::vec3(1.0f, 2.0f, 3.0f);
        for (uint32_t id = 0; id < 24; ++id) {
            const float at = static_cast<float>(id);
            Joint pin;
            pin.id            = id;
            pin.bodyA         = box;
            pin.anchor        = 0.4f * glm::vec3(std::cos(at * 0.7f), std::sin(at * 1.3f), std::cos(at * 2.1f));
            pin.fixedPosition = world[box].position + pin.anchor;
            world.joints.push_back(pin);
        }
    }
}

size_t run(World& world, int count, Workers& workers) {
    size_t most = 0;
    for (int i = 0; i < count; ++i) {
        for (Body& body : world.bodies) {
            if (body.motion == Motion::Kinematic) body.position += body.linearVelocity * world.params.dt;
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
    for (size_t i = world.joints.size(); i > 1; --i) std::swap(world.joints[i - 1], world.joints[random() % i]);
}

#if defined(__GNUC__) && (defined(__x86_64__) || defined(__i386__))
__attribute__((target("fma")))
#endif
float multiplyAdd(float a, float b, float c) {
    // Compiled for a target that can fuse the two operations, as plain x86 has no instruction that does.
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

TEST("a busy world ends at the same recorded bits in every build") {
    // A recorded result. A change that moves where a step lands records it again and says so in its commit (CONTRIBUTING.md).
    constexpr uint64_t LANDS = 0x9b82b883d25220f4;
    World world;
    busyWorld(world);
    run(world, 300, world.serial);
    CHECK(fingerprint(world.bodies, world.joints) == LANDS);
}

TEST("the order in which bodies and joints are handed in does not change the result by a bit") {
    World inOrder;
    World shuffled;
    for (World* world : {&inOrder, &shuffled}) {
        busyWorld(*world);
        pinnedBoxes(*world);
    }
    reorder(shuffled, 7);
    run(inOrder, 200, inOrder.serial);
    run(shuffled, 200, shuffled.serial);
    CHECK(fingerprint(inOrder.bodies, {}) == fingerprint(shuffled.bodies, {}));
    // The same must hold when the order changes again halfway through.
    reorder(shuffled, 11);
    run(inOrder, 100, inOrder.serial);
    run(shuffled, 100, shuffled.serial);
    CHECK(fingerprint(inOrder.bodies, {}) == fingerprint(shuffled.bodies, {}));
}

TEST("a fast body lands on two others at the same bits in whatever order the two are handed in") {
    const auto checkSwapped = [](World& world) {
        World swapped;
        swapped.bodies = world.bodies;
        swapped.parts  = world.parts;
        swapped.params = world.params;
        std::swap(swapped.bodies[0], swapped.bodies[1]);
        world.step(5);
        swapped.step(5);
        CHECK(fingerprint(world.bodies) == fingerprint(swapped.bodies));
    };

    // A box, and a small tilted triangle behind it. A ball flies at both.
    World walled;
    walled.params.gravity = glm::vec3(0.0f);
    Body wall;
    wall.motion   = Motion::Static;
    wall.position = glm::vec3(0.35f, 0.0f, 0.0f);
    walled.add(wall, {boxPart(glm::vec3(0.05f, 1.0f, 1.0f))});
    walled.meshes.emplace_back(std::vector<glm::vec3>{{0.48f, -0.0035f, -0.02f}, {0.52f, 0.0035f, -0.02f}, {0.5f, 0.0f, 0.02f}});
    Body behind;
    behind.motion = Motion::Static;
    Part triangle;
    triangle.shape = Shape::Triangles;
    triangle.mesh  = &walled.meshes.back();
    walled.add(behind, {triangle});
    const uint32_t ball = walled.capsule(glm::vec3(0.0f), 0.05f, 0.0f);
    walled[ball].linearVelocity = glm::vec3(60.0f, 0.0f, 0.0f);
    checkSwapped(walled);

    // Two tiles begin at the same place along the axis that the step sorts them by, so only their ids set them apart.
    std::mt19937 random(1);
    const auto between = [&](float low, float high) { return low + (high - low) * static_cast<float>(random() % 10001) * 1e-4f; };
    for (int thrown = 0; thrown < 300; ++thrown) {
        World world;
        for (const float side : {-5.0f, 5.0f}) {
            Body tile;
            tile.motion   = Motion::Static;
            tile.position = glm::vec3(0.0f, -0.5f, side);
            world.add(tile, {boxPart(glm::vec3(10.0f, 0.5f, 5.0f))});
        }
        const float size = between(0.03f, 0.1f);
        const Part shapes[] = {capsulePart(size, 0.0f), boxPart(size * glm::vec3(1.0f, 0.6f, 0.8f)), capsulePart(0.4f * size, 2.0f * size)};
        const float speed = between(15.0f, 80.0f);
        Body body;
        body.linearVelocity  = speed * glm::normalize(glm::vec3{between(-0.5f, 0.5f), -1.0f, between(-0.5f, 0.5f)});
        body.angularVelocity = glm::vec3{between(-20.0f, 20.0f), between(-20.0f, 20.0f), between(-20.0f, 20.0f)};
        body.rotation        = glm::normalize(glm::quat{between(0.1f, 1.0f), between(-1.0f, 1.0f), between(-1.0f, 1.0f), between(-1.0f, 1.0f)});
        // It reaches the seam within the first step.
        body.position = -body.linearVelocity * (between(0.2f, 0.9f) * world.params.dt);
        world.add(body, {shapes[thrown % 3]});
        checkSwapped(world);
    }
}

TEST("a step on several threads gives the same result as on one, to the bit") {
    World           serial;
    World           threaded;
    ShuffledWorkers shuffled(3);
    for (World* world : {&serial, &threaded}) busyWorld(*world);
    const uint32_t lift = sharedLift(serial);
    sharedLift(threaded);
    run(serial, 200, serial.serial);
    const size_t most = run(threaded, 200, shuffled);
    // More pairs than two chunks of the narrowphase hold, so that several threads have work.
    CHECK(most > 2 * NARROWPHASE_CHUNK_PAIRS);
    CHECK(std::count_if(serial.stepper.touching().begin(), serial.stepper.touching().end(), [&](const Touch& touch) { return touch.a == lift || touch.b == lift; }) == 2);
    CHECK(fingerprint(serial.bodies, serial.joints) == fingerprint(threaded.bodies, threaded.joints));
    // And so does what the step hands out.
    const std::vector<ContactManifold>& one  = serial.stepper.manifolds();
    const std::vector<ContactManifold>& many = threaded.stepper.manifolds();
    REQUIRE(one.size() == many.size());
    CHECK(std::memcmp(one.data(), many.data(), one.size() * sizeof(ContactManifold)) == 0);
    REQUIRE(serial.stepper.touching().size() == threaded.stepper.touching().size());
    CHECK(std::memcmp(serial.stepper.touching().data(), threaded.stepper.touching().data(), serial.stepper.touching().size() * sizeof(Touch)) == 0);
}

TEST("the compiler does not fuse a multiply and an add in a program that links the library") {
#if defined(__GNUC__) && !defined(__clang__) && !defined(__OPTIMIZE__)
    skip("GCC fuses nothing unoptimized");
#endif
#if defined(__GNUC__) && (defined(__x86_64__) || defined(__i386__))
    if (!__builtin_cpu_supports("fma")) skip("this processor has no fused multiply-add");
#endif
    // Without fusing, a * b is rounded to 1 + 2^-11 before c is added, and the sum is 0. Fused, the 2^-24 that the rounding dropped remains.
    volatile float a = 1.0f + 0x1p-12f;
    volatile float b = 1.0f + 0x1p-12f;
    volatile float c = -(1.0f + 0x1p-11f);
    CHECK(multiplyAdd(a, b, c) == 0.0f);
}

TEST("once its buffers have grown, a step allocates nothing, from whichever thread it is called") {
    World world;
    restingWorld(world);
    const uint32_t sleeper = world.box(glm::vec3(4.0f, 0.5f, 0.0f));
    world.meshFloor(5.0f, 4.0f, 2);
    const uint32_t onMesh      = world.box(glm::vec3(0.5f, 5.5f, 0.3f));
    const uint32_t awakeOnMesh = world.box(glm::vec3(-0.8f, 5.5f, -0.6f), glm::vec3(0.3f));
    world[awakeOnMesh].canSleep = false;
    // It spins so fast that the fast-body hold goes over the mesh's triangles in every step.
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
    // Struck down onto the floor as the counted steps begin, so that working out a bounce is among what is counted.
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
    // A caller may step from any thread, as from one of its own jobs.
    uint64_t onThread = ~0ull;
    std::thread([&] {
        const uint64_t start = allocations();
        world.step(2);
        onThread = allocations() - start;
    }).join();
    CHECK(onThread == 0u);
}

TEST("a step changes no body that it does not move itself") {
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
    // A velocity the step did not decide stays as the caller gave it.
    CHECK(world[driven].linearVelocity == before[driven].linearVelocity);
    CHECK(world[driven].angularVelocity == before[driven].angularVelocity);
    CHECK(world[remote].linearVelocity == before[remote].linearVelocity);
    CHECK(world[asleep].sleeping);
}

TEST("a step marks a body as held when a contact or a joint holds it, and not otherwise") {
    World world;
    const uint32_t ground  = world.floor();
    const uint32_t resting = world.box(glm::vec3(0.0f, 0.5f, 0.0f));
    const uint32_t flying  = world.box(glm::vec3(-20.0f, 50.0f, 0.0f));
    const uint32_t sensed  = world.box(glm::vec3(10.0f, 20.0f, 0.0f));
    const uint32_t ghost   = world.box(glm::vec3(20.0f, 0.5f, 0.0f));
    const uint32_t hung    = world.box(glm::vec3(30.0f, 20.0f, 0.0f));
    const uint32_t lower   = world.box(glm::vec3(40.0f, 20.0f, 0.0f));
    const uint32_t upper   = world.box(glm::vec3(40.0f, 22.0f, 0.0f));
    world[ghost].collides = false;
    Body sensor;
    sensor.motion   = Motion::Static;
    sensor.trigger  = true;
    sensor.position = glm::vec3(10.0f, 20.0f, 0.0f);
    const uint32_t trigger = world.add(sensor, {boxPart(glm::vec3(2.0f))});
    Joint pin;
    pin.bodyA         = hung;
    pin.anchor        = glm::vec3(0.0f, 0.5f, 0.0f);
    pin.fixedPosition = glm::vec3(30.0f, 20.5f, 0.0f);
    Joint link;
    link.bodyA           = lower;
    link.bodyB           = upper;
    link.anchor          = glm::vec3(0.0f, 1.0f, 0.0f);
    link.connectedAnchor = glm::vec3(0.0f, -1.0f, 0.0f);
    world.joints = {pin, link};
    world.step(3);

    CHECK(touches(world, sensed, trigger));
    for (const uint32_t index : {ground, resting, hung, lower, upper}) CHECK(world[index].held);
    for (const uint32_t index : {flying, sensed, ghost, trigger}) CHECK(!world[index].held);

    // A sleeping body is still held by what it lies on.
    for (int i = 0; i < 600 && !world[resting].sleeping; ++i) world.step();
    world.step();
    CHECK(world[resting].sleeping);
    CHECK(world[resting].held);
}

TEST("after forget(), or a step without bodies, a step is the one that a new Stepper would take") {
    // Bodies at rest, and a chain that hangs from a fixed point with a heavy end, whose joints start each step from the impulses of the last one.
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
    for (const bool emptied : {false, true}) {
        std::printf("  after %s\n", emptied ? "a step without bodies" : "forget()");
        World forgot;
        build(forgot);
        World kept;
        build(kept);
        World fresh;
        fresh.bodies = forgot.bodies;
        fresh.parts  = forgot.parts;
        fresh.joints = forgot.joints;

        REQUIRE(!forgot.stepper.manifolds().empty());
        REQUIRE(!forgot.stepper.touching().empty());
        World none;
        if (emptied) forgot.stepper.step(none.bodies, none.parts, none.joints, none.params, none.serial);
        else forgot.stepper.forget();
        CHECK(forgot.stepper.manifolds().empty());
        CHECK(forgot.stepper.touching().empty());
        forgot.step();
        kept.step();
        fresh.step();
        CHECK(fingerprint(forgot.bodies) == fingerprint(fresh.bodies));
        // With what the last step left, the same step ends elsewhere, so what is forgotten does matter.
        CHECK(fingerprint(kept.bodies) != fingerprint(fresh.bodies));
    }
}

TEST("a light body that takes over the id of a heavy one is not thrown by its old contacts") {
    World world;
    world.floor();
    const uint32_t heavy = world.box(glm::vec3(0.0f, 0.5f, 0.0f), glm::vec3(0.5f), 200.0f);
    world[heavy].canSleep = false;
    world.step(60);

    // The heavy body is gone, and a light one takes its place under the same id.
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

TEST("a step or a coast asserts on a body, a joint or a number that breaks its rules") {
    if (!Vkm::Log::ASSERTS) skip("the library's asserts are off in this build (VKM_LOG_ASSERTS)");

    // One case at each place that asserts. What unfit refuses is checked below, without asserts.
    const auto ended = [](auto&& act) {
        return inChild([&] {
            World world;
            world.floor();
            world.box(glm::vec3(0.0f, 0.5f, 0.0f));
            world.box(glm::vec3(2.0f, 0.5f, 0.0f));
            act(world);
        });
    };
    const auto stepped = [&](auto&& spoil) {
        return ended([&](World& world) {
            spoil(world);
            world.step();
        });
    };
    const auto coast = [&](float steps, auto&& spoil) {
        return ended([&](World& world) {
            spoil(world);
            coasted(world[1], world.parts, world.params, steps);
        });
    };
    const auto fit = [](World&) {};
    CHECK(stepped(fit) == Ended::Returned);
    CHECK(stepped([](World& world) { world[1].position.y = std::nanf(""); }) == Ended::Stopped);
    CHECK(stepped([](World& world) { world[2].id = world[1].id; }) == Ended::Stopped);
    CHECK(stepped([](World& world) {
              Joint joint;
              joint.bodyA = 1;
              joint.bodyB = 1;
              world.joints.push_back(joint);
          })
          == Ended::Stopped);
    CHECK(stepped([](World& world) {
              Joint joint;
              joint.bodyA = 1;
              joint.bodyB = 2;
              world.joints.push_back(joint);
              joint.id = 1;
              world.joints.push_back(joint);
          })
          == Ended::Returned);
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
    CHECK(stepped([](World& world) { world.params.dt = 0.0f; }) == Ended::Stopped);

    CHECK(coast(0.0f, fit) == Ended::Returned);
    CHECK(coast(15.5f, fit) == Ended::Returned);
    CHECK(coast(-1e-6f, fit) == Ended::Stopped);
    CHECK(coast(0x1p23f, fit) == Ended::Stopped);
    CHECK(coast(INFINITY, fit) == Ended::Stopped);
    CHECK(coast(std::nanf(""), fit) == Ended::Stopped);
    CHECK(coast(0.5f, [](World& world) { world.params.dt = 0.0f; }) == Ended::Stopped);
    CHECK(coast(0.5f, [](World& world) { world[1].mass = 0.0f; }) == Ended::Stopped);
}

TEST("with asserts off, a step lets go of a joint whose mass is lost to rounding and logs why") {
    if (Vkm::Log::ASSERTS) skip("the library's asserts are on in this build (VKM_LOG_ASSERTS)");

    // Each world must step just as the same world does without the joint or hold that is let go, and the log must say why exactly once.
    const auto letGo = [](const char* why, World& world, World& free) {
        const int whys = countInLog(why);
        world.step();
        free.step();
        return countInLog(why) == whys + 1 && fingerprint(world.bodies) == fingerprint(free.bodies);
    };

    // 100 m off a cube of 1 cm. Along the arm the joint's mass is smaller than the rounding of the rest.
    World pinned;
    World falling;
    for (World* world : {&pinned, &falling}) world->box(glm::vec3(0.0f), glm::vec3(0.01f));
    Joint pin;
    pin.anchor        = glm::vec3(100.0f, 0.0f, 0.0f);
    pin.fixedPosition = pin.anchor;
    pinned.joints.push_back(pin);
    CHECK(unfit(pin, pinned.bodies, pinned.parts) != Unfit::None);
    CHECK(letGo("a joint's mass lost to rounding", pinned, falling));

    // A rod 10,000 times as long as it is thick turns so easily about its length that a float loses the rest of the mass.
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

    // Fastened 1e12 m off a light cube of 1 cm, where its mass along the rod is too large for a float.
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

TEST("unfit gives the reason why a step cannot take a body, a joint or its parameters") {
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
    // A value that is none of the enum's, on a body of any motion.
    parts[box].shape = static_cast<Shape>(7);
    CHECK(unfit(world[box], parts, world.params) == Unfit::NoShape);
    Body fixedBody = world[box];
    fixedBody.motion = Motion::Static;
    CHECK(unfit(fixedBody, parts, world.params) == Unfit::NoShape);

    // Each number must also lie in its range, and not only be finite.
    const auto refused = [&](auto&& spoil) {
        Body body = world[box];
        spoil(body);
        return unfit(body, world.parts, world.params);
    };
    CHECK(refused([](Body& body) { body.id = NO_BODY; }) == Unfit::NoId);
    CHECK(refused([](Body& body) { body.partCount = 2; }) == Unfit::PartsPastEnd);
    CHECK(refused([](Body& body) { body.rotation *= 1.01f; }) == Unfit::RotationNotUnit);
    CHECK(refused([](Body& body) { body.rotation *= 1.0006f; }) == Unfit::RotationNotUnit);
    CHECK(refused([](Body& body) { body.rotation *= 1.0004f; }) == Unfit::None);
    CHECK(refused([](Body& body) { body.mass = 0.0f; }) == Unfit::MassRange);
    CHECK(refused([](Body& body) { body.mass = MIN_MASS * 0.5f; }) == Unfit::MassRange);
    CHECK(refused([](Body& body) { body.mass = MAX_MASS * 2.0f; }) == Unfit::MassRange);
    CHECK(refused([](Body& body) { body.mass = MIN_MASS; }) == Unfit::None);
    CHECK(refused([](Body& body) { body.mass = MAX_MASS; }) == Unfit::None);
    CHECK(refused([](Body& body) { body.linearDamping = -60.0f; }) == Unfit::DampingBelowZero);
    CHECK(refused([](Body& body) { body.angularDamping = -0.1f; }) == Unfit::DampingBelowZero);
    CHECK(refused([](Body& body) { body.restitution = -0.1f; }) == Unfit::RestitutionRange);
    CHECK(refused([](Body& body) { body.restitution = 1.5f; }) == Unfit::RestitutionRange);
    CHECK(refused([](Body& body) { body.friction = -0.5f; }) == Unfit::FrictionBelowZero);
    // A surface may run at MAX_SPEED, on a static body too, and no faster.
    CHECK(refused([](Body& body) { body.surfaceVelocity = glm::vec3(0.0f, 0.0f, MAX_SPEED); }) == Unfit::None);
    CHECK(refused([](Body& body) { body.surfaceVelocity = glm::vec3(0.0f, 0.0f, MAX_SPEED * 1.001f); }) == Unfit::SurfaceTooFast);
    CHECK(refused([](Body& body) {
              body.motion          = Motion::Static;
              body.surfaceVelocity = glm::vec3(MAX_SPEED * 1.001f, 0.0f, 0.0f);
          })
          == Unfit::SurfaceTooFast);
    CHECK(refused([](Body& body) { body.surfaceVelocity.y = std::nanf(""); }) == Unfit::NotFinite);
    // The origin of a body and every point of its parts must lie in the world along each axis, however the body is turned.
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
    // No point of a body may move faster than MAX_SPEED: not its origin, which is all of a body without parts, not the corner of a box that spins about X, and not the rim of a ball that moves and spins.
    const float corner = glm::length(glm::vec2(0.5f));
    CHECK(refused([](Body& body) { body.linearVelocity = glm::vec3(0.0f, 0.0f, MAX_SPEED); }) == Unfit::None);
    CHECK(refused([](Body& body) { body.linearVelocity = glm::vec3(0.0f, 0.0f, MAX_SPEED * 1.001f); }) == Unfit::TooFast);
    CHECK(refused([&](Body& body) {
              body.firstPart      = static_cast<uint32_t>(world.parts.size());
              body.partCount      = 0;
              body.linearVelocity = glm::vec3(0.0f, 0.0f, MAX_SPEED * 1.001f);
          })
          == Unfit::TooFast);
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
    CHECK(refused([&](Body& body) {
              body.motion            = Motion::Kinematic;
              body.angularVelocity.x = MAX_SPEED / corner * 1.001f;
              body.freezeRotation    = true;
          }) == Unfit::None);
    CHECK(refused([](Body& body) {
              body.motion         = Motion::Static;
              body.linearVelocity = glm::vec3(MAX_SPEED * 2.0f);
          }) == Unfit::None);
    // Gravity times gravityScale, up or down, is at most 30 m/s^2. For bodies that are not Dynamic the pull is not read.
    world.params.gravity = glm::vec3(0.0f, -30.0f, 0.0f);
    CHECK(refused([](Body& body) { body.gravityScale = 1.0f; }) == Unfit::None);
    CHECK(refused([](Body& body) { body.gravityScale = 1.001f; }) == Unfit::PulledTooHard);
    CHECK(refused([](Body& body) { body.gravityScale = -1.001f; }) == Unfit::PulledTooHard);
    CHECK(refused([](Body& body) {
              body.motion       = Motion::Kinematic;
              body.gravityScale = 1e30f;
          }) == Unfit::None);
    // Its acceleration adds to that pull, whichever way.
    CHECK(refused([](Body& body) { body.acceleration = glm::vec3(0.0f, 2.0f * MAX_ACCELERATION, 0.0f); }) == Unfit::None);
    CHECK(refused([](Body& body) { body.acceleration = glm::vec3(0.0f, -0.001f * MAX_ACCELERATION, 0.0f); }) == Unfit::PulledTooHard);
    CHECK(refused([](Body& body) { body.acceleration = glm::vec3(0.1f * MAX_ACCELERATION, 0.0f, 0.0f); }) == Unfit::PulledTooHard);
    world.params.gravity = glm::vec3(0.0f, -9.81f, 0.0f);
    CHECK(refused([](Body& body) { body.motion = Motion::Count; }) == Unfit::NoMotion);
    CHECK(refused([](Body& body) { body.motion = static_cast<Motion>(9); }) == Unfit::NoMotion);
    CHECK(refused([](Body& body) { body.sleepTimer = std::nanf(""); }) == Unfit::NotFinite);
    CHECK(refused([](Body& body) { body.position.y = std::nanf(""); }) == Unfit::NotFinite);
    CHECK(refused([](Body& body) { body.rotation.w = std::nanf(""); }) == Unfit::NotFinite);
    CHECK(refused([](Body& body) { body.linearVelocity.x = INFINITY; }) == Unfit::NotFinite);
    CHECK(refused([](Body& body) { body.mass = INFINITY; }) == Unfit::NotFinite);
    CHECK(refused([](Body& body) { body.linearDamping = std::nanf(""); }) == Unfit::NotFinite);
    CHECK(refused([](Body& body) { body.gravityScale = std::nanf(""); }) == Unfit::NotFinite);
    CHECK(refused([](Body& body) { body.acceleration.z = std::nanf(""); }) == Unfit::NotFinite);
    CHECK(refused([](Body& body) { body.friction = std::nanf(""); }) == Unfit::NotFinite);
    // A Static body's mass and velocities are never read.
    CHECK(refused([](Body& body) {
              body.motion            = Motion::Static;
              body.mass              = 0.0f;
              body.linearVelocity.x  = std::nanf("");
              body.angularVelocity.y = INFINITY;
          }) == Unfit::None);
    // Nor is the spin of a body with freezeRotation.
    CHECK(refused([](Body& body) {
              body.angularVelocity.y = std::nanf("");
              body.freezeRotation    = true;
          }) == Unfit::None);
    // A body may have no parts, even when its empty run starts at the end of the step's parts.
    const uint32_t end = static_cast<uint32_t>(world.parts.size());
    CHECK(refused([&](Body& body) {
              body.firstPart = end;
              body.partCount = 0;
          }) == Unfit::None);
    // A body may have two meshes, as it may have two boxes.
    {
        std::vector<Part> meshes(2);
        for (Part& part : meshes) {
            part.shape = Shape::Triangles;
            part.mesh  = &mesh;
        }
        Body ground      = world[0];
        ground.firstPart = 0;
        ground.partCount = 2;
        CHECK(unfit(ground, meshes, world.params) == Unfit::None);
    }

    // Every number of a part must be finite, whether its shape reads it or not.
    const auto partRefused = [&](auto&& spoil) {
        std::vector<Part> own = world.parts;
        spoil(own[box]);
        return unfit(world[box], own, world.params);
    };
    CHECK(partRefused([](Part& part) { part.center.y = std::nanf(""); }) == Unfit::NotFinite);
    CHECK(partRefused([](Part& part) { part.radius = std::nanf(""); }) == Unfit::NotFinite);
    CHECK(partRefused([](Part& part) { part.halfHeight = INFINITY; }) == Unfit::NotFinite);
    CHECK(partRefused([](Part& part) { part.halfExtents.x = std::nanf(""); }) == Unfit::NotFinite);
    // A Dynamic body may not be longer or flatter than MAX_INERTIA_SPREAD allows: for a rod that is about 447 times its thickness. One of any other motion, or with freezeRotation, may have any shape.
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
        // The rod is turned to lie along Z. It may spin about its length as fast as its corners allow, but it may not tumble that fast.
        moved.rotation        = glm::angleAxis(glm::two_pi<float>() / 3.0f, glm::normalize(glm::vec3(1.0f)));
        moved.angularVelocity = glm::vec3(0.0f, 0.0f, 0.7f * MAX_SPEED / MIN_SIZE);
        CHECK(unfit(moved, rod, world.params) == Unfit::None);
        moved.angularVelocity = glm::vec3(0.0f, 0.7f * MAX_SPEED / MIN_SIZE, 0.0f);
        CHECK(unfit(moved, rod, world.params) == Unfit::TooFast);
    }

    // dt above zero and at most MAX_DT, at least MIN_SUB_STEPS sub-steps and one bounce pass and no upper limit on either, and a gravity whose length is finite.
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
    CHECK(paramsRefused([](StepParams& p) { p.dt = INFINITY; }) == Unfit::DtRange);
    CHECK(paramsRefused([](StepParams& p) { p.subSteps = MIN_SUB_STEPS; }) == Unfit::None);
    CHECK(paramsRefused([](StepParams& p) { p.subSteps = MIN_SUB_STEPS - 1; }) == Unfit::TooFewSubSteps);
    CHECK(paramsRefused([](StepParams& p) { p.subSteps = 0; }) == Unfit::TooFewSubSteps);
    CHECK(paramsRefused([](StepParams& p) { p.subSteps = 1 << 20; }) == Unfit::None);
    CHECK(paramsRefused([](StepParams& p) { p.bouncePasses = 1; }) == Unfit::None);
    CHECK(paramsRefused([](StepParams& p) { p.bouncePasses = 0; }) == Unfit::TooFewBouncePasses);
    CHECK(paramsRefused([](StepParams& p) { p.bouncePasses = 1 << 20; }) == Unfit::None);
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
    joint.holdHertz  = 0.0f;
    CHECK(unfit(joint, world.bodies, world.parts) == Unfit::HoldHertzRange);
    joint.holdHertz = 8.0f;

    // On a Dynamic body, whether it is A or B, an anchor may be only as far off as MAX_ANCHOR_SPREAD allows: 183 half-sizes from a cube's center. On the static floor or in the fixed frame it may be anywhere in the world.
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

    // Each anchor and the fixed frame itself must lie in the world. A length may be no longer than the diagonal of the world.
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

    // A Distance joint must be fastened within the bound of its Dynamic body, A or B, to within CONTACT_TOLERANCE.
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
    // A kinematic or static body is moved by its caller and never turned by the rod.
    for (const Motion motion : {Motion::Kinematic, Motion::Static}) {
        std::vector<Body> carried = world.bodies;
        carried[box].motion = motion;
        CHECK(unfit(joint, carried, world.parts) == Unfit::None);
    }
    joint.connectedAnchor = glm::vec3(0.0f);

    // Every number of a joint must be finite, whether its type reads it or not, and must lie in its range.
    const auto jointRefused = [&](auto&& spoil) {
        Joint made;
        made.bodyA = box;
        spoil(made);
        return unfit(made, world.bodies, world.parts);
    };
    CHECK(jointRefused([](Joint& held) { held.bodyA = 3; }) == Unfit::NoSuchBody);
    CHECK(jointRefused([](Joint& held) { held.anchor.x = std::nanf(""); }) == Unfit::NotFinite);
    CHECK(jointRefused([](Joint& held) { held.heldRotation.x = std::nanf(""); }) == Unfit::NotFinite);
    CHECK(jointRefused([](Joint& held) { held.holdTorque = std::nanf(""); }) == Unfit::NotFinite);
    CHECK(jointRefused([](Joint& held) { held.holdHertz = INFINITY; }) == Unfit::NotFinite);
    CHECK(jointRefused([](Joint& held) { held.resolvedDistance = INFINITY; }) == Unfit::NotFinite);
    CHECK(jointRefused([](Joint& held) { held.heldRotation *= 2.0f; }) == Unfit::RotationNotUnit);
    CHECK(jointRefused([](Joint& held) { held.stiffness = -0.5f; }) == Unfit::StiffnessRange);
    CHECK(jointRefused([](Joint& held) { held.type = JointType::Count; }) == Unfit::NoJointType);
    CHECK(jointRefused([](Joint& held) { held.type = static_cast<JointType>(9); }) == Unfit::NoJointType);
}
