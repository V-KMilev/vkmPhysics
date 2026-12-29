// What comes to rest, what wakes it, and what a repeated step must leave as it was.

#include <algorithm>
#include <cmath>
#include <cstdio>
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
        post.position = glm::vec3(side, 0.5f, 0.0f);
        world.add(post, {boxPart(glm::vec3(0.2f, 0.5f, 0.3f))});
    }
    world.floor();
}

} // namespace

TEST("a body falls asleep once every point of it has been at rest for SLEEP_DELAY") {
    World world;
    world.floor();
    const uint32_t box    = restingBox(world);
    const uint32_t pushed = restingBox(world, glm::vec3(5.0f, 0.4999f, 0.0f));
    // It has no parts, so its center is all that moves as it swings on a rod.
    Body bob;
    bob.position = glm::vec3(-5.0f, 2.0f, 0.0f);
    const uint32_t swinging = world.add(bob, {});
    Joint rod;
    rod.type          = JointType::Distance;
    rod.bodyA         = swinging;
    rod.fixedPosition = glm::vec3(-6.0f, 2.0f, 0.0f);
    world.joints.push_back(rod);

    const int early = restSteps(world) - 5;
    world.step(early);
    REQUIRE(!world[pushed].sleeping);
    world[pushed].linearVelocity = glm::vec3(0.5f, 0.0f, 0.0f);
    // SLEEP_DELAY of rest, plus a few steps at most for settling.
    const int slept = early + stepsToSleep(world, box, 120);
    CHECK(slept >= restSteps(world));
    CHECK(slept <= restSteps(world) + 3);
    // A push starts the delay again.
    CHECK(slept - early + stepsToSleep(world, pushed, 120) >= restSteps(world));
    CHECK(stepsToSleep(world, swinging, 4 * restSteps(world)) == -1);

    // Each turns slowly on a floor without friction, about its own center and not about its origin.
    struct Row {
        const char* name;
        Part        part;
        glm::vec3   spin;
        bool        sleeps;
    };
    const glm::vec3 slowly(0.0f, 0.04f, 0.0f);
    const glm::vec3 rolling(0.5f, 0.0f, 0.0f);
    const Row rows[] = {
        {"a plank, whose ends move faster than rest allows",         boxPart(glm::vec3(2.0f, 0.1f, 0.1f)), slowly, false},
        {"a box, whose corners do not",                              boxPart(glm::vec3(0.2f, 0.1f, 0.2f)), slowly, true},
        {"a box 3 m off its origin, which moves at 0.12 m/s",        boxPart(glm::vec3(0.2f, 0.1f, 0.2f), glm::vec3(3.0f, 0.0f, 0.0f)), slowly, true},
        {"a rod that rolls, its surface at 2.5 cm/s",                capsulePart(0.05f, 0.95f), rolling, true},
        {"a rolling rod 3 m off its origin, which moves at 1.5 m/s", capsulePart(0.05f, 0.95f, glm::vec3(0.0f, 0.0f, 3.0f)), rolling, true}
    };
    for (const Row& row : rows) {
        std::printf("  %s\n", row.name);
        const bool capsule = row.part.shape == Shape::Capsule;
        World turning;
        Body body;
        // A capsule runs along its own y, which the turn lays along x.
        if (capsule) body.rotation = glm::angleAxis(glm::half_pi<float>(), glm::vec3(0.0f, 0.0f, 1.0f));
        const glm::vec3 off = body.rotation * row.part.center;
        body.position        = glm::vec3(0.0f, (capsule ? row.part.radius : row.part.halfExtents.y) - 1e-4f, 0.0f) - off;
        body.linearVelocity  = glm::cross(row.spin, -off);
        body.angularVelocity = row.spin;
        body.angularDamping  = 0.0f;
        body.friction        = 0.0f;
        const uint32_t index = turning.add(body, {row.part});
        turning[turning.floor()].friction = 0.0f;
        CHECK((stepsToSleep(turning, index, 240) > 0) == row.sleeps);
    }
}

TEST("bodies that touch or share a joint sleep and wake together, and only when something outside holds them") {
    World world;
    world.floor();
    std::vector<uint32_t> stack;
    for (int i = 0; i < 3; ++i) stack.push_back(restingBox(world, glm::vec3(0.0f, 0.4999f + i * 0.9999f, 0.0f)));
    // The second falls a few centimeters, so by itself it would come to rest later than the first.
    const std::vector<uint32_t> jointed = {
        restingBox(world, glm::vec3(5.0f, 0.4999f, 0.0f)),
        restingBox(world, glm::vec3(7.0f, 0.53f, 0.0f))
    };
    Joint rod;
    rod.type  = JointType::Distance;
    rod.bodyA = jointed[0];
    rod.bodyB = jointed[1];
    world.joints.push_back(rod);
    const std::vector<uint32_t> kept = {
        restingBox(world, glm::vec3(10.0f, 0.4999f, 0.0f)),
        restingBox(world, glm::vec3(10.0f, 1.4998f, 0.0f))
    };
    world[kept[1]].canSleep = false;

    const auto asleep = [&](const std::vector<uint32_t>& group) {
        size_t count = 0;
        for (const uint32_t body : group) count += world[body].sleeping ? 1u : 0u;
        return count;
    };
    bool together = true;
    for (int i = 0; i < 240; ++i) {
        world.step();
        for (const auto& group : {stack, jointed}) together = together && (asleep(group) == 0 || asleep(group) == group.size());
    }
    CHECK(together);
    CHECK(asleep(stack) == stack.size());
    CHECK(asleep(jointed) == jointed.size());
    // The one that may not sleep keeps the other awake.
    CHECK(asleep(kept) == 0);

    world[jointed[0]].linearVelocity = glm::vec3(0.5f, 0.0f, 0.0f);
    world.step();
    CHECK(asleep(jointed) == 0);

    // Woken by its caller and no longer allowed to sleep. The rest that it had counted before means nothing.
    world[stack[2]].sleeping = false;
    world[stack[2]].canSleep = false;
    world.step(240);
    CHECK(asleep(stack) == 0);

    // Two boxes rest against each other in the air. Nothing outside holds them, so they never sleep.
    World floating;
    floating.params.gravity = glm::vec3(0.0f);
    const uint32_t a = floating.box(glm::vec3(0.0f));
    const uint32_t b = floating.box(glm::vec3(0.999f, 0.0f, 0.0f));
    floating.step(180);
    CHECK(!floating[a].sleeping);
    CHECK(!floating[b].sleeping);
}

TEST("a sleeping body is woken by a moving body that touches it, and not by one that stands still or by a trigger") {
    World world;
    world.floor();
    const uint32_t hit     = restingBox(world, glm::vec3(0.0f, 0.4999f, 0.0f));
    const uint32_t pushed  = restingBox(world, glm::vec3(5.0f, 0.4999f, 0.0f));
    const uint32_t idle    = restingBox(world, glm::vec3(10.0f, 0.4999f, 0.0f));
    const uint32_t sensed  = restingBox(world, glm::vec3(15.0f, 0.4999f, 0.0f));
    const uint32_t boxes[] = {hit, pushed, idle, sensed};
    for (const uint32_t box : boxes) world[box].sleeping = true;

    const uint32_t ball = world.capsule(glm::vec3(-3.0f, 0.3f, 0.0f), 0.3f, 0.0f);
    world[ball].linearVelocity = glm::vec3(6.0f, 0.0f, 0.0f);

    Body paddle;
    paddle.motion         = Motion::Kinematic;
    paddle.position       = glm::vec3(5.7f, 0.5f, 0.0f);
    paddle.linearVelocity = glm::vec3(-0.5f, 0.0f, 0.0f);
    world.add(paddle, {boxPart(glm::vec3(0.2f, 0.5f, 0.5f))});

    // A second paddle beside the idle box, which does not move.
    paddle.position       = glm::vec3(10.69f, 0.5f, 0.0f);
    paddle.linearVelocity = glm::vec3(0.0f);
    world.add(paddle, {boxPart(glm::vec3(0.2f, 0.5f, 0.5f))});

    // One trigger is carried through the top of its box, 5 cm deep, and one falls through it.
    Body sensor;
    sensor.trigger        = true;
    sensor.motion         = Motion::Kinematic;
    sensor.position       = glm::vec3(13.0f, 1.75f, 0.0f);
    sensor.linearVelocity = glm::vec3(3.0f, 0.0f, 0.0f);
    const uint32_t carried = world.add(sensor, {boxPart(glm::vec3(0.8f))});
    sensor.motion         = Motion::Dynamic;
    sensor.position       = glm::vec3(15.0f, 2.5f, 0.0f);
    sensor.linearVelocity = glm::vec3(0.0f);
    const uint32_t falling = world.add(sensor, {boxPart(glm::vec3(0.8f))});

    bool woke[4]        = {};
    bool carriedThrough = false;
    bool fellThrough    = false;
    for (int i = 0; i < 40; ++i) {
        for (Body& body : world.bodies) {
            if (body.motion == Motion::Kinematic) body.position += body.linearVelocity * world.params.dt;
        }
        world.step();
        for (int box = 0; box < 4; ++box) woke[box] = woke[box] || !world[boxes[box]].sleeping;
        carriedThrough = carriedThrough || touches(world, sensed, carried);
        fellThrough    = fellThrough || touches(world, sensed, falling);
    }
    CHECK(woke[0]);
    CHECK(woke[1]);
    CHECK(!woke[2]);
    CHECK(!woke[3]);
    CHECK(carriedThrough);
    CHECK(fellThrough);
}

TEST("a sleeping body wakes when it is given a velocity or a spin, or when its support is gone") {
    World          world;
    world.floor();
    const uint32_t thrown = restingBox(world);
    const uint32_t other  = restingBox(world, glm::vec3(5.0f, 0.4999f, 0.0f));
    const uint32_t spun   = restingBox(world, glm::vec3(10.0f, 0.4999f, 0.0f));
    const uint32_t frozen = restingBox(world, glm::vec3(15.0f, 0.4999f, 0.0f));
    for (const uint32_t box : {thrown, other, spun, frozen}) world[box].sleeping = true;
    world[frozen].freezeRotation = true;
    world.step();
    for (const uint32_t box : {thrown, other, spun, frozen}) REQUIRE(world[box].sleeping);

    world[thrown].linearVelocity  = glm::vec3(0.0f, 4.0f, 0.0f);
    world[spun].angularVelocity   = glm::vec3(0.0f, 2.0f, 0.0f);
    world[frozen].angularVelocity = glm::vec3(0.0f, 2.0f, 0.0f);
    CHECK(!coasted(world[spun], world.parts, world.params, 1.0f).sleeping);
    CHECK(coasted(world[frozen], world.parts, world.params, 1.0f).sleeping);
    world.step();
    CHECK(!world[thrown].sleeping);
    CHECK(world[thrown].position.y > 0.5f);
    CHECK(!world[spun].sleeping);
    CHECK(world[spun].angularVelocity.y > 0.0f);
    // Only a velocity wakes a body that may not turn.
    CHECK(world[frozen].sleeping);
    CHECK(world[frozen].angularVelocity == glm::vec3(0.0f));
    world[frozen].linearVelocity = glm::vec3(0.0f, 4.0f, 0.0f);
    world.step();
    CHECK(!world[frozen].sleeping);

    // The floor is taken away.
    world.bodies.erase(world.bodies.begin());
    const uint32_t falling = other - 1;
    REQUIRE(world[falling].sleeping);
    world.step();
    CHECK(!world[falling].sleeping);
    CHECK(world[falling].linearVelocity.y < -0.1f);
}

TEST("a sleeping body wakes in the first step, not a replayed one, after what holds it goes, moves or changes") {
    struct Case {
        const char* name;
        Motion      posts;
        void (*change)(World& world);
        float       moves;        ///< How far the plank gets within half a second, at least, meters; 0 if it sleeps on
        float       lean = 0.0f;  ///< How far gravity leans along the plank, degrees
    };
    const auto taken  = [](World& world) { world.bodies.erase(world.bodies.begin() + POST); };
    const auto sensed = [](World& world) { world[POST].trigger = true; };
    const Case cases[] = {
        {"a post is taken away",         Motion::Static,  taken, 0.1f},
        {"a post becomes a trigger",     Motion::Static,  sensed, 0.1f},
        {"a post is lowered",            Motion::Static,  [](World& world) { world[POST].position.y -= 0.3f; }, 0.1f},
        // Only a few high bits of its height change, or only the sign of the body's height and of its box's alike.
        {"a post is raised by 0.5 m",    Motion::Static,  [](World& world) { world[POST].position.y += 0.5f; }, 0.1f},
        {"a post's height is negated",   Motion::Static,  [](World& world) { world[POST].position.y *= -1.0f; }, 0.1f},
        {"a post is moved aside",        Motion::Static,  [](World& world) { world[POST].position.x += 2.0f; }, 0.1f},
        {"a post is turned over",        Motion::Static,  [](World& world) { world[POST].rotation = glm::angleAxis(glm::half_pi<float>(), glm::vec3(0.0f, 0.0f, 1.0f)); }, 0.1f},
        {"a post no longer collides",    Motion::Static,  [](World& world) { world[POST].collides = false; }, 0.1f},
        {"a post collides with nothing", Motion::Static,  [](World& world) { world[POST].collidesWith = 0; }, 0.1f},
        {"a post is made shorter",       Motion::Static,  [](World& world) { world.parts[world[POST].firstPart].halfExtents.y -= 0.3f; }, 0.1f},
        {"a post's part is lowered",     Motion::Static,  [](World& world) { world.parts[world[POST].firstPart].center.y -= 0.3f; }, 0.1f},
        {"the posts lose their friction", Motion::Static, [](World& world) { world[POST - 1].friction = world[POST].friction = 0.0f; }, 0.1f, 15.0f},
        {"gravity turns over",           Motion::Static,  [](World& world) { world.params.gravity = -world.params.gravity; }, 0.1f},
        // It reaches 1 cm into the end of the plank and pushes it out.
        {"a block is set down against it", Motion::Static, [](World& world) {
            world.floor(1.6f, glm::vec3(0.5f));
            world.bodies.back().position.x = 1.99f;
        }, 0.005f},
        // To a Stepper that forgot its last step everything is new, and so nothing is.
        {"the last step is forgotten",   Motion::Static,  [](World& world) { world.stepper.forget(); }, 0.0f},
        {"a loose post is taken away",   Motion::Dynamic, taken, 0.1f},
        {"a loose post becomes a trigger", Motion::Dynamic, sensed, 0.1f},
        {"a loose post is put elsewhere awake", Motion::Dynamic, [](World& world) {
            world[POST].position.x += 5.0f;
            world[POST].sleeping = false;
        }, 0.1f},
        // Its sleeping, still set, says nothing of a static body.
        {"a loose post is made static elsewhere", Motion::Dynamic, [](World& world) {
            world[POST].position.x += 5.0f;
            world[POST].motion = Motion::Static;
        }, 0.1f},
        {"a loose post is made static 2 cm higher", Motion::Dynamic, [](World& world) {
            world[POST].position.y += 0.02f;
            world[POST].motion = Motion::Static;
        }, 0.005f},
        // As a caller that corrects one body does. It sleeps there, and so does the plank it lay under.
        {"a loose post is put elsewhere asleep", Motion::Dynamic, [](World& world) { world[POST].position.x += 5.0f; }, 0.0f}
    };
    // In the step after it fell asleep, some steps later, and after a replay met the change first.
    const std::pair<int, int> timings[] = {{0, 0}, {5, 0}, {5, 3}};
    for (const Case& now : cases) {
        for (const auto& [later, replays] : timings) {
            std::printf("  %s, %d steps later, %d replayed\n", now.name, later, replays);
            World world;
            world.params.gravity = glm::angleAxis(glm::radians(now.lean), glm::vec3(0.0f, 0.0f, 1.0f)) * world.params.gravity;
            plankOnPosts(world, now.posts);
            REQUIRE(stepsToSleep(world, PLANK, 240) > 0);
            world.step(later);
            REQUIRE(world[PLANK].sleeping);
            const glm::vec3 slept = world[PLANK].position;
            now.change(world);
            world.params.replaying = true;
            world.step(replays);
            CHECK(world[PLANK].sleeping);
            world.params.replaying = false;
            world.step();
            CHECK(world[PLANK].sleeping == (now.moves == 0.0f));
            world.step(30);
            if (now.moves > 0.0f) {
                CHECK(glm::length(world[PLANK].position - slept) > now.moves);
                continue;
            }
            for (const Body& body : world.bodies) CHECK((body.motion == Motion::Static || body.sleeping));
            CHECK(world[PLANK].position == slept);
        }
    }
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

TEST("a replayed step puts nothing to sleep, counts no time at rest and reports no touch") {
    World          world;
    world.floor();
    const uint32_t box = restingBox(world);
    world.params.replaying = true;
    world.step(120);
    CHECK(!world[box].sleeping);
    CHECK(world[box].sleepTimer == 0.0f);
    CHECK(world.stepper.touching().empty());
    CHECK(world.stepper.manifolds().size() == 1u);

    // The body comes in with a rest long past SLEEP_DELAY, as from a caller that restored an older step.
    world[box].sleepTimer = 10.0f;
    world.step();
    CHECK(!world[box].sleeping);
    world[box].sleepTimer = 0.0f;

    world.params.replaying = false;
    const int steps = stepsToSleep(world, box, 120);
    CHECK(steps >= restSteps(world));
    CHECK(steps <= restSteps(world) + 3);
    CHECK(world.stepper.touching().size() == 1u);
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
