// Joints: what each kind holds, how hard, from what it held last step, in an order of its own.

#include <algorithm>
#include <cmath>
#include <numeric>
#include <utility>
#include <vector>

#include "vkm_test/check.h"
#include "world.h"

using namespace Vkm::Physics;
using namespace Vkm::PhysicsTest;

namespace {

std::pair<glm::vec3, glm::vec3> anchors(const World& world, const Joint& joint) {
    const Body& a = world.bodies[joint.bodyA];
    const glm::vec3 wa = a.position + a.rotation * joint.anchor;
    if (joint.bodyB == NO_BODY) {
        return {wa, joint.fixedPosition + joint.fixedRotation * joint.connectedAnchor};
    }
    const Body& b = world.bodies[joint.bodyB];
    return {wa, b.position + b.rotation * joint.connectedAnchor};
}

float gap(const World& world, const Joint& joint) {
    const auto [a, b] = anchors(world, joint);
    return glm::length(b - a);
}

/// A limb a meter long out from a shoulder at (0, 5, 0), @p degrees up, held to the world there by @p torque.
uint32_t arm(World& world, float torque, float degrees) {
    Body limb;
    limb.rotation = glm::angleAxis(glm::radians(degrees), glm::vec3(0.0f, 0.0f, 1.0f));
    limb.position = limb.rotation * glm::vec3(0.5f, 0.0f, 0.0f) + glm::vec3(0.0f, 5.0f, 0.0f);
    limb.mass     = 2.0f;
    const uint32_t index = world.add(limb, {boxPart(glm::vec3(0.5f, 0.05f, 0.05f))});
    Joint shoulder;
    shoulder.bodyA         = index;
    shoulder.anchor        = glm::vec3(-0.5f, 0.0f, 0.0f);
    shoulder.bodyB         = NO_BODY;
    shoulder.fixedPosition = glm::vec3(0.0f, 5.0f, 0.0f);
    shoulder.holdTorque    = torque;
    world.joints.push_back(shoulder);
    return index;
}

/// How far @p body's +X rises from level, in degrees.
float angle(const Body& body) {
    const glm::vec3 along = body.rotation * glm::vec3(1.0f, 0.0f, 0.0f);
    return glm::degrees(std::atan2(along.y, along.x));
}

void chain(World& world, int links, float load) {
    uint32_t previous = NO_BODY;
    for (int i = 0; i < links; ++i) {
        const glm::vec3 at(0.0f, 10.0f - 0.5f - i * 1.0f, 0.0f);
        const uint32_t link = world.box(at, glm::vec3(0.1f, 0.5f, 0.1f), i + 1 == links ? load : 1.0f);
        world[link].canSleep = false;
        Joint joint;
        joint.bodyA           = link;
        joint.anchor          = glm::vec3(0.0f, 0.5f, 0.0f);
        joint.bodyB           = previous;
        joint.fixedPosition   = glm::vec3(0.0f, 10.0f, 0.0f);
        joint.connectedAnchor = previous == NO_BODY ? glm::vec3(0.0f) : glm::vec3(0.0f, -0.5f, 0.0f);
        world.joints.push_back(joint);
        previous = link;
    }
}

float stretch(const World& world, int links) {
    const Body& last = world.bodies.back();
    return (10.0f - links * 1.0f) - (last.position.y - 0.5f);
}

} // namespace

TEST("a point joint holds its anchors together, to a body or to a fixed point, while they swing") {
    World world;
    const uint32_t bob   = world.box(glm::vec3(1.0f, 4.0f, 0.0f), glm::vec3(0.2f));
    const uint32_t other = world.box(glm::vec3(2.0f, 4.0f, 0.0f), glm::vec3(0.2f));
    Joint pin;
    pin.bodyA         = bob;
    pin.anchor        = glm::vec3(-0.5f, 0.0f, 0.0f);
    pin.bodyB         = NO_BODY;
    pin.fixedPosition = glm::vec3(0.5f, 4.0f, 0.0f);
    world.joints.push_back(pin);
    Joint link;
    link.bodyA           = other;
    link.anchor          = glm::vec3(-0.5f, 0.0f, 0.0f);
    link.bodyB           = bob;
    link.connectedAnchor = glm::vec3(0.5f, 0.0f, 0.0f);
    world.joints.push_back(link);

    float worst = 0.0f;
    for (int i = 0; i < 180; ++i) {
        world.step();
        worst = std::max({worst, gap(world, world.joints[0]), gap(world, world.joints[1])});
    }
    CHECK(worst < 0.05f);
    // It swung: down from the side, and through.
    CHECK(world[other].position.y < 3.0f);
}

TEST("a joint's anchors are on each body from its origin, wherever its mass lies") {
    World world;
    Body  body;
    world.params.gravity = glm::vec3(0.0f);
    body.canSleep        = false;
    // Pinned at its origin, its box reaching from it a meter and more to the side, turning about the pin.
    body.position        = glm::vec3(0.0f, 4.0f, 0.0f);
    body.angularVelocity = glm::vec3(0.0f, 0.0f, 2.0f);
    const Part across   = boxPart(glm::vec3(0.7f, 0.2f, 0.2f), glm::vec3(0.6f, 0.0f, 0.0f));
    const uint32_t hung = world.add(body, {across});
    // Held by its origin three meters from the other's, its box hanging from it a meter and more, moving across the rod; a rod is fastened within its body's bound (unfit).
    body.position        = glm::vec3(3.0f, 4.0f, 0.0f);
    body.angularVelocity = glm::vec3(0.0f);
    body.linearVelocity  = glm::vec3(0.0f, 0.0f, 1.0f);
    const Part down     = boxPart(glm::vec3(0.2f, 0.7f, 0.2f), glm::vec3(0.0f, -0.6f, 0.0f));
    const uint32_t held = world.add(body, {down});

    Joint pin;
    pin.bodyA         = hung;
    pin.fixedPosition = glm::vec3(0.0f, 4.0f, 0.0f);
    world.joints.push_back(pin);
    Joint rod;
    rod.type  = JointType::Distance;
    rod.bodyA = held;
    rod.bodyB = hung;
    world.joints.push_back(rod);

    world.step();
    CHECK_NEAR(world.joints[1].resolvedDistance, 3.0f, 1e-5f);
    float pinGap = 0.0f;
    float rodOff = 0.0f;
    for (int i = 0; i < 120; ++i) {
        world.step();
        pinGap = std::max(pinGap, gap(world, world.joints[0]));
        rodOff = std::max(rodOff, std::abs(gap(world, world.joints[1]) - 3.0f));
    }
    CHECK(pinGap < 0.02f);
    CHECK(rodOff < 0.02f);
}

TEST("a distance joint holds its length pushing and pulling, and one with no length keeps the first step's") {
    for (const float closing : {-4.0f, 4.0f}) {
        World          world;
        const uint32_t a = world.box(glm::vec3(0.0f), glm::vec3(0.2f));
        const uint32_t b = world.box(glm::vec3(3.0f, 0.0f, 0.0f), glm::vec3(0.2f));

        world.params.gravity    = glm::vec3(0.0f);
        world[a].linearVelocity = glm::vec3(-closing, 0.0f, 0.0f) * 0.5f;
        world[b].linearVelocity = glm::vec3(closing, 0.0f, 0.0f) * 0.5f;
        Joint rod;
        rod.type     = JointType::Distance;
        rod.bodyA    = a;
        rod.bodyB    = b;
        rod.distance = 2.0f;
        world.joints.push_back(rod);
        world.step(30);
        float worst = 0.0f;
        for (int i = 0; i < 60; ++i) {
            world.step();
            worst = std::max(worst, std::abs(gap(world, world.joints[0]) - 2.0f));
        }
        CHECK(worst < 0.02f);
        CHECK(world.joints[0].resolvedDistance == 2.0f);
    }

    World          world;
    const uint32_t a = world.box(glm::vec3(0.0f), glm::vec3(0.2f));
    const uint32_t b = world.box(glm::vec3(1.5f, 2.0f, 0.0f), glm::vec3(0.2f));

    world.params.gravity    = glm::vec3(0.0f);
    world[b].linearVelocity = glm::vec3(0.0f, 3.0f, 0.0f);
    Joint rod;
    rod.type  = JointType::Distance;
    rod.bodyA = a;
    rod.bodyB = b;
    world.joints.push_back(rod);
    world.step();
    CHECK_NEAR(world.joints[0].resolvedDistance, 2.5f, 1e-5f);
    world.step(30);
    CHECK_NEAR(gap(world, world.joints[0]), 2.5f, 0.02f);

    // Moved half a meter out by its caller, it is pulled back to that first length.
    const glm::vec3 out = glm::normalize(world[b].position - world[a].position);
    world[b].position  += out * 0.5f;
    world.step(60);
    CHECK_NEAR(gap(world, world.joints[0]), 2.5f, 0.02f);
    CHECK_NEAR(world.joints[0].resolvedDistance, 2.5f, 1e-5f);
}

TEST("a joint at full stiffness closes drift at its spring's rate, and at none leaves the drift but holds the motion") {
    const auto drifted = [](float stiffness, World& world) {
        world.params.gravity = glm::vec3(0.0f);
        const uint32_t a = world.box(glm::vec3(0.0f), glm::vec3(0.2f));
        const uint32_t b = world.box(glm::vec3(1.5f, 0.0f, 0.0f), glm::vec3(0.2f));
        Joint pin;
        pin.bodyA           = a;
        pin.bodyB           = b;
        pin.anchor          = glm::vec3(0.5f, 0.0f, 0.0f);
        pin.connectedAnchor = glm::vec3(-0.5f, 0.0f, 0.0f);
        pin.stiffness       = stiffness;
        world.joints.push_back(pin);
        return b;
    };

    World stiff;
    drifted(1.0f, stiff);
    stiff.step(30);
    CHECK(gap(stiff, stiff.joints[0]) < 0.01f);

    // A distance joint a meter long, drifted alike along it, closes it as the point joint does: the same spring.
    World pin;
    drifted(1.0f, pin);
    World rod;
    drifted(1.0f, rod);
    rod.joints[0].type            = JointType::Distance;
    rod.joints[0].anchor          = glm::vec3(0.0f);
    rod.joints[0].connectedAnchor = glm::vec3(0.0f);
    rod.joints[0].distance        = 1.0f;
    pin.step(3);
    rod.step(3);
    CHECK(gap(pin, pin.joints[0]) < 0.4f);
    CHECK_NEAR(gap(rod, rod.joints[0]) - 1.0f, gap(pin, pin.joints[0]), 1e-4f);

    World slack;
    const uint32_t b = drifted(0.0f, slack);
    slack.step(30);
    CHECK_NEAR(gap(slack, slack.joints[0]), 0.5f, 1e-3f);
    // Pushed, the other follows, the drift as it was.
    slack[b].linearVelocity = glm::vec3(0.0f, 2.0f, 0.0f);
    slack.step(30);
    CHECK_NEAR(gap(slack, slack.joints[0]), 0.5f, 0.02f);
    CHECK(slack[0].position.y > 0.05f);
}

TEST("a held joint keeps the angle its pair had when they began to move, and sags under a load past its torque") {
    World strong;
    const uint32_t held = arm(strong, 500.0f, 30.0f);
    strong.step(120);
    CHECK_NEAR(angle(strong[held]), 30.0f, 2.0f);

    // The frame turned about X and the limb about Z, which a product taken in the wrong order would not keep: spun about Y, it comes back.
    World tilted;
    tilted.params.gravity = glm::vec3(0.0f);
    const uint32_t bent = arm(tilted, 500.0f, 30.0f);
    tilted.joints.back().fixedRotation = glm::angleAxis(glm::radians(90.0f), glm::vec3(1.0f, 0.0f, 0.0f));
    const glm::quat start = tilted[bent].rotation;
    tilted.step(10);
    tilted[bent].angularVelocity = glm::vec3(0.0f, 2.0f, 0.0f);
    tilted.step(120);
    CHECK(std::abs(glm::dot(start, tilted[bent].rotation)) > std::cos(glm::radians(1.0f)));

    World weak;
    const uint32_t sagging = arm(weak, 1.0f, 30.0f);
    weak.step(120);
    CHECK(angle(weak[sagging]) < 0.0f);

    // Its torque acts alike at any step length: at 60 and 240 steps a second, 12 N m holds the limb, whose load is 9.8 at most, and 6 lets it sag.
    for (const int rate : {60, 240}) {
        World firm;
        firm.params.dt = 1.0f / static_cast<float>(rate);
        const uint32_t kept = arm(firm, 12.0f, 30.0f);
        firm.step(2 * rate);
        CHECK_NEAR(angle(firm[kept]), 30.0f, 2.0f);

        World slack;
        slack.params.dt = 1.0f / static_cast<float>(rate);
        const uint32_t sags = arm(slack, 6.0f, 30.0f);
        slack.step(2 * rate);
        CHECK(angle(slack[sags]) < 0.0f);
    }

    // Asleep, turned by its caller to 60 degrees with its held angle cleared, then woken: it holds 60, not the 30 it was built at.
    World turned;
    const uint32_t limb = arm(turned, 500.0f, 30.0f);
    turned.step(10);
    turned[limb].sleeping        = true;
    turned[limb].linearVelocity  = glm::vec3(0.0f);
    turned[limb].angularVelocity = glm::vec3(0.0f);
    turned.step();
    REQUIRE(turned[limb].sleeping);
    turned[limb].rotation = glm::angleAxis(glm::radians(60.0f), glm::vec3(0.0f, 0.0f, 1.0f));
    turned[limb].position = turned[limb].rotation * glm::vec3(0.5f, 0.0f, 0.0f) + glm::vec3(0.0f, 5.0f, 0.0f);
    turned.joints[0].heldResolved = false;
    turned.step();
    turned[limb].linearVelocity = glm::vec3(0.0f, 0.01f, 0.0f);
    turned.step(120);
    CHECK_NEAR(angle(turned[limb]), 60.0f, 2.0f);

    // The same, woken by a ball set on it: the step the islands wake it holds 60 too.
    World touched;
    const uint32_t struck = arm(touched, 500.0f, 30.0f);
    touched.step(10);
    touched[struck].sleeping        = true;
    touched[struck].linearVelocity  = glm::vec3(0.0f);
    touched[struck].angularVelocity = glm::vec3(0.0f);
    touched.step();
    REQUIRE(touched[struck].sleeping);
    const glm::quat sixty = glm::angleAxis(glm::radians(60.0f), glm::vec3(0.0f, 0.0f, 1.0f));

    touched[struck].rotation       = sixty;
    touched[struck].position       = sixty * glm::vec3(0.5f, 0.0f, 0.0f) + glm::vec3(0.0f, 5.0f, 0.0f);
    touched.joints[0].heldResolved = false;
    touched.step();
    Body ball;
    ball.position = touched[struck].position + touched[struck].rotation * glm::vec3(0.0f, 0.1f, 0.0f);
    ball.mass     = 1.0f;
    touched.add(ball, {capsulePart(0.05f, 0.0f)});
    touched.step(120);
    CHECK_NEAR(angle(touched[struck]), 60.0f, 2.0f);
}

TEST("a hold and a point joint act at the ends of the sizes and masses unfit takes, and a hold on a long, thin rod") {
    // Their inverse inertias run from about 1e-15 to 1e16, and a rod's at MAX_INERTIA_SPREAD turns about its length far more readily than across it: a joint's masses are inverted over their own scale, by pivots, not a determinant.
    struct End {
        float     mass;
        glm::vec3 half;
    };
    const End ends[] = {
        {MIN_MASS, glm::vec3(MIN_SIZE)},
        {MIN_MASS, glm::vec3(MAX_EXTENT * 0.5f)},
        {MAX_MASS, glm::vec3(MIN_SIZE)},
        {MAX_MASS, glm::vec3(MAX_EXTENT * 0.5f)},
        {1e-6f, glm::vec3(0.1f)},
        {1.0f, glm::vec3(MIN_SIZE, 1.0f, MIN_SIZE)},
        {1.0f, glm::vec3(MIN_SIZE, 440.0f * MIN_SIZE, MIN_SIZE)},
    };
    // Turned off every axis, so no matrix is diagonal.
    const glm::quat turned = glm::angleAxis(0.6f, glm::normalize(glm::vec3(1.0f, 2.0f, 3.0f)));
    for (const End& end : ends) {
        World world;
        world.params.gravity = glm::vec3(0.0f);

        const uint32_t body = world.box(glm::vec3(0.0f), end.half, end.mass);
        world[body].rotation = turned;
        // As fast as MAX_SPEED lets its corners go, or 4 rad/s.
        world[body].angularVelocity = glm::vec3(3.0f, 3.0f, 0.0f) * std::min(
            1.0f,
            0.2f * MAX_SPEED / glm::length(end.half)
        );
        world[body].angularDamping = 0.0f;
        Joint held;
        held.bodyA      = body;
        held.bodyB      = NO_BODY;
        held.holdTorque = 1e30f;
        world.joints.push_back(held);
        world.step(60);
        CHECK(unfit(world[body], world.parts, world.params) == Unfit::None);
        CHECK(glm::length(world[body].angularVelocity) < 0.1f);
        CHECK(std::abs(glm::dot(world[body].rotation, turned)) > 0.999f);
    }

    // A body frozen in rotation held to the world: nothing turns, so nothing is held, and the step goes on.
    World frozen;
    const uint32_t still = frozen.box(glm::vec3(0.0f, 5.0f, 0.0f));
    frozen[still].freezeRotation = true;
    Joint kept;
    kept.bodyA         = still;
    kept.bodyB         = NO_BODY;
    kept.anchor        = glm::vec3(0.0f, 0.5f, 0.0f);
    kept.fixedPosition = glm::vec3(0.0f, 5.5f, 0.0f);
    kept.holdTorque    = 10.0f;
    frozen.joints.push_back(kept);
    frozen.step(10);
    CHECK(frozen[still].rotation == glm::quat(1.0f, 0.0f, 0.0f, 0.0f));
    CHECK(gap(frozen, frozen.joints[0]) < 1e-3f);

    // Two of the lightest and smallest, jointed corner to corner: one sent off a size a step stays by the other.
    World pair;
    pair.params.gravity = glm::vec3(0.0f);
    const float h    = MIN_SIZE;
    const uint32_t a = pair.box(glm::vec3(0.0f), glm::vec3(h), MIN_MASS);
    const uint32_t b = pair.box(glm::vec3(2.0f * h), glm::vec3(h), MIN_MASS);
    Joint link;
    link.bodyA           = a;
    link.anchor          = glm::vec3(h);
    link.bodyB           = b;
    link.connectedAnchor = glm::vec3(-h);
    pair.joints.push_back(link);
    pair[b].linearVelocity = glm::vec3(2.0f * h / pair.params.dt, 0.0f, 0.0f);
    pair.step(30);
    CHECK(gap(pair, pair.joints[0]) < h);
}

TEST("a point joint anchored as far off its body as unfit takes holds it, turned any way, every number finite") {
    // A cube as small as unfit takes hung 1.8 m from the pivot, 180 of its half-sizes, its arm along its own Y turned three ways and pushed across: a push across the arm moves the anchor fifty thousand times as far as one along it. Let go from up beside the pivot, it swings at about 7 m/s, where a joint dropped would let it fall free and one lost to rounding fling it.
    const glm::vec3 pivot(0.0f, 5.0f, 0.0f);
    const glm::vec3 arm(0.0f, 180.0f * MIN_SIZE, 0.0f);
    const glm::quat turns[] = {
        glm::quat(1.0f, 0.0f, 0.0f, 0.0f),
        glm::angleAxis(0.6f, glm::normalize(glm::vec3(1.0f, 2.0f, 3.0f))),
        glm::angleAxis(2.5f, glm::normalize(glm::vec3(-3.0f, 1.0f, 2.0f))),
    };
    for (const glm::quat& turn : turns) {
        World world;
        Body bob;
        bob.rotation       = turn;
        bob.position       = pivot - turn * arm;
        bob.mass           = 0.01f;
        bob.linearVelocity = turn * glm::vec3(0.3f, 0.0f, 0.0f);
        const uint32_t body = world.add(bob, {boxPart(glm::vec3(MIN_SIZE))});
        Joint pin;
        pin.bodyA         = body;
        pin.anchor        = arm;
        pin.bodyB         = NO_BODY;
        pin.fixedPosition = pivot;
        world.joints.push_back(pin);
        REQUIRE(unfit(pin, world.bodies, world.parts) == Unfit::None);
        world.step(120);
        CHECK(unfit(world[body], world.parts, world.params) == Unfit::None);
        CHECK(gap(world, world.joints[0]) < 0.02f);
        CHECK(glm::length(world[body].linearVelocity) < 10.0f);
    }
}

TEST("a held angle its caller sets is kept while the pair sleeps, and held again once it wakes") {
    // A box on a floor held to the world at its center, at a turn its hold is too weak to reach.
    World world;
    world.floor();
    const uint32_t box     = world.box(glm::vec3(0.0f, 0.5f, 0.0f));
    const glm::quat target = glm::angleAxis(glm::radians(30.0f), glm::vec3(0, 1, 0));
    Joint held;
    held.bodyA         = box;
    held.bodyB         = NO_BODY;
    held.fixedPosition = world[box].position;
    held.holdTorque    = 0.01f;
    held.heldRotation  = target;
    held.heldResolved  = true;
    world.joints.push_back(held);
    world.step(120);
    REQUIRE(world[box].sleeping);
    world.step(10);
    world[box].sleeping = false;
    world.step();
    CHECK(world.joints[0].heldResolved);
    CHECK(std::abs(glm::dot(world.joints[0].heldRotation, target)) > 0.9999f);
}

TEST("a held angle is kept through sleep with either end static, and taken again where its caller moved the pair") {
    // A limb held to a static post, as either end, let sleep and woken eight times: each wake holds the angle it slept at, not the one it sags to.
    for (const bool limbFirst : {true, false}) {
        World world;
        Body post;
        post.motion   = Motion::Static;
        post.position = glm::vec3(0.0f, 5.0f, 0.0f);

        const uint32_t fixed = world.add(post, {boxPart(glm::vec3(0.05f))});
        const uint32_t limb  = arm(world, 500.0f, 30.0f);
        Joint& shoulder = world.joints.back();
        shoulder.bodyB = fixed;
        if (!limbFirst) {
            std::swap(shoulder.bodyA, shoulder.bodyB);
            std::swap(shoulder.anchor, shoulder.connectedAnchor);
        }
        float slept = 0.0f;
        for (int cycle = 0; cycle < 8; ++cycle) {
            for (int i = 0; i < 1200 && !world[limb].sleeping; ++i) world.step();
            REQUIRE(world[limb].sleeping);
            if (cycle == 0) slept = angle(world[limb]);
            world.step(3);
            world[limb].sleeping        = false;
            world[limb].sleepTimer      = 0.0f;
            world[limb].angularVelocity = glm::vec3(0.0f, 0.0f, 0.5f);
            world.step();
        }
        for (int i = 0; i < 1200 && !world[limb].sleeping; ++i) world.step();
        CHECK_NEAR(angle(world[limb]), slept, 1.0f);
    }

    // Made kinematic and turned to 60 degrees by its caller, or handed to another end that turns it there, asleep or not, then stepped here again: it holds 60, not the 30 it was let go at.
    const glm::quat sixty = glm::angleAxis(glm::radians(60.0f), glm::vec3(0.0f, 0.0f, 1.0f));
    for (const int away : {0, 1, 2}) {
        World world;
        const uint32_t limb = arm(world, 500.0f, 30.0f);
        world.step(10);
        if (away == 0) world[limb].motion = Motion::Kinematic;
        world[limb].simulated       = away == 0;
        world[limb].sleeping        = away == 2;
        world[limb].rotation        = sixty;
        world[limb].position        = sixty * glm::vec3(0.5f, 0.0f, 0.0f) + glm::vec3(0.0f, 5.0f, 0.0f);
        world[limb].linearVelocity  = glm::vec3(0.0f);
        world[limb].angularVelocity = glm::vec3(0.0f);
        world.step();
        world[limb].motion    = Motion::Dynamic;
        world[limb].simulated = true;
        world[limb].sleeping  = false;
        world.step(120);
        CHECK_NEAR(angle(world[limb]), 60.0f, 2.0f);
    }
}

TEST("a chain whose joints start each step from what they held hangs far nearer its length than one started from nothing") {
    const int links = 10;
    World     carried;
    World     restarted;
    // Ten links, the last three times as heavy as each above it.
    chain(carried, links, 3.0f);
    chain(restarted, links, 3.0f);
    for (int i = 0; i < 240; ++i) {
        carried.step();
        // Named anew each step, so the stepper meets each of its joints for the first time.
        for (Joint& joint : restarted.joints) joint.id += static_cast<uint32_t>(links);
        restarted.step();
    }
    CHECK(stretch(carried, links) < 0.75f * stretch(restarted, links));
}

TEST("a chain whose light links bear a heavy load makes no energy as it swings: balls on point joints where they touch, boxes on distance joints at their ends") {
    // A link light against its load turns about its anchors the faster the lighter and the shorter it is: a 1.9 cm ball under thirty times its weight, nearly five radians a step at 60 Hz. Met by one solve a step, that turn made energy: the balls gained 2.3 times their weight over their length, the boxes a sixth. Each scene's the most it gains over three seconds, as a share of its weight over its length.
    const auto made = [](World& world, float length) {
        double weight = 0.0;
        for (const Body& body : world.bodies) weight += body.mass * glm::length(world.params.gravity);
        const auto total = [&] {
            double sum = 0.0;
            for (uint32_t i = 0; i < world.bodies.size(); ++i) sum += energyOf(world, i);
            return sum;
        };
        const double start = total();
        double most = start;
        for (int s = 0; s < 180; ++s) {
            world.step();
            most = std::max(most, total());
        }
        return (most - start) / (weight * length);
    };
    const auto undamped = [](World& world, uint32_t index) {
        world[index].linearDamping  = 0.0f;
        world[index].angularDamping = 0.0f;
        world[index].canSleep       = false;
    };

    // Four balls, each but the lowest bearing thirty times its weight, hung one under another from a point and let go at 45 degrees.
    World beads;
    const int count = 4;
    const float radius = 0.019f;
    const glm::vec3 down = glm::normalize(glm::vec3(1.0f, -1.0f, 0.0f));
    std::vector<float> masses(count, 1.0f);
    for (int i = count - 2; i >= 0; --i) {
        masses[i] = std::accumulate(masses.begin() + i + 1, masses.end(), 0.0f) / 30.0f;
    }
    glm::vec3 top(0.0f);
    uint32_t above = NO_BODY;
    for (const float mass : masses) {
        const uint32_t bead = beads.capsule(top + down * radius, radius, 0.0f, mass);
        undamped(beads, bead);
        Joint joint;
        joint.bodyA           = bead;
        joint.anchor          = -down * radius;
        joint.bodyB           = above;
        joint.connectedAnchor = above == NO_BODY ? glm::vec3(0.0f) : down * radius;
        beads.joints.push_back(joint);
        top  += down * (2.0f * radius);
        above = bead;
    }
    CHECK(made(beads, 2.0f * radius * count) <= 1e-4);

    // Two 4 x 10 x 4 cm boxes, the lower ten times the upper, hung end to end on 5 cm rods fastened at their ends, swinging.
    World boxes;
    const glm::vec3 half(0.02f, 0.05f, 0.02f);
    const uint32_t upper = boxes.box(glm::vec3(0.0f, -0.1f, 0.0f), half, 1.0f);
    const uint32_t lower = boxes.box(glm::vec3(0.0f, -0.25f, 0.0f), half, 10.0f);
    boxes[upper].linearVelocity = glm::vec3(1.0f, 0.0f, 0.0f);
    boxes[lower].linearVelocity = glm::vec3(2.0f, 0.0f, 0.0f);
    Joint hang;
    hang.type   = JointType::Distance;
    hang.bodyA  = upper;
    hang.anchor = glm::vec3(0.0f, half.y, 0.0f);
    Joint link;
    link.type            = JointType::Distance;
    link.bodyA           = lower;
    link.bodyB           = upper;
    link.anchor          = glm::vec3(0.0f, half.y, 0.0f);
    link.connectedAnchor = glm::vec3(0.0f, -half.y, 0.0f);
    boxes.joints         = {hang, link};
    for (const uint32_t index : {upper, lower}) undamped(boxes, index);
    CHECK(made(boxes, 0.3f) <= 1e-4);
}

TEST("a joint a step is not handed is let go: handed again, it starts from nothing, as one never seen does") {
    // Two chains alike lose their joints for a step; one has them back as they were, the other under new ids.
    const int links = 6;
    World back;
    World renamed;
    chain(back, links, 20.0f);
    chain(renamed, links, 20.0f);
    for (World* world : {&back, &renamed}) {
        world->step(120);
        const std::vector<Joint> kept = world->joints;
        world->joints.clear();
        world->step();
        world->joints = kept;
    }
    for (Joint& joint : renamed.joints) joint.id += static_cast<uint32_t>(links);
    back.step(60);
    renamed.step(60);
    CHECK(fingerprint(back.bodies, back.joints) == fingerprint(renamed.bodies, renamed.joints));
}

TEST("joints on the same two bodies are solved by their ids, whatever order they come in and whatever comes between") {
    // Two boxes, each held to the fixed frame by many pins at once: one body's pins sort by their ids alone.
    const auto build = [](World& world, bool interleaved, bool reversed) {
        const uint32_t first  = world.box(glm::vec3(0.0f, 5.0f, 0.0f));
        const uint32_t second = world.box(glm::vec3(5.0f, 5.0f, 0.0f));
        std::vector<Joint> ofFirst;
        std::vector<Joint> ofSecond;
        for (int i = 0; i < 24; ++i) {
            const float at = static_cast<float>(i);
            const glm::vec3 anchor =
                0.4f * glm::vec3(std::cos(at * 0.7f), std::sin(at * 1.3f), std::cos(at * 2.1f));
            for (const uint32_t body : {first, second}) {
                Joint pin;
                pin.id            = static_cast<uint32_t>(i);
                pin.bodyA         = body;
                pin.anchor        = anchor;
                pin.fixedPosition = world[body].position + anchor;
                (body == first ? ofFirst : ofSecond).push_back(pin);
            }
        }
        if (reversed) {
            std::reverse(ofFirst.begin(), ofFirst.end());
            std::reverse(ofSecond.begin(), ofSecond.end());
        }
        for (size_t i = 0; i < ofFirst.size(); ++i) {
            world.joints.push_back(ofFirst[i]);
            if (interleaved) world.joints.push_back(ofSecond[i]);
        }
        if (!interleaved) world.joints.insert(world.joints.end(), ofSecond.begin(), ofSecond.end());
        for (const uint32_t body : {first, second}) {
            world[body].canSleep        = false;
            world[body].angularVelocity = glm::vec3(1.0f, 2.0f, 3.0f);
        }
    };
    World apart;
    World between;
    World reversed;
    build(apart, false, false);
    build(between, true, false);
    build(reversed, false, true);
    apart.step(30);
    between.step(30);
    reversed.step(30);
    CHECK(fingerprint(apart.bodies) == fingerprint(between.bodies));
    CHECK(fingerprint(apart.bodies) == fingerprint(reversed.bodies));
}

TEST("joints are solved by their bodies' ids, whatever order they come in, and by their own only on the same two bodies") {
    World inOrder;
    World reversed;
    chain(inOrder, 5, 5.0f);
    chain(reversed, 5, 5.0f);
    for (World* world : {&inOrder, &reversed}) {
        world->bodies.back().linearVelocity = glm::vec3(3.0f, 0.0f, 1.0f);
    }
    std::reverse(reversed.joints.begin(), reversed.joints.end());
    inOrder.step(120);
    reversed.step(120);
    CHECK(fingerprint(inOrder.bodies, inOrder.joints) == fingerprint(reversed.bodies, reversed.joints));

    // Numbered down the chain or up it, each joint on a pair of its own: it lands alike.
    World up;
    World down;
    chain(up, 5, 5.0f);
    chain(down, 5, 5.0f);
    for (uint32_t i = 0; i < 5; ++i) {
        up.joints[i].id   = i;
        down.joints[i].id = 4 - i;
    }
    for (World* world : {&up, &down}) world->bodies.back().linearVelocity = glm::vec3(3.0f, 0.0f, 1.0f);
    up.step(120);
    down.step(120);
    CHECK(fingerprint(up.bodies, up.joints) == fingerprint(down.bodies, down.joints));
}
