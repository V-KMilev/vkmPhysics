// Scenes drawn from seeds, at and near the corners of the domain, checked after every step against what a step promises (docs/how-it-works.md, "How the domain is tested"). The checks use only the scene's own geometry and the numbers the domain states, never what the library reports. VKM_PHYSICS_SWEEP_SAY prints what the drop, stack, hung, chain and struck kinds measure of a scene beyond its checks.

#include <algorithm>
#include <cmath>
#include <cstdarg>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <initializer_list>
#include <limits>
#include <string>
#include <vector>

#include <glm/glm.hpp>
#include <glm/gtc/constants.hpp>
#include <glm/gtc/quaternion.hpp>

#include "vkm_physics/detail/islands.h"
#include "vkm_physics/detail/joint_solver.h"
#include "vkm_physics/detail/mass_model.h"
#include "vkm_physics/detail/shapes.h"
#include "vkm_physics/detail/solver.h"
#include "vkm_physics/geometry/rotation.h"
#include "vkm_physics/tolerance.h"
#include "vkm_test/check.h"
#include "world.h"

using namespace Vkm::Physics;
using namespace Vkm::PhysicsTest;

namespace {

constexpr uint32_t CI_COUNT = SANITIZED ? 8 : 64;  ///< The seeds CI runs of each kind; fewer under a sanitizer, where each step takes far longer
constexpr uint32_t CI_FIRST = 1;   ///< The first seed CI runs

constexpr float SPRING_HERTZ   = 30.0f;  ///< Frequency of the contact's spring as the domain states it (docs/how-it-works.md, "How deep a body sinks"); the sweeps hold the library to it
constexpr float SPRING_DAMPING = 10.0f;  ///< Damping ratio of that spring
constexpr int   MOST_STILL     = 16;     ///< The most steps in a row after which a moving body may end where it began, against what it meets. A hold that stopped it at the start of its move every time would keep it there while its speed stays

// A turn by @p angle about a unit axis. From the library's own turned, because std::cos and std::sin differ between C libraries, and a seed must be the same scene in every build.
glm::quat turnOf(float angle, const glm::vec3& axis) {
    return turned(glm::quat(1.0f, 0.0f, 0.0f, 0.0f), axis * angle, 1.0f);
}

// The turn that lays the local Y axis along a unit direction, found without an angle.
glm::quat alongOf(const glm::vec3& way) {
    const glm::vec3 up(0.0f, 1.0f, 0.0f);
    if (glm::dot(up, way) < -0.999999f) return glm::quat(0.0f, 1.0f, 0.0f, 0.0f);
    return glm::normalize(glm::quat(1.0f + glm::dot(up, way), glm::cross(up, way)));
}

// The cosine and sine of an angle, from turnOf for the same reason.
glm::vec2 cosSinOf(float angle) {
    const glm::vec3 turnedX = turnOf(angle, glm::vec3(0.0f, 0.0f, 1.0f)) * glm::vec3(1.0f, 0.0f, 0.0f);
    return glm::vec2(turnedX.x, turnedX.y);
}

struct Draw {
    explicit Draw(uint32_t seed) : random(seed) {}

    // The same on every standard library, which std's distributions are not.
    float unit() { return static_cast<float>(random() >> 8) * (1.0f / 16777216.0f); }

    float between(float low, float high) { return low + (high - low) * unit(); }

    bool chance(float p) { return unit() < p; }

    template <typename T>
    T pick(std::initializer_list<T> values) {
        const uint32_t at = random() % static_cast<uint32_t>(values.size());
        return values.begin()[at];
    }

    glm::vec3 direction() {
        const float z   = between(-1.0f, 1.0f);
        const float phi = between(0.0f, glm::two_pi<float>());
        const float r   = std::sqrt(std::max(0.0f, 1.0f - z * z));
        const glm::vec2 cs = cosSinOf(phi);
        return glm::vec3(r * cs.x, z, r * cs.y);
    }

    glm::quat turn() {
        const glm::vec3 axis = direction();
        const float angle    = between(0.0f, glm::two_pi<float>());
        return glm::normalize(turnOf(angle, axis));
    }

    std::mt19937 random;
};

constexpr int MANY = 16;  ///< Many sub-steps: more of them must break nothing the domain states

// A scene as a kind draws it: its seed, and the sub-steps it is stepped at.
struct Drawn {
    uint32_t seed     = 0;
    int      subSteps = 0;
};

// The sub-step counts each seed is stepped at. Under a sanitizer only the default runs, because it does not look at the numbers of a step.
std::vector<int> subStepCounts() {
    if (const char* asked = std::getenv("VKM_PHYSICS_SWEEP_SUB_STEPS")) return {std::atoi(asked)};
    if (SANITIZED) return {StepParams{}.subSteps};
    std::vector<int> counts = {MIN_SUB_STEPS, StepParams{}.subSteps, MANY};
    counts.erase(std::unique(counts.begin(), counts.end()), counts.end());
    return counts;
}

// The scenes a kind runs: the seeds VKM_PHYSICS_SWEEP asks for, or CI's together with the scenes the kind keeps. A kept scene is one that an allowance of the sweep, or a fix of the solver, was needed for.
std::vector<Drawn> seeds(std::initializer_list<Drawn> kept = {}) {
    unsigned long first = CI_FIRST;
    unsigned long count = CI_COUNT;
    bool asked = false;
    if (const char* sweep = std::getenv("VKM_PHYSICS_SWEEP")) {
        unsigned long a = 0;
        unsigned long b = 0;
        if (std::sscanf(sweep, "%lu %lu", &a, &b) == 2) {
            first = a;
            count = b;
            asked = true;
        }
    }
    std::vector<Drawn> out;
    for (const int subSteps : subStepCounts()) {
        for (unsigned long seed = first; seed < first + count; ++seed) out.push_back({static_cast<uint32_t>(seed), subSteps});
    }
    if (!asked) {
        for (const Drawn& scene : kept) out.push_back({scene.seed, scene.subSteps > 0 ? scene.subSteps : StepParams{}.subSteps});
    }
    return out;
}

bool saying() {
    return std::getenv("VKM_PHYSICS_SWEEP_SAY") != nullptr;
}

std::string say(const char* format, ...) __attribute__((format(printf, 1, 2)));

std::string say(const char* format, ...) {
    char text[600];
    va_list args;
    va_start(args, format);
    std::vsnprintf(text, sizeof(text), format, args);
    va_end(args);
    return text;
}

// The spring's angular frequency at a step of dt, its frequency limited to half the rate of the steps.
float springRate(float hertz, float dt) {
    return glm::two_pi<float>() * std::min(hertz, 0.5f / dt);
}

// How deep a pull sinks a body at rest into what holds it: the pull over the square of the spring's angular frequency at a sub-step of @p params.
float sinkOf(float pull, const StepParams& params) {
    const float rate = springRate(SPRING_HERTZ, params.dt / static_cast<float>(params.subSteps));
    return pull / (rate * rate);
}

// The length of a sub-step, seconds.
float subStepOf(const World& world) {
    return world.params.dt / static_cast<float>(world.params.subSteps);
}

// A spring's soft step (Catto) at a world's sub-step: asks is the speed it asks for per meter of the gap past its rest, and share the part of that speed its soft mass passes on.
struct Soft {
    float asks  = 0.0f;
    float share = 0.0f;

    float closing() const { return asks * share; }
};

Soft softOf(float hertz, float damping, const World& world) {
    const float subStep = subStepOf(world);
    const float rate    = springRate(hertz, subStep);
    const float a1      = 2.0f * damping + subStep * rate;
    const float a2      = subStep * rate * a1;
    return {rate / a1, a2 / (1.0f + a2)};
}

// A contact's spring as the soft step runs it, starting from the lift that the relax pass took out of the bodies (solver.cpp). A sub-step h takes the gap x past its rest and the lift u to u' = asks share x + (1 - share) u and x' = x - h u'. Its slower mode closes the gap at rate per second, or step per step, and leaves at most lead times the gap that this mode alone would. Up to MAX_RECOVERY_SPEED the lift takes delay seconds to build up.
struct Lift {
    float asks  = 0.0f;
    float rate  = 0.0f;
    float step  = 0.0f;
    float lead  = 1.0f;
    float delay = 0.0f;
};

Lift contactLift(const World& world) {
    const Soft soft     = softOf(SPRING_HERTZ, SPRING_DAMPING, world);
    const double h      = subStepOf(world);
    const double kept   = 1.0 - soft.share;
    const double trace  = 1.0 - h * soft.closing() + kept;
    const double slower = 0.5 * (trace + std::sqrt(trace * trace - 4.0 * kept));
    const double faster = kept / slower;
    Lift lift;
    lift.asks  = soft.asks;
    lift.rate  = static_cast<float>(-std::log(slower) / h);
    lift.step  = static_cast<float>(1.0 - std::pow(slower, world.params.subSteps));
    lift.lead  = static_cast<float>((slower - kept) / (slower - faster));
    lift.delay = static_cast<float>(h * kept / soft.share);
    return lift;
}

// How long it takes to lift a landing from deep to limit, where its load alone sinks it by sunk: at MAX_RECOVERY_SPEED while the spring asks for more, and then at the rate of the slower mode.
float liftTime(float deep, float limit, float sunk, const Lift& lift) {
    if (deep <= limit) return 0.0f;
    const float capped = MAX_RECOVERY_SPEED / lift.asks;
    const float past   = deep - sunk;
    const float slow   = past > capped ? (past - capped) / MAX_RECOVERY_SPEED + lift.delay : 0.0f;
    return slow + std::log(lift.lead * std::min(past, capped) / (limit - sunk)) / lift.rate;
}

// The distance between neighboring floats that far from the origin.
float spacingAt(float far) {
    return std::nextafter(std::fabs(far), INFINITY) - std::fabs(far);
}

// How far past its rest a contact's spring may leave a body that far from the origin: what it closes in a step along each axis is then less than half the spacing of the floats and is rounded away.
float stuckAt(float far, const Lift& lift) {
    return std::sqrt(3.0f) * spacingAt(far) / (2.0f * lift.step);
}

// The same for a joint, whose spring closes the gap at its closing rate.
float stuckAt(float far, const Soft& soft, float dt) {
    return std::sqrt(3.0f) * spacingAt(far) / (2.0f * soft.closing() * dt);
}

// How much lighter a body is at one of its points than at its middle, at most, so a contact there sinks that much deeper. One more than the largest (r x n) . I^-1 (r x n) for any push n at a corner r of the bound: 1 for a ball, 4 at the end of a rod-like capsule.
float leverOf(const Body& body, const std::vector<Part>& parts) {
    if (body.freezeRotation) return 1.0f;
    const Part* own = parts.data() + body.firstPart;
    const AABB bound = bodyBounds(own, body.partCount);
    const MassModel model = MassModel::of(own, body.partCount, bound);
    const glm::vec3 inverse = 1.0f / model.inertia(1.0f);
    const glm::mat3 easy(
        glm::vec3(inverse.x, 0.0f, 0.0f),
        glm::vec3(0.0f, inverse.y, 0.0f),
        glm::vec3(0.0f, 0.0f, inverse.z)
    );
    float most = 1.0f;
    for (int c = 0; c < 8; ++c) {
        const glm::vec3 corner(
            c & 1 ? bound.max.x : bound.min.x,
            c & 2 ? bound.max.y : bound.min.y,
            c & 4 ? bound.max.z : bound.min.z
        );
        const glm::vec3 r = corner - model.center;
        // r x n as a matrix times n. Its form has r itself as a zero, so the largest root is the larger of the two that the trace and the minors give.
        const glm::mat3 across(
            glm::vec3(0.0f, r.z, -r.y),
            glm::vec3(-r.z, 0.0f, r.x),
            glm::vec3(r.y, -r.x, 0.0f)
        );
        const glm::mat3 form = glm::transpose(across) * easy * across;
        const float trace    = form[0][0] + form[1][1] + form[2][2];
        const float minors   = form[0][0] * form[1][1] - form[0][1] * form[1][0] + form[1][1] * form[2][2] - form[1][2] * form[2][1] + form[0][0] * form[2][2] - form[0][2] * form[2][0];
        most = std::max(
            most,
            1.0f + 0.5f * (trace + std::sqrt(std::max(0.0f, trace * trace - 4.0f * minors)))
        );
    }
    return most;
}

// The deepest a body at rest may lie in what holds it, when it carries load times its own weight at its lightest point: twice its sink, plus what rounding leaves that far from the origin.
float restingFor(float pull, float load, float far, const World& world) {
    return 2.0f * load * sinkOf(pull, world.params) + stuckAt(far, contactLift(world));
}

// How much of a landing may be left when a body falls asleep while it is still being lifted: what the spring closes slower than SLEEP_SPEED, less what it closes during SLEEP_DELAY. Over a body that moves itself, the two may part at up to SLEEP_SPEED each, so @p parting is 2 there.
float sleptLifting(const World& world, float parting) {
    const float closes = contactLift(world).step;
    const float steps  = std::floor(SLEEP_DELAY / world.params.dt);
    return parting * SLEEP_SPEED * world.params.dt / closes * std::pow(1.0f - closes, steps);
}

// At rest as the library judges it: asleep, or still for as long as it takes to fall asleep.
bool restingAt(const Body& body) {
    return body.sleeping || body.sleepTimer >= SLEEP_DELAY;
}

// The surfaces of a scene's bodies: friction from none to above one, restitution from none to full, and a body's default damping or none.
struct Surface {
    float friction    = 0.5f;
    float restitution = 0.2f;
    bool  undamped    = false;

    void onto(Body& body) const {
        body.friction    = friction;
        body.restitution = restitution;
        if (!undamped) return;
        body.linearDamping  = 0.0f;
        body.angularDamping = 0.0f;
    }
};

enum class Form { Box, Ball, Capsule };

// A part of the given form whose smallest half-size is least, stretched along its own Y axis to at most longest.
Part partOf(Draw& draw, Form form, float least, float longest) {
    const float stretch = draw.pick({1.0f, 2.0f, 30.0f, 1e9f});
    switch (form) {
        case Form::Box: {
            const float wide = least * draw.pick({1.0f, 1.0f, 3.0f});
            return boxPart(glm::vec3(wide, std::min(least * stretch, longest), least));
        }
        case Form::Ball:
            return capsulePart(least, 0.0f);
        case Form::Capsule:
            return capsulePart(least, std::min(least * stretch, longest));
    }
    return boxPart(glm::vec3(least));
}

// Shrink a part along its length until a Dynamic body made of it lies in the domain.
void fitSpread(Part& part) {
    Body body;
    body.partCount = 1;
    const StepParams params;
    for (int i = 0; i < 2000; ++i) {
        if (unfit(body, {part}, params) != Unfit::InertiaSpread) return;
        if (part.shape == Shape::Box) part.halfExtents.y *= 0.98f;
        else part.halfHeight *= 0.98f;
    }
}

float leastOf(const Part& part) {
    if (part.shape == Shape::Capsule) return part.radius;
    return std::min({part.halfExtents.x, part.halfExtents.y, part.halfExtents.z});
}

float reachOf(const Part& part) {
    float own = glm::length(part.halfExtents);
    if (part.shape == Shape::Capsule) own = part.radius + part.halfHeight;
    return glm::length(part.center) + own;
}

float reachOf(const std::vector<Part>& parts) {
    float reach = 0.0f;
    for (const Part& part : parts) reach = std::max(reach, reachOf(part));
    return reach;
}

std::string describe(const Part& part) {
    if (part.shape == Shape::Box) return say("box %g %g %g", part.halfExtents.x, part.halfExtents.y, part.halfExtents.z);
    return say("capsule r %g hh %g", part.radius, part.halfHeight);
}

std::string describe(const std::vector<Part>& parts) {
    std::string out;
    for (const Part& part : parts) {
        if (!out.empty()) out += " + ";
        out += describe(part);
        if (part.center != glm::vec3(0.0f)) out += say(" at (%g %g %g)", part.center.x, part.center.y, part.center.z);
    }
    return out;
}

// A shape of the scene as the test itself sees it, placed in the world. A face, of a mesh or a grid, is solid from its front only.
struct Solid {
    enum class Kind { Box, Capsule, Face };

    Kind      kind   = Kind::Box;
    glm::vec3 center = {0.0f, 0.0f, 0.0f};  ///< A box's center, a face's middle
    glm::mat3 axes   = glm::mat3(1.0f);     ///< A box's axes
    glm::vec3 half   = {0.0f, 0.0f, 0.0f};  ///< A box's half-sizes; a face's half across, along X and Z
    glm::vec3 a      = {0.0f, 0.0f, 0.0f};  ///< A capsule's segment, from a to b
    glm::vec3 b      = {0.0f, 0.0f, 0.0f};
    float     radius = 0.0f;                ///< A capsule's radius
};

Solid solidOf(const Body& body, const Part& part) {
    Solid solid;
    const glm::mat3 r = glm::mat3_cast(body.rotation);
    solid.center = body.position + r * part.center;
    solid.axes   = r;
    if (part.shape == Shape::Capsule) {
        solid.kind   = Solid::Kind::Capsule;
        solid.a      = solid.center - r[1] * part.halfHeight;
        solid.b      = solid.center + r[1] * part.halfHeight;
        solid.radius = part.radius;
    } else {
        solid.half = part.halfExtents;
    }
    return solid;
}

std::vector<Solid> solidsOf(const World& world, uint32_t index) {
    std::vector<Solid> out;
    const Body& body = world.bodies[index];
    for (uint32_t i = 0; i < body.partCount; ++i) out.push_back(solidOf(body, world.parts[body.firstPart + i]));
    return out;
}

Solid faceOf(const glm::vec3& middle, float half) {
    Solid face;
    face.kind   = Solid::Kind::Face;
    face.center = middle;
    face.half   = glm::vec3(half, 0.0f, half);
    return face;
}

float boxDistance(const glm::vec3& point, const Solid& box) {
    const glm::vec3 local = glm::transpose(box.axes) * (point - box.center);
    const glm::vec3 q     = glm::abs(local) - box.half;
    return glm::length(glm::max(q, glm::vec3(0.0f))) + std::min(std::max({q.x, q.y, q.z}), 0.0f);
}

float segmentDistance(const glm::vec3& point, const glm::vec3& a, const glm::vec3& b) {
    const glm::vec3 ab = b - a;
    const float length = glm::dot(ab, ab);
    const float t      = length > 0.0f ? glm::clamp(glm::dot(point - a, ab) / length, 0.0f, 1.0f) : 0.0f;
    return glm::length(point - (a + ab * t));
}

// The least value of a convex function along a segment, found by cutting the segment by thirds.
template <typename Convex>
float leastAlong(const glm::vec3& a, const glm::vec3& b, Convex&& f) {
    double low  = 0.0;
    double high = 1.0;
    for (int i = 0; i < 80; ++i) {
        const double m1 = low + (high - low) / 3.0;
        const double m2 = high - (high - low) / 3.0;
        if (f(a + (b - a) * static_cast<float>(m1)) < f(a + (b - a) * static_cast<float>(m2))) high = m2;
        else low = m1;
    }
    return std::min({f(a), f(b), f(a + (b - a) * static_cast<float>(0.5 * (low + high)))});
}

glm::vec3 cornerOf(const Solid& box, int corner) {
    const glm::vec3 sign(corner & 1 ? 1.0f : -1.0f, corner & 2 ? 1.0f : -1.0f, corner & 4 ? 1.0f : -1.0f);
    return box.center + box.axes * (sign * box.half);
}

// How deep a point lies below a face; minus infinity outside the face's square.
float underFace(const glm::vec3& point, const Solid& face) {
    const glm::vec2 off(point.x - face.center.x, point.z - face.center.z);
    if (std::fabs(off.x) > face.half.x || std::fabs(off.y) > face.half.z) return -INFINITY;
    return face.center.y - point.y;
}

// How deep part lies in what, worked out from the two shapes alone. Exact except for two boxes that cross edge on edge, which it sees only when a corner is inside.
float depthIn(const Solid& part, const Solid& what) {
    if (what.kind == Solid::Kind::Face) {
        float deepest = -INFINITY;
        if (part.kind == Solid::Kind::Box) {
            for (int c = 0; c < 8; ++c) deepest = std::max(deepest, underFace(cornerOf(part, c), what));
        } else {
            for (const glm::vec3& end : {part.a, part.b}) deepest = std::max(deepest, underFace(end, what) + part.radius);
        }
        return deepest;
    }
    if (what.kind == Solid::Kind::Capsule) {
        if (part.kind == Solid::Kind::Capsule) {
            const auto apart = [&](const glm::vec3& p) { return segmentDistance(p, part.a, part.b); };
            return part.radius + what.radius - leastAlong(what.a, what.b, apart);
        }
        return what.radius - leastAlong(what.a, what.b, [&](const glm::vec3& p) { return boxDistance(p, part); });
    }
    if (part.kind == Solid::Kind::Capsule) {
        return part.radius - leastAlong(part.a, part.b, [&](const glm::vec3& p) { return boxDistance(p, what); });
    }
    float deepest = -INFINITY;
    for (int c = 0; c < 8; ++c) {
        deepest = std::max(deepest, -boxDistance(cornerOf(part, c), what));
        deepest = std::max(deepest, -boxDistance(cornerOf(what, c), part));
    }
    return deepest;
}

float depthIn(const std::vector<Solid>& parts, const Solid& what) {
    float deepest = -INFINITY;
    for (const Solid& part : parts) deepest = std::max(deepest, depthIn(part, what));
    return deepest;
}

// Whether a point lies inside what: in a box, in a capsule, or behind a face and within its square.
bool inside(const glm::vec3& point, const Solid& what) {
    switch (what.kind) {
        case Solid::Kind::Box:
            return boxDistance(point, what) < 0.0f;
        case Solid::Kind::Capsule:
            return segmentDistance(point, what.a, what.b) < what.radius;
        case Solid::Kind::Face:
            return underFace(point, what) >= 0.0f;
    }
    return false;
}

// Names a part of the body whose center lies inside what; empty when there is none.
std::string partInside(const std::vector<Solid>& parts, const Solid& what, const char* name) {
    for (const Solid& part : parts) {
        if (inside(part.center, what)) {
            return say(
                "a part's center (%g %g %g) inside %s",
                part.center.x,
                part.center.y,
                part.center.z,
                name
            );
        }
    }
    return std::string();
}

// The fastest that any point of a body moves, as the domain limits it.
float fastestOf(const Body& body, const std::vector<Part>& parts) {
    const glm::quat toLocal = glm::conjugate(body.rotation);
    const glm::vec3 v = toLocal * body.linearVelocity;
    const glm::vec3 w = toLocal * body.angularVelocity;
    float fastest = glm::length(v);
    for (uint32_t i = 0; i < body.partCount; ++i) {
        const Part& part     = parts[body.firstPart + i];
        const bool capsule   = part.shape == Shape::Capsule;
        const glm::vec3 half = capsule ? glm::vec3(0.0f, part.halfHeight, 0.0f) : part.halfExtents;
        const float round    = capsule ? glm::length(w) * part.radius : 0.0f;
        for (int c = 0; c < 8; ++c) {
            const glm::vec3 sign(c & 1 ? 1.0f : -1.0f, c & 2 ? 1.0f : -1.0f, c & 4 ? 1.0f : -1.0f);
            fastest = std::max(fastest, glm::length(v + glm::cross(w, part.center + sign * half)) + round);
        }
    }
    return fastest;
}

// A body's center of mass, its speed, and its energy under a pull along -Y, measured from the height base.
struct State {
    glm::vec3 center;
    float     speed;
    double    energy;
};

State stateOf(const Body& body, const std::vector<Part>& parts, float pull, float base) {
    const Reading reading = readingOf(body, parts);
    const double height   = reading.center.y - base;
    const double weight   = static_cast<double>(body.mass) * pull;
    return {glm::vec3(reading.center), static_cast<float>(glm::length(reading.velocity)), reading.energy + weight * height};
}

bool finite(const Body& body) {
    for (int i = 0; i < 3; ++i) {
        if (!std::isfinite(body.position[i]) || !std::isfinite(body.linearVelocity[i])) return false;
        if (!std::isfinite(body.angularVelocity[i])) return false;
    }
    for (int i = 0; i < 4; ++i) {
        if (!std::isfinite(body.rotation[i])) return false;
    }
    return true;
}

// How far a step may lift a body or leave it short of its path (docs/how-it-works.md, "Energy"). The fast-body hold may leave it short by up to a step's travel, when the fastest point of a part moves further than its core's radius or the part already lies deep. The recovery may lift a landing by as much as a step carries the fastest point, at most the largest of the parts' smallest half-sizes. A scene compared with its start is allowed the most that any of its steps was.
float travelOf(
    const Body& began,
    const Body& ended,
    const std::vector<Part>& parts,
    float speed,
    float deep,
    float dt
) {
    const float moved = std::max(fastestOf(began, parts), fastestOf(ended, parts)) * dt;
    float held  = 0.0f;
    float least = 0.0f;
    for (uint32_t i = 0; i < began.partCount; ++i) {
        const float own = leastOf(parts[began.firstPart + i]);
        if (moved > CORE_SIZE * own || deep > (1.0f - CORE_SIZE) * own) held = speed * dt;
        least = std::max(least, own);
    }
    return std::max(held, std::min(moved, least));
}

// How much energy a step may add to a body without having made any: what the contact's spring holds at twice the body's sink, the rounding of its height, its turn and its speed, and its weight over travel and one step's fall.
double slackFor(
    const Body& body,
    const std::vector<Part>& parts,
    float pull,
    float base,
    float far,
    float load,
    float travel,
    const StepParams& params,
    int steps
) {
    const float dt = params.dt;
    const double held  = static_cast<double>(travel) + static_cast<double>(pull) * dt * dt;
    const double still = spacingAt(far) / (2.0 * dt);
    // Rounding the turn moves the inertia under the spin. A rounding is less than 5e-8 radians as a root mean square, and the three in each sub-step add up as a random walk. A check in every step meets the walk where it is furthest out, so five of its spreads are allowed.
    const Part* own = parts.data() + body.firstPart;
    const glm::vec3 inertia = MassModel::of(own, body.partCount, bodyBounds(own, body.partCount)).inertia(1.0f);
    const float hardest = std::max({inertia.x, inertia.y, inertia.z});
    const float spread  = hardest - std::min({inertia.x, inertia.y, inertia.z});
    const double roundings = 3.0 * params.subSteps * static_cast<double>(steps);
    const double turned = static_cast<double>(glm::dot(body.angularVelocity, body.angularVelocity)) * spread * 5.0 * 5e-8 * std::sqrt(roundings);
    const double sunk = pull * (2.0 * load * sinkOf(pull, params) + std::fabs(base) * 1e-7 + held);
    return body.mass * (sunk + turned + 1.5 * still * still);
}

// How much rounding may change the energy of a moving body in a step, read in a frame that moves at @p frame: half a spacing of each component of its velocity in each sub-step, at the larger of its speeds before and after the step, times its momentum along it in that frame, the rounding of its momentum times the frame's speed, and half a spacing of its height, times its weight, when its speed carries it that far.
double roundedOf(const Body& before, const Body& after, float pull, const StepParams& params, const glm::vec3& frame, int touches) {
    double rounded = 0.0;
    for (int axis = 0; axis < 3; ++axis) {
        const float was     = before.linearVelocity[axis];
        const float is      = after.linearVelocity[axis];
        const float fastest = std::max(std::fabs(was), std::fabs(is));
        const float seen    = std::max(std::fabs(was - frame[axis]), std::fabs(is - frame[axis]));
        rounded += seen * 0.5 * spacingAt(fastest) * params.subSteps;
        // In a moving frame, every rounding of a momentum counts times the frame's speed: by each of the @p touches bodies it may touch, in two passes a sub-step and once with a bounce, at up to the faster end of the step and a lift.
        rounded += std::fabs(frame[axis]) * 0.5 * spacingAt(fastest + MAX_RECOVERY_SPEED) * (2 * params.subSteps + 1) * touches;
    }
    const double height = spacingAt(std::max(std::fabs(before.position.y), std::fabs(after.position.y)));
    const float rising  = std::max(std::fabs(before.linearVelocity.y), std::fabs(after.linearVelocity.y));
    if (rising * params.dt >= 0.5 * height) rounded += pull * 0.5 * height;
    return static_cast<double>(before.mass) * rounded;
}

// The same for a body that a joint holds, whose speed a step changes little, read where it is still.
double roundedOf(const Body& body, float pull, const StepParams& params) {
    return roundedOf(body, body, pull, params, glm::vec3(0.0f), 0);
}

// How much energy the rounding of positions may give a body that a joint holds: a speed of one float spacing a step, which adds up as the square root of the steps, one spacing of height, and the speed at which the spring closes that spacing.
double jostledOf(const Body& body, float reach, float pull, const World& world, int steps) {
    const float dt = world.params.dt;
    const glm::vec3 place = glm::abs(body.position) + glm::vec3(reach);
    const double spacing = spacingAt(std::max({place.x, place.y, place.z}));
    const double walks   = std::sqrt(static_cast<double>(steps));
    const double walked  = glm::length(body.linearVelocity) * spacing / dt * walks;
    const double closing = spacing * softOf(JOINT_HERTZ, JOINT_DAMPING, world).closing();
    return body.mass * (walked + pull * spacing + 0.5 * closing * closing);
}

// A sub-step updates the velocity first and then moves the body at it, so bodies that rise lie half a sub-step's travel above where their energy would put them, and falling ones as far below. This sums their weight times that distance (the modified energy of symplectic Euler: Hairer, Lubich and Wanner, "Geometric Numerical Integration", IX.3).
double offsetOf(const World& world, const std::vector<uint32_t>& ids, float pull) {
    double offset = 0.0;
    for (const uint32_t k : ids) offset += static_cast<double>(world.bodies[k].mass) * pull * world.bodies[k].linearVelocity.y;
    return 0.5 * subStepOf(world) * offset;
}

// How much energy the joints' springs may give while they close the gaps they were handed: at most what each holds when stretched by its gap, half the pair's reduced mass times the square of its rate times the gap.
double handedOf(const World& world) {
    const float rate = springRate(JOINT_HERTZ, subStepOf(world));
    const auto massOf = [&](uint32_t body) {
        if (body == NO_BODY || world.bodies[body].motion != Motion::Dynamic) return 0.0;
        return static_cast<double>(world.bodies[body].mass);
    };
    double handed = 0.0;
    for (const Joint& joint : world.joints) {
        const Body& a = world.bodies[joint.bodyA];
        const glm::vec3 at = a.position + a.rotation * joint.anchor;
        glm::vec3 to = joint.fixedPosition + joint.fixedRotation * joint.connectedAnchor;
        if (joint.bodyB != NO_BODY) {
            const Body& b = world.bodies[joint.bodyB];
            to = b.position + b.rotation * joint.connectedAnchor;
        }
        // A rod without a set length takes the one of the first step, so it is handed no gap.
        const float apart = glm::length(to - at);
        float length = apart;
        if (joint.distance >= 0.0f) length = joint.distance;
        else if (joint.resolvedDistance >= 0.0f) length = joint.resolvedDistance;
        const float gap = joint.type == JointType::Distance ? std::fabs(apart - length) : apart;
        // The mass is the body's own when only one of the two can move, and their reduced mass when both can.
        const double massA   = massOf(joint.bodyA);
        const double massB   = massOf(joint.bodyB);
        const double reduced = massA * massB > 0.0 ? massA * massB / (massA + massB) : massA + massB;
        const double closing = static_cast<double>(gap) * rate;
        handed += 0.5 * reduced * closing * closing;
    }
    return handed;
}

std::string unfitOf(const World& world) {
    const Unfit step = unfit(world.params);
    if (step != Unfit::None) return std::string("the step: ") + said(step);
    for (const Body& body : world.bodies) {
        const Unfit why = unfit(body, world.parts, world.params);
        if (why != Unfit::None) return std::string("a body: ") + said(why);
    }
    for (const Joint& joint : world.joints) {
        const Unfit why = unfit(joint, world.bodies, world.parts);
        if (why != Unfit::None) return std::string("a joint: ") + said(why);
    }
    return std::string();
}

// Why a body that a step carried out of the domain can no longer be stepped; empty when it can. Only a body that fell off the world, or that a strike flung past MAX_SPEED, is its caller's to leave out.
std::string leftOf(const World& world, uint32_t index, bool flung) {
    const Unfit why = unfit(world.bodies[index], world.parts, world.params);
    if (why == Unfit::None) return std::string();
    if (why == Unfit::PastExtent || (flung && why == Unfit::TooFast)) return said(why);
    return std::string("flung out of the domain: ") + said(why);
}

// Add a floor of the given kind (0 a box, 1 a mesh, 2 a height grid) with its top at at.y, reaching half each way from at, with its seams cell apart. Returns it as the scene's own shape.
Solid floorOf(
    World& world,
    std::deque<HeightGrid>& grids,
    int kind,
    const glm::vec3& at,
    float half,
    float& cell,
    float thickness
) {
    Body body;
    body.motion = Motion::Static;
    Part part;
    if (kind == 0) {
        body.position = at - glm::vec3(0.0f, thickness, 0.0f);
        part          = boxPart(glm::vec3(half, thickness, half));
        world.add(body, {part});
        return solidOf(body, part);
    }
    if (kind == 1) {
        const int cells = std::max(1, std::min(64, static_cast<int>(2.0f * half / cell)));
        cell = 2.0f * half / static_cast<float>(cells);
        world.meshes.push_back(gridMesh(2.0f * half, cells));
        part.shape = Shape::Triangles;
        part.mesh  = &world.meshes.back();
    } else {
        const int squares = std::max(1, std::min(64, static_cast<int>(2.0f * half / cell)));
        const uint32_t resolution = static_cast<uint32_t>(squares + 1);
        cell = 2.0f * half / static_cast<float>(squares);
        grids.emplace_back(std::vector<float>(resolution * resolution, 0.0f), resolution, cell);
        part.shape = Shape::HeightGrid;
        part.grid  = &grids.back();
    }
    body.position = at;
    world.add(body, {part});
    return faceOf(at, half);
}

// Where the scene is placed: at the world's origin, or as near a corner of the world as its size across, above and below allows.
glm::vec3 placeOf(Draw& draw, float across, float above, float below) {
    if (draw.chance(0.5f)) return glm::vec3(0.0f);
    const float x = draw.pick({-1.0f, 1.0f});
    const float y = draw.pick({-1.0f, 0.0f, 1.0f});
    const float z = draw.pick({-1.0f, 1.0f});
    const float top    = MAX_EXTENT - above;
    const float bottom = below - MAX_EXTENT;
    const float high   = bottom > top ? 0.0f : glm::clamp(y > 0.0f ? top : y < 0.0f ? bottom : 0.0f, bottom, top);
    return glm::vec3(x * std::max(0.0f, MAX_EXTENT - across), high, z * std::max(0.0f, MAX_EXTENT - across));
}

// Draw the gravity of a scene and the length of its steps, and set its sub-steps.
void pullOf(Draw& draw, const Drawn& drawn, World& world, float& pull) {
    world.params.subSteps = drawn.subSteps;
    pull                 = draw.pick({9.81f, MAX_ACCELERATION, 1.0f});
    world.params.gravity = glm::vec3(0.0f, -pull, 0.0f);
    world.params.dt      = draw.pick(
        {MAX_DT, 1.0f / 64.0f, 1.0f / 120.0f, 1.0f / 240.0f, 1.0f / 480.0f, 1.0f / 1000.0f}
    );
}

// Draw a scene's surfaces, the default values among them.
Surface surfaceOf(Draw& draw) {
    Surface surface;
    surface.friction    = draw.pick({0.0f, 0.02f, 0.5f, 0.9f, 2.0f});
    surface.restitution = draw.pick({0.0f, 0.2f, 0.5f, 0.95f, 1.0f});
    surface.undamped    = draw.chance(0.5f);
    return surface;
}

// Counts the scenes of a kind.
struct Tally {
    int failed = 0;  ///< Scenes that failed a check
    int left   = 0;  ///< Scenes in which a body fell off the world, or was flung past MAX_SPEED where a strike may do that
    int awake  = 0;  ///< Scenes still moving at their end, so that nothing was checked at rest
    int scenes = 0;  ///< Scenes run

    void end(const std::string& scene, const std::string& broke) {
        ++scenes;
        if (broke.empty()) return;
        ++failed;
        std::printf("FAIL %s: %s\n", scene.c_str(), broke.c_str());
    }

    void report(const char* kind) const {
        std::printf(
            "%s: %d scenes, %d failed, %d left the domain, %d still moving at the end\n",
            kind,
            scenes,
            failed,
            left,
            awake
        );
    }
};

// The parts of a dropped body: one, or two or three placed around its origin like a dumbbell, an L or a table.
std::vector<Part> dropParts(Draw& draw, float least) {
    const Form form = draw.pick({Form::Box, Form::Ball, Form::Capsule});
    Part first = partOf(draw, form, least, 300.0f);
    fitSpread(first);
    if (!draw.chance(0.25f)) return {first};
    std::vector<Part> parts = {first};
    const int more = draw.pick({1, 2});
    for (int i = 0; i < more; ++i) {
        const float size = least * draw.pick({1.0f, 0.5f, 2.0f});
        Part next = partOf(
            draw,
            draw.pick({Form::Box, Form::Ball, Form::Capsule}),
            std::max(MIN_SIZE, size),
            3.0f * least
        );
        const glm::vec3 way = draw.direction();
        const float apart   = draw.between(0.3f, 1.0f);
        next.center = way * (reachOf(first) + reachOf(next)) * apart;
        if (reachOf(next) <= 300.0f) parts.push_back(next);
    }
    Body body;
    body.partCount = static_cast<uint32_t>(parts.size());
    return unfit(body, parts, StepParams{}) != Unfit::None ? std::vector<Part>{first} : parts;
}

} // namespace

TEST("a body of any shape dropped anywhere in the world does not pass through the floor or stay deep in it, and gains no energy") {
    Tally tally;
    // Kept: a body that lands 52 cm deep and stays deep for longer than SLEEP_DELAY while it is lifted out (liftTime).
    for (const Drawn& drawn : seeds({{1993}})) {
        const uint32_t seed = drawn.seed;
        Draw draw(seed);
        World world;
        std::deque<HeightGrid> grids;
        float pull = 0.0f;
        pullOf(draw, drawn, world, pull);

        const float least = draw.pick(
            {MIN_SIZE, MIN_SIZE * 1.05f, draw.between(MIN_SIZE, 0.1f), draw.between(0.1f, 2.0f), draw.between(2.0f, 100.0f)}
        );
        const std::vector<Part> parts = dropParts(draw, least);
        const float reach = reachOf(parts);

        const int floorKind = draw.pick({0, 1, 2});
        float cell = draw.pick({least, 2.0f * reach, draw.between(least, 4.0f * reach)});
        const float half  = std::min(std::max(4.0f * reach, 2.0f * cell), 0.4f * MAX_EXTENT);
        const float thick = floorKind == 0 ? draw.pick({MIN_SIZE, 1.0f, half}) : 0.0f;
        const glm::vec3 at = placeOf(draw, half + reach, 4.0f * reach + 10.0f, 2.0f * thick + 1.0f);
        const Solid floor = floorOf(world, grids, floorKind, at, half, cell, thick);

        // Laid flat, tilted slightly off flat, or turned any way; dropped from touching the floor or from up to its own height; over a corner of a seam, on a seam, or anywhere on the floor.
        const glm::quat lay = draw.pick({glm::quat(1, 0, 0, 0), turnOf(glm::half_pi<float>(), glm::vec3(0, 0, 1))});
        const float tilt = draw.pick({0.0f, 1e-6f, 1e-3f, 0.05f, draw.between(0.0f, glm::pi<float>())});
        const glm::vec3 axis = draw.direction();
        const float yaw = draw.between(0.0f, glm::two_pi<float>());
        const glm::quat turn = glm::normalize(turnOf(yaw, glm::vec3(0, 1, 0)) * turnOf(tilt, axis) * lay);
        const float gap    = draw.pick({0.0f, least * 0.1f, draw.between(0.0f, std::min(reach, 5.0f))});
        const float within = std::max(0.0f, half - reach);
        const float overX  = glm::clamp(
            draw.pick({0.0f, cell, 0.5f * cell, draw.between(-cell, cell)}),
            -within,
            within
        );
        const float overZ = glm::clamp(draw.pick({0.0f, cell, draw.between(-cell, cell)}), -within, within);

        Body body;
        body.rotation = turn;
        body.mass     = draw.pick({MIN_MASS, 1.0f, MAX_MASS, draw.between(0.01f, 1000.0f)});
        const AABB placed = transform(
            glm::mat3_cast(turn),
            glm::vec3(0.0f),
            bodyBounds(parts.data(), static_cast<uint32_t>(parts.size()))
        );
        body.position = at + glm::vec3(overX, gap - placed.min.y, overZ);
        const Surface surface = surfaceOf(draw);
        surface.onto(body);
        surface.onto(world[0]);
        const uint32_t index = world.add(body, parts);

        const std::string scene = say(
            "drop seed %u: %s mass %g, %s floor %g across at (%g %g %g) cells %g, tilt %g gap %g, friction %g restitution %g%s, pull %g dt %g at %d sub-steps",
            seed,
            describe(parts).c_str(),
            body.mass,
            floorKind == 0 ? "box" : floorKind == 1 ? "mesh" : "grid",
            2.0f * half,
            at.x,
            at.y,
            at.z,
            cell,
            tilt,
            gap,
            surface.friction,
            surface.restitution,
            surface.undamped ? " undamped" : "",
            pull,
            world.params.dt,
            world.params.subSteps
        );

        // Enough steps to fall from where it was let go and then come to rest.
        const float far    = std::max({std::fabs(at.x), std::fabs(at.y), std::fabs(at.z)}) + reach;
        const double start = stateOf(world[index], world.parts, pull, at.y).energy;
        const float lever  = leverOf(world[index], world.parts);
        const float fall   = std::sqrt(2.0f * (gap + reach) / pull);
        const int steps    = static_cast<int>(std::min(fall + 4.0f, 12.0f) / world.params.dt);
        std::string broke  = unfitOf(world);
        if (!broke.empty()) broke = "the scene is unfit: " + broke;
        bool left = false;
        // The body may lie deeper than it may at rest, plus what one that is still settling may have left, only for as long as the recovery needs to lift its deepest landing and it needs to fall asleep. One that stays deeper for longer is stuck.
        const float rest     = restingFor(pull, lever, far, world);
        const float settling = rest + SLEEP_SPEED / contactLift(world).rate;
        const float sunk     = lever * sinkOf(pull, world.params);
        float deepFor = 0.0f;
        float landed  = 0.0f;
        double rounded = 0.0;
        float kept = 0.0f;
        int s = 0;
        for (; s < steps && broke.empty(); ++s) {
            const std::string out = s > 0 ? leftOf(world, index, false) : std::string();
            if (out.rfind("flung", 0) == 0) broke = say("step %d: %s", s, out.c_str());
            if (!out.empty()) {
                left = true;
                break;
            }
            const Body began  = world[index];
            const float speed = stateOf(began, world.parts, pull, at.y).speed;
            const float deep  = depthIn(solidsOf(world, index), floor);
            world.step();
            rounded += roundedOf(began, world[index], pull, world.params, glm::vec3(0.0f), 0);
            kept                = std::max(kept, travelOf(began, world[index], world.parts, speed, deep, world.params.dt));
            const double most   = start + rounded + slackFor(began, world.parts, pull, at.y, far, lever, kept, world.params, s + 1);
            const double energy = stateOf(world[index], world.parts, pull, at.y).energy;
            const float now     = depthIn(solidsOf(world, index), floor);
            deepFor = now > settling ? deepFor + world.params.dt : 0.0f;
            landed  = deepFor > 0.0f ? std::max(landed, now) : 0.0f;
            const float lifted = liftTime(landed, settling, sunk, contactLift(world));
            if (!finite(world[index])) broke = "not finite";
            else if (energy > most) broke = say("energy %g, past %g", energy, most);
            else if (deepFor > SLEEP_DELAY + lifted) {
                broke = say("%g deep for %g s, past %g, landed %g deep", now, deepFor, settling, landed);
            }
            else broke = partInside(solidsOf(world, index), floor, "the floor");
            if (!broke.empty()) broke = say("step %d: %s", s, broke.c_str());
        }
        tally.left += left ? 1 : 0;
        // A body may roll forever on a level floor, and a tall one may still be falling over, so only what came to rest is checked at rest.
        const bool resting = restingAt(world[index]);
        if (s == steps && !resting) {
            ++tally.awake;
            if (saying()) std::printf("AWAKE %s\n", scene.c_str());
        }
        const float deep = depthIn(solidsOf(world, index), floor);
        const float slept = rest + sleptLifting(world, 1.0f);
        if (saying() && s == steps && resting) std::printf("REST %g of %g %s\n", deep, slept, scene.c_str());
        if (broke.empty() && s == steps && resting && deep > slept) broke = say("at rest %g deep, past %g", deep, slept);
        tally.end(scene, broke);
    }
    tally.report("drop");
    CHECK(tally.failed == 0);
}

TEST("a body as fast as MAX_SPEED never ends a step with its center past the surface it hit, is not held in place and gains no energy") {
    Tally tally;
    // Kept: a plank that grazes a mesh at 50 m/s. The friction it carries into the move must first be cut to the cone of the push it has by then (fitCone).
    for (const Drawn& drawn : seeds({{2028}})) {
        const uint32_t seed = drawn.seed;
        Draw draw(seed + 0x10000u);
        World world;
        std::deque<HeightGrid> grids;
        float pull = 0.0f;
        pullOf(draw, drawn, world, pull);
        if (draw.chance(0.3f)) {
            pull                 = 0.0f;
            world.params.gravity = glm::vec3(0.0f);
        }

        const Form form   = draw.pick({Form::Box, Form::Ball, Form::Capsule});
        const float least = draw.pick(
            {MIN_SIZE, MIN_SIZE * 1.05f, draw.between(MIN_SIZE, 0.1f), draw.between(0.1f, 2.0f)}
        );
        Part part = partOf(draw, form, least, 10.0f);
        fitSpread(part);
        const float reach = reachOf(part);

        // What the body meets reaches across the world: a slab, a mesh, a grid, or a log across its path. It is static, or kinematic and at rest, or moved by its caller toward the body.
        const int barrier = draw.pick({0, 1, 2, 3});
        const float span    = MAX_EXTENT - 1.0f;
        const float thick   = draw.pick({MIN_SIZE, 1.0f});
        const float logR    = draw.pick({MIN_SIZE, 1.0f, 50.0f});
        const float run     = 0.5f;
        const float heading = draw.between(0.0f, glm::two_pi<float>());
        const glm::vec2 headingCs = cosSinOf(heading);
        const glm::vec3 along(headingCs.x, 0.0f, headingCs.y);
        Body wall;
        wall.motion = draw.chance(0.4f) ? Motion::Kinematic : Motion::Static;
        // Slowly enough to stay in the world for the run.
        const float push = wall.motion == Motion::Kinematic ? draw.pick({0.0f, 1.0f, 10.0f, 100.0f}) : 0.0f;
        float cell = span / 32.0f;
        if (barrier == 3) {
            // The log lies square to the path with its top at y = 0.
            wall.position       = glm::vec3(0.0f, -logR, 0.0f);
            wall.rotation       = turnOf(glm::half_pi<float>(), along);
            wall.linearVelocity = -along * push;
            world.add(wall, {capsulePart(logR, span - logR - 1.0f - push * run)});
        } else if (barrier == 0) {
            wall.position       = glm::vec3(0.0f, -thick, 0.0f);
            wall.linearVelocity = glm::vec3(0.0f, push, 0.0f);
            world.add(wall, {boxPart(glm::vec3(span, thick, span))});
        } else {
            floorOf(world, grids, barrier, glm::vec3(0.0f), span * 0.999f, cell, 0.0f);
            world[0].motion         = wall.motion;
            world[0].linearVelocity = glm::vec3(0.0f, push, 0.0f);
        }

        // The body's fastest point moves at up to MAX_SPEED, less what gravity can add over the run and less the barrier's push.
        const float budget = draw.pick({0.9999f, 0.98f, 0.5f, 0.05f, 0.005f}) * (MAX_SPEED - pull * run - push);
        const float share = draw.pick({1.0f, 0.9f, 0.5f, 0.0f});
        const glm::vec3 spinAxis = draw.direction();
        const float angle = draw.pick(
            {glm::half_pi<float>(), 1e-3f, 1e-2f, 0.1f, draw.between(0.0f, glm::half_pi<float>())}
        );
        const glm::vec2 angleCs = cosSinOf(angle);
        const glm::vec3 heading3 = along * angleCs.x - glm::vec3(0.0f, angleCs.y, 0.0f);
        const float speed = budget * share;

        Body body;
        body.rotation       = draw.turn();
        body.mass           = draw.pick({MIN_MASS, 1.0f, MAX_MASS});
        body.restitution    = draw.pick({0.0f, 0.2f, 0.95f, 1.0f});
        body.friction       = draw.pick({0.0f, 0.5f, 2.0f});
        body.linearVelocity = heading3 * speed;
        // The straight path of its center crosses the top of the surface halfway through the run, and starts no lower than the body's own reach above it.
        const float rise = std::max(angleCs.y * speed * run * 0.5f, reach * 1.01f + MIN_SIZE);
        body.position = -along * (angleCs.x * speed * run * 0.5f) + glm::vec3(0.0f, rise, 0.0f);
        const uint32_t index = world.add(body, {part});
        // It spins as fast as keeps its fastest point within that speed.
        float low  = 0.0f;
        float high = budget / leastOf(part);
        for (int i = 0; i < 60; ++i) {
            const float mid = 0.5f * (low + high);
            world[index].angularVelocity = spinAxis * mid;
            if (fastestOf(world[index], world.parts) <= budget) low = mid;
            else high = mid;
        }
        world[index].angularVelocity = spinAxis * low;

        const std::string scene = say(
            "fast seed %u: %s mass %g restitution %g, at %g m/s spin %g rad/s (fastest %g), %g rad off the surface, into a %s %s (thick %g, log radius %g) pushed at %g, pull %g dt %g at %d sub-steps",
            seed,
            describe(part).c_str(),
            body.mass,
            body.restitution,
            speed,
            low,
            fastestOf(world[index], world.parts),
            angle,
            wall.motion == Motion::Static ? "static" : "kinematic",
            barrier == 0 ? "slab" : barrier == 1 ? "mesh" : barrier == 2 ? "grid" : "log",
            thick,
            logR,
            push,
            pull,
            world.params.dt,
            world.params.subSteps
        );
        const int steps   = static_cast<int>(run / world.params.dt);
        std::string broke = unfitOf(world);
        if (!broke.empty()) broke = "the scene is unfit: " + broke;
        bool left = false;
        int still = 0;
        for (int s = 0; s < steps && broke.empty(); ++s) {
            // A step may fling the body past MAX_SPEED, because a rod struck at one end turns faster than it came. From there on the domain makes no promise about it.
            if (s > 0 && !leftOf(world, index, true).empty()) {
                left = true;
                break;
            }
            // The caller moves the barrier by its velocity to where this step's move ends.
            world[0].position += world[0].linearVelocity * world.params.dt;
            // Each step is compared with the one before it, because a step's travel counts again at every bounce. A barrier that its caller moves also does work on the body.
            const State before = stateOf(world[index], world.parts, pull, 0.0f);
            const Body was = world[index];
            const glm::vec3 wasOff = was.position - world[0].position;
            const float deep = depthIn(
                solidsOf(world, index),
                barrier == 0 || barrier == 3 ? solidOf(world[0], world.parts[0]) : faceOf(world[0].position, span * 0.999f)
            );
            world.step();
            const float travel = travelOf(was, world[index], world.parts, before.speed, deep, world.params.dt);
            const double most = push > 0.0f ? 1e300 : before.energy + slackFor(was, world.parts, pull, 0.0f, MAX_EXTENT, 1.0f, travel, world.params, 1);
            const double energy = stateOf(world[index], world.parts, pull, 0.0f).energy;
            const std::vector<Solid> solids = solidsOf(world, index);
            Body against = world[index];
            against.linearVelocity -= world[0].linearVelocity;
            const bool unmoved = against.position - world[0].position == wasOff && against.rotation == was.rotation;
            still = unmoved && fastestOf(against, world.parts) > SLEEP_SPEED ? still + 1 : 0;
            if (!finite(world[index])) {
                broke = "not finite";
            } else if (still > MOST_STILL) {
                broke = say(
                    "held still %d steps while its fastest point moves at %g m/s",
                    still,
                    fastestOf(against, world.parts)
                );
            } else if (energy > most) {
                broke = say("energy %g, past %g", energy, most);
            } else if (barrier == 3) {
                broke = partInside(solids, solidOf(world[0], world.parts[0]), "the log");
            } else {
                // Past the front means below the top of a slab or below a level face, anywhere along it.
                const float top = barrier == 0 ? world[0].position.y + thick : world[0].position.y;
                for (const Solid& own : solids) {
                    if (broke.empty() && own.center.y <= top) broke = say("a part's center %g past the surface %g", own.center.y, top);
                }
            }
            if (!broke.empty()) broke = say("step %d: %s", s, broke.c_str());
        }
        tally.left += left ? 1 : 0;
        tally.end(scene, broke);
    }
    tally.report("fast");
    CHECK(tally.failed == 0);
}

TEST("a body that rests on a lighter or a heavier one, or between two logs, does not stay too deep and gains no energy") {
    skipSanitized();
    Tally tally;
    // Kept: 3613, a body that lands 41 cm deep in the one below and stays deep for longer than SLEEP_DELAY (liftTime). 594, a capsule of 900,000 tonnes on a box 27 times as light, flung at 17 m/s if a contact keeps the speed other pushes gave it as its own spring's lift (keepLift).
    for (const Drawn& drawn : seeds({{3613}, {594, 64}})) {
        const uint32_t seed = drawn.seed;
        Draw draw(seed + 0x20000u);
        World world;
        float pull = 0.0f;
        pullOf(draw, drawn, world, pull);
        const float sink = sinkOf(pull, world.params);
        const Surface surface = surfaceOf(draw);

        // A load of R times the weight of the body that carries it sinks both (1 + R) times as far, and each part is at least four times as thick as that.
        const bool cradle = draw.chance(0.5f);
        const float ratio = cradle ? 0.0f : draw.pick(
            {1.0f, MAX_CONTACT_LOAD, 1.0f / MAX_CONTACT_LOAD, draw.between(1.0f, MAX_CONTACT_LOAD)}
        );
        float load = 1.0f + ratio;
        const float floorSize = std::max(MIN_SIZE, 4.0f * load * sink);
        const Form topForm = draw.pick({Form::Box, Form::Ball, Form::Capsule});
        const float topLeast = draw.pick(
            {floorSize, floorSize * 1.05f, draw.between(floorSize, 0.5f), draw.between(0.5f, 3.0f)}
        );
        Part top = partOf(draw, topForm, std::max(topLeast, floorSize), 20.0f);
        fitSpread(top);
        const float topReach = reachOf(top);
        // Along X, then turned about Y from the long axis of what it lies on: not at all, very slightly, by a little less or more than three degrees, by ten, across it, or by any angle.
        const float across = draw.pick(
            {0.0f, 1e-6f, 1e-3f, 0.0506f, 0.0541f, 0.17f, glm::half_pi<float>(), draw.between(0.0f, glm::pi<float>())}
        );
        const glm::quat lay     = turnOf(glm::half_pi<float>(), glm::vec3(0, 0, 1));
        const glm::quat topTurn = glm::normalize(turnOf(across, glm::vec3(0, 1, 0)) * lay);
        const AABB topBound     = transform(glm::mat3_cast(topTurn), glm::vec3(0.0f), partBounds(top));

        std::string what;
        uint32_t lower = NO_BODY;
        float base     = 0.0f;
        float logAxis  = 0.0f;
        float reach    = 0.0f;
        float grip     = 0.0f;
        bool locked    = false;
        glm::vec3 at   = glm::vec3(0.0f);
        std::vector<Solid> holders;
        Solid ground;
        Body upper;
        upper.rotation = topTurn;
        surface.onto(upper);
        if (cradle) {
            // Two static logs lie side by side along X, as long as the world allows, with a gap that the upper part spans.
            float logR  = draw.pick({MIN_SIZE, draw.between(MIN_SIZE, 1.0f), draw.between(1.0f, 50.0f)});
            float apart = std::min(draw.pick({0.0f, 0.5f, 0.9f}) * leastOf(top), 0.9f * topReach);
            // A body in the groove rests on two contacts, each leaning by theta off upright and each carrying 1 / (2 cos theta) of its weight. MAX_CONTACT_LOAD limits that load too.
            Body lone;
            lone.partCount = 1;
            const float round = leastOf(top);
            const float most  = std::min(MAX_CONTACT_LOAD, round / (4.0f * sink * leverOf(lone, {top})));
            const auto wedge = [&] {
                const float lean = (logR + 0.5f * apart) / (logR + round);
                return 0.5f / std::sqrt(std::max(1e-12f, 1.0f - lean * lean));
            };
            for (int i = 0; i < 40 && wedge() > most; ++i) {
                apart *= 0.5f;
                logR = std::max(MIN_SIZE, logR * 0.7f);
            }
            load    = wedge();
            logAxis = logR + 0.5f * apart;
            const float logHH = draw.pick(
                {std::max(4.0f * topReach, 1.0f), draw.between(4.0f * topReach + 1.0f, 300.0f), MAX_EXTENT - logR - 2.0f * topReach - 2.0f}
            );
            at = placeOf(
                draw,
                2.0f * logR + 2.0f * topReach + 1.0f,
                2.0f * (logR + topReach) + 1.0f,
                2.0f * logR + 1.0f
            );
            at.x = 0.0f;
            const float alongLog = draw.pick({0.0f, 0.37f, 0.71f}) * (logHH - 2.0f * topReach);
            Body log;
            log.motion = Motion::Static;
            surface.onto(log);
            log.rotation = turnOf(glm::half_pi<float>(), glm::vec3(0, 0, 1));
            for (const float side : {-1.0f, 1.0f}) {
                log.position = at + glm::vec3(0.0f, 0.0f, side * (logR + apart * 0.5f));
                world.add(log, {capsulePart(logR, logHH)});
                holders.push_back(solidOf(log, capsulePart(logR, logHH)));
            }
            // Set where it first touches the logs on its way down. Dropped into a narrow groove, it would wedge itself deeper than its weight does.
            float low  = at.y;
            float high = at.y + logR - topBound.min.y;
            for (int i = 0; i < 48; ++i) {
                const float mid = 0.5f * (low + high);
                Body probe = upper;
                probe.position = glm::vec3(at.x + alongLog, mid, at.z);
                const Solid placed = solidOf(probe, top);
                if (std::max(depthIn(placed, holders[0]), depthIn(placed, holders[1])) >= 0.0f) low = mid;
                else high = mid;
            }
            upper.position = glm::vec3(at.x + alongLog, high + draw.pick({0.0f, 0.1f * leastOf(top)}), at.z);
            base           = at.y;
            // Where friction is strong enough the contacts' push cannot lift the body, and it stays as deep as it landed (docs/how-it-works.md, "Why these limits", a wedge).
            const float upright = 1.0f / (2.0f * load);
            reach  = logR + round;
            grip   = std::sqrt(upper.friction * log.friction);
            locked = upright < std::sqrt(1.0f - upright * upright) * grip;
            what = say(
                "a cradle of logs radius %g half-length %g, %g apart at (%g %g %g), load %g%s",
                logR,
                logHH,
                apart,
                at.x,
                at.y,
                at.z,
                load,
                locked ? " locked" : ""
            );
        } else {
            // A box on a box floor, wide enough to hold what lies on it.
            const float lowLeast = draw.pick({floorSize, draw.between(floorSize, 0.5f), draw.between(0.5f, 3.0f)});
            const float wide = std::max(lowLeast, topReach * draw.pick({1.0f, 1.5f}));
            const Part low = boxPart(glm::vec3(wide, lowLeast, wide));
            const float floorHalf = 4.0f * wide + 10.0f;
            const Part floorPart = boxPart(glm::vec3(floorHalf, 1.0f, floorHalf));
            at = placeOf(draw, floorHalf, 2.0f * (lowLeast + topReach) + 1.0f, 2.0f);
            Body floorBody;
            floorBody.motion = Motion::Static;
            surface.onto(floorBody);
            floorBody.position = at - glm::vec3(0.0f, 1.0f, 0.0f);
            world.add(floorBody, {floorPart});
            ground = solidOf(floorBody, floorPart);
            // Each body is set slightly into the one below, so that its first step finds the contact. The fast-body hold would not stop it at a Dynamic body.
            const float into = std::max(
                2.0f * spacingAt(
                    std::max({std::fabs(at.x), std::fabs(at.y), std::fabs(at.z)}) + 2.0f * (lowLeast + topReach)
                ),
                0.5f * sink
            );
            Body bearing;
            surface.onto(bearing);
            bearing.mass     = draw.pick({1.0f, MIN_MASS * MAX_CONTACT_LOAD, MAX_MASS / MAX_CONTACT_LOAD});
            bearing.position = at + glm::vec3(0.0f, lowLeast - into, 0.0f);
            lower            = world.add(bearing, {low});
            upper.mass       = bearing.mass * ratio;

            const float off = draw.pick({0.0f, 1e-6f, draw.between(-0.5f, 0.5f) * (wide - topReach * 0.5f)});
            upper.position = at + glm::vec3(off, 2.0f * (lowLeast - into) - topBound.min.y, 0.0f);
            base           = at.y;
            what = say(
                "on a %s of mass %g at (%g %g %g), ratio %g",
                describe(low).c_str(),
                bearing.mass,
                at.x,
                at.y,
                at.z,
                ratio
            );
        }
        if (cradle) upper.mass = draw.pick({MIN_MASS, 1.0f, MAX_MASS});
        const uint32_t index = world.add(upper, {top});

        const std::string scene = say(
            "stack seed %u: %s mass %g turned %g, %s, friction %g restitution %g%s, pull %g dt %g at %d sub-steps",
            seed,
            describe(top).c_str(),
            upper.mass,
            across,
            what.c_str(),
            surface.friction,
            surface.restitution,
            surface.undamped ? " undamped" : "",
            pull,
            world.params.dt,
            world.params.subSteps
        );
        std::vector<uint32_t> moving = {index};
        if (lower != NO_BODY) moving.push_back(lower);
        // What each body carries at its lightest point, as a multiple of its own weight. On a box the upper one's contact also gives way by the lower one's share, because its two masses act in series.
        const float upperLever = leverOf(world[index], world.parts);
        const float lowerLever = lower == NO_BODY ? 0.0f : leverOf(world[lower], world.parts);
        const auto borne = [&](uint32_t k) {
            if (cradle) return load * upperLever;
            return k == index ? upperLever + ratio * lowerLever : (1.0f + ratio) * lowerLever;
        };
        double start = 0.0;
        for (const uint32_t k : moving) start += stateOf(world[k], world.parts, pull, base).energy;
        const float far   = std::max({std::fabs(at.x), std::fabs(at.y), std::fabs(at.z)}) + topReach;
        const int steps   = static_cast<int>(5.0f / world.params.dt);
        std::string broke = unfitOf(world);
        if (!broke.empty()) broke = "the scene is unfit: " + broke;
        // What holds each body. The fast-body hold stops a body only at those that no contact pushes.
        const auto underOf = [&](uint32_t k) {
            if (cradle) return holders;
            return k == lower ? std::vector<Solid>{ground} : std::vector<Solid>{solidsOf(world, lower)[0], ground};
        };
        const auto deepIn = [&](uint32_t k, const std::vector<Solid>& under) {
            float deep = -INFINITY;
            for (const Solid& holder : under) deep = std::max(deep, depthIn(solidsOf(world, k), holder));
            return deep;
        };
        bool left = false;
        // How deep a body may rest: twice its sink under its load in what holds it. In a cradle, friction holds back the part of the contacts' push that would slide it up and out, so a body that landed deeper rests where what is left of the push carries its weight, but no deeper than it landed.
        std::vector<float> landing(moving.size(), 0.0f);
        std::vector<float> kept(moving.size(), 0.0f);
        const auto restOf = [&](uint32_t k, float deep) {
            const float most = restingFor(pull, borne(k), far, world);
            if (!cradle) return most;
            const float lean  = std::min(1.0f, logAxis / std::max(reach - std::max(deep, 0.0f), logAxis));
            const float lifts = std::sqrt(1.0f - lean * lean) - lean * grip;
            const float held  = locked || lifts <= 0.0f ? INFINITY : restingFor(pull, 0.5f / lifts * upperLever, far, world);
            return std::max(most, std::min(held, most + landing[0]));
        };
        // A body may lie deeper than it may rest, plus what one still settling may have left, only for as long as the recovery needs to lift its deepest landing and it needs to fall asleep. One that stays deeper for longer is stuck.
        std::vector<float> deepFor(moving.size(), 0.0f);
        std::vector<float> landed(moving.size(), 0.0f);
        double rounded = 0.0;
        int s = 0;
        for (; s < steps && broke.empty(); ++s) {
            for (const uint32_t k : moving) {
                const std::string out = s > 0 ? leftOf(world, k, false) : std::string();
                if (out.rfind("flung", 0) == 0 && broke.empty()) broke = say("step %d: %s", s, out.c_str());
                left = left || !out.empty();
            }
            if (left) break;
            std::vector<Body> began;
            std::vector<float> deep;
            for (size_t i = 0; i < moving.size(); ++i) {
                const uint32_t k = moving[i];
                began.push_back(world[k]);
                deep.push_back(deepIn(k, cradle ? holders : std::vector<Solid>{ground}));
                landing[i] = std::max(
                    landing[i],
                    std::min(
                        fastestOf(world[k], world.parts) * world.params.dt,
                        leastOf(world.parts[world[k].firstPart])
                    )
                );
            }
            world.step();
            for (size_t i = 0; i < moving.size(); ++i) rounded += roundedOf(began[i], world[moving[i]], pull, world.params, glm::vec3(0.0f), 0);
            double most   = start + rounded;
            double energy = 0.0;
            for (size_t i = 0; i < moving.size(); ++i) {
                const uint32_t k   = moving[i];
                const float speed  = stateOf(began[i], world.parts, pull, base).speed;
                kept[i] = std::max(kept[i], travelOf(began[i], world[k], world.parts, speed, deep[i], world.params.dt));
                most += slackFor(
                    began[i],
                    world.parts,
                    pull,
                    base,
                    far,
                    borne(k),
                    kept[i],
                    world.params,
                    s + 1
                );
                if (broke.empty() && !finite(world[k])) broke = "not finite";
                energy += stateOf(world[k], world.parts, pull, base).energy;
            }
            if (broke.empty() && energy > most) broke = say("energy %g, past %g", energy, most);
            for (size_t i = 0; i < moving.size() && broke.empty(); ++i) {
                const float now   = deepIn(moving[i], underOf(moving[i]));
                const float rests = restOf(moving[i], now) + SLEEP_SPEED / contactLift(world).rate;
                deepFor[i] = now > rests ? deepFor[i] + world.params.dt : 0.0f;
                landed[i]  = deepFor[i] > 0.0f ? std::max(landed[i], now) : 0.0f;
                const float sunk   = borne(moving[i]) * sinkOf(pull, world.params);
                const float lifted = liftTime(landed[i], rests, sunk, contactLift(world));
                if (deepFor[i] > SLEEP_DELAY + lifted) {
                    broke = say(
                        "body %u %g deep for %g s, past %g, landed %g deep",
                        moving[i],
                        now,
                        deepFor[i],
                        rests,
                        landed[i]
                    );
                }
            }
            const std::vector<Solid> solids = solidsOf(world, index);
            if (cradle) {
                for (const Solid& log : holders) {
                    if (broke.empty()) broke = partInside(solids, log, "a log");
                }
                const float aside = std::fabs(solids[0].center.z - at.z);
                if (broke.empty() && solids[0].center.y <= at.y && aside < logAxis) {
                    broke = say(
                        "its center %g fell between the logs, under their axes %g",
                        solids[0].center.y,
                        at.y
                    );
                }
            } else {
                if (broke.empty()) broke = partInside(solids, solidsOf(world, lower)[0], "the lower body");
                for (const uint32_t k : moving) {
                    if (broke.empty()) broke = partInside(solidsOf(world, k), ground, "the floor");
                }
            }
            if (!broke.empty()) broke = say("step %d: %s", s, broke.c_str());
        }
        tally.left += left ? 1 : 0;
        // A body at rest may lie no deeper than it may rest, plus what its lift may have had left when it fell asleep.
        for (const uint32_t k : moving) {
            const bool resting = restingAt(world[k]);
            if (s == steps && !resting) {
                ++tally.awake;
                if (saying()) std::printf("AWAKE %s: body %u\n", scene.c_str(), k);
            }
            if (s != steps || !resting) continue;
            const float deep = deepIn(k, underOf(k));
            const float most = restOf(k, deep) + sleptLifting(world, cradle || k == lower ? 1.0f : 2.0f);
            if (saying()) std::printf("REST %g of %g %s: body %u\n", deep, most, scene.c_str(), k);
            if (broke.empty() && deep > most) broke = say("body %u at rest %g deep, past %g", k, deep, most);
        }
        tally.end(scene, broke);
    }
    tally.report("stack");
    CHECK(tally.failed == 0);
}

TEST("a body that hangs from a joint gains no energy and does not stretch the joint too far") {
    Tally tally;
    // Kept: 2352, a capsule whose rounding of the turn walks past one spread (slackFor), and 2912, a ball that nothing turns, whose energy must read the same however its rotation is rounded (readingOf).
    for (const Drawn& drawn : seeds({{2352}, {2912}})) {
        const uint32_t seed = drawn.seed;
        Draw draw(seed + 0x30000u);
        World world;
        float pull = 0.0f;
        pullOf(draw, drawn, world, pull);
        if (draw.chance(0.25f)) {
            pull                 = 0.0f;
            world.params.gravity = glm::vec3(0.0f);
        }

        const Form form   = draw.pick({Form::Box, Form::Ball, Form::Capsule});
        const float least = draw.pick(
            {MIN_SIZE, MIN_SIZE * 1.05f, draw.between(MIN_SIZE, 0.1f), draw.between(0.1f, 2.0f)}
        );
        Part part = partOf(draw, form, least, 10.0f);
        fitSpread(part);
        Body body;
        body.mass     = draw.pick({MIN_MASS, 1.0f, MAX_MASS, draw.between(0.01f, 1000.0f)});
        body.rotation = draw.turn();

        // The anchor lies at the body's center, at a corner or an end, or as far off in a drawn direction as MAX_ANCHOR_SPREAD allows.
        const glm::vec3 inertia = MassModel::of(&part, 1, partBounds(part)).inertia(1.0f);
        const glm::vec3 way     = draw.direction();
        const glm::vec3 sq      = way * way;
        const float turnsBy = (sq.y + sq.z) / inertia.x + (sq.x + sq.z) / inertia.y
            + (sq.x + sq.y) / inertia.z;
        const int where = draw.pick({0, 1, 2, 2});
        const float share = draw.pick({0.5f, 0.95f, 0.999f});
        const glm::vec3 corner = part.shape == Shape::Box ? part.halfExtents : glm::vec3(0.0f, part.halfHeight + part.radius, 0.0f);
        glm::vec3 anchor = where == 0 ? glm::vec3(0.0f) : where == 1 ? corner * glm::sign(way + glm::vec3(1e-9f)) : way * std::sqrt(share * MAX_ANCHOR_SPREAD / turnsBy);
        // A rod must be fastened within its body's bound (unfit).
        const bool distance = draw.chance(0.5f);
        if (distance && where == 2) {
            const AABB bound = partBounds(part);
            // Drawn one by one, because the arguments of a call are evaluated in no fixed order.
            const float acrossX = draw.between(0.0f, 1.0f);
            const float acrossY = draw.between(0.0f, 1.0f);
            const float acrossZ = draw.between(0.0f, 1.0f);
            anchor = bound.min + (bound.max - bound.min) * glm::vec3(acrossX, acrossY, acrossZ);
        }
        const float rod = draw.pick({least, 1.0f, 10.0f});
        const glm::vec3 hang = draw.direction();
        // Only so far off that the whole scene has room in the world.
        const float furthest = MAX_EXTENT - 2.0f * rod - 2.0f * reachOf(part) - 1.0f;
        if (glm::length(anchor) > furthest) anchor *= furthest / glm::length(anchor);
        const float arm    = glm::length(anchor);
        const float room   = arm + 2.0f * rod + 2.0f * reachOf(part) + 1.0f;
        const glm::vec3 at = placeOf(draw, room, room, room);

        // The pivot lies at the anchor, or the length of the rod away from it. The body is let go with a swing and a spin that keep its fastest point within MAX_SPEED.
        const float swing    = draw.pick({0.0f, 1.0f, 10.0f});
        const float spin     = draw.pick({0.0f, 1.0f, 5.0f});
        body.position        = at - body.rotation * anchor;
        body.linearVelocity  = draw.direction() * swing;
        body.angularVelocity = draw.direction() * std::min(spin, 0.3f * MAX_SPEED / glm::length(partBounds(part).max));
        const Surface surface = surfaceOf(draw);
        surface.onto(body);
        const uint32_t index = world.add(body, {part});
        Joint joint;
        joint.bodyA         = index;
        joint.bodyB         = NO_BODY;
        joint.anchor        = anchor;
        joint.type          = distance ? JointType::Distance : JointType::Point;
        joint.fixedPosition = distance ? at + hang * rod : at;
        world.joints.push_back(joint);

        const std::string scene = say(
            "hung seed %u: %s mass %g, a %s joint anchored at (%g %g %g), %g off, rod %g, swung %g spun %g%s, pull %g dt %g at %d sub-steps",
            seed,
            describe(part).c_str(),
            body.mass,
            distance ? "distance" : "point",
            anchor.x,
            anchor.y,
            anchor.z,
            arm,
            distance ? rod : 0.0f,
            swing,
            spin,
            surface.undamped ? " undamped" : "",
            pull,
            world.params.dt,
            world.params.subSteps
        );
        const float far     = std::max({std::fabs(at.x), std::fabs(at.y), std::fabs(at.z)}) + room;
        const double start  = stateOf(world[index], world.parts, pull, at.y).energy;
        const double offset = offsetOf(world, {index}, pull);
        const int steps     = static_cast<int>(3.0f / world.params.dt);
        std::string broke   = unfitOf(world);
        if (!broke.empty()) broke = "the scene is unfit: " + broke;
        bool left = false;
        double rounded = 0.0;
        int s = 0;
        for (; s < steps && broke.empty(); ++s) {
            if (s > 0 && !leftOf(world, index, true).empty()) {
                left = true;
                break;
            }
            rounded += roundedOf(world[index], pull, world.params);
            const double most = start + rounded + slackFor(
                world[index],
                world.parts,
                pull,
                at.y,
                far,
                1.0f,
                0.0f,
                world.params,
                s + 1
            ) + jostledOf(world[index], reachOf(part), pull, world, s + 1);
            world.step();
            const double energy = stateOf(world[index], world.parts, pull, at.y).energy;
            const double risen  = std::max(0.0, offsetOf(world, {index}, pull) - offset);
            if (!finite(world[index])) broke = "not finite";
            else if (energy > most + risen) broke = say("energy %.9g, past %.9g", energy, most + risen);
            if (!broke.empty()) broke = say("step %d: %s", s, broke.c_str());
        }
        tally.left += left ? 1 : 0;
        // At the end its joint may be stretched by its load: by gravity, and by what turning the body about the pivot asks of the joint there.
        if (broke.empty() && s == steps) {
            const Body& hung = world[index];
            const State state = stateOf(hung, world.parts, pull, at.y);
            const glm::vec3 onBody = hung.position + hung.rotation * anchor;
            const float apart = glm::length(onBody - world.joints[0].fixedPosition);
            const float gap   = distance ? std::fabs(apart - world.joints[0].resolvedDistance) : apart;
            // How the anchor swings about the far end of the rod, and how it turns about the body's center.
            const glm::vec3 moving = hung.linearVelocity + glm::cross(hung.angularVelocity, onBody - hung.position);
            const float spun  = glm::length(hung.angularVelocity);
            const float swung = (distance ? glm::dot(moving, moving) / std::max(apart, MIN_SIZE) : 0.0f)
                + spun * spun * glm::length(state.center - onBody);
            // A load that pulls with acceleration a stretches the spring by a over the square of its angular frequency. On a body that turns, the load turns on within a sub-step h, which adds a h / 2 over the spring's closing rate. Far from the origin there is also what is rounded away, and one spacing along each axis for the anchor's place in the world. A rotation is kept to half a spacing in each of its four components, which turns the arm by up to 2^-23.
            const Soft spring   = softOf(JOINT_HERTZ, JOINT_DAMPING, world);
            const float rate    = springRate(JOINT_HERTZ, subStepOf(world));
            const float stretch = 1.0f / (rate * rate) + subStepOf(world) / (2.0f * spring.closing());
            const float stuck   = stuckAt(far, spring, world.params.dt);
            const float held    = pull * 1.0f / (rate * rate) + swung * stretch;
            const float bound   = 2.0f * held + CONTACT_TOLERANCE + stuck + std::sqrt(3.0f) * spacingAt(far) + arm * 0x1p-23f;
            if (saying()) std::printf("GAP %g of %g %s\n", gap, bound, scene.c_str());
            if (gap > bound) broke = say("its joint %g apart at the end, past %g", gap, bound);
        }
        tally.end(scene, broke);
    }
    tally.report("hung");
    CHECK(tally.failed == 0);
}

TEST("a chain of jointed bodies gains no energy, whether it hangs or flies free") {
    Tally tally;
    for (const Drawn& drawn : seeds()) {
        const uint32_t seed = drawn.seed;
        Draw draw(seed + 0x50000u);
        World world;
        float pull = 0.0f;
        pullOf(draw, drawn, world, pull);
        if (draw.chance(0.25f)) {
            pull                 = 0.0f;
            world.params.gravity = glm::vec3(0.0f);
        }
        const int links     = draw.pick({2, 3, 5});
        const bool distance = draw.chance(0.5f);
        const bool centered = distance && draw.chance(0.5f);
        const bool hung     = draw.chance(0.75f);
        const float least   = draw.pick(
            {MIN_SIZE, MIN_SIZE * 1.05f, draw.between(MIN_SIZE, 0.1f), draw.between(0.1f, 2.0f)}
        );
        // From the lowest link up, what hangs below a link is a drawn multiple of its own weight, at most MAX_JOINT_LOAD. All masses are then scaled to a drawn weight within what unfit takes.
        const float bears = draw.pick(
            {MAX_JOINT_LOAD, 1.0f, 1.0f / MAX_JOINT_LOAD, draw.between(1.0f, MAX_JOINT_LOAD)}
        );
        std::vector<float> masses(static_cast<size_t>(links), 1.0f);
        float hanging = 1.0f;
        for (int i = links - 2; i >= 0; --i) {
            masses[static_cast<size_t>(i)] = hanging / bears;
            hanging += masses[static_cast<size_t>(i)];
        }
        const float lightest = *std::min_element(masses.begin(), masses.end());
        const float heaviest = *std::max_element(masses.begin(), masses.end());
        const float weight   = glm::clamp(
            draw.pick({1.0f, MIN_MASS, MAX_MASS, draw.between(0.01f, 1000.0f)}),
            MIN_MASS / lightest,
            MAX_MASS / heaviest
        );
        for (float& mass : masses) mass = glm::clamp(mass * weight, MIN_MASS, MAX_MASS);

        // Along a drawn line down from the top, each link twisted about it and tilted off it, with a gap between them for rods.
        const glm::vec3 way = draw.direction();
        const float gap     = distance ? draw.pick({least, 1.0f}) : 0.0f;
        const float tilt    = draw.pick({0.0f, 1e-3f, 0.3f});
        std::vector<Part> parts;
        float length = gap;
        for (int i = 0; i < links; ++i) {
            Part part = partOf(draw, draw.pick({Form::Box, Form::Ball, Form::Capsule}), least, 10.0f * least);
            fitSpread(part);
            parts.push_back(part);
            length += 2.0f * reachOf(part) + gap;
        }
        const glm::vec3 at = placeOf(draw, length + 1.0f, length + 1.0f, length + 1.0f);
        // Drawn one by one, because the operands of an operator are evaluated in no fixed order.
        const glm::vec3 spinWay = draw.direction();
        const float spinRate    = std::min(draw.pick({0.0f, 1.0f, 5.0f}), 0.3f * MAX_SPEED / length);
        const glm::vec3 pushWay = draw.direction();
        const float pushSpeed   = draw.pick({0.0f, 1.0f, 5.0f});
        const glm::vec3 spin    = spinWay * spinRate;
        const glm::vec3 push    = pushWay * pushSpeed;
        const Surface surface   = surfaceOf(draw);
        std::vector<uint32_t> ids;
        glm::vec3 end = at;
        for (int i = 0; i < links; ++i) {
            const Part& part = parts[static_cast<size_t>(i)];
            const glm::vec3 tiltWay = draw.direction();
            const float twist = draw.between(0.0f, glm::two_pi<float>());
            const glm::quat twisted = turnOf(twist, glm::vec3(0.0f, 1.0f, 0.0f));
            Body body;
            body.mass     = masses[static_cast<size_t>(i)];
            body.rotation = glm::normalize(turnOf(tilt, tiltWay) * alongOf(way) * twisted);
            body.position = end + way * (gap + reachOf(part));
            // A hanging chain turns as one about its top, and a free one moves and turns as one, so that no joint starts out pulled apart.
            body.angularVelocity = spin;
            body.linearVelocity  = (hung ? glm::vec3(0.0f) : push) + glm::cross(spin, body.position - at);
            surface.onto(body);
            ids.push_back(world.add(body, {part}));
            end = body.position + way * reachOf(part);
        }
        // A Point joint sits where the link meets the next one. A rod is fastened at the link's center or at the end of its length, which lies on the body (unfit).
        const auto anchorOn = [&](size_t i, const glm::vec3& meet, bool top) {
            if (!distance) return glm::conjugate(world[ids[i]].rotation) * (meet - world[ids[i]].position);
            const AABB bound    = partBounds(parts[i]);
            const glm::vec3 mid = 0.5f * (bound.min + bound.max);
            return centered ? mid : glm::vec3(mid.x, top ? bound.min.y : bound.max.y, mid.z);
        };
        const auto join = [&](uint32_t a, uint32_t b, const glm::vec3& anchor, const glm::vec3& onB) {
            Joint joint;
            joint.type   = distance ? JointType::Distance : JointType::Point;
            joint.bodyA  = a;
            joint.bodyB  = b;
            joint.id     = static_cast<uint32_t>(world.joints.size());
            joint.anchor = anchor;
            if (b == NO_BODY) joint.fixedPosition = onB;
            else joint.connectedAnchor = onB;
            world.joints.push_back(joint);
        };
        if (hung) {
            const glm::vec3 top = world[ids[0]].position - way * reachOf(parts[0]);
            join(ids[0], NO_BODY, anchorOn(0, top, true), distance ? at : top);
        }
        for (size_t i = 0; i + 1 < ids.size(); ++i) {
            const glm::vec3 meet = world[ids[i]].position + way * reachOf(parts[i]);
            join(ids[i + 1], ids[i], anchorOn(i + 1, meet, true), anchorOn(i, meet, false));
        }

        const std::string scene = say(
            "chain seed %u: %d links of %s%s, %s%s, each bearing %g its weight, the lowest %g, tilt %g, spun %g pushed %g%s, at (%g %g %g), pull %g dt %g at %d sub-steps",
            seed,
            links,
            describe(parts[0]).c_str(),
            links > 1 ? " ..." : "",
            distance ? (centered ? "distance joints at their centers" : "distance joints at their ends") : "point joints",
            hung ? ", hung" : ", free",
            bears,
            masses.back(),
            tilt,
            glm::length(spin),
            hung ? 0.0f : glm::length(push),
            surface.undamped ? ", undamped" : "",
            at.x,
            at.y,
            at.z,
            pull,
            world.params.dt,
            world.params.subSteps
        );
        const auto energyOf = [&] {
            double sum = 0.0;
            for (const uint32_t k : ids) sum += stateOf(world[k], world.parts, pull, at.y).energy;
            return sum;
        };
        const float far     = std::max({std::fabs(at.x), std::fabs(at.y), std::fabs(at.z)}) + length;
        const double start  = energyOf() + handedOf(world);
        const double offset = offsetOf(world, ids, pull);
        const int steps     = static_cast<int>(3.0f / world.params.dt);
        std::string broke   = unfitOf(world);
        if (!broke.empty()) broke = "the scene is unfit: " + broke;
        bool left = false;
        double rounded = 0.0;
        for (int s = 0; s < steps && broke.empty() && !left; ++s) {
            // A chain can crack like a whip and fling its light end past MAX_SPEED with the energy of its heavy links.
            for (const uint32_t k : ids) {
                const std::string out = s > 0 ? leftOf(world, k, true) : std::string();
                if (out.rfind("flung", 0) == 0 && broke.empty()) broke = say("step %d: %s", s, out.c_str());
                left = left || !out.empty();
            }
            if (left) break;
            for (const uint32_t k : ids) rounded += roundedOf(world[k], pull, world.params);
            double most = start + rounded;
            for (size_t i = 0; i < ids.size(); ++i) {
                // What the link's joints hold is counted from its weight and from the drawn spin. The spin it has now and twice the sink under the load below it are not allowed for: the failure this test looks for, a light link that turns faster than a step can follow (joints.cpp), would hide in either.
                const Body& link   = world[ids[i]];
                const float pulled = pull + spinRate * spinRate * length;
                most += slackFor(link, world.parts, pulled, at.y, far, 1.0f, 0.0f, world.params, s + 1);
                most += jostledOf(link, reachOf(parts[i]), pull, world, s + 1);
            }
            world.step();
            for (const uint32_t k : ids) {
                if (broke.empty() && !finite(world[k])) broke = say("step %d: not finite", s);
            }
            const double energy = energyOf();
            most += std::max(0.0, offsetOf(world, ids, pull) - offset);
            if (broke.empty() && energy > most) broke = say(
                "step %d: energy %.9g, past %.9g by %g of it",
                s,
                energy,
                most,
                (energy - start) / std::max(std::fabs(start), 1e-30)
            );
        }
        tally.left += left ? 1 : 0;
        if (saying()) std::printf("CHAIN %s\n", scene.c_str());
        tally.end(scene, broke);
    }
    tally.report("chain");
    CHECK(tally.failed == 0);
}

TEST("bodies that are struck never have more energy than they were given") {
    skipSanitized();
    Tally tally;
    // Kept: two crates struck by a capsule, whose energy grows to 33 times what came in if a contact keeps the speed other pushes gave it as its own spring's lift (keepLift).
    for (const Drawn& drawn : seeds({{500, 64}})) {
        const uint32_t seed = drawn.seed;
        Draw draw(seed + 0x40000u);
        World world;
        std::deque<HeightGrid> grids;
        float pull = 0.0f;
        pullOf(draw, drawn, world, pull);
        const bool mover = draw.chance(0.25f);
        if (mover) {
            pull                 = 0.0f;
            world.params.gravity = glm::vec3(0.0f);
        }
        const float dt = world.params.dt;

        // Each crate carries the ones above it, at most MAX_CONTACT_LOAD times its own weight, and is at least four times as thick as it sinks under that.
        const int crates  = 1 + static_cast<int>(draw.unit() * 8.0f);
        const float least = std::max(MIN_SIZE, 4.0f * 2.0f * static_cast<float>(crates) * sinkOf(pull, world.params));
        const float flat  = draw.pick({1.0f, 0.5f});
        const float size  = std::max(
            draw.pick({least, draw.between(least, 0.5f), draw.between(0.5f, 2.0f)}),
            least / flat
        );
        const float baseMass    = draw.pick({1.0f, 1000.0f, draw.between(0.01f, 1000.0f)});
        const float restitution = draw.pick({0.0f, 0.2f, 0.5f, 0.95f, 1.0f});
        const float friction    = draw.pick({0.0f, 0.5f, 2.0f});
        const bool undamped = draw.chance(0.5f);
        const bool mixed    = draw.chance(0.3f);
        const float offset = draw.pick({0.0f, 0.013f, 0.3f}) * size;

        Solid floor{};
        glm::vec3 at(0.0f);
        int floorKind = -1;
        if (!mover) {
            floorKind = draw.pick({0, 0, 1, 2});
            float cell = draw.pick({size, 4.0f * size});
            const float half = 8.0f * size;
            at    = placeOf(
                draw,
                half + 10.0f,
                2.0f * static_cast<float>(crates + 2) * size + 10.0f,
                2.0f * size + 1.0f
            );
            floor = floorOf(world, grids, floorKind, at, half, cell, size);
        }
        std::vector<uint32_t> moving;
        std::vector<float> masses;
        float height = at.y;
        for (int c = 0; c < crates; ++c) {
            Body body;
            body.mass        = baseMass * draw.between(0.5f, 2.0f);
            body.restitution = mixed ? draw.pick({0.0f, 0.2f, 0.5f, 0.95f, 1.0f}) : restitution;
            body.friction    = friction;
            if (undamped) {
                body.linearDamping  = 0.0f;
                body.angularDamping = 0.0f;
            }
            const glm::vec3 half(size, flat * size, size);
            const float asideX = draw.between(-1.0f, 1.0f) * offset;
            const float asideZ = draw.between(-1.0f, 1.0f) * offset;
            // A row along X without gravity, or a stack along Y on the floor with it.
            body.position = mover ? glm::vec3(2.0f * size * static_cast<float>(c), asideX, asideZ) : glm::vec3(at.x + asideX, height + half.y, at.z + asideZ);
            height += 2.0f * half.y;
            moving.push_back(world.add(body, {boxPart(half)}));
            masses.push_back(body.mass);
        }
        std::string broke = unfitOf(world);
        if (!broke.empty()) broke = "the scene is unfit: " + broke;
        // The stack settles first, so that the strike meets it at rest. One that topples off the edge of the world has left the scene.
        bool left = false;
        std::string away;
        for (int s = 0; !mover && broke.empty() && !left && s < static_cast<int>(1.0f / dt); ++s) {
            world.step();
            for (const uint32_t k : moving) {
                if (away.empty()) away = leftOf(world, k, false);
            }
            left = !away.empty();
        }

        // A ball, a box or a capsule, no larger than the crates and up to thirty times as heavy or as light as one. It comes slower than its core's radius a step, as the domain asks of a body that falls onto a Dynamic one.
        const Form form    = draw.pick({Form::Ball, Form::Box, Form::Capsule});
        const float small  = draw.pick({size, draw.between(MIN_SIZE, size)});
        const Part part    = form == Form::Box ? boxPart(glm::vec3(small)) : capsulePart(small, form == Form::Ball ? 0.0f : small);
        const float cap    = std::min(0.75f * std::min(small, flat * size) / dt, 50.0f);
        const float speed  = draw.pick(
            {cap, draw.between(0.0f, cap), std::min(cap, 2.0f * RESTITUTION_THRESHOLD)}
        );
        const int way = draw.pick({0, 1, 2});
        Body striker;
        striker.mass        = masses.back() * draw.pick(
            {1.0f, 0.1f, 10.0f, draw.between(1.0f / MAX_CONTACT_LOAD, MAX_CONTACT_LOAD)}
        );
        striker.restitution = draw.pick({0.0f, 0.5f, 0.95f, 1.0f});
        striker.friction    = friction;
        if (undamped) {
            striker.linearDamping  = 0.0f;
            striker.angularDamping = 0.0f;
        }
        const float reach = reachOf(part);
        uint32_t slab     = NO_BODY;
        glm::vec3 frame(0.0f);
        if (mover) {
            // A kinematic slab starts behind the row and is carried into it: handed in where the step ends, with its move over dt as its velocity.
            Body driven;
            driven.motion         = Motion::Kinematic;
            driven.position       = glm::vec3(-size - small - 1e-4f, 0.0f, 0.0f);
            driven.linearVelocity = glm::vec3(speed, 0.0f, 0.0f);
            frame                 = driven.linearVelocity;
            slab                  = world.add(driven, {boxPart(glm::vec3(small, 2.0f * size, 2.0f * size))});
        } else {
            const Body& top = world[moving[static_cast<size_t>(draw.unit() * static_cast<float>(crates))]];
            const glm::vec3 in = way == 0 ? glm::vec3(0.0f, -1.0f, 0.0f) : way == 1 ? glm::vec3(1.0f, 0.0f, 0.0f) : glm::normalize(glm::vec3(1.0f, -1.0f, 0.0f));
            // Clear of every crate: above the top one, or beside the one that stands out furthest to that side. At a slant it also starts as far above a crate's middle.
            const float clear = reach + 1e-4f;
            float side = top.position.x;
            for (const uint32_t k : moving) side = std::min(side, world[k].position.x);
            striker.position = way == 0 ? world[moving.back()].position + glm::vec3(0.0f, flat * size + clear, 0.0f)
                                        : glm::vec3(
                                            side - size - clear,
                                            top.position.y + (way == 2 ? clear : 0.0f),
                                            top.position.z
                                        );
            // Above the floor as well, because a strike from the side could begin inside it.
            striker.position.y     = std::max(striker.position.y, at.y - partBounds(part).min.y + 1e-4f);
            striker.linearVelocity = in * speed;
            moving.push_back(world.add(striker, {part}));
        }

        const std::string scene = say(
            "struck seed %u: %d crates %g (%g flat) mass %g offset %g, restitution %g%s friction %g%s, %s %s mass %g restitution %g at %g m/s way %d, %s pull %g dt %g at %d sub-steps",
            seed,
            crates,
            size,
            flat,
            baseMass,
            offset,
            restitution,
            mixed ? " mixed" : "",
            friction,
            undamped ? " undamped" : "",
            mover ? "a kinematic slab" : "struck by",
            describe(part).c_str(),
            striker.mass,
            striker.restitution,
            speed,
            way,
            mover ? "no floor" : floorKind == 0 ? "box floor" : floorKind == 1 ? "mesh floor" : "grid floor",
            pull,
            dt,
            world.params.subSteps
        );
        // The energy of the bodies, measured in the frame of the slab, where the slab is a wall and no step may add to it.
        const auto energyOf = [&] {
            double energy = 0.0;
            for (const uint32_t k : moving) {
                Body seen = world[k];
                seen.linearVelocity -= frame;
                energy += stateOf(seen, world.parts, pull, at.y).energy;
            }
            return energy;
        };
        // How much rounding may have changed the energy of the bodies so far.
        double rounded = 0.0;
        const float far = std::max({std::fabs(at.x), std::fabs(at.y), std::fabs(at.z)}) + height + 2.0f * size;
        const double start = energyOf();
        const int steps = static_cast<int>(2.0f / dt);
        if (broke.empty() && !left) broke = unfitOf(world);
        if (!broke.empty() && broke.rfind("the scene", 0) != 0) broke = "the scene is unfit: " + broke;
        // What each body carries, as a multiple of its own weight: the crates above it and the striker.
        std::vector<float> loads(moving.size(), 1.0f);
        float above = mover ? 0.0f : striker.mass;
        for (int c = crates - 1; c >= 0; --c) {
            loads[static_cast<size_t>(c)] = 1.0f + above / masses[static_cast<size_t>(c)];
            above += masses[static_cast<size_t>(c)];
        }
        std::vector<float> kept(moving.size(), 0.0f);
        for (int s = 0; s < steps && broke.empty() && !left; ++s) {
            for (const uint32_t k : moving) {
                const std::string out = leftOf(world, k, false);
                if (out.rfind("flung", 0) == 0 && broke.empty()) broke = say("step %d: %s", s, out.c_str());
                if (away.empty()) away = out;
                left = left || !out.empty();
            }
            if (left) break;
            std::vector<Body> began;
            std::vector<float> deep;
            for (const uint32_t k : moving) {
                began.push_back(world[k]);
                deep.push_back(mover ? -INFINITY : depthIn(solidsOf(world, k), floor));
            }
            if (slab != NO_BODY) world[slab].position += frame * dt;
            world.step();
            // The step reads the slab's speed off its move, which the rounding of its place changes by half a spacing over dt. The energy read in the slab's frame is off by that times the momentum the bodies gained.
            glm::vec3 misread(0.0f);
            if (slab != NO_BODY) {
                for (int axis = 0; axis < 3; ++axis) misread[axis] = 0.5f * (spacingAt(world[slab].position[axis]) / dt + spacingAt(frame[axis]));
            }
            for (size_t i = 0; i < moving.size(); ++i) {
                const Body& now = world[moving[i]];
                // One manifold for each other body: the other crates, the striker or the slab, and the floor.
                rounded += roundedOf(began[i], now, pull, world.params, frame, static_cast<int>(moving.size()) + 1);
                rounded += static_cast<double>(now.mass) * glm::dot(misread, glm::abs(now.linearVelocity - began[i].linearVelocity));
            }
            double most = start + rounded;
            for (size_t i = 0; i < moving.size(); ++i) {
                const float going = stateOf(began[i], world.parts, pull, at.y).speed;
                kept[i] = std::max(kept[i], travelOf(began[i], world[moving[i]], world.parts, going, deep[i], dt));
                most += slackFor(began[i], world.parts, pull, at.y, far, loads[i], kept[i], world.params, s + 1);
            }
            for (const uint32_t k : moving) {
                if (broke.empty() && !finite(world[k])) broke = "not finite";
            }
            const double energy = energyOf();
            if (broke.empty() && energy > most) broke = say(
                "step %d: energy %g, past %g by %g of what came in",
                s,
                energy,
                most,
                (energy - start) / std::max(start, 1e-30)
            );
        }
        tally.left += left ? 1 : 0;
        if (saying() && left) std::printf("LEFT %s: %s\n", scene.c_str(), away.c_str());
        tally.end(scene, broke);
    }
    tally.report("struck");
    CHECK(tally.failed == 0);
}

TEST("a body that rests under its own weight sinks no deeper than MAX_SINK, at the origin and at the world's edge") {
    // At the hardest pull, the parts as thin as MIN_SIZE: on a floor, and on posts that hold a rod at its ends and a plate at its corners, where a push turns the body as well. At the edge, what rounding leaves is added, as everywhere.
    const float thin = MIN_SIZE;
    for (const glm::vec3& place : {glm::vec3(0.0f), glm::vec3(MAX_EXTENT - 1.0f, MAX_EXTENT - 1.0f, 1.0f - MAX_EXTENT)}) {
        for (int scene = 0; scene < 4; ++scene) {
            World world;
            world.params.gravity = glm::vec3(0.0f, -MAX_ACCELERATION, 0.0f);
            uint32_t body = 0;
            if (scene < 2) {
                world.floor(0.0f, glm::vec3(0.5f));
                if (scene == 0) {
                    body = world.box(glm::vec3(0.0f, thin, 0.0f), glm::vec3(thin));
                } else {
                    body = world.capsule(glm::vec3(0.0f, thin, 0.0f), thin, 0.2f);
                    world[body].rotation = glm::angleAxis(glm::half_pi<float>(), glm::vec3(0.0f, 0.0f, 1.0f));
                }
            } else {
                const glm::vec3 half = scene == 2 ? glm::vec3(0.25f, thin, thin) : glm::vec3(0.25f, thin, 0.25f);
                for (const float x : {-0.22f, 0.22f}) {
                    for (const float z : scene == 2 ? std::vector<float>{0.0f} : std::vector<float>{-0.22f, 0.22f}) {
                        const uint32_t post = world.floor(0.0f, glm::vec3(0.02f));
                        world[post].position.x = x;
                        world[post].position.z = z;
                    }
                }
                body = world.box(glm::vec3(0.0f, thin, 0.0f), half);
            }
            for (Body& each : world.bodies) each.position += place;
            // In double, so that reading the depth at the edge rounds nothing away.
            double deepest = 0.0;
            for (int s = 0; s < 180; ++s) {
                world.step();
                const Body& at   = world[body];
                const Part& part = world.parts[at.firstPart];
                double lowest    = std::numeric_limits<double>::max();
                if (part.shape == Shape::Box) {
                    for (int c = 0; c < 8; ++c) {
                        const glm::vec3 h = part.halfExtents;
                        const glm::vec3 corner(c & 1 ? h.x : -h.x, c & 2 ? h.y : -h.y, c & 4 ? h.z : -h.z);
                        lowest = std::min(lowest, static_cast<double>(at.position.y) + (at.rotation * corner).y);
                    }
                } else {
                    for (const float end : {-part.halfHeight, part.halfHeight}) {
                        const glm::vec3 axis = at.rotation * glm::vec3(0.0f, end, 0.0f);
                        lowest = std::min(lowest, static_cast<double>(at.position.y) + axis.y - part.radius);
                    }
                }
                if (s >= 60) deepest = std::max(deepest, static_cast<double>(place.y) - lowest);
            }
            CHECK(deepest > 0.0);
            CHECK(deepest <= MAX_SINK + stuckAt(std::fabs(place.x) + 1.0f, contactLift(world)));
        }
    }
}

TEST("a plate that stands on one corner sinks no deeper than 7 times a ball's sink, past MAX_SINK, and falls asleep") {
    // A plate as thin as MIN_SIZE leans on a wall, twisted so that one corner stands on the floor, and a second wall across the first keeps it from turning down. The walls have no friction, so the corner carries all of its weight, and the floor's holds it where it stands. A push there turns the plate most: its mass over the mass there is 1 + 3 + 3 at most. At the edge, what rounding leaves is added, as everywhere.
    const glm::vec3 half(0.25f, MIN_SIZE, 0.25f);
    const glm::quat leaning = glm::angleAxis(glm::radians(-10.0f), glm::vec3(1.0f, 0.0f, 0.0f)) * glm::angleAxis(glm::radians(-25.0f), glm::vec3(0.0f, 0.0f, 1.0f));
    const auto cornerOf = [&](const glm::quat& rotation, int c) {
        return rotation * (half * glm::vec3(c & 1 ? 1.0f : -1.0f, c & 2 ? 1.0f : -1.0f, c & 4 ? 1.0f : -1.0f));
    };
    glm::vec3 least(0.0f);
    glm::vec3 most(0.0f);
    for (int c = 0; c < 8; ++c) {
        least = glm::min(least, cornerOf(leaning, c));
        most  = glm::max(most, cornerOf(leaning, c));
    }
    for (const glm::vec3& place : {glm::vec3(0.0f), glm::vec3(MAX_EXTENT - 1.0f, MAX_EXTENT - 1.0f, 1.0f - MAX_EXTENT)}) {
        World world;
        world.params.gravity = glm::vec3(0.0f, -MAX_ACCELERATION, 0.0f);
        const uint32_t floor = world.floor(0.0f, glm::vec3(0.5f));
        // The walls stand toward the origin, so that they stay inside the world at its edge.
        const uint32_t wall = world.floor(0.45f, glm::vec3(0.5f, 0.45f, 0.5f));
        const uint32_t side = world.floor(0.45f, glm::vec3(0.5f, 0.45f, 0.5f));
        world[wall].position.x = least.x - 0.5f;
        world[side].position.z = most.z + 0.5f;
        world[wall].friction   = 0.0f;
        world[side].friction   = 0.0f;
        const uint32_t plate = world.box(glm::vec3(0.0f, -least.y, 0.0f), half);
        world[plate].rotation = leaning;
        world[plate].friction = 5.0f;
        world[floor].friction = 5.0f;
        for (Body& each : world.bodies) each.position += place;
        // In double, so that reading the depth at the edge rounds nothing away.
        double deepest = 0.0;
        for (int s = 0; s < 180; ++s) {
            world.step();
            if (s < 60) continue;
            const Body& at = world[plate];
            for (int c = 0; c < 8; ++c) {
                const double y = static_cast<double>(at.position.y) + static_cast<double>(cornerOf(at.rotation, c).y);
                deepest = std::max(deepest, static_cast<double>(place.y) - y);
            }
        }
        CHECK(world[plate].sleeping);
        CHECK(deepest > MAX_SINK);
        CHECK(deepest <= 7.0f * sinkOf(MAX_ACCELERATION, world.params) + stuckAt(std::fabs(place.x) + 1.0f, contactLift(world)));
    }
}
