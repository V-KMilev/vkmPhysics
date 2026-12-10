// The domain (docs/how-it-works.md, "The domain"): scenes drawn from a seed at and near its corners, every step checked for what a step must hold, by the scene's own geometry and the domain's stated numbers, never by what the library reports. A seed draws every size, turn, speed and mass of one scene, so a seed that fails is the scene to keep as a test. CI runs the seeds below and the scenes each kind keeps; VKM_PHYSICS_SWEEP="<first seed> <count>" runs others, and VKM_PHYSICS_SWEEP_SAY prints what the drop, stack, hung, chain and struck kinds measure of a scene past its checks.

#include <algorithm>
#include <cmath>
#include <cstdarg>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <initializer_list>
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

#if defined(__has_feature)
#if __has_feature(thread_sanitizer) || __has_feature(address_sanitizer)
#define VKM_PHYSICS_SANITIZED 1
#endif
#endif
#if defined(__SANITIZE_THREAD__) || defined(__SANITIZE_ADDRESS__)
#define VKM_PHYSICS_SANITIZED 1
#endif

#ifdef VKM_PHYSICS_SANITIZED
constexpr uint32_t CI_COUNT = 8;   ///< The seeds CI runs of each kind: under a sanitizer, which steps some fifty times slower, as many as CI's time limit takes
#else
constexpr uint32_t CI_COUNT = 64;  ///< The seeds CI runs of each kind
#endif
constexpr uint32_t CI_FIRST = 1;   ///< The first of them

constexpr float SPRING_HERTZ   = 30.0f;  ///< The contact's spring the domain states (docs/how-it-works.md, "The domain"): the sweep holds the library to it
constexpr float SPRING_DAMPING = 10.0f;  ///< And its damping ratio
constexpr int   MOST_STILL     = 16;     ///< The most steps running a moving body may end where it began, against what it meets: a hold of its pose at none of its move, step after step, stops it while its speed stays ("Fast bodies")

const double ROUNDING_SHARE = 0x1p-24 * (2 * StepParams{}.subSteps + COMPRESSION_PASSES);  ///< The share of what bodies carry that a step's rounding may add to it: a float keeps a speed to 2^-24 of itself, and a step rounds it once in each of its sub-steps' two passes; and COMPRESSION_PASSES times more, once the rounding of a bounce's passes in float, which with them in double is no longer made, kept as the energy's own reading through float poses and spins, which no grant derives: without it a ball spun at 5 rad/s on a rod (hung 2912) passed the share

// A turn of angle about a unit axis, by the library's own turned: the same bits under every C library, as std::cos and std::sin are not, so a seed is one scene in every build.
glm::quat turnOf(float angle, const glm::vec3& axis) {
    return turned(glm::quat(1.0f, 0.0f, 0.0f, 0.0f), axis * angle, 1.0f);
}

// The turn that lays local Y along a unit way, with no angle taken.
glm::quat alongOf(const glm::vec3& way) {
    const glm::vec3 up(0.0f, 1.0f, 0.0f);
    if (glm::dot(up, way) < -0.999999f) return glm::quat(0.0f, 1.0f, 0.0f, 0.0f);
    return glm::normalize(glm::quat(1.0f + glm::dot(up, way), glm::cross(up, way)));
}

// An angle's cosine and sine, as turnOf turns.
glm::vec2 cosSinOf(float angle) {
    const glm::vec3 turnedX = turnOf(angle, glm::vec3(0.0f, 0.0f, 1.0f)) * glm::vec3(1.0f, 0.0f, 0.0f);
    return glm::vec2(turnedX.x, turnedX.y);
}

struct Draw {
    explicit Draw(uint32_t seed) : random(seed) {}

    // The same on every standard library: std's distributions are not.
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

// The seeds a kind runs: those VKM_PHYSICS_SWEEP asks, or CI's and the scenes the kind keeps, each the one a grant of the sweep's is needed by, so CI holds the grant.
std::vector<uint32_t> seeds(std::initializer_list<uint32_t> kept = {}) {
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
    std::vector<uint32_t> out;
    for (unsigned long seed = first; seed < first + count; ++seed) out.push_back(static_cast<uint32_t>(seed));
    if (!asked) out.insert(out.end(), kept.begin(), kept.end());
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

// The spring's rate at a step of dt: half the tick rate at most, as the domain states.
float springRate(float hertz, float dt) {
    return glm::two_pi<float>() * std::min(hertz, 0.5f / dt);
}

// How deep a pull sinks a body into what holds it, at rest: its pull over the contact's spring squared.
float sinkOf(float pull, float dt) {
    const float rate = springRate(SPRING_HERTZ, dt);
    return pull / (rate * rate);
}

// A sub-step of a world's step, which every spring is made for.
float subStepOf(const World& world) {
    return world.params.dt / static_cast<float>(world.params.subSteps);
}

// A spring's soft step at a world's sub-step (Catto's): the speed it asks to close a gap past its rest, per meter of it, and the share of that its soft mass passes, so a body closes the gap at their product.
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

Soft contactSoft(const World& world) {
    return softOf(SPRING_HERTZ, SPRING_DAMPING, world);
}

// How long the recovery takes to lift a landing deep down to limit, of which its load sinks it sunk: its share of MAX_RECOVERY_SPEED while its spring asks more, then at its closing rate.
float liftTime(float deep, float limit, float sunk, const Soft& soft) {
    if (deep <= limit) return 0.0f;
    const float capped = MAX_RECOVERY_SPEED / soft.asks;
    const float past   = deep - sunk;
    const float slow   = past > capped ? (past - capped) / (soft.share * MAX_RECOVERY_SPEED) : 0.0f;
    return slow + std::log(std::min(past, capped) / (limit - sunk)) / soft.closing();
}

// A float's spacing at far from the origin.
float spacingAt(float far) {
    return std::nextafter(std::fabs(far), INFINITY) - std::fabs(far);
}

// How far past its rest a spring may leave a body far from the origin: where what its soft step closes a step, along each axis alone, is under half a float's spacing there, which rounds away.
float stuckAt(float far, const Soft& soft, float dt) {
    return std::sqrt(3.0f) * spacingAt(far) / (2.0f * soft.closing() * dt);
}

// How much lighter a body is at a point of it than at its middle, at the lightest: a contact's spring is the body's mass at the point it touches, so a contact there sinks that much deeper under the same push ("The domain"). One more than the largest (r x n) . I^-1 (r x n) of any push n at its bound's corners r: a ball's is 1, a capsule rod's end 4.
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
        // r x n as a matrix on n; its form over n has r itself as a zero, so its largest root is the larger of the two its trace and minors give.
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

// The deepest a body at rest far out may be in what holds it, bearing load times its weight at its lightest point (leverOf): twice its sink, and what rounds away there.
float restingFor(float pull, float load, float far, const World& world) {
    return 2.0f * load * sinkOf(pull, world.params.dt) + stuckAt(far, contactSoft(world), world.params.dt);
}

// At rest as the library judges it: asleep, or still for as long as it takes to sleep.
bool restingAt(const Body& body) {
    return body.sleeping || body.sleepTimer >= SLEEP_DELAY;
}

// A scene's surfaces, as a body's own may be: friction from none to past one, restitution from none to all, damping a body's own or none.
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

// A part of form whose least half-size is least, stretched along its local Y up to longest.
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

// The part shrunk along its length until a Dynamic body of it lies in the domain: the spread's limit itself, when it was drawn past it.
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

// The scene's own shapes, placed in the world: a box, a capsule, or the level face of a mesh or a grid, one-sided and square.
struct Solid {
    enum class Kind { Box, Capsule, Face };

    Kind      kind   = Kind::Box;
    glm::vec3 center = {0.0f, 0.0f, 0.0f};  ///< A box's center, a face's middle
    glm::mat3 axes   = glm::mat3(1.0f);     ///< A box's axes
    glm::vec3 half   = {0.0f, 0.0f, 0.0f};  ///< A box's half-sizes; a face's half across, along X and Z
    glm::vec3 a      = {0.0f, 0.0f, 0.0f};  ///< A capsule's segment
    glm::vec3 b      = {0.0f, 0.0f, 0.0f};
    float     radius = 0.0f;                ///< And its radius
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

// The least of a convex function along a segment, by thirds.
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

// How far into the face a point lies, where the face is under it; minus infinity for none.
float underFace(const glm::vec3& point, const Solid& face) {
    const glm::vec2 off(point.x - face.center.x, point.z - face.center.z);
    if (std::fabs(off.x) > face.half.x || std::fabs(off.y) > face.half.z) return -INFINITY;
    return face.center.y - point.y;
}

// How deep part lies in what, by the two shapes alone: the deepest point of one inside the other. Exact but for two boxes crossing edge on edge, which it sees only where a corner is inside.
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

// Whether a point lies inside what: a box, a capsule, or behind a face where the face is over it.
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

// The center of a part of the body that lies inside what, as text; empty for none.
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

// The fastest any point of a body moves: its origin, a box's corners, a capsule's ends and its spin times its radius, as the domain bounds it.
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

// A body's mass's center in the world, its speed, and its energy under a pull along -Y over base, in double: a gain is small against what it sums.
struct State {
    glm::vec3 center;
    float     speed;
    double    energy;
};

State stateOf(const Body& body, const std::vector<Part>& parts, float pull, float base) {
    const Part* own = parts.data() + body.firstPart;
    const MassModel model = MassModel::of(own, body.partCount, bodyBounds(own, body.partCount));
    const glm::vec3 offset   = body.rotation * model.center;
    const glm::vec3 center   = body.position + offset;
    const glm::vec3 velocity = body.linearVelocity + glm::cross(body.angularVelocity, offset);
    const glm::vec3 spun     = glm::transpose(glm::mat3_cast(body.rotation)) * body.angularVelocity;
    const double spin   = glm::dot(spun, model.inertia(1.0f) * spun);
    const double moving = glm::dot(velocity, velocity);
    const double height = static_cast<double>(center.y) - base;
    return {center, glm::length(velocity), static_cast<double>(body.mass) * (0.5 * moving + 0.5 * spin + pull * height)};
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

// How far a step may lift a body or leave it short (how-it-works, "The domain", the Energy row): where the fast-body hold may act on it, a part's fastest point moving further than its core's radius or a part deeper in what holds it than the quarter its core leaves out, the hold puts it back on its path at the speed it reached, less the pull of the move it did not make, up to a step's travel at its center's speed short; and a landing lies as deep as a step carries its fastest point, at most the largest of its parts' least half-sizes, which the recovery lifts it out by. The fastest point the larger of where the step began and ended, deep where it began. What a hold keeps and what the recovery lifts stay with the body, so a scene measured against where it began grants the most of them any step has.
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

// What a step may add to a body's energy and still have made none: what the contact's spring holds at twice its sink, the rounding of its height base and of its turn, a speed whose step far from the origin rounds away along each axis at once, so it is held without moving, and its weight over travel and a step's fall: what a fast body's hold keeps, at the speed it reached less the pull of the move it did not make.
double slackFor(
    const Body& body,
    const std::vector<Part>& parts,
    float pull,
    float base,
    float far,
    float load,
    float travel,
    float dt,
    int steps
) {
    const double held  = static_cast<double>(travel) + static_cast<double>(pull) * dt * dt;
    const double still = spacingAt(far) / (2.0 * dt);
    // A float rounds each part of a unit quaternion by up to half its spacing, 3e-8, under 5e-8 radians of turn at their root mean square (3.5e-8 over 200,000 drawn), which moves the inertia under its spin; a step rounds its turn at each of its sub-steps' turns and spins, three times a sub-step, and the roundings walk, as the root of how many. A check at every step meets the walk at its farthest, which passes five of its spreads in one scene in 1.7 million (twice a normal draw's chance, the reflection principle); at one spread, 1.7e-7 radians a step at four sub-steps, hung 2352, a capsule spun at 1 rad/s at 1 ms steps, passed it at step 302.
    const Part* own = parts.data() + body.firstPart;
    const glm::vec3 inertia = MassModel::of(own, body.partCount, bodyBounds(own, body.partCount)).inertia(1.0f);
    const float hardest = std::max({inertia.x, inertia.y, inertia.z});
    const float spread  = hardest - std::min({inertia.x, inertia.y, inertia.z});
    const double roundings = 3.0 * StepParams{}.subSteps * static_cast<double>(steps);
    const double turned = static_cast<double>(glm::dot(body.angularVelocity, body.angularVelocity)) * spread * 5.0 * 5e-8 * std::sqrt(roundings);
    const double sunk = pull * (2.0 * load * sinkOf(pull, dt) + std::fabs(base) * 1e-7 + held);
    return body.mass * (sunk + turned + 1.5 * still * still);
}

// What a float may round a moving body's energy by in a step: half the spacing of each of its velocity's parts, times its momentum there, and of its height, times its weight, where its speed as the step begins carries it half the spacing there in a step (short of it, the height rounds back to itself). Under a steady pull each rounds the same way step after step, so they add up over the steps.
double roundedOf(const Body& body, float pull, float dt) {
    const glm::vec3& velocity = body.linearVelocity;
    double rounded = 0.0;
    for (int axis = 0; axis < 3; ++axis) rounded += std::fabs(velocity[axis]) * 0.5 * spacingAt(velocity[axis]);
    const double height = spacingAt(body.position.y);
    if (std::fabs(velocity.y) * dt >= 0.5 * height) rounded += pull * 0.5 * height;
    return static_cast<double>(body.mass) * rounded;
}

// A joint has no slop: its recovery meets each step's rounding of where its bodies lie, a speed of the spacing there over a step, walking as the root of the steps, against the body's momentum; leaves the body a spacing higher or lower, against its weight; and closes that spacing at its spring's closing rate, a speed of its own, at rest too.
double jostledOf(const Body& body, float reach, float pull, const World& world, int steps) {
    const float dt = world.params.dt;
    const glm::vec3 place = glm::abs(body.position) + glm::vec3(reach);
    const double spacing = spacingAt(std::max({place.x, place.y, place.z}));
    const double walks   = std::sqrt(static_cast<double>(steps));
    const double walked  = glm::length(body.linearVelocity) * spacing / dt * walks;
    const double closing = spacing * softOf(JOINT_HERTZ, JOINT_DAMPING, world).closing();
    return body.mass * (walked + pull * spacing + 0.5 * closing * closing);
}

// A sub-step takes the velocity, then the position at it, so bodies rising lie half a sub-step's travel at their speed over where their energy would put them, and falling as far under: their weight times that, summed, which a swing trades back and forth (the modified energy of symplectic Euler, Hairer, Lubich and Wanner, "Geometric Numerical Integration", IX.3).
double offsetOf(const World& world, const std::vector<uint32_t>& ids, float pull) {
    double offset = 0.0;
    for (const uint32_t k : ids) offset += static_cast<double>(world.bodies[k].mass) * pull * world.bodies[k].linearVelocity.y;
    return 0.5 * subStepOf(world) * offset;
}

// What the joints' springs may give closing the gaps they were handed: what each holds stretched by its gap, the pair's reduced mass times its rate times the gap, squared, half, of what the step moves: a chain built a float's spacing apart at rest. Not the speed its damped recovery closes the gap at: the passes of a chain's joints, met one after another, closed gaps of a float's spacing 3.6 times as fast in energy.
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
        // A rod with no length keeps the first step's: no gap handed.
        const float apart = glm::length(to - at);
        float length = apart;
        if (joint.distance >= 0.0f) length = joint.distance;
        else if (joint.resolvedDistance >= 0.0f) length = joint.resolvedDistance;
        const float gap = joint.type == JointType::Distance ? std::fabs(apart - length) : apart;
        // One body moved: its own mass; two: their reduced mass.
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

// Why a body the step carried out of the domain is no longer one it takes; empty for none. Only off the world's edge, or flung past MAX_SPEED by a strike, is it the caller's to leave out; anything else is the step's.
std::string leftOf(const World& world, uint32_t index, bool flung) {
    const Unfit why = unfit(world.bodies[index], world.parts, world.params);
    if (why == Unfit::None) return std::string();
    if (why == Unfit::PastExtent || (flung && why == Unfit::TooFast)) return said(why);
    return std::string("flung out of the domain: ") + said(why);
}

// A floor of kind (0 a box, 1 a mesh, 2 a height grid), its top at at.y, half across each way from at, its seams cell apart; its face or its box as the scene's own shape.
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

// The scene's middle: the world's origin, or as near a corner of it as across, above and below leave; the origin's height when neither way leaves room.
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

// The pull of a scene and the step that carries it: gravity up to MAX_ACCELERATION, at a step from MAX_DT down.
void pullOf(Draw& draw, World& world, float& pull) {
    pull                 = draw.pick({9.81f, MAX_ACCELERATION, 1.0f});
    world.params.gravity = glm::vec3(0.0f, -pull, 0.0f);
    world.params.dt      = draw.pick(
        {MAX_DT, 1.0f / 64.0f, 1.0f / 120.0f, 1.0f / 240.0f, 1.0f / 480.0f, 1.0f / 1000.0f}
    );
}

// A scene's surfaces, the defaults among them.
Surface surfaceOf(Draw& draw) {
    Surface surface;
    surface.friction    = draw.pick({0.0f, 0.02f, 0.5f, 0.9f, 2.0f});
    surface.restitution = draw.pick({0.0f, 0.2f, 0.5f, 0.95f, 1.0f});
    surface.undamped    = draw.chance(0.5f);
    return surface;
}

// A kind's scenes: how many failed, left the domain the caller's way, or were still moving at the end.
struct Tally {
    int failed = 0;  ///< Scenes a check failed
    int left   = 0;  ///< Scenes the step carried off the world, or flung past MAX_SPEED where a strike may
    int awake  = 0;  ///< Scenes still moving at their end, measured at rest by nothing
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

// The parts of a dropped body: one, or two or three at offsets about its origin, as a dumbbell, an L or a table.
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

TEST("the domain's corners: a body of every shape and size, one part or several, dropped turned on every floor anywhere in the world, keeps every part's center over the floor, makes no energy, and rests no deeper than twice its sink") {
    Tally tally;
    // Kept: 1993, a body landing 52 cm deep, held there past SLEEP_DELAY while the recovery lifts it (liftTime).
    for (const uint32_t seed : seeds({1993})) {
        Draw draw(seed);
        World world;
        std::deque<HeightGrid> grids;
        float pull = 0.0f;
        pullOf(draw, world, pull);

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

        // Laid flat, a hair off it, or anyhow; dropped from touching, from a hair above, or from up to as high as it is; over a seam's corner, on a seam, or anywhere, its origin over the floor.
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
            "drop seed %u: %s mass %g, %s floor %g across at (%g %g %g) cells %g, tilt %g gap %g, friction %g restitution %g%s, pull %g dt %g",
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
            world.params.dt
        );

        // Long enough to fall from where it was let go and then come to rest.
        const float far    = std::max({std::fabs(at.x), std::fabs(at.y), std::fabs(at.z)}) + reach;
        const double start = stateOf(world[index], world.parts, pull, at.y).energy;
        const float lever  = leverOf(world[index], world.parts);
        const float fall   = std::sqrt(2.0f * (gap + reach) / pull);
        const int steps    = static_cast<int>(std::min(fall + 4.0f, 12.0f) / world.params.dt);
        std::string broke  = unfitOf(world);
        if (!broke.empty()) broke = "the scene is unfit: " + broke;
        bool left = false;
        // No deeper than at rest, and what a body still settling may have left ("The domain", sleep), for longer than it takes to fall asleep once the recovery has lifted the deepest landing since it was last that shallow: a body held deeper is stuck.
        const float rest     = restingFor(pull, lever, far, world);
        const float settling = rest + SLEEP_SPEED / contactSoft(world).closing();
        const float sunk     = lever * sinkOf(pull, world.params.dt);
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
            rounded += roundedOf(began, pull, world.params.dt);
            world.step();
            kept                = std::max(kept, travelOf(began, world[index], world.parts, speed, deep, world.params.dt));
            const double most   = start + rounded + slackFor(began, world.parts, pull, at.y, far, lever, kept, world.params.dt, s + 1);
            const double energy = stateOf(world[index], world.parts, pull, at.y).energy;
            const float now     = depthIn(solidsOf(world, index), floor);
            deepFor = now > settling ? deepFor + world.params.dt : 0.0f;
            landed  = deepFor > 0.0f ? std::max(landed, now) : 0.0f;
            const float lifted = liftTime(landed, settling, sunk, contactSoft(world));
            if (!finite(world[index])) broke = "not finite";
            else if (energy > most) broke = say("energy %g, past %g", energy, most);
            else if (deepFor > SLEEP_DELAY + lifted) {
                broke = say("%g deep for %g s, past %g, landed %g deep", now, deepFor, settling, landed);
            }
            else broke = partInside(solidsOf(world, index), floor, "the floor");
            if (!broke.empty()) broke = say("step %d: %s", s, broke.c_str());
        }
        tally.left += left ? 1 : 0;
        // Rolling has no end on a level floor, and a tall body may still be falling over: what came to rest is measured at rest.
        const bool resting = restingAt(world[index]);
        if (s == steps && !resting) {
            ++tally.awake;
            if (saying()) std::printf("AWAKE %s\n", scene.c_str());
        }
        const float deep = depthIn(solidsOf(world, index), floor);
        if (saying() && s == steps && resting) std::printf("REST %g of %g %s\n", deep, rest, scene.c_str());
        if (broke.empty() && s == steps && resting && deep > rest) broke = say("at rest %g deep, past %g", deep, rest);
        tally.end(scene, broke);
    }
    tally.report("drop");
    CHECK(tally.failed == 0);
}

TEST("the domain's corners: a body whose fastest point moves as fast as MAX_SPEED, head-on or grazing, never ends a part's center past the front of a floor, a slab or a log of what no contact pushes, still or moved by its caller") {
    Tally tally;
    // Kept: 2028, a plank grazing a mesh at 50 m/s, whose friction rode the move at a cone its own push had narrowed (fitCone).
    for (const uint32_t seed : seeds({2028})) {
        Draw draw(seed + 0x10000u);
        World world;
        std::deque<HeightGrid> grids;
        float pull = 0.0f;
        pullOf(draw, world, pull);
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

        // What it meets spans the world: a slab as thin as unfit takes, a mesh, a grid, or a log lying across its path; static, or kinematic and still, or moved by its caller into the body.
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
        // Moved up into a body coming down at it, or along the path into one coming at it; slow enough to stay in the world for the run.
        const float push = wall.motion == Motion::Kinematic ? draw.pick({0.0f, 1.0f, 10.0f, 100.0f}) : 0.0f;
        float cell = span / 32.0f;
        if (barrier == 3) {
            // Lying square to the path, its top at y = 0.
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

        // Its fastest point at up to MAX_SPEED, its origin's share of that drawn, the pull's half second and the barrier's push left out of it.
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
        // Its center's straight path crosses the surface's top halfway through the run, from no lower than its own reach above it.
        const float rise = std::max(angleCs.y * speed * run * 0.5f, reach * 1.01f + MIN_SIZE);
        body.position = -along * (angleCs.x * speed * run * 0.5f) + glm::vec3(0.0f, rise, 0.0f);
        const uint32_t index = world.add(body, {part});
        // Spun as fast as leaves its fastest point at the budget.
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
            "fast seed %u: %s mass %g restitution %g, at %g m/s spin %g rad/s (fastest %g), %g rad off the surface, into a %s %s (thick %g, log radius %g) pushed at %g, pull %g dt %g",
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
            world.params.dt
        );
        const int steps   = static_cast<int>(run / world.params.dt);
        std::string broke = unfitOf(world);
        if (!broke.empty()) broke = "the scene is unfit: " + broke;
        bool left = false;
        int still = 0;
        for (int s = 0; s < steps && broke.empty(); ++s) {
            // The step may fling it past MAX_SPEED, a rod struck at its end turning faster than it came: past there the domain no longer holds it.
            if (s > 0 && !leftOf(world, index, true).empty()) {
                left = true;
                break;
            }
            // Its caller moves the barrier on by its velocity, to where this step's move ends.
            world[0].position += world[0].linearVelocity * world.params.dt;
            // From the step before: a bounce takes the speed it came in at, from up to a step's travel off where it touched, each time it bounces. A barrier its caller moves works on it.
            const State before = stateOf(world[index], world.parts, pull, 0.0f);
            const Body was = world[index];
            const glm::vec3 wasOff = was.position - world[0].position;
            const float deep = depthIn(
                solidsOf(world, index),
                barrier == 0 || barrier == 3 ? solidOf(world[0], world.parts[0]) : faceOf(world[0].position, span * 0.999f)
            );
            world.step();
            const float travel = travelOf(was, world[index], world.parts, before.speed, deep, world.params.dt);
            const double most = push > 0.0f ? 1e300 : before.energy + slackFor(was, world.parts, pull, 0.0f, MAX_EXTENT, 1.0f, travel, world.params.dt, 1);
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
                // Past the front: behind a slab's top or a level face, anywhere along it.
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

TEST("the domain's corners: a body resting on another as much as thirty times heavier or lighter, or across a cradle of two logs up to as long as the world, turned near parallel, keeps every part's center out of what holds it, makes no energy, and rests no deeper than twice its sink under its load") {
    Tally tally;
    // Kept: 3613, a body landing 41 cm into the one under it, held there past SLEEP_DELAY while the recovery lifts it (liftTime).
    for (const uint32_t seed : seeds({3613})) {
        Draw draw(seed + 0x20000u);
        World world;
        float pull = 0.0f;
        pullOf(draw, world, pull);
        const float sink = sinkOf(pull, world.params.dt);
        const Surface surface = surfaceOf(draw);

        // A load R times what bears it sinks both (1 + R) times as far; each part stays four times that thick, as the domain asks.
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
        // Laid along X, then turned about Y from the cradle's or the lower box's long axis: along it, a hair off, either side of three degrees, where it once lay along by an angle, or across.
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
            // Two static logs along X, side by side with a gap the top spans; as long as the world lets them be.
            float logR  = draw.pick({MIN_SIZE, draw.between(MIN_SIZE, 1.0f), draw.between(1.0f, 50.0f)});
            float apart = std::min(draw.pick({0.0f, 0.5f, 0.9f}) * leastOf(top), 0.9f * topReach);
            // In the groove it bears its weight on two contacts each leaning theta off upright, a load of 1 / (2 cos theta) on each: a narrow groove, a small body between wide logs, is a heavy load, which the domain holds to MAX_CONTACT_LOAD and to a body four times its sink thick at its lightest point.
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
            // Set where it first touches them coming down into their groove: dropped into a narrow one, its blow wedges it deeper than its weight would.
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
            // Its contacts lean in theta off upright; past friction's cone their push cannot lift it, so it stays as deep as the step it landed in carried it ("The domain", a wedge).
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
            // Each set a hair into what bears it, so its first step finds the contact: let go above a Dynamic body, it falls in as a fast body would, which only what no contact pushes holds ("Fast bodies").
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
            "stack seed %u: %s mass %g turned %g, %s, friction %g restitution %g%s, pull %g dt %g",
            seed,
            describe(top).c_str(),
            upper.mass,
            across,
            what.c_str(),
            surface.friction,
            surface.restitution,
            surface.undamped ? " undamped" : "",
            pull,
            world.params.dt
        );
        std::vector<uint32_t> moving = {index};
        if (lower != NO_BODY) moving.push_back(lower);
        // What each bears at its lightest point, over its own weight: the upper its load, and on a box the lower's give too, the two contact's masses in series; the lower its own and the upper's.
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
        // What holds each: the upper the lower or the logs, the lower the floor; and of those, what no contact pushes, which the hold stops it at.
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
        // How deep a body may rest: twice its sink under its load in what holds it, the upper in the lower or the logs, the lower in the floor. Held where it rests: the deeper it lies in a cradle the further over its contacts lean, and friction holds back the share of each one's push that would slide it up and out, all of it where the wedge locks. A body its landing carried deeper than its touch, as deep as a step carries its fastest point, which the hold keeps to about its least half-size, rests where what is left of the push bears its weight, no deeper than it landed ("The domain", a wedge).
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
        // Each no deeper than it rests, and what a body still settling may have left, for longer than it takes to fall asleep once the recovery has lifted the deepest landing since it was last that shallow: a body held deeper is stuck.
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
            for (const uint32_t k : moving) rounded += roundedOf(world[k], pull, world.params.dt);
            world.step();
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
                    world.params.dt,
                    s + 1
                );
                if (broke.empty() && !finite(world[k])) broke = "not finite";
                energy += stateOf(world[k], world.parts, pull, base).energy;
            }
            if (broke.empty() && energy > most) broke = say("energy %g, past %g", energy, most);
            for (size_t i = 0; i < moving.size() && broke.empty(); ++i) {
                const float now   = deepIn(moving[i], underOf(moving[i]));
                const float rests = restOf(moving[i], now) + SLEEP_SPEED / contactSoft(world).closing();
                deepFor[i] = now > rests ? deepFor[i] + world.params.dt : 0.0f;
                landed[i]  = deepFor[i] > 0.0f ? std::max(landed[i], now) : 0.0f;
                const float sunk   = borne(moving[i]) * sinkOf(pull, world.params.dt);
                const float lifted = liftTime(landed[i], rests, sunk, contactSoft(world));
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
        // Each body at rest no deeper than it rests.
        for (const uint32_t k : moving) {
            const bool resting = restingAt(world[k]);
            if (s == steps && !resting) {
                ++tally.awake;
                if (saying()) std::printf("AWAKE %s: body %u\n", scene.c_str(), k);
            }
            if (s != steps || !resting) continue;
            const float deep = deepIn(k, underOf(k));
            const float most = restOf(k, deep);
            if (saying()) std::printf("REST %g of %g %s: body %u\n", deep, most, scene.c_str(), k);
            if (broke.empty() && deep > most) broke = say("body %u at rest %g deep, past %g", k, deep, most);
        }
        tally.end(scene, broke);
    }
    tally.report("stack");
    CHECK(tally.failed == 0);
}

TEST("the domain's corners: a body hung by a point or a distance joint anchored as far off it as unfit takes, turned and swung, makes no energy and ends its joint stretched no further than twice what its load stretches the joint's spring") {
    Tally tally;
    // Kept: 2352, a capsule spun slowly at 1 ms steps, whose turn's rounding walks past one spread (slackFor); 2912, a ball spun on a rod, which needs ROUNDING_SHARE's reading.
    for (const uint32_t seed : seeds({2352, 2912})) {
        Draw draw(seed + 0x30000u);
        World world;
        float pull = 0.0f;
        pullOf(draw, world, pull);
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

        // The anchor at its center, at a corner or an end, or as far off along a drawn way as MAX_ANCHOR_SPREAD lets it be.
        const glm::vec3 inertia = MassModel::of(&part, 1, partBounds(part)).inertia(1.0f);
        const glm::vec3 way     = draw.direction();
        const glm::vec3 sq      = way * way;
        const float turnsBy = (sq.y + sq.z) / inertia.x + (sq.x + sq.z) / inertia.y
            + (sq.x + sq.y) / inertia.z;
        const int where = draw.pick({0, 1, 2, 2});
        const float share = draw.pick({0.5f, 0.95f, 0.999f});
        const glm::vec3 corner = part.shape == Shape::Box ? part.halfExtents : glm::vec3(0.0f, part.halfHeight + part.radius, 0.0f);
        glm::vec3 anchor = where == 0 ? glm::vec3(0.0f) : where == 1 ? corner * glm::sign(way + glm::vec3(1e-9f)) : way * std::sqrt(share * MAX_ANCHOR_SPREAD / turnsBy);
        // A rod is fastened on its body, within its bound (unfit): at its center, a corner, or anywhere inside.
        const bool distance = draw.chance(0.5f);
        if (distance && where == 2) {
            const AABB bound = partBounds(part);
            // Each share named, as a call's arguments are taken in no set order.
            const float acrossX = draw.between(0.0f, 1.0f);
            const float acrossY = draw.between(0.0f, 1.0f);
            const float acrossZ = draw.between(0.0f, 1.0f);
            anchor = bound.min + (bound.max - bound.min) * glm::vec3(acrossX, acrossY, acrossZ);
        }
        const float rod = draw.pick({least, 1.0f, 10.0f});
        const glm::vec3 hang = draw.direction();
        // An anchor no further off than leaves the scene's room inside the world.
        const float furthest = MAX_EXTENT - 2.0f * rod - 2.0f * reachOf(part) - 1.0f;
        if (glm::length(anchor) > furthest) anchor *= furthest / glm::length(anchor);
        const float arm    = glm::length(anchor);
        const float room   = arm + 2.0f * rod + 2.0f * reachOf(part) + 1.0f;
        const glm::vec3 at = placeOf(draw, room, room, room);

        // The pivot at the anchor, or a rod's length off it; let go swung and spun, its fastest point within MAX_SPEED.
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
            "hung seed %u: %s mass %g, a %s joint anchored at (%g %g %g), %g off, rod %g, swung %g spun %g%s, pull %g dt %g",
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
            world.params.dt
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
            rounded += roundedOf(world[index], pull, world.params.dt);
            const double most = start + rounded + slackFor(
                world[index],
                world.parts,
                pull,
                at.y,
                far,
                1.0f,
                0.0f,
                world.params.dt,
                s + 1
            ) + ROUNDING_SHARE * stateOf(world[index], world.parts, 0.0f, at.y).energy
                + jostledOf(world[index], reachOf(part), pull, world, s + 1);
            world.step();
            const double energy = stateOf(world[index], world.parts, pull, at.y).energy;
            const double risen  = std::max(0.0, offsetOf(world, {index}, pull) - offset);
            if (!finite(world[index])) broke = "not finite";
            else if (energy > most + risen) broke = say("energy %.9g, past %.9g", energy, most + risen);
            if (!broke.empty()) broke = say("step %d: %s", s, broke.c_str());
        }
        tally.left += left ? 1 : 0;
        // At the end, its joint stretched by its load: the pull, and what turning the body about the pivot asks of it there.
        if (broke.empty() && s == steps) {
            const Body& hung = world[index];
            const State state = stateOf(hung, world.parts, pull, at.y);
            const glm::vec3 onBody = hung.position + hung.rotation * anchor;
            const float apart = glm::length(onBody - world.joints[0].fixedPosition);
            const float gap   = distance ? std::fabs(apart - world.joints[0].resolvedDistance) : apart;
            // The anchor swung about the rod's far end, and turned about the body's center.
            const glm::vec3 moving = hung.linearVelocity + glm::cross(hung.angularVelocity, onBody - hung.position);
            const float spun  = glm::length(hung.angularVelocity);
            const float swung = (distance ? glm::dot(moving, moving) / std::max(apart, MIN_SIZE) : 0.0f)
                + spun * spun * glm::length(state.center - onBody);
            // At rest a load a stretches it a over its spring squared, at the sub-step it is made for; turning, its axis turns a sub-step's angle on, which the spring closes at its closing rate: a h / 2 more over that rate. And far out, what rounds away, and what the gap's own sums round there: the anchor's world point, a spacing along each axis.
            const Soft spring   = softOf(JOINT_HERTZ, JOINT_DAMPING, world);
            const float rate    = springRate(JOINT_HERTZ, subStepOf(world));
            const float stretch = 1.0f / (rate * rate) + subStepOf(world) / (2.0f * spring.closing());
            const float stuck   = stuckAt(far, spring, world.params.dt);
            const float held    = pull * 1.0f / (rate * rate) + swung * stretch;
            const float bound   = 2.0f * held + CONTACT_TOLERANCE + stuck + std::sqrt(3.0f) * spacingAt(far);
            if (saying()) std::printf("GAP %g of %g %s\n", gap, bound, scene.c_str());
            if (gap > bound) broke = say("its joint %g apart at the end, past %g", gap, bound);
        }
        tally.end(scene, broke);
    }
    tally.report("hung");
    CHECK(tally.failed == 0);
}

TEST("the domain's corners: a chain of two to five bodies on point joints at their ends or distance joints between their ends or their centers, each bearing up to three times its weight or a third of it, hung or free, swung and spun as one, makes no energy") {
    Tally tally;
    for (const uint32_t seed : seeds()) {
        Draw draw(seed + 0x50000u);
        World world;
        float pull = 0.0f;
        pullOf(draw, world, pull);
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
        // Each link's mass from the lowest up, what hangs below it over its own weight as drawn: at most MAX_JOINT_LOAD ("The domain", a joint's load), as much as itself, or a third, and all of them scaled to a drawn weight inside the masses unfit takes.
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

        // Down a drawn line from the top, each link along it, twisted about it and tilted off it as drawn, a gap apart for rods.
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
        // Each draw named, as an operator's operands are taken in no set order.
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
            // Turning as one about the top, or moving and turning as one when free: no joint is drawn apart.
            body.angularVelocity = spin;
            body.linearVelocity  = (hung ? glm::vec3(0.0f) : push) + glm::cross(spin, body.position - at);
            surface.onto(body);
            ids.push_back(world.add(body, {part}));
            end = body.position + way * reachOf(part);
        }
        // A joint's anchor on a link: a point joint's where it meets the next; a rod's at the link's center or its end along its own length, on the body (unfit).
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
            "chain seed %u: %d links of %s%s, %s%s, each bearing %g its weight, the lowest %g, tilt %g, spun %g pushed %g%s, at (%g %g %g), pull %g dt %g",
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
            world.params.dt
        );
        const auto energyOf = [&](bool moving) {
            double sum = 0.0;
            for (const uint32_t k : ids) {
                const State state = stateOf(world[k], world.parts, moving ? 0.0f : pull, at.y);
                sum += state.energy;
            }
            return sum;
        };
        const float far     = std::max({std::fabs(at.x), std::fabs(at.y), std::fabs(at.z)}) + length;
        const double start  = energyOf(false) + handedOf(world);
        const double offset = offsetOf(world, ids, pull);
        const int steps     = static_cast<int>(3.0f / world.params.dt);
        std::string broke   = unfitOf(world);
        if (!broke.empty()) broke = "the scene is unfit: " + broke;
        bool left = false;
        double rounded = 0.0;
        for (int s = 0; s < steps && broke.empty() && !left; ++s) {
            // A whip flings its light end past MAX_SPEED on the heavy links' energy: the caller's to take out, the energy check holding whether the step made any.
            for (const uint32_t k : ids) {
                const std::string out = s > 0 ? leftOf(world, k, true) : std::string();
                if (out.rfind("flung", 0) == 0 && broke.empty()) broke = say("step %d: %s", s, out.c_str());
                left = left || !out.empty();
            }
            if (left) break;
            for (const uint32_t k : ids) rounded += roundedOf(world[k], pull, world.params.dt);
            double most = start + rounded + ROUNDING_SHARE * energyOf(true);
            for (size_t i = 0; i < ids.size(); ++i) {
                // What its joints hold: its weight, and the drawn spin's pull about an axis no further off than the chain is long. Not the spin it has now, which the class below raises, nor the table's twice the sink under what hangs under it: in a chain that grant is as large as what a link light against its load, turning faster than a step follows, makes (joints.cpp), the class this kind is to catch. So a link's spring under a heavy load is not granted.
                const Body& link   = world[ids[i]];
                const float pulled = pull + spinRate * spinRate * length;
                most += slackFor(link, world.parts, pulled, at.y, far, 1.0f, 0.0f, world.params.dt, s + 1);
                most += jostledOf(link, reachOf(parts[i]), pull, world, s + 1);
            }
            world.step();
            for (const uint32_t k : ids) {
                if (broke.empty() && !finite(world[k])) broke = say("step %d: not finite", s);
            }
            const double energy = energyOf(false);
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

TEST("the domain's corners: a stack of one to eight crates on a floor, struck from above or the side at any restitution, friction and damping, or bodies in a row met by a kinematic body moving through them, makes no energy") {
    Tally tally;
    for (const uint32_t seed : seeds()) {
        Draw draw(seed + 0x40000u);
        World world;
        std::deque<HeightGrid> grids;
        float pull = 0.0f;
        pullOf(draw, world, pull);
        const bool mover = draw.chance(0.25f);
        if (mover) {
            pull                 = 0.0f;
            world.params.gravity = glm::vec3(0.0f);
        }
        const float dt = world.params.dt;

        // The crates, each bearing those above it, at most MAX_CONTACT_LOAD times its weight, and four times its sink thick under that.
        const int crates  = 1 + static_cast<int>(draw.unit() * 8.0f);
        const float least = std::max(MIN_SIZE, 4.0f * 2.0f * static_cast<float>(crates) * sinkOf(pull, dt));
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
            // A row along X with no pull, a stack along Y on the floor with one.
            body.position = mover ? glm::vec3(2.0f * size * static_cast<float>(c), asideX, asideZ) : glm::vec3(at.x + asideX, height + half.y, at.z + asideZ);
            height += 2.0f * half.y;
            moving.push_back(world.add(body, {boxPart(half)}));
            masses.push_back(body.mass);
        }
        std::string broke = unfitOf(world);
        if (!broke.empty()) broke = "the scene is unfit: " + broke;
        // Settled first, so the strike meets a stack at rest; a stack toppled off the world's edge has left it, its last step too.
        bool left = false;
        std::string away;
        for (int s = 0; !mover && broke.empty() && !left && s < static_cast<int>(1.0f / dt); ++s) {
            world.step();
            for (const uint32_t k : moving) {
                if (away.empty()) away = leftOf(world, k, false);
            }
            left = !away.empty();
        }

        // The striker: a ball, a box or a capsule at most the crates' size, of up to thirty times a crate's mass either way, coming in from above, the side or aslant, slower than its core's radius a step, as the domain asks of a body falling onto a Dynamic one.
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
            // A kinematic slab behind the row, carried into it along X as its caller would: where the step ends with it, its velocity its move over dt.
            Body driven;
            driven.motion         = Motion::Kinematic;
            driven.position       = glm::vec3(-size - small - 1e-4f, 0.0f, 0.0f);
            driven.linearVelocity = glm::vec3(speed, 0.0f, 0.0f);
            frame                 = driven.linearVelocity;
            slab                  = world.add(driven, {boxPart(glm::vec3(small, 2.0f * size, 2.0f * size))});
        } else {
            const Body& top = world[moving[static_cast<size_t>(draw.unit() * static_cast<float>(crates))]];
            const glm::vec3 in = way == 0 ? glm::vec3(0.0f, -1.0f, 0.0f) : way == 1 ? glm::vec3(1.0f, 0.0f, 0.0f) : glm::normalize(glm::vec3(1.0f, -1.0f, 0.0f));
            // Its reach clear of every crate: over the top one, or beside the one that stands out furthest that way, as their offsets stagger them, and as far above a crate's middle aslant.
            const float clear = reach + 1e-4f;
            float side = top.position.x;
            for (const uint32_t k : moving) side = std::min(side, world[k].position.x);
            striker.position = way == 0 ? world[moving.back()].position + glm::vec3(0.0f, flat * size + clear, 0.0f)
                                        : glm::vec3(
                                            side - size - clear,
                                            top.position.y + (way == 2 ? clear : 0.0f),
                                            top.position.z
                                        );
            // Over the floor, where a strike from the side would start it inside.
            striker.position.y     = std::max(striker.position.y, at.y - partBounds(part).min.y + 1e-4f);
            striker.linearVelocity = in * speed;
            moving.push_back(world.add(striker, {part}));
        }

        const std::string scene = say(
            "struck seed %u: %d crates %g (%g flat) mass %g offset %g, restitution %g%s friction %g%s, %s %s mass %g restitution %g at %g m/s way %d, %s pull %g dt %g",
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
            dt
        );
        // Measured in the mover's frame, where it is a wall: no step may add to what the bodies carry relative to it. Their energy, and of it what they carry as they move.
        const auto energyOf = [&](double pulled) {
            double energy = 0.0;
            for (const uint32_t k : moving) {
                Body seen = world[k];
                seen.linearVelocity -= frame;
                energy += stateOf(seen, world.parts, pulled, at.y).energy;
            }
            return energy;
        };
        // What a float has rounded the bodies' energy by over the steps.
        double rounded = 0.0;
        const float far = std::max({std::fabs(at.x), std::fabs(at.y), std::fabs(at.z)}) + height + 2.0f * size;
        const double start = energyOf(pull);
        const int steps = static_cast<int>(2.0f / dt);
        if (broke.empty() && !left) broke = unfitOf(world);
        if (!broke.empty() && broke.rfind("the scene", 0) != 0) broke = "the scene is unfit: " + broke;
        // What each body bears: the crates above it and the striker, over its own weight.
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
                rounded += roundedOf(world[k], pull, world.params.dt);
            }
            if (slab != NO_BODY) world[slab].position += frame * dt;
            world.step();
            double most = start + rounded + ROUNDING_SHARE * energyOf(0.0);
            for (size_t i = 0; i < moving.size(); ++i) {
                const float going = stateOf(began[i], world.parts, pull, at.y).speed;
                kept[i] = std::max(kept[i], travelOf(began[i], world[moving[i]], world.parts, going, deep[i], dt));
                most += slackFor(began[i], world.parts, pull, at.y, far, loads[i], kept[i], dt, s + 1);
            }
            for (const uint32_t k : moving) {
                if (broke.empty() && !finite(world[k])) broke = "not finite";
            }
            const double energy = energyOf(pull);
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
