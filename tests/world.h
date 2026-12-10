#pragma once

// A world as a caller keeps one, for the tests that step a world.

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <deque>
#include <random>
#include <thread>
#include <tuple>
#include <utility>
#include <vector>

#include <glm/glm.hpp>
#include <glm/gtc/quaternion.hpp>

#include "vkm_physics/body.h"
#include "vkm_physics/collision/height_grid.h"
#include "vkm_physics/collision/triangle_mesh.h"
#include "vkm_physics/detail/mass_model.h"
#include "vkm_physics/joint.h"
#include "vkm_physics/part.h"
#include "vkm_physics/stepper.h"
#include "vkm_physics/workers.h"

#include "vkm_test/scratch.h"

#if defined(__has_feature)
#if __has_feature(thread_sanitizer) || __has_feature(address_sanitizer)
#define VKM_PHYSICS_SANITIZED 1
#endif
#endif
#if defined(__SANITIZE_THREAD__) || defined(__SANITIZE_ADDRESS__)
#define VKM_PHYSICS_SANITIZED 1
#endif

// Not Vkm::Test, which has a Body too.
namespace Vkm::PhysicsTest {

#ifdef VKM_PHYSICS_SANITIZED
constexpr bool SANITIZED = true;  ///< Built with a sanitizer, under which each step takes far longer
#else
constexpr bool SANITIZED = false;
#endif

/// Skip a long test that steps on one thread when a sanitizer is on.
inline void skipSanitized() {
    if (SANITIZED) Test::skip("on one thread a sanitizer finds nothing, and so many steps outlast CI's time for a test");
}

/// Runs the indices on four threads of its own, in an order shuffled by @p seed.
struct ShuffledWorkers : Physics::Workers {
    explicit ShuffledWorkers(uint32_t seed) : random(seed) {}

    void forEach(size_t count, const Physics::Job& job) override {
        std::vector<size_t> order(count);
        for (size_t i = 0; i < count; ++i) order[i] = count - 1 - i;
        for (size_t i = count; i > 1; --i) std::swap(order[i - 1], order[random() % i]);
        std::atomic<size_t>      next{0};
        std::vector<std::thread> threads;
        for (int t = 0; t < 4; ++t) {
            threads.emplace_back([&] {
                for (size_t at = next++; at < count; at = next++) job.run(job.state, order[at]);
            });
        }
        for (std::thread& thread : threads) thread.join();
    }

    std::mt19937 random;
};

/// A box part with half-sizes @p half, at @p center in its body's frame.
inline Physics::Part boxPart(const glm::vec3& half, const glm::vec3& center = glm::vec3(0.0f)) {
    Physics::Part part;
    part.shape       = Physics::Shape::Box;
    part.center      = center;
    part.halfExtents = half;
    return part;
}

/// A capsule part along its body's Y axis; with a @p halfHeight of 0 it is a ball.
inline Physics::Part capsulePart(float radius, float halfHeight, const glm::vec3& center = glm::vec3(0.0f)) {
    Physics::Part part;
    part.shape      = Physics::Shape::Capsule;
    part.center     = center;
    part.radius     = radius;
    part.halfHeight = halfHeight;
    return part;
}

/// A flat square mesh, @p size across and cut into @p cells by @p cells squares, centered on the origin with its front up.
inline Physics::TriangleMesh gridMesh(float size, int cells) {
    std::vector<glm::vec3> points;
    const float  step = size / static_cast<float>(cells);
    const float  low  = -size * 0.5f;
    for (int z = 0; z < cells; ++z) {
        for (int x = 0; x < cells; ++x) {
            const glm::vec3 a(low + x * step, 0.0f, low + z * step);
            const glm::vec3 b(a.x + step, 0.0f, a.z);
            const glm::vec3 c(a.x, 0.0f, a.z + step);
            const glm::vec3 d(a.x + step, 0.0f, a.z + step);
            // Counter-clockwise seen from above.
            for (const glm::vec3& p : {a, c, b, b, c, d}) points.push_back(p);
        }
    }
    return Physics::TriangleMesh(std::move(points));
}

/// The heights of gentle hills for a HeightGrid, row by row: @p resolution points a side, @p spacing apart.
inline std::vector<float> hills(uint32_t resolution, float spacing) {
    std::vector<float> heights;
    const float half = 0.5f * static_cast<float>(resolution - 1) * spacing;
    for (uint32_t j = 0; j < resolution; ++j) {
        for (uint32_t i = 0; i < resolution; ++i) {
            const float x = static_cast<float>(i) * spacing - half;
            const float z = static_cast<float>(j) * spacing - half;
            heights.push_back(0.3f * std::sin(x * 0.7f) * std::cos(z * 0.5f));
        }
    }
    return heights;
}

/// The triangles of @p grid as a mesh.
inline Physics::TriangleMesh meshOf(const Physics::HeightGrid& grid) {
    std::vector<glm::vec3> points;
    for (uint32_t t = 0; t < grid.triangleCount(); ++t) {
        glm::vec3 corner[3];
        grid.corners(t, corner);
        points.insert(points.end(), corner, corner + 3);
    }
    return Physics::TriangleMesh(std::move(points));
}

/// What a caller hands each step, and the Stepper that takes it.
struct World {
    std::vector<Physics::Body>  bodies;
    std::vector<Physics::Part>  parts;
    std::vector<Physics::Joint> joints;
    Physics::StepParams         params;
    Physics::Stepper            stepper;
    Physics::Workers            serial;

    std::deque<Physics::TriangleMesh> meshes;  ///< A deque, because the parts point at these meshes, which must not move in memory

    World() { params.dt = 1.0f / 60.0f; }

    /**
     * @brief Add a body made of the parts @p own.
     *
     * An id of 0 becomes the next free one.
     *
     * @return Its index.
     */
    uint32_t add(Physics::Body body, const std::vector<Physics::Part>& own) {
        if (body.id == 0) body.id = static_cast<uint32_t>(bodies.size()) + 1;
        body.firstPart = static_cast<uint32_t>(parts.size());
        body.partCount = static_cast<uint32_t>(own.size());
        parts.insert(parts.end(), own.begin(), own.end());
        bodies.push_back(body);
        return static_cast<uint32_t>(bodies.size() - 1);
    }

    /// Add a dynamic box with half-sizes @p half at @p position.
    uint32_t box(const glm::vec3& position, const glm::vec3& half = glm::vec3(0.5f), float mass = 1.0f) {
        Physics::Body body;
        body.position = position;
        body.mass     = mass;
        return add(body, {boxPart(half)});
    }

    /// Add a dynamic capsule that stands at @p position; with a @p halfHeight of 0 it is a ball.
    uint32_t capsule(const glm::vec3& position, float radius, float halfHeight, float mass = 1.0f) {
        Physics::Body body;
        body.position = position;
        body.mass     = mass;
        return add(body, {capsulePart(radius, halfHeight)});
    }

    /// Add a static box whose top lies at height @p top.
    uint32_t floor(float top = 0.0f, const glm::vec3& half = glm::vec3(50.0f, 0.5f, 50.0f)) {
        Physics::Body body;
        body.motion   = Physics::Motion::Static;
        body.position = glm::vec3(0.0f, top - half.y, 0.0f);
        return add(body, {boxPart(half)});
    }

    /// Add a static floor of triangles, @p size across, at height @p top with its front up.
    uint32_t meshFloor(float top = 0.0f, float size = 20.0f, int cells = 8) {
        meshes.push_back(gridMesh(size, cells));
        Physics::Body body;
        body.motion   = Physics::Motion::Static;
        body.position = glm::vec3(0.0f, top, 0.0f);
        Physics::Part part;
        part.shape = Physics::Shape::Triangles;
        part.mesh  = &meshes.back();
        return add(body, {part});
    }

    void step(int count = 1) { step(count, serial); }

    void step(int count, Physics::Workers& workers) {
        for (int i = 0; i < count; ++i) stepper.step(bodies, parts, joints, params, workers);
    }

    Physics::Body& operator[](uint32_t index) { return bodies[index]; }
};

/// A hash of the state of every body and the in-and-out fields of every joint, the same in whatever order the worlds hold them.
inline uint64_t fingerprint(
    const std::vector<Physics::Body>& bodies,
    const std::vector<Physics::Joint>& joints = {}
) {
    uint64_t hash = 14695981039346656037ull;
    const auto mix = [&](const void* data, size_t size) {
        const auto* bytes = static_cast<const unsigned char*>(data);
        for (size_t i = 0; i < size; ++i) hash = (hash ^ bytes[i]) * 1099511628211ull;
    };
    std::vector<const Physics::Body*> byId;
    for (const Physics::Body& body : bodies) byId.push_back(&body);
    std::sort(byId.begin(), byId.end(), [](const Physics::Body* a, const Physics::Body* b) {
        return a->id < b->id;
    });
    for (const Physics::Body* body : byId) {
        mix(&body->id, sizeof(body->id));
        mix(&body->position, sizeof(body->position));
        mix(&body->rotation, sizeof(body->rotation));
        mix(&body->linearVelocity, sizeof(body->linearVelocity));
        mix(&body->angularVelocity, sizeof(body->angularVelocity));
        mix(&body->sleeping, sizeof(body->sleeping));
        mix(&body->sleepTimer, sizeof(body->sleepTimer));
    }
    // As the step tells joints apart.
    const auto idOf = [&](uint32_t body) {
        return body == Physics::NO_BODY ? Physics::NO_BODY : bodies[body].id;
    };
    const auto key = [&](const Physics::Joint* joint) {
        return std::make_tuple(idOf(joint->bodyA), idOf(joint->bodyB), joint->id);
    };
    std::vector<const Physics::Joint*> byKey;
    for (const Physics::Joint& joint : joints) byKey.push_back(&joint);
    std::sort(byKey.begin(), byKey.end(), [&](const Physics::Joint* a, const Physics::Joint* b) {
        return key(a) < key(b);
    });
    for (const Physics::Joint* joint : byKey) {
        mix(&joint->resolvedDistance, sizeof(joint->resolvedDistance));
        mix(&joint->heldRotation, sizeof(joint->heldRotation));
        mix(&joint->heldResolved, sizeof(joint->heldResolved));
    }
    return hash;
}

/// The manifold that the last step found between bodies @p a and @p b, in either order; null when there is none.
inline const Physics::ContactManifold* manifoldOf(const World& world, uint32_t a, uint32_t b) {
    for (const Physics::ContactManifold& manifold : world.stepper.manifolds()) {
        if ((manifold.bodyA == a && manifold.bodyB == b) || (manifold.bodyA == b && manifold.bodyB == a)) {
            return &manifold;
        }
    }
    return nullptr;
}

/// Whether the last step reported bodies @p a and @p b as touching, in either order.
inline bool touches(const World& world, uint32_t a, uint32_t b) {
    for (const Physics::Touch& touch : world.stepper.touching()) {
        if ((touch.a == a && touch.b == b) || (touch.a == b && touch.b == a)) return true;
    }
    return false;
}

/// The angle between two rotations in radians, at most half a turn.
inline float turnBetween(const glm::quat& a, const glm::quat& b) {
    return 2.0f * std::acos(std::min(1.0f, std::fabs(glm::dot(a, b))));
}

/// How a body moves: its center of mass, that center's velocity, and the energy of its motion and spin, joules.
struct Reading {
    glm::dvec3 center;
    glm::dvec3 velocity;
    double     energy;
};

/**
 * @brief Read how @p body moves.
 *
 * In double and at a rotation of unit length. Read in float, the energy of a spin that stays the same would change with how its rotation is rounded.
 */
inline Reading readingOf(const Physics::Body& body, const std::vector<Physics::Part>& parts) {
    const Physics::Part* own = parts.data() + body.firstPart;
    const Physics::MassModel model = Physics::MassModel::of(own, body.partCount, Physics::bodyBounds(own, body.partCount));
    const glm::dquat turn = glm::normalize(glm::dquat(body.rotation));
    const glm::dvec3 spin(body.angularVelocity);
    const glm::dvec3 arm      = turn * glm::dvec3(model.center);
    const glm::dvec3 velocity = glm::dvec3(body.linearVelocity) + glm::cross(spin, arm);
    const glm::dvec3 spun     = glm::conjugate(turn) * spin;
    const double squared = glm::dot(velocity, velocity) + glm::dot(spun, glm::dvec3(model.inertia(1.0f)) * spun);
    return {glm::dvec3(body.position) + arm, velocity, 0.5 * body.mass * squared};
}

/// The energy of a body in joules: of its motion, and of its height above zero in the step's gravity.
inline double energyOf(const World& world, uint32_t index) {
    const Physics::Body& body = world.bodies[index];
    const Reading reading = readingOf(body, world.parts);
    const glm::dvec3 pull(world.params.gravity * body.gravityScale + body.acceleration);
    return reading.energy - body.mass * glm::dot(pull, reading.center);
}

/// How far the body's own up axis leans from straight up, degrees.
inline float tiltDegrees(const Physics::Body& body) {
    const glm::vec3 up = body.rotation * glm::vec3(0.0f, 1.0f, 0.0f);
    return glm::degrees(std::acos(glm::clamp(up.y, -1.0f, 1.0f)));
}

} // namespace Vkm::PhysicsTest
