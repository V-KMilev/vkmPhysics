#pragma once

#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

#include <glm/glm.hpp>

#include "vkm_physics/body.h"
#include "vkm_physics/collision/contact.h"
#include "vkm_physics/detail/body_frame.h"
#include "vkm_physics/detail/joint_solver.h"
#include "vkm_physics/detail/shapes.h"
#include "vkm_physics/detail/solver.h"
#include "vkm_physics/geometry/bounds.h"
#include "vkm_physics/part.h"

namespace Vkm::Physics {

/**
 * @brief Broadphase and narrowphase view of one collidable body, cached per tick.
 *
 * `body` indexes the parallel solver-body array. `immovable` is a zero BodyFrame::invMass plus the bodies a replay is not deciding; a sleeping dynamic body is not, since its contacts support what rests on it.
 */
struct ColliderProxy {
    uint32_t body = 0;

    uint32_t boxFirst     = 0;  ///< This body's parts already placed in world space, as two spans: monomorphic arrays, not a tagged list, so the quadratic pair loops test shape once per part. Filled once per body by prepare. A mesh part is in neither: it is walked per pair against the other bound.
    uint32_t boxCount     = 0;
    uint32_t capsuleFirst = 0;
    uint32_t capsuleCount = 0;

    AABB bounds;                ///< World bound of every part together
    bool immovable    = false;
    bool fixed        = false;  ///< Motion::Static: never moves at all, unlike a kinematic body.
    bool hasTriangles = false;  ///< A part is made of triangles: only then does a pair walk its parts, which the caller wrote this step, so another thread's cache lacks them.

    // Copied by prepare, so the pair loop does not reach back into the bodies.
    bool trigger      = false;
    int  layer        = 1;
    int  collidesWith = ~0;

    uint32_t firstPart = 0;  ///< Its parts in the tick's parts, as the body holds them
    uint32_t partCount = 0;
};

static_assert(sizeof(ColliderProxy) <= 64, "all a pair reads of a proxy is one cache line");

inline constexpr uint32_t NARROWPHASE_CHUNK_PAIRS = 64;  ///< Broadphase pairs in one Job index of the narrowphase. It decides who computes a pair, never the result.

/// A broadphase pair that touched this tick, as its chunk hands it to the merge.
struct TouchingPair {
    uint32_t  pair          = 0;                            ///< Index into the tick's broadphase pairs
    uint32_t  manifoldCount = 0;                            ///< Its manifolds, next in the chunk's list; none for a trigger
    glm::vec3 point         = glm::vec3(0.0f);              ///< First contact found, the event's representative
    glm::vec3 normal        = glm::vec3(0.0f, 1.0f, 0.0f);  ///< That contact's normal, A -> B
};

/**
 * @brief Everything one narrowphase chunk writes, so chunks on different threads share nothing.
 *
 * Cleared, not rebuilt, so it stops allocating after its busiest tick. Merged in chunk then pair order, so the result matches one thread sweeping every pair.
 */
struct NarrowphaseChunk {
    std::vector<TouchingPair>    touching;        ///< In pair order
    std::vector<ContactManifold> manifolds;       ///< The touching pairs', end to end, same order
    std::vector<uint32_t>        meshCandidates;  ///< Scratch: the triangles a tree walk found
};

/**
 * @brief Disjoint sets over the tick's bodies, for grouping what rests together.
 *
 * Rebuilt each tick into the same storage, so the tick allocates nothing.
 */
class BodyIslands {
    public:
        BodyIslands() = default;
        ~BodyIslands() = default;

        BodyIslands(const BodyIslands& other) = delete;
        BodyIslands& operator=(const BodyIslands& other) = delete;

        BodyIslands(BodyIslands && other) = delete;
        BodyIslands& operator=(BodyIslands && other) = delete;

    public:
        /// Every body its own island again.
        void reset(size_t count) {
            m_parent.resize(count);
            m_size.assign(count, 1);
            for (size_t i = 0; i < count; ++i) m_parent[i] = static_cast<uint32_t>(i);
        }

        uint32_t find(uint32_t i) {
            while (m_parent[i] != i) {
                m_parent[i] = m_parent[m_parent[i]];
                i           = m_parent[i];
            }
            return i;
        }

        void join(uint32_t a, uint32_t b) {
            a = find(a);
            b = find(b);
            if (a == b) return;
            if (m_size[a] < m_size[b]) std::swap(a, b);
            m_parent[b] = a;
            m_size[a]  += m_size[b];
        }

    private:
        std::vector<uint32_t> m_parent;
        std::vector<uint32_t> m_size;
};

/// The key a pair of bodies is held under from one step to the next, by their ids: A's in the high half, so the order is the pair's.
inline uint64_t pairKey(uint32_t idA, uint32_t idB) {
    return (static_cast<uint64_t>(idA) << 32) | idB;
}

/// The key Tick::jointedPairs holds for the bodies at @p a and @p b, in either order.
inline uint64_t jointKey(uint32_t a, uint32_t b) {
    const uint64_t low  = a < b ? a : b;
    const uint64_t high = a < b ? b : a;
    return (low << 32) | high;
}

inline constexpr uint32_t NO_PROXY = ~0u;  ///< Tick::proxyOf for a body with no proxy: one in no pair.

/// Where a hold stops a body along its move: its center at the least share any part's core met, its turn at the least a part's skeleton met. The core at its mass's center, a lone ball's or the core about a lone part's center, holds the center alone, which no turn moves.
struct Hold {
    float share     = 1.0f;  ///< Of its center's move; 1 for none
    float turnShare = 1.0f;  ///< Of its turn; 1 for none, and no less than share
};

/// One fast part's run, for the hold: whose it is, and how far along its body's move a barrier lets it go.
struct CoreRun {
    uint32_t  body     = 0;                         ///< Its body's index
    uint32_t  proxy    = 0;                         ///< Its body's proxy, for the pairs' rule
    uint32_t  part     = 0;                         ///< Its part, in the tick's parts
    bool      deep     = false;                     ///< A contact reached past its core's quarter as the step began, so its core may touch what holds it: met however little it moved
    Hold      hold;                                 ///< How far along its body's move, as each barrier it meets sees it, it goes before one holds it
    glm::vec3 center   = {0.0f, 0.0f, 0.0f};        ///< Its body's mass's center where a barrier holds it
    glm::quat rotation = {1.0f, 0.0f, 0.0f, 0.0f};  ///< Its body's rotation where a barrier holds its turn
    AABB      swept;                                ///< The bound its core runs through
};

/**
 * @brief Everything one step works in, from its bodies to what it hands back, read until the next step.
 *
 * Cleared, not freed, between steps, so a step in steady state allocates nothing. What does carry across steps stays on the Stepper.
 */
struct Tick {
    std::vector<uint32_t>   ids;           ///< Each body's id, by body index: what every order the tick depends on ties on, so the answer does not depend on the order bodies come in. Unique within a tick.
    std::vector<SolverBody> solverBodies;  ///< Cached dynamic state, aligned with ids, then longer: joint world anchors are appended past the real bodies, so a walk over the bodies walks ids.
    std::vector<BodyFrame>  bodyFrames;    ///< Each body's mass properties this step, parallel to ids
    std::vector<uint32_t>   idsSorted;     ///< The ids in order, for the assert that no two bodies share one

    Body*       bodies = nullptr;  ///< The step's bodies, as handed: the islands read and write their sleep
    const Part* parts  = nullptr;  ///< The step's parts, as handed

    std::vector<ColliderProxy> proxies;             ///< Broad/narrowphase view of each collidable body
    std::vector<uint32_t>      proxyOf;             ///< Each body's proxy in proxies; NO_PROXY for none.
    std::vector<uint32_t>      barriers;            ///< What a fast body is swept against: each proxy of a body no contact pushes (static, kinematic, or another end's) and not a trigger, in proxies' order until the hold sorts them along axis.
    std::vector<BoxShape>      shapeBoxes;          ///< Every proxy's boxes in world space, end to end
    std::vector<AABB>          shapeBoxBounds;      ///< World bound of each box, parallel to shapeBoxes
    std::vector<CapsuleShape>  shapeCapsules;       ///< Every proxy's capsules in world space, end to end
    std::vector<AABB>          shapeCapsuleBounds;  ///< World bound of each capsule, parallel to shapeCapsules.

    std::vector<JointConstraint> joints;        ///< The joints, as body indices
    std::vector<uint64_t>        jointedPairs;  ///< Body pairs a joint holds together, as jointKey packs them, and sorted. Jointed bodies overlap by construction (two links share their hinge), so they do not collide unless the joint says so.

    int                                        axis = 0;  ///< The axis the broadphase sorts along: 0, 1 or 2 for X, Y or Z
    std::vector<uint32_t>                      sorted;    ///< Proxy order along axis (broadphase)
    std::vector<uint32_t>                      moving;    ///< Places in sorted that can move or sense
    std::vector<uint32_t>                      still;     ///< Places in sorted that do neither
    std::vector<std::pair<uint32_t, uint32_t>> pairs;     ///< Candidate proxy-index pairs (broadphase)

    std::vector<NarrowphaseChunk> narrowphaseChunks;  ///< One per chunk of the narrowphase's pairs, in pair order; never shrunk, so the buffers inside are not reallocated on the next busy tick.
    std::vector<uint64_t>         stillShapes;        ///< Per body: its world shapes hashed while nothing this tick can move it, once a pair asks
    std::vector<int32_t>          pairResting;        ///< Per pair: the resting pair it takes in place of colliding, or -1.

    std::vector<ContactManifold> manifolds;     ///< The narrowphase's, then solved
    std::vector<ManifoldRows>    contactRows;   ///< The solve's rows for them, by the same index
    SolveScratch                 solveScratch;  ///< What the solve works in
    std::vector<Touch>           touching;      ///< The pairs touching on a live tick, by the narrowphase

    BodyIslands          islands;          ///< The sleep islands
    std::vector<uint8_t> islandHeld;       ///< Per-island "something outside it holds it", by root
    std::vector<uint8_t> islandDisturbed;  ///< Per-island "something moves it this tick", by root
    std::vector<uint8_t> islandReady;      ///< Per-island "every member has held still long enough", by root

    std::vector<CoreRun>  cores;          ///< The fast parts' core runs, in body and part order (holdFastBodies)
    std::vector<uint32_t> coreOrder;      ///< Places in cores, in order along axis
    std::vector<float>    coreDepth;      ///< Each body's deepest contact with what no contact pushes, as the step began (holdFastBodies)
    std::vector<uint32_t> holdTriangles;  ///< Scratch: the triangles of a barrier a fast part's move passes (holdFastBodies)
};

} // namespace Vkm::Physics
