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
#include "vkm_physics/detail/narrowphase.h"
#include "vkm_physics/detail/shapes.h"
#include "vkm_physics/detail/solver.h"
#include "vkm_physics/detail/step_contacts.h"
#include "vkm_physics/geometry/bounds.h"
#include "vkm_physics/part.h"

namespace Vkm::Physics {

/**
 * @brief What the broadphase and the narrowphase read of one body that collides, worked out once a step.
 */
struct ColliderProxy {
    uint32_t body = 0;

    uint32_t boxFirst     = 0;  ///< Its boxes, placed in the world, as a run of Tick::shapeBoxes; its capsules are a run of Tick::shapeCapsules. Parts made of triangles are in neither
    uint32_t boxCount     = 0;
    uint32_t capsuleFirst = 0;
    uint32_t capsuleCount = 0;

    AABB bounds;                ///< The box around all its parts in the world; for a body its caller moves, around its whole move
    bool immovable    = false;  ///< Nothing can move it in this step. A sleeping body is not: its contacts hold what rests on it
    bool fixed        = false;  ///< It never moves at all, unlike a Kinematic body
    bool hasTriangles = false;  ///< Whether a part of it is made of triangles. Only then does a pair read its parts, which lie in the caller's memory

    // Copied from the body, so that the loop over pairs does not read the bodies.
    bool trigger      = false;
    int  layer        = 1;
    int  collidesWith = ~0;

    uint32_t firstPart = 0;  ///< Its first part in the step's parts
    uint32_t partCount = 0;
};

static_assert(sizeof(ColliderProxy) <= 64, "all a pair reads of a proxy is one cache line");

inline constexpr uint32_t NARROWPHASE_CHUNK_PAIRS = 64;  ///< How many pairs one chunk of the narrowphase collides. It decides which thread works on a pair, never the result

/**
 * @brief What one chunk of the narrowphase writes, so that chunks on different threads share nothing.
 *
 * They are merged in the order of their pairs, so the result is that of one thread.
 */
struct NarrowphaseChunk {
    std::vector<ContactManifold> manifolds;       ///< In the order of its pairs
    std::vector<HeldManifold>    held;            ///< What each manifold starts the step from
    std::vector<uint32_t>        meshCandidates;  ///< Scratch: the triangles near a part
    std::vector<glm::vec3>       meshCorners;     ///< Scratch: the corners of those triangles, in world space
    TriangleScratch              triangles;       ///< Scratch
    std::vector<ContactManifold> meshManifolds;   ///< Scratch: what those triangles give
    HeldPoints                   heldPoints;      ///< Scratch: the contacts a pair had in the last step
};

/**
 * @brief Groups of connected bodies, as a union-find structure over the step's bodies.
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
        /// Make every body an island of its own again.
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

/// A's id in the high half, B's in the low half.
inline uint64_t pairKey(uint32_t idA, uint32_t idB) {
    return (static_cast<uint64_t>(idA) << 32) | idB;
}

/// The key of two bodies by index, the same in either order.
inline uint64_t jointKey(uint32_t a, uint32_t b) {
    const uint64_t low  = a < b ? a : b;
    const uint64_t high = a < b ? b : a;
    return (low << 32) | high;
}

inline constexpr uint32_t NO_PROXY  = ~0u;  ///< Tick::proxyOf of a body that is in no pair
inline constexpr uint32_t NO_ISLAND = ~0u;  ///< Tick::islandOf of a body that the solve does not move
inline constexpr uint32_t NEW_PAIR  = ~0u;  ///< Tick::pairBefore of a pair the last step did not have

/**
 * @brief How far along its move the fast-body hold lets a body go.
 */
struct Hold {
    float share     = 1.0f;  ///< How much of its center's move it makes, 0 to 1
    float turnShare = 1.0f;  ///< How much of its turn it makes, never less than share. A core at the center of mass, as a single ball's, stops only the center
};

/// One fast part and how far its body may go.
struct CoreRun {
    uint32_t  body     = 0;                         ///< Index of its body
    uint32_t  proxy    = 0;                         ///< Its body's proxy
    uint32_t  part     = 0;                         ///< Its index in the step's parts
    bool      deep     = false;                     ///< Whether a contact already reached into its core as the step began
    Hold      hold;                                 ///< How far the barriers tested so far let its body go
    glm::vec3 center   = {0.0f, 0.0f, 0.0f};        ///< Its body's center of mass where a barrier stops it
    glm::quat rotation = {1.0f, 0.0f, 0.0f, 0.0f};  ///< Its body's rotation where a barrier stops its turn
    AABB      swept;                                ///< The box around the path of its core
};

/// A body that may cross another within the step, and the box around everything it goes through.
struct SweptProxy {
    AABB     bounds;
    uint32_t proxy = 0;
};

/// A body that moved far in the step, and one that it may have crossed.
struct Crossing {
    uint64_t key    = 0;     ///< Ids of the two, packed by pairKey
    float    turned = 0.0f;  ///< How far the body that is followed turned, radians
    uint32_t self   = 0;     ///< The proxy of that body
    uint32_t other  = 0;     ///< The proxy of the other
};

/**
 * @brief One island as the solve works it, or every island with no contact and no joint: arrays of its own, so that islands on different threads share nothing (docs/how-it-works.md, "Islands on threads").
 *
 * Kept from step to step, so that its buffers are kept.
 */
struct IslandWork {
    std::vector<uint32_t> bodies;     ///< The step's index of each body it holds: its own in order, then each body that its contacts and joints touch and the solve does not move, in order
    uint32_t              own  = 0;   ///< How many of bodies are its own
    uint32_t              size = 0;   ///< How much its passes work through: its own bodies, contact points and joints
    std::vector<uint32_t> manifolds;  ///< The step's index of each of its manifolds, in order
    std::vector<uint32_t> joints;     ///< The place in Tick::joints of each of its joints, in order

    std::vector<SolverBody>      solverBodies;  ///< Copies of bodies, by the same index
    std::vector<ContactManifold> contacts;      ///< Copies of its manifolds, which name its bodies by their place in bodies
    std::vector<HeldManifold>    held;          ///< Copies of what its manifolds start from
    std::vector<JointConstraint> constraints;   ///< Copies of its joints, which name its bodies by their place in bodies
    SolveScratch                 scratch;
};

/**
 * @brief Everything one step works in, cleared and not freed between steps.
 *
 * What the next step needs stays on the Stepper.
 */
struct Tick {
    std::vector<uint32_t>   ids;           ///< Each body's id, by index. Ids decide every order the step depends on, so the order of the bodies does not change the result
    std::vector<SolverBody> solverBodies;  ///< The bodies as the solver moves them, by index, and after them the fixed frames of joints to the world
    std::vector<BodyFrame>  bodyFrames;    ///< By index of the body
    std::vector<glm::vec3>  sweeps;        ///< How far each body's own pull carries it from rest in this step, by index: its pull times the step's length squared. Zero for a body the solve does not move
    std::vector<uint32_t>   idsSorted;     ///< For the assert that no two bodies share one

    Body*       bodies = nullptr;  ///< The caller's bodies
    const Part* parts  = nullptr;  ///< The caller's parts

    std::vector<ColliderProxy> proxies;             ///< Each body that collides, as the broadphase and the narrowphase read it
    std::vector<uint32_t>      proxyOf;             ///< Each body's place in proxies, or NO_PROXY
    std::vector<uint32_t>      barriers;            ///< The proxies of bodies that no contact pushes (static, kinematic, or not simulated) and that are not triggers. The hold sorts them along axis
    std::vector<uint32_t>      triggers;            ///< The proxies of the triggers
    std::vector<BoxShape>      shapeBoxes;          ///< The boxes of every proxy, one after another
    std::vector<AABB>          shapeBoxBounds;      ///< The world bound of each
    std::vector<CapsuleShape>  shapeCapsules;       ///< The capsules of every proxy, one after another
    std::vector<AABB>          shapeCapsuleBounds;  ///< The world bound of each

    std::vector<JointConstraint> joints;        ///< The joints as the solver works them
    std::vector<uint64_t>        jointedPairs;  ///< The pairs of bodies a joint keeps from colliding, by jointKey, sorted

    int                                        axis = 0;  ///< The axis the broadphase sorts along: 0, 1 or 2 for X, Y or Z
    std::vector<uint32_t>                      sorted;    ///< The proxies in order along axis
    std::vector<uint32_t>                      moving;    ///< Places in sorted of the proxies that can move or are triggers
    std::vector<uint32_t>                      still;     ///< Places in sorted of the others
    std::vector<std::pair<uint32_t, uint32_t>> pairs;     ///< Pairs of proxies whose bounds overlap and that may collide

    std::vector<std::pair<uint64_t, uint32_t>> lastPairs;          ///< The pairs of the last step, each as its key and its place, sorted
    std::vector<uint32_t>                      pairBefore;         ///< For each pair, its place in the last step, or NEW_PAIR
    std::vector<uint64_t>                      stillShapes;        ///< For each body that nothing can move in this step, a hash of its shapes in the world and of its friction; worked out when a pair first asks
    std::vector<uint32_t>                      colliding;          ///< The pairs to collide, in order: all but those at rest
    std::vector<NarrowphaseChunk>              narrowphaseChunks;  ///< One for every NARROWPHASE_CHUNK_PAIRS of them. The list never shrinks, so their buffers are kept

    StepContacts                 contacts;          ///< Found, then solved, then handed to the next step
    std::vector<Touch>           touching;          ///< The pairs that touch; none in a replay
    std::vector<ContactManifold> touchingContacts;  ///< Of each manifold, the contacts that touch, which Stepper::manifolds() hands out

    std::vector<uint8_t>                       stirred;        ///< For each body, whether what holds it, or the gravity, changed since the last step that was no replay; none in a replay
    std::vector<uint8_t>                       pairKept;       ///< Scratch: for each pair of that step, whether the two still have a contact
    std::vector<std::pair<uint64_t, uint64_t>> jointsChanged;  ///< Scratch: the joints that only one of the two steps has, as StepContacts::joints
    std::vector<std::pair<uint32_t, uint32_t>> bodyById;       ///< Scratch: each body's id and index, sorted

    BodyIslands          islands;          ///< The bodies that sleep together
    std::vector<uint8_t> islandHeld;       ///< For each island, by its root: whether something outside it holds it
    std::vector<uint8_t> islandDisturbed;  ///< For each island, by its root: whether something disturbs it in this step
    std::vector<uint8_t> islandReady;      ///< For each island, by its root: whether it may fall asleep as the step ends: all its bodies have rested long enough, and no two surfaces of it run unlike

    std::vector<IslandWork> islandWork;   ///< One for each island the solve moves, in the order of its lowest body, then those with no contact and no joint joined into the first of them. The list never shrinks, so their buffers are kept
    std::vector<uint32_t>   islandOrder;  ///< The places in islandWork of this step's islands, the largest first: the order they are handed to the workers in
    std::vector<uint32_t>   islandOf;     ///< For each body the solve moves, its island's place in islandWork; NO_ISLAND for the others
    std::vector<uint32_t>   placeOf;      ///< For each body the solve moves, its place in its island's bodies

    std::vector<CoreRun>  cores;          ///< The fast parts, in the order of bodies and parts (holdFastBodies)
    std::vector<uint32_t> coreOrder;      ///< Places in cores, sorted along axis
    std::vector<float>    coreDepth;      ///< How deep each body lay in what no contact pushes as the step began (holdFastBodies)
    std::vector<uint32_t> holdTriangles;  ///< Scratch: the triangles near a fast part's move (holdFastBodies)

    std::vector<uint32_t>   fast;             ///< The proxies of the bodies with a part that moved further than its core's radius, triggers too, and with a trigger in the world those that their caller moved (holdFastBodies)
    std::vector<uint64_t>   sensed;           ///< Scratch: the keys of the pairs that touched a trigger as the step began, sorted (listCrossings)
    std::vector<SweptProxy> sweptFast;        ///< Scratch: the fast bodies, sorted along axis (listCrossings)
    std::vector<SweptProxy> sweptOthers;      ///< Scratch: what they may have crossed, sorted along axis (listCrossings)
    std::vector<Crossing>   crossings;        ///< Scratch: each fast body and what it may have crossed (listCrossings)
    NarrowphaseChunk        crossingScratch;  ///< Scratch: the triangles near a fast body's move (listCrossings)
};

} // namespace Vkm::Physics
