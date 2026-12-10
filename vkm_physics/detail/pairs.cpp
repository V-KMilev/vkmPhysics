#include "vkm_physics/detail/pairs.h"

#include <algorithm>
#include <cstdint>
#include <cstring>
#include <utility>
#include <vector>

#include <glm/glm.hpp>

#include "vkm_physics/body.h"
#include "vkm_physics/detail/narrowphase.h"
#include "vkm_physics/detail/part_triangles.h"
#include "vkm_physics/detail/profile.h"
#include "vkm_physics/detail/support.h"
#include "vkm_physics/geometry/bounds.h"

namespace Vkm::Physics {

namespace {

template <typename Fn>
void forEachMeshPart(const Tick& tick, const ColliderProxy& proxy, Fn&& fn) {
    if (!proxy.hasTriangles) return;
    for (uint32_t i = proxy.firstPart; i < proxy.firstPart + proxy.partCount; ++i) {
        if (madeOfTriangles(tick.parts[i].shape)) fn(tick.parts[i]);
    }
}

constexpr uint64_t FNV1A_OFFSET_BASIS = 14695981039346656037ull;
constexpr uint64_t FNV1A_PRIME        = 1099511628211ull;

// 64-bit FNV-1a a word a step: a key for what still pairs found, compared only within one run, so free to change.
uint64_t hashWords(const uint64_t* words, size_t count, uint64_t hash) {
    for (size_t i = 0; i < count; ++i) {
        hash ^= words[i];
        hash *= FNV1A_PRIME;
    }
    return hash;
}

// What a resting pair is kept against: both colliders' shapes, as each was hashed.
uint64_t pairShapes(uint64_t a, uint64_t b) {
    const uint64_t words[2] = {a, b};
    return hashWords(words, 2, FNV1A_OFFSET_BASIS);
}

// Hash @p bytes of @p data into @p hash eight at a time, the last word padded with zeros.
uint64_t hashBytes(const void* data, size_t bytes, uint64_t hash) {
    const auto* at = static_cast<const unsigned char*>(data);
    for (; bytes > 0; at += 8) {
        uint64_t word = 0;
        const size_t taken = std::min<size_t>(bytes, 8);
        std::memcpy(&word, at, taken);
        bytes -= taken;
        hash = hashWords(&word, 1, hash);
    }
    return hash;
}

template <typename T>
uint64_t hashOf(const T& value, uint64_t hash) {
    return hashBytes(&value, sizeof(value), hash);
}

float closingSpeed(
    const SolverBody& a,
    const SolverBody& b,
    const glm::vec3& point,
    const glm::vec3& normal
) {
    // Read before the solve, as prepare set them: how hard a contact struck, not what is left of it after.
    const glm::vec3 va = a.linearVelocity + glm::cross(a.angularVelocity, point - a.position);
    const glm::vec3 vb = b.linearVelocity + glm::cross(b.angularVelocity, point - b.position);
    return glm::max(glm::dot(va - vb, normal), 0.0f);
}


constexpr uint64_t UNASKED = 0;  ///< Tick::stillShapes of a body no pair has asked about yet
constexpr uint64_t MOVES   = 2;  ///< And of one this tick moves; a hash is odd, so never either

// The world shapes of a body nothing this tick moves - asleep, static, or kinematic and where it was - hashed the first time a pair asks, with its parts as the narrowphase reads them: where they stand, and a mesh's or a grid's triangles by its serial. MOVES for one that moves.
uint64_t stillShapesOf(Tick& tick, const ColliderProxy& proxy) {
    uint64_t& kept = tick.stillShapes[proxy.body];
    if (kept != UNASKED) return kept;

    const SolverBody& body = tick.solverBodies[proxy.body];
    if (body.invMass != 0.0f) {
        kept = MOVES;
        return kept;
    }
    const size_t capsuleBytes = proxy.capsuleCount * sizeof(CapsuleShape);
    uint64_t hash = hashOf(body.position, FNV1A_OFFSET_BASIS);
    hash = hashOf(body.rotation, hash);
    hash = hashOf(tick.bodyFrames[proxy.body].model.center, hash);
    hash = hashBytes(tick.shapeBoxes.data() + proxy.boxFirst, proxy.boxCount * sizeof(BoxShape), hash);
    hash = hashBytes(tick.shapeCapsules.data() + proxy.capsuleFirst, capsuleBytes, hash);
    hash = hashOf(proxy.trigger, hash);
    forEachMeshPart(tick, proxy, [&](const Part& part) {
        hash = hashOf(serialOf(part), hash);
        hash = hashOf(part.center, hash);
    });
    kept = hash | 1u;
    return kept;
}

// Find the pairs last tick's resting pairs answer, hashing the still bodies the pairs name.
void findRestingPairs(Tick& tick, const RestingPairs& resting) {
    VKM_PHYSICS_ZONE("Physics/Resting/Find");

    tick.stillShapes.assign(tick.ids.size(), UNASKED);
    tick.pairResting.assign(tick.pairs.size(), -1);
    for (size_t p = 0; p < tick.pairs.size(); ++p) {
        const ColliderProxy& A = tick.proxies[tick.pairs[p].first];
        const ColliderProxy& B = tick.proxies[tick.pairs[p].second];
        const uint64_t a = stillShapesOf(tick, A);
        const uint64_t b = stillShapesOf(tick, B);
        if (a == MOVES || b == MOVES || resting.pairs.empty()) continue;

        const uint64_t pair = pairKey(tick.ids[A.body], tick.ids[B.body]);
        const auto kept     = std::lower_bound(
            resting.pairs.begin(),
            resting.pairs.end(),
            pair,
            [](const RestingPair& held, uint64_t key) { return held.pair < key; }
        );
        if (kept == resting.pairs.end() || kept->pair != pair) continue;
        if (kept->shapes != pairShapes(a, b)) continue;
        tick.pairResting[p] = static_cast<int32_t>(kept - resting.pairs.begin());
    }
}

// Keep this tick's pairs of held-still bodies, and what each found, for the next tick.
void keepRestingPairs(Tick& tick, RestingPairs& resting, size_t chunkCount) {
    VKM_PHYSICS_ZONE("Physics/Resting/Keep");
    resting.next.clear();
    resting.nextManifolds.clear();
    for (size_t c = 0; c < chunkCount; ++c) {
        const NarrowphaseChunk& chunk = tick.narrowphaseChunks[c];
        size_t touched = 0;
        uint32_t manifold = 0;
        const size_t end = std::min(tick.pairs.size(), (c + 1) * NARROWPHASE_CHUNK_PAIRS);
        for (size_t p = c * NARROWPHASE_CHUNK_PAIRS; p < end; ++p) {
            const bool touches   = touched < chunk.touching.size() && chunk.touching[touched].pair == p;
            const uint32_t first = manifold;
            if (touches) manifold += chunk.touching[touched].manifoldCount;

            const ColliderProxy& A = tick.proxies[tick.pairs[p].first];
            const ColliderProxy& B = tick.proxies[tick.pairs[p].second];
            const uint64_t a = tick.stillShapes[A.body];
            const uint64_t b = tick.stillShapes[B.body];
            if (a != MOVES && b != MOVES) {
                RestingPair kept;
                kept.pair    = pairKey(tick.ids[A.body], tick.ids[B.body]);
                kept.shapes  = pairShapes(a, b);
                kept.touched = touches;
                if (touches) {
                    kept.touch         = chunk.touching[touched];
                    kept.manifoldFirst = static_cast<uint32_t>(resting.nextManifolds.size());
                    resting.nextManifolds.insert(
                        resting.nextManifolds.end(),
                        chunk.manifolds.begin() + first,
                        chunk.manifolds.begin() + manifold
                    );
                }
                resting.next.push_back(kept);
            }
            if (touches) ++touched;
        }
    }
    std::sort(resting.next.begin(), resting.next.end(), [](const RestingPair& x, const RestingPair& y) {
        return x.pair < y.pair;
    });
    resting.pairs.swap(resting.next);
    resting.manifolds.swap(resting.nextManifolds);
}

void collidePair(const Tick& tick, const RestingPairs& resting, uint32_t pair, NarrowphaseChunk& chunk) {
    // Writes only chunk, so any thread may run it.
    const ColliderProxy& A = tick.proxies[tick.pairs[pair].first];
    const ColliderProxy& B = tick.proxies[tick.pairs[pair].second];

    // Both held still since the tick that collided them, so what it found stands.
    if (const int32_t entry = tick.pairResting[pair]; entry >= 0) {
        const RestingPair& kept = resting.pairs[entry];
        if (!kept.touched) return;
        for (uint32_t m = 0; m < kept.touch.manifoldCount; ++m) {
            ContactManifold manifold = resting.manifolds[kept.manifoldFirst + m];
            manifold.bodyA = A.body;
            manifold.bodyB = B.body;
            chunk.manifolds.push_back(manifold);
        }
        TouchingPair touch = kept.touch;
        touch.pair = pair;
        chunk.touching.push_back(touch);
        return;
    }

    // Placed in world space by prepare.
    const BoxShape* boxesA = tick.shapeBoxes.data() + A.boxFirst;
    const BoxShape* boxesB = tick.shapeBoxes.data() + B.boxFirst;
    const CapsuleShape* capsulesA = tick.shapeCapsules.data() + A.capsuleFirst;
    const CapsuleShape* capsulesB = tick.shapeCapsules.data() + B.capsuleFirst;
    const AABB* boxBoundsA     = tick.shapeBoxBounds.data() + A.boxFirst;
    const AABB* boxBoundsB     = tick.shapeBoxBounds.data() + B.boxFirst;
    const AABB* capsuleBoundsA = tick.shapeCapsuleBounds.data() + A.capsuleFirst;
    const AABB* capsuleBoundsB = tick.shapeCapsuleBounds.data() + B.capsuleFirst;
    const uint32_t boxCountA     = A.boxCount;
    const uint32_t boxCountB     = B.boxCount;
    const uint32_t capsuleCountA = A.capsuleCount;
    const uint32_t capsuleCountB = B.capsuleCount;

    const bool trigger = A.trigger || B.trigger;

    Contact scratch[MAX_CONTACTS_PER_MANIFOLD];
    TouchingPair touch;
    touch.pair = pair;
    bool anyContact = false;
    // A trigger's first contact answers it; the remaining shapes are never tried.
    bool sensed = false;

    // A body pair can yield several manifolds, all with the same bodyA/bodyB; contacts arrive A -> B.
    auto record = [&](int n) {
        if (n == 0) return;
        if (!anyContact) {  // keep the first contact as the event's representative
            touch.point  = scratch[0].point;
            touch.normal = scratch[0].normal;
        }
        anyContact = true;
        if (trigger) {  // queried, not resolved
            sensed = true;
            return;
        }

        ContactManifold manifold;
        manifold.bodyA = A.body;
        manifold.bodyB = B.body;
        manifold.count = std::min(n, MAX_CONTACTS_PER_MANIFOLD);
        for (int c = 0; c < manifold.count; ++c) manifold.contacts[c] = scratch[c];
        chunk.manifolds.push_back(manifold);
        ++touch.manifoldCount;
    };

    for (uint32_t i = 0; i < boxCountA && !sensed; ++i) {
        if (!boxBoundsA[i].overlaps(B.bounds)) continue;
        for (uint32_t j = 0; j < boxCountB && !sensed; ++j) {
            if (!boxBoundsA[i].overlaps(boxBoundsB[j])) continue;
            record(contactBoxes(boxesA[i], boxesB[j], scratch));
        }
    }

    for (uint32_t i = 0; i < capsuleCountA && !sensed; ++i) {
        if (!capsuleBoundsA[i].overlaps(B.bounds)) continue;
        for (uint32_t j = 0; j < boxCountB && !sensed; ++j) {
            if (!capsuleBoundsA[i].overlaps(boxBoundsB[j])) continue;
            record(contactCapsuleBox(capsulesA[i], boxesB[j], scratch));
        }
    }

    // Capsule-vs-box is not symmetric: run capsule-first, then flip the normals back to A -> B.
    for (uint32_t i = 0; i < capsuleCountB && !sensed; ++i) {
        if (!capsuleBoundsB[i].overlaps(A.bounds)) continue;
        for (uint32_t j = 0; j < boxCountA && !sensed; ++j) {
            if (!capsuleBoundsB[i].overlaps(boxBoundsA[j])) continue;
            const int n = contactCapsuleBox(capsulesB[i], boxesA[j], scratch);
            for (int c = 0; c < n; ++c) scratch[c].normal = -scratch[c].normal;
            record(n);
        }
    }

    for (uint32_t i = 0; i < capsuleCountA && !sensed; ++i) {
        if (!capsuleBoundsA[i].overlaps(B.bounds)) continue;
        for (uint32_t j = 0; j < capsuleCountB && !sensed; ++j) {
            if (!capsuleBoundsA[i].overlaps(capsuleBoundsB[j])) continue;
            record(contactCapsuleCapsule(capsulesA[i], capsulesB[j], scratch));
        }
    }

    // Only triangles under the other shape are fetched; a triangle is convex, so one routine covers all.
    const auto meshAgainst = [&](
        const ColliderProxy& meshProxy,
        const Part& meshPart,
        const SupportShape& other,
        const AABB& otherBounds,
        bool meshIsA
    ) {
        const SolverBody& meshBody = tick.solverBodies[meshProxy.body];
        const glm::mat3 rotation   = glm::mat3_cast(meshBody.rotation);
        const glm::mat3 toLocal    = glm::transpose(rotation);
        // The triangles are in the part's frame: the bound comes back through the body's pose and the part's center, both, or the walk misses.
        const glm::vec3 center = tick.bodyFrames[meshProxy.body].model.center;
        const glm::vec3 origin = meshBody.position + rotation * (meshPart.center - center);
        const AABB local = transform(toLocal, toLocal * -origin, otherBounds);

        chunk.meshCandidates.clear();
        trianglesIn(meshPart, local, chunk.meshCandidates);

        for (uint32_t triangle : chunk.meshCandidates) {
            if (sensed) break;

            glm::vec3 world[3];
            corners(meshPart, triangle, world);
            for (glm::vec3& corner : world) corner = origin + rotation * corner;

            // Normals run from the face to the shape: A -> B only when the mesh is A.
            const int n = contactTriangle(world, other, scratch);
            if (!meshIsA) {
                for (int c = 0; c < n; ++c) scratch[c].normal = -scratch[c].normal;
            }
            record(n);
        }
    };

    forEachMeshPart(tick, A, [&](const Part& p) {
        for (uint32_t i = 0; i < boxCountB && !sensed; ++i)
            meshAgainst(A, p, supportOf(boxesB[i]), boxBoundsB[i], true);
        for (uint32_t i = 0; i < capsuleCountB && !sensed; ++i)
            meshAgainst(A, p, supportOf(capsulesB[i]), capsuleBoundsB[i], true);
    });
    forEachMeshPart(tick, B, [&](const Part& p) {
        for (uint32_t i = 0; i < boxCountA && !sensed; ++i)
            meshAgainst(B, p, supportOf(boxesA[i]), boxBoundsA[i], false);
        for (uint32_t i = 0; i < capsuleCountA && !sensed; ++i)
            meshAgainst(B, p, supportOf(capsulesA[i]), capsuleBoundsA[i], false);
    });

    if (anyContact) chunk.touching.push_back(touch);
}

struct ChunkWork {
    Tick*               tick    = nullptr;
    const RestingPairs* resting = nullptr;
};

void collideChunk(const void* state, size_t c) {
    // The run of a Job whose state is a ChunkWork.
    const ChunkWork& work = *static_cast<const ChunkWork*>(state);
    Tick& tick = *work.tick;
    NarrowphaseChunk& chunk = tick.narrowphaseChunks[c];
    chunk.touching.clear();
    chunk.manifolds.clear();
    const size_t end = std::min(tick.pairs.size(), (c + 1) * NARROWPHASE_CHUNK_PAIRS);
    for (size_t p = c * NARROWPHASE_CHUNK_PAIRS; p < end; ++p) {
        collidePair(tick, *work.resting, static_cast<uint32_t>(p), chunk);
    }
}

bool jointed(const Tick& tick, uint32_t a, uint32_t b) {
    if (tick.jointedPairs.empty()) return false;
    return std::binary_search(tick.jointedPairs.begin(), tick.jointedPairs.end(), jointKey(a, b));
}

} // namespace

bool collides(const Tick& tick, const ColliderProxy& a, const ColliderProxy& b) {
    // A trigger never senses the level, or it would report the floor under it every tick.
    if ((a.trigger && b.fixed) || (b.trigger && a.fixed)) return false;
    if (!layersCollide(a.layer, a.collidesWith, b.layer, b.collidesWith)) return false;
    return !jointed(tick, a.body, b.body);
}

void broadphase(Tick& tick) {
    VKM_PHYSICS_ZONE("Physics/Broadphase");

    std::vector<uint32_t>& sorted = tick.sorted;
    std::vector<uint32_t>& moving = tick.moving;
    std::vector<uint32_t>& still  = tick.still;
    sorted.clear();
    tick.pairs.clear();

    // Neither end of a still pair can move, so nothing resolves - unless a trigger is asking.
    const auto holdsStill = [](const ColliderProxy& p) { return p.immovable && !p.trigger; };

    // Along the axis the centers of all but what holds still (a body that can move, or a trigger) spread widest, so a world laid out along any one walks short. Least and greatest, so no order of bodies decides it.
    AABB spread = AABB::empty();
    for (uint32_t p = 0; p < tick.proxies.size(); ++p) {
        sorted.push_back(p);
        if (!holdsStill(tick.proxies[p])) spread.expand(tick.proxies[p].bounds.center());
    }
    const glm::vec3 size = spread.max - spread.min;
    int axis = size.y > size.x ? 1 : 0;
    if (size.z > size[axis]) axis = 2;
    tick.axis = axis;

    // Ties break on id, so the order is a function of the world, not of the order bodies came in.
    std::sort(sorted.begin(), sorted.end(), [&](uint32_t a, uint32_t b) {
        const ColliderProxy& pa = tick.proxies[a];
        const ColliderProxy& pb = tick.proxies[b];
        if (pa.bounds.min[axis] != pb.bounds.min[axis]) return pa.bounds.min[axis] < pb.bounds.min[axis];
        return tick.ids[pa.body] < tick.ids[pb.body];
    });

    // Two lists keep the level from walking itself; merged, they give the pairs the order one would.
    moving.clear();
    still.clear();
    for (uint32_t i = 0; i < sorted.size(); ++i) {
        (holdsStill(tick.proxies[sorted[i]]) ? still : moving).push_back(i);
    }

    size_t movingAfter = 0;
    size_t stillAfter  = 0;
    for (size_t a = 0; a < sorted.size(); ++a) {
        const ColliderProxy& pa = tick.proxies[sorted[a]];
        const bool aStill = holdsStill(pa);
        ++(aStill ? stillAfter : movingAfter);

        size_t m = movingAfter;
        size_t s = aStill ? still.size() : stillAfter;
        for (;;) {
            const bool fromMoving = m < moving.size() && (s == still.size() || moving[m] < still[s]);
            if (!fromMoving && s == still.size()) break;
            const uint32_t b = fromMoving ? moving[m++] : still[s++];

            const ColliderProxy& pb = tick.proxies[sorted[b]];
            if (pb.bounds.min[axis] > pa.bounds.max[axis]) break;  // sorted on the axis: no further overlap
            if (!pa.bounds.overlaps(pb.bounds) || !collides(tick, pa, pb)) continue;

            // A is the lower id, not whichever sorted first (equal bounds swap by rounding): A decides the normal's direction, the cache key and the event's order.
            const bool swapped = tick.ids[pb.body] < tick.ids[pa.body];
            tick.pairs.emplace_back(swapped ? sorted[b] : sorted[a], swapped ? sorted[a] : sorted[b]);
        }
    }
}

void narrowphase(Tick& tick, RestingPairs& resting, bool replaying, Workers& workers) {
    VKM_PHYSICS_ZONE("Physics/Narrowphase");

    tick.manifolds.clear();
    tick.touching.clear();
    findRestingPairs(tick, resting);

    const size_t pairCount  = tick.pairs.size();
    const size_t chunkCount = (pairCount + NARROWPHASE_CHUNK_PAIRS - 1) / NARROWPHASE_CHUNK_PAIRS;
    if (tick.narrowphaseChunks.size() < chunkCount) tick.narrowphaseChunks.resize(chunkCount);

    {
        VKM_PHYSICS_ZONE("Physics/Narrowphase/Pairs");
        // Each chunk writes only its own NarrowphaseChunk, so threading does not change the answer.
        const ChunkWork work{&tick, &resting};
        workers.forEach(chunkCount, Job{collideChunk, &work});
    }

    VKM_PHYSICS_ZONE("Physics/Narrowphase/Merge");
    for (size_t c = 0; c < chunkCount; ++c) {
        const NarrowphaseChunk& chunk   = tick.narrowphaseChunks[c];
        const ContactManifold* manifold = chunk.manifolds.data();

        for (const TouchingPair& touch : chunk.touching) {
            const ColliderProxy& A = tick.proxies[tick.pairs[touch.pair].first];
            const ColliderProxy& B = tick.proxies[tick.pairs[touch.pair].second];
            if (!replaying) {
                Touch touching;
                touching.a      = A.body;
                touching.b      = B.body;
                touching.point  = touch.point;
                touching.normal = touch.normal;
                touching.speed  = closingSpeed(
                    tick.solverBodies[A.body],
                    tick.solverBodies[B.body],
                    touch.point,
                    touch.normal
                );
                tick.touching.push_back(touching);
            }

            for (uint32_t m = 0; m < touch.manifoldCount; ++m, ++manifold) {
                tick.manifolds.push_back(*manifold);
            }
        }
    }

    keepRestingPairs(tick, resting, chunkCount);
}

} // namespace Vkm::Physics
