#include "vkm_physics/detail/pairs.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <initializer_list>
#include <iterator>
#include <utility>
#include <vector>

#include <glm/glm.hpp>

#include "vkm_physics/body.h"
#include "vkm_physics/detail/body_frame.h"
#include "vkm_physics/detail/narrowphase.h"
#include "vkm_physics/detail/part_triangles.h"
#include "vkm_physics/detail/profile.h"
#include "vkm_physics/detail/serial.h"
#include "vkm_physics/detail/solver.h"
#include "vkm_physics/detail/step_contacts.h"
#include "vkm_physics/detail/support.h"
#include "vkm_physics/geometry/bounds.h"
#include "vkm_physics/joint.h"
#include "vkm_physics/sweep.h"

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

// A 64-bit FNV-1a hash that takes a whole word at a time. The shift mixes the high bits down, as a multiplication carries a bit only upward. It is compared only within one run of the program.
uint64_t hashWords(const uint64_t* words, size_t count, uint64_t hash) {
    for (size_t i = 0; i < count; ++i) {
        hash ^= words[i];
        hash *= FNV1A_PRIME;
        hash ^= hash >> 32;
    }
    return hash;
}

// Eight bytes at a time, the last word filled up with zeros.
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

// Where a part made of triangles stands as the step begins. From its body's origin and not from the center of mass, which moves when a grid is written to.
Pose placeOf(const Tick& tick, const ColliderProxy& proxy, const Part& part) {
    const BodyFrame& frame = tick.bodyFrames[proxy.body];
    const glm::mat3 basis  = glm::mat3_cast(frame.rotation);
    return {frame.position + basis * part.center, basis};
}

// @p bounds, in the world, turned into the frame of the part that stands at @p place.
AABB boundIn(const Pose& place, const AABB& bounds) {
    const glm::mat3 toLocal = glm::transpose(place.basis);
    return transform(toLocal, toLocal * -place.position, bounds);
}

constexpr uint64_t UNASKED = 0;  ///< Tick::stillShapes of a body no pair has asked about yet. A hash is odd, so it is never this value nor MOVES

// A hash of the shapes in the world of a body that does not move in this step and of its friction, or MOVES. It leaves out what was written into a grid (pairShapesOf, writtenUnder).
uint64_t stillShapesOf(Tick& tick, const ColliderProxy& proxy) {
    uint64_t& kept = tick.stillShapes[proxy.body];
    if (kept != UNASKED) return kept;

    if (tick.solverBodies[proxy.body].invMass != 0.0f) {
        kept = MOVES;
        return kept;
    }
    const BodyFrame& frame    = tick.bodyFrames[proxy.body];
    const size_t capsuleBytes = proxy.capsuleCount * sizeof(CapsuleShape);
    uint64_t hash = hashOf(frame.position, FNV1A_OFFSET_BASIS);
    hash = hashOf(frame.rotation, hash);
    hash = hashBytes(tick.shapeBoxes.data() + proxy.boxFirst, proxy.boxCount * sizeof(BoxShape), hash);
    hash = hashBytes(tick.shapeCapsules.data() + proxy.capsuleFirst, capsuleBytes, hash);
    hash = hashOf(proxy.trigger, hash);
    hash = hashOf(tick.bodies[proxy.body].friction, hash);
    forEachMeshPart(tick, proxy, [&](const Part& part) {
        hash = hashOf(part.center, hash);
        hash = hashOf(builtUnder(part), hash);
    });
    kept = hash | 1u;
    return kept;
}

// StepPair::shapes: the shapes of both bodies, and the number of the triangles in each part that the other body may reach, so that a change elsewhere on a grid does not matter. MOVES when either body moves.
uint64_t pairShapesOf(Tick& tick, const ColliderProxy& A, const ColliderProxy& B) {
    const uint64_t words[2] = {stillShapesOf(tick, A), stillShapesOf(tick, B)};
    if (words[0] == MOVES || words[1] == MOVES) return MOVES;
    uint64_t hash = hashWords(words, 2, FNV1A_OFFSET_BASIS);
    const auto hashUnder = [&](const ColliderProxy& proxy, const AABB& other) {
        forEachMeshPart(tick, proxy, [&](const Part& part) {
            hash = hashOf(serialUnder(part, boundIn(placeOf(tick, proxy, part), other)), hash);
        });
    };
    hashUnder(A, B.bounds);
    hashUnder(B, A.bounds);
    return hash | 1u;
}

// Whether @p body is Static, or Kinematic and handed in without a velocity.
bool standsStill(const Tick& tick, uint32_t body) {
    const SolverBody& moving = tick.solverBodies[body];
    return tick.bodies[body].motion != Motion::Dynamic
        && moving.linearVelocity == glm::vec3(0.0f)
        && moving.angularVelocity == glm::vec3(0.0f);
}

// StepPair::ground when it is the body of @p proxy that stands still, else 0.
uint64_t groundOf(Tick& tick, const ColliderProxy& proxy) {
    return standsStill(tick, proxy.body) ? stillShapesOf(tick, proxy) : 0;
}

// Whether a grid of @p proxy was written to under @p other, a bound in the world, after the step with the number @p serial.
bool writtenUnder(const Tick& tick, const ColliderProxy& proxy, const AABB& other, uint64_t serial) {
    bool written = false;
    forEachMeshPart(tick, proxy, [&](const Part& part) {
        if (part.shape != Shape::HeightGrid || part.grid->serial() <= serial) return;
        written = written || part.grid->serialUnder(boundIn(placeOf(tick, proxy, part), other)) > serial;
    });
    return written;
}

// Find the place of each pair among those of @p before, into Tick::pairBefore.
void matchPairs(Tick& tick, const StepContacts& before) {
    tick.lastPairs.clear();
    for (uint32_t i = 0; i < before.pairs.size(); ++i) tick.lastPairs.emplace_back(before.pairs[i].key, i);
    std::sort(tick.lastPairs.begin(), tick.lastPairs.end());

    tick.pairBefore.clear();
    for (const StepPair& pair : tick.contacts.pairs) {
        const auto at = std::lower_bound(
            tick.lastPairs.begin(),
            tick.lastPairs.end(),
            std::pair(pair.key, 0u)
        );
        const bool known = at != tick.lastPairs.end() && at->first == pair.key;
        tick.pairBefore.push_back(known ? at->second : NEW_PAIR);
    }
}

// Find each pair among those of the last step. It is not collided when neither body moves and both shapes are as they were.
void findPairs(Tick& tick, const StepContacts& last) {
    VKM_PHYSICS_ZONE("Physics/Narrowphase/Find");

    tick.stillShapes.assign(tick.ids.size(), UNASKED);
    tick.contacts.serial = nextSerial();
    tick.contacts.pairs.clear();
    tick.colliding.clear();
    for (uint32_t p = 0; p < tick.pairs.size(); ++p) {
        const ColliderProxy& A = tick.proxies[tick.pairs[p].first];
        const ColliderProxy& B = tick.proxies[tick.pairs[p].second];
        const Body& a = tick.bodies[A.body];
        const Body& b = tick.bodies[B.body];
        StepPair pair;
        pair.key       = pairKey(tick.ids[A.body], tick.ids[B.body]);
        pair.shapes    = pairShapesOf(tick, A, B);
        pair.ground    = std::max(groundOf(tick, A), groundOf(tick, B));
        pair.bodyA     = A.body;
        pair.bodyB     = B.body;
        pair.positionA = a.position;
        pair.positionB = b.position;
        pair.rotationA = a.rotation;
        pair.rotationB = b.rotation;
        tick.contacts.pairs.push_back(pair);
    }

    matchPairs(tick, last);
    for (uint32_t p = 0; p < tick.pairs.size(); ++p) {
        const uint32_t before = tick.pairBefore[p];
        const uint64_t shapes = tick.contacts.pairs[p].shapes;
        const bool rests = before != NEW_PAIR && shapes != MOVES && last.pairs[before].shapes == shapes;
        if (!rests) tick.colliding.push_back(p);
    }
}

// HeldManifold::round of a capsule of @p proxy.
uint64_t roundOf(const Tick& tick, const ColliderProxy& proxy, uint32_t capsule) {
    return (static_cast<uint64_t>(tick.ids[proxy.body]) << 32) | capsule;
}

void collidePair(
    const Tick& tick,
    const ColliderProxy& A,
    const ColliderProxy& B,
    StepPair& pair,
    NarrowphaseChunk& chunk
) {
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

    // Where the two lie apart, a point is kept while their own pulls may close the gap in this step (docs/how-it-works.md, "Gaps"). A trigger senses only an overlap.
    const glm::vec3 sweepA = trigger ? glm::vec3(0.0f) : tick.sweeps[A.body];
    const glm::vec3 sweepB = trigger ? glm::vec3(0.0f) : tick.sweeps[B.body];
    const float margin     = glm::length(sweepA) + glm::length(sweepB);

    Contact scratch[MAX_CONTACTS_PER_MANIFOLD];
    const bool& sensed = pair.touched;  // one contact is enough for a trigger

    // Keep the contacts in scratch as one manifold of the pair, their normals pointing from A to B. The last two are HeldManifold's.
    auto record = [&](int n, uint64_t round = NO_ROUND, bool onEdge = false) {
        int kept = 0;
        for (int c = 0; c < n; ++c) {
            const Contact& contact = scratch[c];
            const float closesA = std::max(glm::dot(sweepA, contact.normal), 0.0f);
            const float closesB = std::max(-glm::dot(sweepB, contact.normal), 0.0f);
            if (-contact.penetration <= closesA + closesB) scratch[kept++] = contact;
        }
        n = kept;
        if (n == 0) return;
        if (trigger) {  // a trigger pushes nothing
            pair.touched = true;
            pair.point   = scratch[0].point;
            pair.normal  = scratch[0].normal;
            return;
        }

        ContactManifold manifold;
        manifold.count = std::min(n, MAX_CONTACTS_PER_MANIFOLD);
        for (int c = 0; c < manifold.count; ++c) manifold.contacts[c] = scratch[c];
        chunk.manifolds.push_back(manifold);
        HeldManifold held;
        held.round  = round;
        held.onEdge = onEdge;
        chunk.held.push_back(held);
        ++pair.manifoldCount;
    };

    for (uint32_t i = 0; i < boxCountA && !sensed; ++i) {
        if (!boxBoundsA[i].overlaps(B.bounds)) continue;
        for (uint32_t j = 0; j < boxCountB && !sensed; ++j) {
            if (!boxBoundsA[i].overlaps(boxBoundsB[j])) continue;
            record(contactBoxes(boxesA[i], boxesB[j], scratch, margin));
        }
    }

    for (uint32_t i = 0; i < capsuleCountA && !sensed; ++i) {
        if (!capsuleBoundsA[i].overlaps(B.bounds)) continue;
        for (uint32_t j = 0; j < boxCountB && !sensed; ++j) {
            if (!capsuleBoundsA[i].overlaps(boxBoundsB[j])) continue;
            const int n = contactCapsuleBox(capsulesA[i], boxesB[j], scratch, margin);
            if (n == 0) continue;
            record(n, roundOf(tick, A, i), !isHeldByFace(capsulesA[i], boxesB[j], scratch[0].normal));
        }
    }

    // The capsule is B's here, so the normals are turned round to point from A to B.
    for (uint32_t i = 0; i < capsuleCountB && !sensed; ++i) {
        if (!capsuleBoundsB[i].overlaps(A.bounds)) continue;
        for (uint32_t j = 0; j < boxCountA && !sensed; ++j) {
            if (!capsuleBoundsB[i].overlaps(boxBoundsA[j])) continue;
            const int n = contactCapsuleBox(capsulesB[i], boxesA[j], scratch, margin);
            if (n == 0) continue;
            for (int c = 0; c < n; ++c) scratch[c].normal = -scratch[c].normal;
            record(n, roundOf(tick, B, i), !isHeldByFace(capsulesB[i], boxesA[j], scratch[0].normal));
        }
    }

    for (uint32_t i = 0; i < capsuleCountA && !sensed; ++i) {
        if (!capsuleBoundsA[i].overlaps(B.bounds)) continue;
        for (uint32_t j = 0; j < capsuleCountB && !sensed; ++j) {
            if (!capsuleBoundsA[i].overlaps(capsuleBoundsB[j])) continue;
            record(contactCapsuleCapsule(capsulesA[i], capsulesB[j], scratch, margin));
        }
    }

    const auto meshAgainst = [&](
        const ColliderProxy& meshProxy,
        const Part& meshPart,
        const SupportShape& other,
        const AABB& otherBounds,
        bool meshIsA,
        uint64_t round = NO_ROUND
    ) {
        const Pose place = placeOf(tick, meshProxy, meshPart);
        chunk.meshCandidates.clear();
        trianglesIn(meshPart, boundIn(place, otherBounds), chunk.meshCandidates);

        chunk.meshCorners.resize(chunk.meshCandidates.size() * 3);
        for (size_t t = 0; t < chunk.meshCandidates.size(); ++t) {
            glm::vec3* held = chunk.meshCorners.data() + 3 * t;
            corners(meshPart, chunk.meshCandidates[t], held);
            for (int c = 0; c < 3; ++c) held[c] = place.position + place.basis * held[c];
        }
        if (trigger) {
            for (size_t t = 0; t < chunk.meshCandidates.size() && !sensed; ++t) {
                if (!senseTriangle(chunk.meshCorners.data() + 3 * t, other, scratch[0])) continue;
                if (!meshIsA) scratch[0].normal = -scratch[0].normal;
                record(1);
            }
            return;
        }
        chunk.meshManifolds.clear();
        size_t onFaces = contactTriangles(chunk.meshCorners.data(), chunk.meshCandidates.size(), other, chunk.triangles, chunk.meshManifolds);
        // Gaps only for a shape that touches no triangle. One that lies on them needs none, and the faces and edges it meets are told apart by depth, which a margin would change.
        if (chunk.meshManifolds.empty() && margin > 0.0f) {
            onFaces = contactTriangles(chunk.meshCorners.data(), chunk.meshCandidates.size(), other, chunk.triangles, chunk.meshManifolds, margin);
        }
        for (size_t m = 0; m < chunk.meshManifolds.size(); ++m) {
            const ContactManifold& manifold = chunk.meshManifolds[m];
            // The normals point from the triangles to the shape.
            for (int c = 0; c < manifold.count; ++c) {
                scratch[c] = manifold.contacts[c];
                if (!meshIsA) scratch[c].normal = -scratch[c].normal;
            }
            record(manifold.count, round, m >= onFaces);
        }
    };

    forEachMeshPart(tick, A, [&](const Part& p) {
        for (uint32_t i = 0; i < boxCountB && !sensed; ++i)
            meshAgainst(A, p, supportOf(boxesB[i]), boxBoundsB[i], true);
        for (uint32_t i = 0; i < capsuleCountB && !sensed; ++i)
            meshAgainst(A, p, supportOf(capsulesB[i]), capsuleBoundsB[i], true, roundOf(tick, B, i));
    });
    forEachMeshPart(tick, B, [&](const Part& p) {
        for (uint32_t i = 0; i < boxCountA && !sensed; ++i)
            meshAgainst(B, p, supportOf(boxesA[i]), boxBoundsA[i], false);
        for (uint32_t i = 0; i < capsuleCountA && !sensed; ++i)
            meshAgainst(B, p, supportOf(capsulesA[i]), capsuleBoundsA[i], false, roundOf(tick, A, i));
    });
}

struct ChunkWork {
    Tick*               tick = nullptr;
    const StepContacts* last = nullptr;
};

void collideChunk(const void* state, size_t c) {
    // A Job's function, whose state is a ChunkWork. It writes only to its own chunk and its own pairs, so any thread may run it.
    const ChunkWork& work = *static_cast<const ChunkWork*>(state);
    Tick& tick = *work.tick;
    NarrowphaseChunk& chunk = tick.narrowphaseChunks[c];
    chunk.manifolds.clear();
    chunk.held.clear();
    const size_t end = std::min(tick.colliding.size(), (c + 1) * NARROWPHASE_CHUNK_PAIRS);
    for (size_t i = c * NARROWPHASE_CHUNK_PAIRS; i < end; ++i) {
        const uint32_t p   = tick.colliding[i];
        StepPair& pair     = tick.contacts.pairs[p];
        const size_t first = chunk.manifolds.size();
        collidePair(tick, tick.proxies[tick.pairs[p].first], tick.proxies[tick.pairs[p].second], pair, chunk);
        if (pair.manifoldCount == 0 || tick.pairBefore[p] == NEW_PAIR) continue;
        startFrom(
            *work.last,
            work.last->pairs[tick.pairBefore[p]],
            pair,
            chunk.manifolds.data() + first,
            chunk.held.data() + first,
            chunk.heldPoints
        );
    }
}

// Append a pair's manifolds to the step's, with what each contact starts from: pair.manifoldCount entries of each.
void append(StepContacts& contacts, StepPair& pair, const ContactManifold* manifolds, const HeldManifold* held) {
    pair.manifoldFirst = static_cast<uint32_t>(contacts.manifolds.size());
    contacts.manifolds.insert(contacts.manifolds.end(), manifolds, manifolds + pair.manifoldCount);
    contacts.held.insert(contacts.held.end(), held, held + pair.manifoldCount);
    for (uint32_t m = pair.manifoldFirst; m < contacts.manifolds.size(); ++m) {
        ContactManifold& manifold = contacts.manifolds[m];
        manifold.bodyA = pair.bodyA;
        manifold.bodyB = pair.bodyB;
        for (int c = 0; c < manifold.count; ++c) {
            manifold.contacts[c].normalImpulse = contacts.held[m].contacts[c].normalImpulse;
        }
    }
}

// Take out the manifolds that hold no contact any more.
void closeUp(StepContacts& contacts) {
    uint32_t kept = 0;
    for (StepPair& pair : contacts.pairs) {
        const uint32_t first = pair.manifoldFirst;
        const uint32_t end   = first + pair.manifoldCount;
        pair.manifoldFirst = kept;
        for (uint32_t m = first; m < end; ++m) {
            if (contacts.manifolds[m].count == 0) continue;
            contacts.manifolds[kept] = contacts.manifolds[m];
            contacts.held[kept]      = contacts.held[m];
            ++kept;
        }
        pair.manifoldCount = kept - pair.manifoldFirst;
    }
    contacts.manifolds.resize(kept);
    contacts.held.resize(kept);
}

// Leave out each edge that a round part meets flush with a face that holds it (docs/how-it-works.md, "An edge flush with a face").
void dropFlushEdges(Tick& tick) {
    StepContacts& contacts = tick.contacts;
    tick.edges.clear();
    for (uint32_t m = 0; m < contacts.held.size(); ++m) {
        if (contacts.held[m].onEdge) tick.edges.emplace_back(contacts.held[m].round, m);
    }
    if (tick.edges.empty()) return;
    std::sort(tick.edges.begin(), tick.edges.end());

    // Out of the ground, toward the round part, and a point of the ground's surface.
    const auto outOf = [&](uint32_t m) {
        const bool roundIsB = tick.ids[contacts.manifolds[m].bodyB] == contacts.held[m].round >> 32;
        return contacts.manifolds[m].contacts[0].normal * (roundIsB ? 1.0f : -1.0f);
    };
    const auto onGround = [&](uint32_t m, int c, const glm::vec3& out) {
        const Contact& contact = contacts.manifolds[m].contacts[c];
        return contact.point + out * (0.5f * contact.penetration);
    };
    bool dropped = false;
    for (uint32_t face = 0; face < contacts.held.size(); ++face) {
        const uint64_t round = contacts.held[face].round;
        if (round == NO_ROUND || contacts.held[face].onEdge) continue;
        const glm::vec3 up = outOf(face);
        const glm::vec3 at = onGround(face, 0, up);
        for (auto edge = std::lower_bound(tick.edges.begin(), tick.edges.end(), std::pair(round, 0u)); edge != tick.edges.end() && edge->first == round; ++edge) {
            ContactManifold& manifold = contacts.manifolds[edge->second];
            const glm::vec3 out = outOf(edge->second);
            bool flush = true;
            for (int c = 0; c < manifold.count; ++c) {
                flush = flush && std::fabs(glm::dot(onGround(edge->second, c, out) - at, up)) <= DEEPEST_SINK;
            }
            if (!flush) continue;
            manifold.count = 0;
            dropped        = true;
        }
    }
    if (dropped) closeUp(contacts);
}

// A hash of how @p joint holds its bodies, and of where one of them stands still. It leaves out which bodies those are, and heldRotation: the step records that as it begins to simulate them, which must not wake them.
uint64_t setOf(const Tick& tick, const Joint& joint) {
    uint64_t hash = hashOf(joint.id, FNV1A_OFFSET_BASIS);
    const auto hashPose = [&](const glm::vec3& position, const glm::quat& rotation) {
        hash = hashOf(position, hash);
        hash = hashOf(rotation, hash);
    };
    for (const uint32_t body : {joint.bodyA, joint.bodyB}) {
        if (body == NO_BODY) hashPose(joint.fixedPosition, joint.fixedRotation);
        else if (standsStill(tick, body)) hashPose(tick.bodies[body].position, tick.bodies[body].rotation);
    }
    hash = hashOf(joint.type, hash);
    hash = hashOf(joint.anchor, hash);
    hash = hashOf(joint.connectedAnchor, hash);
    hash = hashOf(joint.resolvedDistance, hash);
    hash = hashOf(joint.stiffness, hash);
    hash = hashOf(joint.holdTorque, hash);
    hash = hashOf(joint.holdHertz, hash);
    return hashOf(joint.collideConnected, hash);
}

// The index of the body with the id @p id, or NO_BODY. @p was is its index in an earlier step, where most bodies still are.
uint32_t indexOf(Tick& tick, uint32_t id, uint32_t was) {
    const uint32_t count = static_cast<uint32_t>(tick.ids.size());
    if (was < count && tick.ids[was] == id) return was;
    if (tick.bodyById.empty()) {
        for (uint32_t k = 0; k < count; ++k) tick.bodyById.emplace_back(tick.ids[k], k);
        std::sort(tick.bodyById.begin(), tick.bodyById.end());
    }
    const auto at = std::lower_bound(tick.bodyById.begin(), tick.bodyById.end(), std::pair(id, 0u));
    return at != tick.bodyById.end() && at->first == id ? at->second : NO_BODY;
}

// Stir what touches a body that stands still and changed since the step @p live, and what sleeps against one that did not stand there. The pose of a Dynamic body never counts: a correction puts sleeping bodies where the network rounded them to.
void stirOnGround(Tick& tick, const StepContacts& live) {
    tick.pairKept.assign(live.pairs.size(), 0);
    for (uint32_t p = 0; p < tick.pairs.size(); ++p) {
        const StepPair& pair  = tick.contacts.pairs[p];
        const uint32_t before = tick.pairBefore[p];
        const bool hasContact = pair.manifoldCount > 0;
        if (before != NEW_PAIR) tick.pairKept[before] = hasContact;
        if (pair.ground == 0) continue;

        if (before == NEW_PAIR || live.pairs[before].ground == 0) {
            for (const uint32_t body : {pair.bodyA, pair.bodyB}) {
                if (hasContact && tick.bodies[body].sleeping) tick.stirred[body] = 1;
            }
            continue;
        }
        const StepPair& was = live.pairs[before];
        if (!hasContact && was.manifoldCount == 0) continue;
        const ColliderProxy& A = tick.proxies[tick.pairs[p].first];
        const ColliderProxy& B = tick.proxies[tick.pairs[p].second];
        if (pair.ground == was.ground
            && !writtenUnder(tick, A, B.bounds, live.serial)
            && !writtenUnder(tick, B, A.bounds, live.serial)) continue;
        tick.stirred[pair.bodyA] = 1;
        tick.stirred[pair.bodyB] = 1;
    }
}

// Stir each sleeping body that lost what it touched in the step @p live. After stirOnGround, which finds the pairs that still have a contact.
void stirOnLoss(Tick& tick, const StepContacts& live) {
    // Whether @p other still counts as what holds @p body, which it no longer touches: a Dynamic one while it sleeps, as one of the two was put elsewhere asleep, and any other one while it is the ground that it was.
    const auto holds = [&](uint32_t other, uint32_t body, uint64_t ground) {
        if (other == NO_BODY || tick.proxyOf[other] == NO_PROXY || tick.proxyOf[body] == NO_PROXY) return false;
        const ColliderProxy& O = tick.proxies[tick.proxyOf[other]];
        const ColliderProxy& P = tick.proxies[tick.proxyOf[body]];
        if (O.trigger || P.trigger || !collides(tick, O, P)) return false;
        if (tick.bodies[other].motion == Motion::Dynamic) return tick.bodies[other].sleeping;
        return ground != 0 && groundOf(tick, O) == ground && !writtenUnder(tick, O, P.bounds, live.serial);
    };
    for (uint32_t i = 0; i < live.pairs.size(); ++i) {
        const StepPair& pair = live.pairs[i];
        if (tick.pairKept[i] || pair.manifoldCount == 0) continue;
        const uint32_t a = indexOf(tick, static_cast<uint32_t>(pair.key >> 32), pair.bodyA);
        const uint32_t b = indexOf(tick, static_cast<uint32_t>(pair.key), pair.bodyB);
        for (const auto& [body, other] : {std::pair(a, b), std::pair(b, a)}) {
            if (body == NO_BODY || !tick.bodies[body].sleeping) continue;
            if (!holds(other, body, pair.ground)) tick.stirred[body] = 1;
        }
    }
}

// Stir the bodies of each joint that is gone, new or set anew since the step @p live, or that holds them to a still body that was moved.
void stirOnJoints(Tick& tick, const StepContacts& live) {
    const std::vector<std::pair<uint64_t, uint64_t>>& now = tick.contacts.joints;
    tick.jointsChanged.clear();
    std::set_symmetric_difference(
        live.joints.begin(),
        live.joints.end(),
        now.begin(),
        now.end(),
        std::back_inserter(tick.jointsChanged)
    );
    for (const auto& joint : tick.jointsChanged) {
        for (const uint64_t id : {joint.first >> 32, joint.first}) {
            const uint32_t body = indexOf(tick, static_cast<uint32_t>(id), NO_BODY);
            if (body != NO_BODY) tick.stirred[body] = 1;
        }
    }
}

bool jointed(const Tick& tick, uint32_t a, uint32_t b) {
    if (tick.jointedPairs.empty()) return false;
    return std::binary_search(tick.jointedPairs.begin(), tick.jointedPairs.end(), jointKey(a, b));
}

} // namespace

bool collides(const Tick& tick, const ColliderProxy& a, const ColliderProxy& b) {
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

    // Two bodies that hold still cannot push each other apart.
    const auto holdsStill = [](const ColliderProxy& p) { return p.immovable && !p.trigger; };

    // Along the axis on which the bodies that move, and the triggers, lie furthest apart. Only the lowest and the highest center count, so the order of the bodies does not matter.
    AABB spread = AABB::empty();
    for (uint32_t p = 0; p < tick.proxies.size(); ++p) {
        sorted.push_back(p);
        if (!holdsStill(tick.proxies[p])) spread.expand(tick.proxies[p].bounds.center());
    }
    const glm::vec3 size = spread.max - spread.min;
    int axis = size.y > size.x ? 1 : 0;
    if (size.z > size[axis]) axis = 2;
    tick.axis = axis;

    // Ties go by id, so the order never depends on the one the bodies came in.
    std::sort(sorted.begin(), sorted.end(), [&](uint32_t a, uint32_t b) {
        const ColliderProxy& pa = tick.proxies[a];
        const ColliderProxy& pb = tick.proxies[b];
        if (pa.bounds.min[axis] != pb.bounds.min[axis]) return pa.bounds.min[axis] < pb.bounds.min[axis];
        return tick.ids[pa.body] < tick.ids[pb.body];
    });

    // The bodies that hold still have a list of their own, so the parts of a level are never compared with each other. The two lists walked together give the pairs in the order a single list would.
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
            if (pb.bounds.min[axis] > pa.bounds.max[axis]) break;  // no later one overlaps either
            if (!pa.bounds.overlaps(pb.bounds) || !collides(tick, pa, pb)) continue;

            // A is the body with the lower id and not the one that sorted first, because bounds that start at nearly the same place can change order by rounding.
            const bool swapped = tick.ids[pb.body] < tick.ids[pa.body];
            tick.pairs.emplace_back(swapped ? sorted[b] : sorted[a], swapped ? sorted[a] : sorted[b]);
        }
    }
}

void narrowphase(Tick& tick, const StepContacts& last, Workers& workers) {
    VKM_PHYSICS_ZONE("Physics/Narrowphase");

    findPairs(tick, last);

    const size_t chunkCount = (tick.colliding.size() + NARROWPHASE_CHUNK_PAIRS - 1) / NARROWPHASE_CHUNK_PAIRS;
    if (tick.narrowphaseChunks.size() < chunkCount) tick.narrowphaseChunks.resize(chunkCount);

    {
        VKM_PHYSICS_ZONE("Physics/Narrowphase/Pairs");
        const ChunkWork work{&tick, &last};
        workers.forEach(chunkCount, Job{collideChunk, &work});
    }

    VKM_PHYSICS_ZONE("Physics/Narrowphase/Merge");
    StepContacts& contacts = tick.contacts;
    contacts.manifolds.clear();
    contacts.held.clear();
    size_t collided = 0;  // In tick.colliding
    size_t taken    = 0;  // In the manifolds of the current chunk
    for (uint32_t p = 0; p < contacts.pairs.size(); ++p) {
        StepPair& pair = contacts.pairs[p];
        if (collided < tick.colliding.size() && tick.colliding[collided] == p) {
            const NarrowphaseChunk& chunk = tick.narrowphaseChunks[collided / NARROWPHASE_CHUNK_PAIRS];
            if (collided % NARROWPHASE_CHUNK_PAIRS == 0) taken = 0;
            append(contacts, pair, chunk.manifolds.data() + taken, chunk.held.data() + taken);
            taken += pair.manifoldCount;
            ++collided;
        } else {
            const StepPair& before = last.pairs[tick.pairBefore[p]];
            pair.touched       = before.touched;
            pair.point         = before.point;
            pair.normal        = before.normal;
            pair.manifoldCount = before.manifoldCount;
            const uint32_t first = before.manifoldFirst;
            append(contacts, pair, last.manifolds.data() + first, last.held.data() + first);
        }
    }
    dropFlushEdges(tick);
}

void findStirred(Tick& tick, const std::vector<Joint>& joints, const StepContacts& live, bool replayed) {
    VKM_PHYSICS_ZONE("Physics/Stirred");

    std::vector<std::pair<uint64_t, uint64_t>>& set = tick.contacts.joints;
    set.clear();
    for (const JointConstraint& joint : tick.joints) set.emplace_back(joint.pair, setOf(tick, joints[joint.joint]));
    std::sort(set.begin(), set.end());

    // With no step to compare with, nothing changed.
    if (live.serial == 0) return;

    if (tick.contacts.gravity != live.gravity) tick.stirred.assign(tick.ids.size(), 1);

    if (replayed) matchPairs(tick, live);
    tick.bodyById.clear();
    stirOnGround(tick, live);
    stirOnLoss(tick, live);
    stirOnJoints(tick, live);
}

float closingSpeed(
    const Tick& tick,
    uint32_t a,
    uint32_t b,
    const glm::vec3& onA,
    const glm::vec3& onB,
    const glm::vec3& normal
) {
    const auto velocityOf = [&](uint32_t k, const glm::vec3& point) {
        const Body& body = tick.bodies[k];
        if (body.motion == Motion::Static) return glm::vec3(0.0f);
        return body.linearVelocity + glm::cross(spinHeld(body), point - tick.bodyFrames[k].position);
    };
    return std::max(glm::dot(velocityOf(a, onA) - velocityOf(b, onB), normal), 0.0f);
}

void listTouches(Tick& tick, bool replaying) {
    VKM_PHYSICS_ZONE("Physics/Touches");

    tick.touching.clear();
    tick.touchingContacts.clear();
    for (StepPair& pair : tick.contacts.pairs) {
        Touch touch;
        touch.a = pair.bodyA;
        touch.b = pair.bodyB;
        const auto meet = [&](const glm::vec3& point, const glm::vec3& normal) {
            const float speed = closingSpeed(tick, pair.bodyA, pair.bodyB, point, point, normal);
            if (pair.touched && speed <= touch.speed) return;
            pair.touched = true;
            touch.point  = point;
            touch.normal = normal;
            touch.speed  = speed;
        };
        // A trigger's pair has no manifold.
        const bool sensed = pair.manifoldCount == 0 && pair.touched;
        pair.touched = false;
        if (sensed) meet(pair.point, pair.normal);
        for (uint32_t m = pair.manifoldFirst; m < pair.manifoldFirst + pair.manifoldCount; ++m) {
            const ContactManifold& manifold = tick.contacts.manifolds[m];
            ContactManifold touching;
            touching.bodyA = manifold.bodyA;
            touching.bodyB = manifold.bodyB;
            for (int c = 0; c < manifold.count; ++c) {
                const Contact& contact = manifold.contacts[c];
                if (contact.penetration < 0.0f && contact.normalImpulse <= 0.0f) continue;
                touching.contacts[touching.count++] = contact;
                meet(contact.point, contact.normal);
            }
            if (touching.count > 0) tick.touchingContacts.push_back(touching);
        }
        if (pair.touched && !replaying) tick.touching.push_back(touch);
    }
}

} // namespace Vkm::Physics
