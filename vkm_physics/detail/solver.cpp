#include "vkm_physics/detail/solver.h"

#include <algorithm>
#include <cmath>
#include <initializer_list>
#include <limits>

#include <glm/glm.hpp>
#include <glm/gtc/constants.hpp>
#include <glm/gtc/quaternion.hpp>

#include "vkm_physics/body.h"
#include "vkm_physics/detail/body_frame.h"
#include "vkm_physics/detail/joint_solver.h"
#include "vkm_physics/detail/solver_math.h"
#include "vkm_physics/detail/tick.h"
#include "vkm_physics/geometry/rotation.h"

namespace Vkm::Physics {

namespace {

constexpr float CONTACT_HERTZ = 30.0f;  ///< How stiff a contact is, as a spring frequency in hertz: Box2D's (Catto), and the middle, by ratio, of what the domain's sweeps hold (1,024 seeds of each kind): at 15 Hz five bodies rested deeper than twice their sink, at 60 Hz a fast one made energy. softness() clamps it to half the rate of the sub-steps it is made for, above which a spring oscillates; the two meet at a 60 Hz sub-step, a 15 Hz step of four.

constexpr float CONTACT_DAMPING = 10.0f;  ///< Damping ratio of that spring, well above 1, as a contact must not ring: Box2D's, and the middle, by ratio, of what the sweeps hold: at 5 three scenes failed, at 20 twenty-eight, most resting deeper than their bound as the recovery slowed.

constexpr double BLOCK_COMPLIANCE = 1e-7;  ///< The share of each push a manifold's block leaves unstopped, its diagonal raised by it, about what a float keeps of an impulse: a face's four corners, whose pushes three make, and three points in a line leave the block singular, and the raise gives it the one answer that spreads the push over them, as a point at a time converged would. An impulse or a speed under zero by less than this share of the block's is zero.

float combineRestitution(const SolverBody& a, const SolverBody& b) {
    // Why: docs/how-it-works.md, "The solver".
    return std::max(a.restitution, b.restitution);
}

float combineFriction(const SolverBody& a, const SolverBody& b) {
    // Why: docs/how-it-works.md, "The solver". A product past a float's range is held at its top, so a contact with no push still has no friction, not infinity times zero.
    return std::sqrt(std::min(a.friction * b.friction, std::numeric_limits<float>::max()));
}

bool movable(const std::vector<SolverBody>& bodies, const ContactManifold& manifold) {
    // Not two sleepers, or a sleeper on a static floor: passes would only leak their load, so the pair is skipped and its impulses pass to the cache untouched.
    return bodies[manifold.bodyA].invMass > 0.0f || bodies[manifold.bodyB].invMass > 0.0f;
}

// A manifold's block at its bodies' pose now: the same for every pass at that pose, a sub-step's and a bounce's, as neither its bodies' masses nor its points change between them.
ContactBlock blockOf(
    const SolverBody& a,
    const SolverBody& b,
    const ContactManifold& manifold,
    const ManifoldRows& rows
) {
    ContactBlock block;
    block.count = manifold.count;
    glm::dvec3 turnA[MAX_CONTACTS_PER_MANIFOLD] = {};
    glm::dvec3 turnB[MAX_CONTACTS_PER_MANIFOLD] = {};
    // Each inverse inertia in its body's own axes, as spinOf takes it, in double: spinOf's twin, for a block whose answer a float's rounding would lose. None for a body nothing turns.
    const glm::dmat3 axesA(a.axes);
    const glm::dmat3 axesB(b.axes);
    const glm::dvec3 inverseA(a.invInertiaLocal);
    const glm::dvec3 inverseB(b.invInertiaLocal);
    for (int i = 0; i < block.count; ++i) {
        block.normal[i] = glm::dvec3(manifold.contacts[i].normal);
        block.armA[i]   = glm::cross(glm::dvec3(rows.contacts[i].rA), block.normal[i]);
        block.armB[i]   = glm::cross(glm::dvec3(rows.contacts[i].rB), block.normal[i]);
        if (turnable(a)) turnA[i] = axesA * (inverseA * (glm::transpose(axesA) * block.armA[i]));
        if (turnable(b)) turnB[i] = axesB * (inverseB * (glm::transpose(axesB) * block.armB[i]));
    }
    const double mass = static_cast<double>(a.invMass) + static_cast<double>(b.invMass);
    for (int i = 0; i < block.count; ++i) {
        for (int j = 0; j < block.count; ++j) {
            const double straight = mass * glm::dot(block.normal[i], block.normal[j]);
            const double turnsA   = straight + glm::dot(block.armA[i], turnA[j]);
            block.response[i][j] = turnsA + glm::dot(block.armB[i], turnB[j]);
        }
    }
    return block;
}

// The block's approach at its bodies' velocities, less what each point's push past its bound, pushed, gave it.
void approachOf(
    ContactBlock& block,
    const glm::dvec3& movingA,
    const glm::dvec3& spinA,
    const glm::dvec3& movingB,
    const glm::dvec3& spinB,
    const float* pushed
) {
    const glm::dvec3 moving = movingB - movingA;
    block.scale = 0.0;
    for (int i = 0; i < block.count; ++i) {
        const double along = glm::dot(block.normal[i], moving) + glm::dot(block.armB[i], spinB);
        block.unpushed[i] = along - glm::dot(block.armA[i], spinA);
        for (int j = 0; j < block.count; ++j) block.unpushed[i] -= block.response[i][j] * pushed[j];
        block.scale = std::max(block.scale, std::fabs(block.unpushed[i]));
    }
}

// The impulses that leave each point of set at rest, but for BLOCK_COMPLIANCE's share, none at the others.
void solvedOn(const ContactBlock& block, int set, double* impulse) {
    int point[MAX_CONTACTS_PER_MANIFOLD];
    int size = 0;
    for (int i = 0; i < block.count; ++i) {
        impulse[i] = 0.0;
        if (set & (1 << i)) point[size++] = i;
    }
    // Gaussian elimination, the right-hand side in the last column: the block, its diagonal raised, is symmetric and positive definite, so its pivots are positive and need no search.
    double system[MAX_CONTACTS_PER_MANIFOLD][MAX_CONTACTS_PER_MANIFOLD + 1];
    for (int r = 0; r < size; ++r) {
        for (int c = 0; c < size; ++c) system[r][c] = block.response[point[r]][point[c]];
        system[r][r] *= 1.0 + BLOCK_COMPLIANCE;
        system[r][size] = -block.unpushed[point[r]];
    }
    for (int c = 0; c < size; ++c) {
        for (int r = c + 1; r < size; ++r) {
            const double factor = system[r][c] / system[c][c];
            for (int k = c; k <= size; ++k) system[r][k] -= factor * system[c][k];
        }
    }
    for (int r = size - 1; r >= 0; --r) {
        double value = system[r][size];
        for (int c = r + 1; c < size; ++c) value -= system[r][c] * impulse[point[c]];
        impulse[point[r]] = value / system[r][r];
    }
}

// How far impulses that leave set's points at rest miss being the answer: the most any is under zero, of all of them, or any other point is left approaching, of the block's scale.
double missOf(const ContactBlock& block, int set, const double* impulse) {
    double total = 0.0;
    for (int i = 0; i < block.count; ++i) total += std::fabs(impulse[i]);
    double miss = 0.0;
    for (int i = 0; i < block.count; ++i) {
        if (set & (1 << i)) {
            if (impulse[i] < 0.0) miss = std::max(miss, -impulse[i] / total);
            continue;
        }
        double approach = block.unpushed[i];
        for (int j = 0; j < block.count; ++j) approach += block.response[i][j] * impulse[j];
        if (approach < 0.0) miss = std::max(miss, -approach / block.scale);
    }
    return miss;
}

// The impulses past each point's bound that leave each it pushes at rest and no other approaching: the one set of points' that does, the sets tried from all the points down by their bits (at two points, the standard two-point block solve); where rounding leaves every set short of that, the nearest.
void answerOf(const ContactBlock& block, double* nearest) {
    double impulse[MAX_CONTACTS_PER_MANIFOLD];
    double least = std::numeric_limits<double>::infinity();
    for (int set = (1 << block.count) - 1; set >= 0; --set) {
        solvedOn(block, set, impulse);
        const double miss = missOf(block, set, impulse);
        if (miss < least) {
            least = miss;
            std::copy(impulse, impulse + block.count, nearest);
        }
        if (miss <= BLOCK_COMPLIANCE) break;
    }
}

// What a sub-step's passes read: the contact's spring at its length, the joints', its length's inverse, and whether it is the first, which holds a bounce's floors.
struct SubStep {
    SoftConstraint contact;
    JointSprings   joint;
    float          inverse = 0.0f;
    bool           first   = true;
};

// A contact's separation now: as the narrowphase found it, moved by how far each body's surface at it has gone since the step began.
float separationOf(const SolverBody& a, const SolverBody& b, const Contact& contact, const ContactRow& row) {
    const glm::vec3 movedA = a.travel + (row.rA - row.beganA);
    const glm::vec3 movedB = b.travel + (row.rB - row.beganB);
    return glm::dot(movedB - movedA, contact.normal) - contact.penetration;
}

// An impulse of pushed along the contact's normal and of rubbed1 and rubbed2 along its tangents, on B and against A, each body turned by its turn per unit impulse as the sub-step aimed it.
void pushAt(
    SolverBody& a,
    SolverBody& b,
    const glm::vec3& normal,
    const ContactRow& row,
    float pushed,
    float rubbed1,
    float rubbed2
) {
    const glm::vec3 impulse = pushed * normal + rubbed1 * row.tangent1 + rubbed2 * row.tangent2;
    a.linearVelocity  -= impulse * a.invMass;
    b.linearVelocity  += impulse * b.invMass;
    a.angularVelocity -= pushed * row.turnA[0] + rubbed1 * row.turnA[1] + rubbed2 * row.turnA[2];
    b.angularVelocity += pushed * row.turnB[0] + rubbed1 * row.turnB[1] + rubbed2 * row.turnB[2];
}

// Friction's mass across both its axes at once, the inverse of k, what an impulse along each moves the point along each, and the one mass of their mean that a slide is taken by.
void frictionMass(float k11, float k12, float k22, ContactRow& row) {
    const float mean = 0.5f * (k11 + k22);
    // A manifold the solve visits has a body it moves, so its masses are past zero.
    row.slideMass = 1.0f / mean;
    // Where rounding leaves the pair no inverse, both axes by the slide's one mass, which takes no push along one twice.
    const float det = k11 * k22 - k12 * k12;
    const glm::vec3 sliding(row.slideMass, 0.0f, row.slideMass);
    row.tangentMass = det > 0.0f ? glm::vec3(k22, -k12, k11) / det : sliding;
}

// Friction at each of a manifold's points, accumulated across passes so a later pass corrects rather than adds: clamped to the cone of the push the point carries as one vector, as per axis bounds it by a square and a box would slide faster corner-on than face-on.
void rubManifold(
    SolverBody& a,
    SolverBody& b,
    const ContactManifold& manifold,
    ManifoldRows& rows,
    float friction
) {
    for (int c = 0; c < manifold.count; ++c) {
        const Contact& contact = manifold.contacts[c];
        ContactRow& row = rows.contacts[c];

        const glm::vec3 slip = velocityAt(b, row.rB) - velocityAt(a, row.rA);
        const float slide1 = glm::dot(slip, row.tangent1);
        const float slide2 = glm::dot(slip, row.tangent2);
        float wanted1 = row.tangentImpulse1 - (row.tangentMass.x * slide1 + row.tangentMass.y * slide2);
        float wanted2 = row.tangentImpulse2 - (row.tangentMass.y * slide1 + row.tangentMass.z * slide2);

        // Past the cone it slides: taken against the slip by one mass for both axes, then scaled onto the cone, and to nothing with no normal impulse.
        const float maxFriction = friction * contact.normalImpulse;
        if (wanted1 * wanted1 + wanted2 * wanted2 > maxFriction * maxFriction) {
            wanted1 = row.tangentImpulse1 - row.slideMass * slide1;
            wanted2 = row.tangentImpulse2 - row.slideMass * slide2;
            const float asked = std::sqrt(wanted1 * wanted1 + wanted2 * wanted2);
            if (asked > maxFriction) {
                const float scale = maxFriction / asked;
                wanted1 *= scale;
                wanted2 *= scale;
            }
        }

        pushAt(a, b, contact.normal, row, 0.0f, wanted1 - row.tangentImpulse1, wanted2 - row.tangentImpulse2);
        row.tangentImpulse1 = wanted1;
        row.tangentImpulse2 = wanted2;
    }
}

// The friction a manifold carries brought within the cone of the push it now has, as a whole and radially: a push that lets go of the load leaves the move to carry friction no load holds, which the relax pass, its arms turned since, gives back at another slip than the one it was taken at. As a whole, as a face's block shares its push among its corners differently in each pass: a point at a time, a box on a slope its friction holds lost friction at a corner the share left and crept.
void fitCone(
    SolverBody& a,
    SolverBody& b,
    const ContactManifold& manifold,
    ManifoldRows& rows,
    float friction
) {
    float load    = 0.0f;
    float carried = 0.0f;
    for (int c = 0; c < manifold.count; ++c) {
        const ContactRow& row = rows.contacts[c];
        const float along1    = row.tangentImpulse1;
        const float along2    = row.tangentImpulse2;
        load    += manifold.contacts[c].normalImpulse;
        carried += std::sqrt(along1 * along1 + along2 * along2);
    }
    const float most = friction * load;
    if (carried <= most) return;
    const float kept = most / carried;
    for (int c = 0; c < manifold.count; ++c) {
        ContactRow& row = rows.contacts[c];
        const float to1 = row.tangentImpulse1 * kept;
        const float to2 = row.tangentImpulse2 * kept;
        const glm::vec3& normal = manifold.contacts[c].normal;
        pushAt(a, b, normal, row, 0.0f, to1 - row.tangentImpulse1, to2 - row.tangentImpulse2);
        row.tangentImpulse1 = to1;
        row.tangentImpulse2 = to2;
    }
}

// The push a contact's spring asks, as its separation now stands: overlapping, out at the spring's rate when biased; apart, closing the gap this sub-step and no more, either pass.
struct Ask {
    float bias         = 0.0f;
    float massScale    = 1.0f;
    float impulseScale = 0.0f;
};

Ask askOf(
    const SolverBody& a,
    const SolverBody& b,
    const Contact& contact,
    const ContactRow& row,
    const SubStep& sub,
    bool useBias
) {
    const float separation = separationOf(a, b, contact, row);
    if (separation > 0.0f) return Ask{separation * sub.inverse, 1.0f, 0.0f};
    if (!useBias) return Ask{};
    const float out = std::max(sub.contact.biasRate * separation, -MAX_RECOVERY_SPEED);
    return Ask{out, sub.contact.massScale, sub.contact.impulseScale};
}

// A one-point manifold's push, its accumulated impulse clamped at no less than a bounce's floor in the first sub-step, only the change applied: the soft step's answer, its spring's share of the rigid one's, as massScale and impulseScale sum to one.
void pushPoint(
    SolverBody& a,
    SolverBody& b,
    ContactManifold& manifold,
    const ManifoldRows& rows,
    const SubStep& sub,
    bool useBias
) {
    Contact& contact = manifold.contacts[0];
    const ContactRow& row = rows.contacts[0];
    const Ask ask = askOf(a, b, contact, row, sub, useBias);
    const float vn  = glm::dot(velocityAt(b, row.rB) - velocityAt(a, row.rA), contact.normal);
    const float old = contact.normalImpulse;
    const float jn  = -row.normalMass * ask.massScale * (vn + ask.bias) - ask.impulseScale * old;
    contact.normalImpulse = std::max(sub.first ? row.leastImpulse : 0.0f, old + jn);
    pushAt(a, b, contact.normal, row, contact.normalImpulse - old, 0.0f, 0.0f);
}

// A manifold's points pushed at once, past a bounce's floor in the first sub-step: a point at a time, one pass pushes a face unevenly, and the turn that leaves only a pull would take back. Each point's answer is its spring's share of the rigid block's.
void pushTogether(
    SolverBody& a,
    SolverBody& b,
    ContactManifold& manifold,
    const ManifoldRows& rows,
    ContactBlock& block,
    const SubStep& sub,
    bool useBias
) {
    float floor[MAX_CONTACTS_PER_MANIFOLD]  = {};
    float pushed[MAX_CONTACTS_PER_MANIFOLD] = {};
    float share[MAX_CONTACTS_PER_MANIFOLD]  = {};
    for (int c = 0; c < manifold.count; ++c) {
        floor[c]  = sub.first ? rows.contacts[c].leastImpulse : 0.0f;
        pushed[c] = manifold.contacts[c].normalImpulse - floor[c];
    }
    const glm::dvec3 spinA(a.angularVelocity);
    const glm::dvec3 spinB(b.angularVelocity);
    approachOf(block, glm::dvec3(a.linearVelocity), spinA, glm::dvec3(b.linearVelocity), spinB, pushed);
    block.scale = 0.0;
    for (int c = 0; c < manifold.count; ++c) {
        const Ask ask = askOf(a, b, manifold.contacts[c], rows.contacts[c], sub, useBias);
        share[c] = ask.massScale;
        block.unpushed[c] += static_cast<double>(ask.bias);
        block.scale = std::max(block.scale, std::fabs(block.unpushed[c]));
    }
    double nearest[MAX_CONTACTS_PER_MANIFOLD];
    answerOf(block, nearest);
    for (int c = 0; c < manifold.count; ++c) {
        Contact& contact = manifold.contacts[c];
        const float old  = contact.normalImpulse;
        contact.normalImpulse = floor[c] + share[c] * static_cast<float>(std::max(0.0, nearest[c]));
        pushAt(a, b, contact.normal, rows.contacts[c], contact.normalImpulse - old, 0.0f, 0.0f);
    }
}

// One pass over the contacts. Biased, friction first and the push last, so the surface has the last word, as a push across a long body's end moves the end along its normal too, and the friction carried then fitted to the push's cone; relaxed, the push first, which takes back the recovery's, then friction within what is left of it, as the recovery's push is no load to rub with.
void solvePass(
    std::vector<SolverBody>& bodies,
    std::vector<ContactManifold>& manifolds,
    std::vector<ManifoldRows>& rows,
    const std::vector<uint32_t>& moving,
    std::vector<ContactBlock>& faces,
    const SubStep& sub,
    bool useBias
) {
    for (size_t k = 0; k < moving.size(); ++k) {
        ContactManifold& manifold = manifolds[moving[k]];
        ManifoldRows& own = rows[moving[k]];
        // By reference: a manifold's two bodies are never the same one.
        SolverBody& a = bodies[manifold.bodyA];
        SolverBody& b = bodies[manifold.bodyB];
        const float friction = combineFriction(a, b);
        if (useBias) rubManifold(a, b, manifold, own, friction);
        if (manifold.count > 1) pushTogether(a, b, manifold, own, faces[k], sub, useBias);
        else pushPoint(a, b, manifold, own, sub, useBias);
        if (useBias) fitCone(a, b, manifold, own, friction);
        else rubManifold(a, b, manifold, own, friction);
    }
}

// An impulse of pushed along a contact's normal, on B and against A, in a bounce's velocities.
void pushBounce(
    BounceVelocity& a,
    BounceVelocity& b,
    const SolverBody& bodyA,
    const SolverBody& bodyB,
    const glm::vec3& normal,
    const ContactRow& row,
    float pushed
) {
    const double impulse = static_cast<double>(pushed);
    a.linear  -= glm::dvec3(normal) * (impulse * static_cast<double>(bodyA.invMass));
    b.linear  += glm::dvec3(normal) * (impulse * static_cast<double>(bodyB.invMass));
    a.angular -= glm::dvec3(row.turnA[0]) * impulse;
    b.angular += glm::dvec3(row.turnB[0]) * impulse;
}

// Every point of a manifold stopped at once, as its points share their bodies and each one's impulse moves the others' approach: a point at a time stops short where the block is ill-conditioned, as on a rod's end face, whose spin about its length is 1e5 times freer than across it, and where it is singular.
void compressTogether(
    BounceVelocity& a,
    BounceVelocity& b,
    const SolverBody& bodyA,
    const SolverBody& bodyB,
    const ContactManifold& manifold,
    ManifoldRows& rows,
    ContactBlock& block
) {
    float past[MAX_CONTACTS_PER_MANIFOLD] = {};
    for (int c = 0; c < manifold.count; ++c) past[c] = rows.contacts[c].leastImpulse - rows.contacts[c].bound;
    approachOf(block, a.linear, a.angular, b.linear, b.angular, past);
    double nearest[MAX_CONTACTS_PER_MANIFOLD];
    answerOf(block, nearest);
    for (int c = 0; c < manifold.count; ++c) {
        ContactRow& row = rows.contacts[c];
        const float old = row.leastImpulse;
        row.leastImpulse = row.bound + static_cast<float>(std::max(0.0, nearest[c]));
        pushBounce(a, b, bodyA, bodyB, manifold.contacts[c].normal, row, row.leastImpulse - old);
    }
}

// COMPRESSION_PASSES over the bounces' islands, their joints holding as their contacts stop. Islands share no body, so each finds what it would alone.
void compressBounces(
    const std::vector<SolverBody>& bodies,
    const std::vector<ContactManifold>& manifolds,
    std::vector<ManifoldRows>& rows,
    std::vector<JointConstraint>& joints,
    SolveScratch& scratch
) {
    std::vector<BounceVelocity>& bounce = scratch.bounce;
    std::vector<SolverBody>& approach   = scratch.approach;
    for (int pass = 0; pass < COMPRESSION_PASSES; ++pass) {
        // The joints solve the bodies in float, set from the bounce's velocities, and hand back what they changed.
        if (!scratch.bounceJoints.empty()) {
            for (const uint32_t body : scratch.jointBodies) {
                approach[body].linearVelocity  = glm::vec3(bounce[body].linear);
                approach[body].angularVelocity = glm::vec3(bounce[body].angular);
            }
            for (const uint32_t j : scratch.bounceJoints) {
                solveJoint(approach, joints[j], JointSprings{}, false);
            }
            for (const uint32_t body : scratch.jointBodies) {
                const SolverBody& solved = approach[body];
                BounceVelocity& kept     = bounce[body];
                kept.linear  += glm::dvec3(solved.linearVelocity) - glm::dvec3(glm::vec3(kept.linear));
                kept.angular += glm::dvec3(solved.angularVelocity) - glm::dvec3(glm::vec3(kept.angular));
            }
        }
        for (const uint32_t k : scratch.bounceManifolds) {
            const uint32_t m = scratch.moving[k];
            const ContactManifold& manifold = manifolds[m];
            const uint32_t a = manifold.bodyA;
            const uint32_t b = manifold.bodyB;
            compressTogether(bounce[a], bounce[b], bodies[a], bodies[b], manifold, rows[m], scratch.faces[k]);
        }
    }
}

// Poisson's law over each bounce's island, from the velocities the bodies came into the step at, before its pull, on a copy so the solve starts where it would: what stops each contact's approach, its joints holding, then each bouncing contact's restitution's share of that again held as its bound, and what then stops the approach that share leaves, so bodies resting under a struck one hold its push as their floor holds them. Left in each row's leastImpulse, its floor. The joints leave with the impulses they came in with.
void compress(
    const std::vector<SolverBody>& bodies,
    const std::vector<ContactManifold>& manifolds,
    std::vector<ManifoldRows>& rows,
    std::vector<JointConstraint>& joints,
    BodyIslands& islands,
    SolveScratch& scratch
) {
    // Each island a bounce is in, by the bodies the solve moves: a static floor joins none.
    const auto rootOf = [&](uint32_t body) {
        return bodies[body].invMass > 0.0f ? islands.find(body) : NO_BODY;
    };
    std::vector<uint32_t>& bouncing = scratch.bouncing;
    bouncing.clear();
    for (const uint32_t m : scratch.moving) {
        if (manifolds[m].count == 0 || rows[m].restitution == 0.0f) continue;
        for (const uint32_t body : {manifolds[m].bodyA, manifolds[m].bodyB}) {
            if (rootOf(body) != NO_BODY) bouncing.push_back(rootOf(body));
        }
    }
    std::sort(bouncing.begin(), bouncing.end());
    bouncing.erase(std::unique(bouncing.begin(), bouncing.end()), bouncing.end());
    const auto bounceRoot = [&](uint32_t a, uint32_t b) {
        for (const uint32_t body : {a, b}) {
            const uint32_t root = rootOf(body);
            if (root != NO_BODY && std::binary_search(bouncing.begin(), bouncing.end(), root)) return root;
        }
        return NO_BODY;
    };
    // The manifolds of those islands, by their place in moving, and their joints, by index.
    scratch.bounceManifolds.clear();
    for (uint32_t k = 0; k < scratch.moving.size(); ++k) {
        const ContactManifold& manifold = manifolds[scratch.moving[k]];
        if (bounceRoot(manifold.bodyA, manifold.bodyB) != NO_BODY) scratch.bounceManifolds.push_back(k);
    }
    scratch.bounceJoints.clear();
    for (uint32_t j = 0; j < joints.size(); ++j) {
        if (bounceRoot(joints[j].bodyA, joints[j].bodyB) != NO_BODY) scratch.bounceJoints.push_back(j);
    }

    // The joints start from none, as the rows do; what the step carried in is put back after.
    scratch.carried.clear();
    for (const uint32_t j : scratch.bounceJoints) {
        scratch.carried.push_back(joints[j].impulse);
        scratch.carried.push_back(joints[j].holdImpulse);
        joints[j].impulse     = glm::vec3(0.0f);
        joints[j].holdImpulse = glm::vec3(0.0f);
    }

    // Each manifold's block as the aim built it, at the poses the step began in; a lone point's, which no pass reads, built here.
    for (const uint32_t k : scratch.bounceManifolds) {
        const uint32_t m = scratch.moving[k];
        const ContactManifold& manifold = manifolds[m];
        if (manifold.count != 1) continue;
        scratch.faces[k] = blockOf(bodies[manifold.bodyA], bodies[manifold.bodyB], manifold, rows[m]);
    }
    if (!scratch.bounceJoints.empty()) scratch.approach = bodies;
    scratch.bounce.resize(bodies.size());
    for (size_t i = 0; i < bodies.size(); ++i) {
        scratch.bounce[i].linear  = glm::dvec3(bodies[i].linearVelocity);
        scratch.bounce[i].angular = glm::dvec3(bodies[i].angularVelocity);
    }
    scratch.jointBodies.clear();
    for (const uint32_t j : scratch.bounceJoints) {
        scratch.jointBodies.push_back(joints[j].bodyA);
        scratch.jointBodies.push_back(joints[j].bodyB);
    }
    std::vector<uint32_t>& jointBodies = scratch.jointBodies;
    std::sort(jointBodies.begin(), jointBodies.end());
    jointBodies.erase(std::unique(jointBodies.begin(), jointBodies.end()), jointBodies.end());
    compressBounces(bodies, manifolds, rows, joints, scratch);
    for (const uint32_t k : scratch.bounceManifolds) {
        const uint32_t m = scratch.moving[k];
        const ContactManifold& manifold = manifolds[m];
        for (int c = 0; c < manifold.count; ++c) {
            ContactRow& row = rows[m].contacts[c];
            const float raised = (1.0f + rows[m].restitution) * row.leastImpulse;
            const uint32_t a = manifold.bodyA;
            const uint32_t b = manifold.bodyB;
            const float raise = raised - row.leastImpulse;
            const glm::vec3& normal = manifold.contacts[c].normal;
            pushBounce(scratch.bounce[a], scratch.bounce[b], bodies[a], bodies[b], normal, row, raise);
            row.bound        = raised;
            row.leastImpulse = raised;
        }
    }
    compressBounces(bodies, manifolds, rows, joints, scratch);

    for (size_t k = 0; k < scratch.bounceJoints.size(); ++k) {
        joints[scratch.bounceJoints[k]].impulse     = scratch.carried[2 * k];
        joints[scratch.bounceJoints[k]].holdImpulse = scratch.carried[2 * k + 1];
    }
}

// The share of an arm that turns with its body: on a lone capsule, round about its spine, the spine's point under the contact, so the contact stays opposite its normal as the capsule rolls or tips; on a lone ball none; else all of it.
glm::vec3 spineOf(const SolverBody& body, const glm::vec3& arm) {
    if (body.freeAxis == glm::vec3(0.0f)) return arm;
    const float along = std::clamp(glm::dot(arm, body.freeAxis), -body.spine, body.spine);
    return body.freeAxis * along;
}

// Each contact's arms, axes and carried friction from the poses the step began in, and whether it bounces; the manifolds with a body the solve moves listed in moving. Returns whether any bounces.
bool prepareRows(
    const std::vector<SolverBody>& bodies,
    const std::vector<ContactManifold>& manifolds,
    std::vector<ManifoldRows>& rows,
    std::vector<uint32_t>& moving
) {
    moving.clear();
    bool bounces = false;
    for (uint32_t m = 0; m < manifolds.size(); ++m) {
        const ContactManifold& manifold = manifolds[m];
        const SolverBody& a = bodies[manifold.bodyA];
        const SolverBody& b = bodies[manifold.bodyB];
        const bool solved = movable(bodies, manifold);
        if (solved) moving.push_back(m);
        float fastest = 0.0f;
        for (int c = 0; c < manifold.count; ++c) {
            const Contact& contact = manifold.contacts[c];
            ContactRow& row = rows[m].contacts[c];
            row.leastImpulse = 0.0f;
            row.bound        = 0.0f;
            row.stepImpulse  = glm::vec3(0.0f);

            // From the normal alone, so a persisting contact keeps the frame its impulses were measured in.
            const glm::vec3 seed = std::abs(contact.normal.x) < 0.9f
                ? glm::vec3(1.0f, 0.0f, 0.0f) : glm::vec3(0.0f, 1.0f, 0.0f);
            row.tangent1 = glm::normalize(glm::cross(seed, contact.normal));
            row.tangent2 = glm::cross(contact.normal, row.tangent1);

            row.tangentImpulse1 = glm::dot(row.warmFriction, row.tangent1);
            row.tangentImpulse2 = glm::dot(row.warmFriction, row.tangent2);

            // The cache records the carried friction on these axes; the rest only visited pairs need.
            if (!solved) continue;

            // Each body's arm to its own surface, half the depth either side of the point: a thin body's friction turns it as its surface rolls, not about a point inside it.
            const glm::vec3 half = contact.normal * (contact.penetration * 0.5f);
            row.rA           = contact.point + half - a.position;
            row.rB           = contact.point - half - b.position;
            row.beganA       = row.rA;
            row.beganB       = row.rB;
            row.spineA       = spineOf(a, row.rA);
            row.spineB       = spineOf(b, row.rB);

            // As they came in, before the step's pull: a body resting under a pull meets its floor at that pull a step, which is no bounce.
            const glm::vec3 relVel = velocityAt(b, row.rB) - velocityAt(a, row.rA);
            fastest = std::max(fastest, -glm::dot(relVel, contact.normal));
        }

        // The pair's points bounce alike, or a point that bounces would throw one that does not past what came in.
        rows[m].struck      = fastest > RESTITUTION_THRESHOLD;
        rows[m].restitution = rows[m].struck ? combineRestitution(a, b) : 0.0f;
        if (rows[m].restitution > 0.0f) bounces = true;
    }
    return bounces;
}

// Each contact's arms as its bodies have turned, and its masses and turns there at their inertia now: an arm left where the step began would push a long body turned under it at a lever its spin about its length takes up, and one turned whole with a round surface would leave the contact's place under its spine.
void aimContacts(
    const std::vector<SolverBody>& bodies,
    const std::vector<ContactManifold>& manifolds,
    std::vector<ManifoldRows>& rows,
    const std::vector<uint32_t>& moving,
    std::vector<ContactBlock>& faces
) {
    faces.resize(moving.size());
    for (size_t k = 0; k < moving.size(); ++k) {
        const uint32_t m = moving[k];
        const ContactManifold& manifold = manifolds[m];
        const SolverBody& a = bodies[manifold.bodyA];
        const SolverBody& b = bodies[manifold.bodyB];
        // A body nothing turns takes no turn, unprojected.
        const bool turnsA = turnable(a);
        const bool turnsB = turnable(b);
        for (int c = 0; c < manifold.count; ++c) {
            ContactRow& row = rows[m].contacts[c];
            row.rA = a.turnedBy * row.spineA + (row.beganA - row.spineA);
            row.rB = b.turnedBy * row.spineB + (row.beganB - row.spineB);
            // Each direction's lever in each body's own axes, once: its turn there (spinOfOwn), and its masses (ownDot).
            const glm::vec3 directions[3] = {manifold.contacts[c].normal, row.tangent1, row.tangent2};
            glm::vec3 ownA[3] = {};
            glm::vec3 ownB[3] = {};
            for (int d = 0; d < 3; ++d) {
                if (turnsA) ownA[d] = ownOf(a, glm::cross(row.rA, directions[d]));
                if (turnsB) ownB[d] = ownOf(b, glm::cross(row.rB, directions[d]));
                row.turnA[d] = turnsA ? spinOfOwn(a, ownA[d]) : glm::vec3(0.0f);
                row.turnB[d] = turnsB ? spinOfOwn(b, ownB[d]) : glm::vec3(0.0f);
            }
            const auto turns = [&](int i, int j) {
                return ownDot(a, ownA[i], ownA[j]) + ownDot(b, ownB[i], ownB[j]);
            };
            const float straight = a.invMass + b.invMass;
            // Past zero, as friction's (frictionMass).
            row.normalMass = 1.0f / (straight + turns(0, 0));
            frictionMass(straight + turns(1, 1), turns(1, 2), straight + turns(2, 2), row);
        }
        if (manifold.count > 1) faces[k] = blockOf(a, b, manifold, rows[m]);
    }
}

// Warm start: each sub-step starts from the impulses the last one ended on, the first from last tick's share, so a stack holds within its passes instead of sinking a little every sub-step.
void warmStart(
    std::vector<SolverBody>& bodies,
    const std::vector<ContactManifold>& manifolds,
    const std::vector<ManifoldRows>& rows,
    const std::vector<uint32_t>& moving
) {
    for (const uint32_t m : moving) {
        const ContactManifold& manifold = manifolds[m];
        SolverBody& a = bodies[manifold.bodyA];
        SolverBody& b = bodies[manifold.bodyB];
        for (int c = 0; c < manifold.count; ++c) {
            const Contact& contact = manifold.contacts[c];
            const ContactRow& row  = rows[m].contacts[c];
            const float pushed     = contact.normalImpulse;
            pushAt(a, b, contact.normal, row, pushed, row.tangentImpulse1, row.tangentImpulse2);
        }
    }
}

// A sub-step's pull and damping.
void integrateVelocity(SolverBody& body, float h) {
    // Left alone: static, kinematic, asleep or undecided. Given gravity, an undecided one would press on its support with speed the solver cannot take back.
    if (body.invMass == 0.0f) return;
    body.linearVelocity += body.pull * h;
    body.linearVelocity *= 1.0f / (1.0f + body.linearDamping * h);
    body.angularVelocity *= 1.0f / (1.0f + body.angularDamping * h);
}

// A Dynamic body's spin that moves its surface, held to most: what spins about a lone ball's center, or about a lone capsule's axis, moves none of it and is left whole. Cut, a spin only loses energy, a capsule's inertia being the same every way across its axis.
void holdTurn(SolverBody& body, float most) {
    glm::vec3 freeSpin(0.0f);
    if (body.freeAxis != glm::vec3(0.0f)) {
        if (body.spine == 0.0f) return;
        const glm::vec3 axis = body.turnedBy * body.freeAxis;
        freeSpin = axis * glm::dot(body.angularVelocity, axis);
    }
    const glm::vec3 moving = body.angularVelocity - freeSpin;
    const float squared    = glm::dot(moving, moving);
    if (squared > most * most) body.angularVelocity = freeSpin + moving * (most / std::sqrt(squared));
}

// A sub-step's move of a body with a velocity, one its caller carries too, so a contact's separation sees it come. The turn is the spin's own, as far as MAX_TURN a step lets it (most, its rate): to first order, a body spun half a turn would turn 115 degrees.
void integratePosition(SolverBody& body, float h, float most) {
    const glm::vec3 still(0.0f);
    if (body.invMass == 0.0f && body.linearVelocity == still && body.angularVelocity == still) return;
    if (body.invMass != 0.0f) holdTurn(body, most);
    body.travel += body.linearVelocity * h;
    body.turn   += body.angularVelocity * h;
    const float inverseAcross = body.invInertiaLocal.x;
    const float inverseAlong  = body.invInertiaLocal.y;
    if (body.spine == 0.0f || inverseAlong == 0.0f) {
        // A ball, a body of no lone axis, and one its caller carries, whose carry turned it back so, turn about their spin.
        body.turnSoFar = turned(body.turnSoFar, body.angularVelocity, h);
        body.turnedBy  = glm::mat3_cast(body.turnSoFar);
    } else {
        // A lone capsule turns as a top without torque: its angular momentum stays where it is, it precesses about it at that over its moment across, and it turns about its axis by the rest of its spin along it. Turned about its whole spin at once, a thin one's axis would cone about that spin instead of tipping.
        const glm::vec3 axis = body.turnedBy * body.freeAxis;
        const float spun     = glm::dot(body.angularVelocity, axis);
        // Its moment along its axis over its moment across: near none for a thin rod, one for a ball.
        const float ratio = inverseAcross / inverseAlong;
        const float twist = spun * (1.0f - ratio);
        const glm::vec3 precession = body.angularVelocity - axis * twist;
        body.turnSoFar = turned(turned(body.turnSoFar, axis * twist, h), precession, h);
        body.turnedBy  = glm::mat3_cast(body.turnSoFar);
        // Its spin is its momentum's at its axis now: the precession, and the twist about the axis it turned to.
        body.angularVelocity = precession + body.turnedBy * body.freeAxis * twist;
    }
    body.rotation = glm::normalize(body.turnSoFar * body.began);
}

// Each body's axes at its rotation now, as the sub-step after a move takes its inertia.
void aimBodies(std::vector<SolverBody>& bodies) {
    for (SolverBody& body : bodies) {
        if (!turnable(body)) continue;
        body.axes = glm::mat3_cast(body.rotation);
    }
}

} // namespace

void solveStep(
    std::vector<SolverBody>& bodies,
    std::vector<ContactManifold>& manifolds,
    std::vector<ManifoldRows>& rows,
    std::vector<JointConstraint>& joints,
    BodyIslands& islands,
    SolveScratch& scratch,
    int subSteps,
    float dt
) {
    std::vector<uint32_t>& moving = scratch.moving;
    const bool bounces = prepareRows(bodies, manifolds, rows, moving);

    const float h    = dt / static_cast<float>(subSteps);
    const float most = MAX_TURN / dt;
    SubStep sub;
    sub.contact = softness(CONTACT_HERTZ, CONTACT_DAMPING, h);
    sub.inverse = 1.0f / h;

    // Each contact's masses, turns and each manifold's block at the poses the step began in, which the bounce pushes with too.
    aimContacts(bodies, manifolds, rows, moving, scratch.faces);

    // Each bouncing point is held to the impulse that stopped it and restitution's share of that again (Poisson's law), never a speed of its own: per point, a rod landing on one end as the other rises would leave with up to a third more than it came in with. Its joints hold as it stops, so they are prepared first.
    sub.joint = prepareJoints(bodies, joints, dt, h);
    if (bounces) compress(bodies, manifolds, rows, joints, islands, scratch);

    // What carried over is the step's: each sub-step starts from its share. A bounce's floor is the first sub-step's, applied with its warm start all at once, as the bounce found it: met a row at a time, the passes would carry a struck body's push through what holds it only as far as they reach. A struck pair starts from its floor alone, bouncing or not: what the cache carried is the push it held the step before, a landing's or a resting load's, and laid on a contact coming in fast it throws the bodies out for the passes to take back, which one pass of each kind does not wholly.
    const float share = 1.0f / static_cast<float>(subSteps);
    for (const uint32_t m : moving) {
        const float carried = rows[m].struck ? 0.0f : share;
        for (int c = 0; c < manifolds[m].count; ++c) {
            ContactRow& row  = rows[m].contacts[c];
            Contact& contact = manifolds[m].contacts[c];
            contact.normalImpulse = contact.normalImpulse * carried + row.leastImpulse;
            row.tangentImpulse1 *= carried;
            row.tangentImpulse2 *= carried;
        }
    }
    for (JointConstraint& joint : joints) {
        if (!joint.active) continue;
        joint.impulse     *= share;
        joint.holdImpulse *= share;
        joint.holdLimit   *= share;
    }

    for (int step = 0; step < subSteps; ++step) {
        for (SolverBody& body : bodies) integrateVelocity(body, h);
        warmStart(bodies, manifolds, rows, moving);
        warmStartJoints(bodies, joints);
        solveJointPass(bodies, joints, sub.joint, true);
        solvePass(bodies, manifolds, rows, moving, scratch.faces, sub, true);
        for (SolverBody& body : bodies) integratePosition(body, h, most);
        // Every inertia, contact and joint aimed at the pose the move left, so a body turned under its push meets it where it is now.
        aimBodies(bodies);
        aimContacts(bodies, manifolds, rows, moving, scratch.faces);
        aimJoints(bodies, joints, sub.joint);
        // Relaxed after the move, so the velocity the recovery added is taken back out and leaves no speed.
        solveJointPass(bodies, joints, sub.joint, false);
        solvePass(bodies, manifolds, rows, moving, scratch.faces, sub, false);

        for (const uint32_t m : moving) {
            for (int c = 0; c < manifolds[m].count; ++c) {
                ContactRow& row    = rows[m].contacts[c];
                const float pushed = manifolds[m].contacts[c].normalImpulse;
                row.stepImpulse += glm::vec3(pushed, row.tangentImpulse1, row.tangentImpulse2);
            }
        }
        for (JointConstraint& joint : joints) {
            if (!joint.active) continue;
            joint.stepImpulse += joint.impulse;
            joint.stepHold    += joint.holdImpulse;
        }

        // The next sub-step starts from what the first held past its floors, and from the share of its friction that push rubbed with: the bounce, and what it rubbed, the later sub-steps start from none of.
        if (!sub.first) continue;
        sub.first = false;
        for (const uint32_t m : moving) {
            for (int c = 0; c < manifolds[m].count; ++c) {
                ContactRow& row  = rows[m].contacts[c];
                Contact& contact = manifolds[m].contacts[c];
                if (row.leastImpulse == 0.0f) continue;
                const float past = contact.normalImpulse - row.leastImpulse;
                const float kept = contact.normalImpulse > 0.0f ? past / contact.normalImpulse : 0.0f;
                contact.normalImpulse = past;
                row.tangentImpulse1 *= kept;
                row.tangentImpulse2 *= kept;
            }
        }
    }

    // What the step held, its sub-steps' summed.
    for (const uint32_t m : moving) {
        for (int c = 0; c < manifolds[m].count; ++c) {
            ContactRow& row = rows[m].contacts[c];
            manifolds[m].contacts[c].normalImpulse = row.stepImpulse.x;
            row.tangentImpulse1                    = row.stepImpulse.y;
            row.tangentImpulse2                    = row.stepImpulse.z;
        }
    }
    for (JointConstraint& joint : joints) {
        if (!joint.active) continue;
        joint.impulse     = joint.stepImpulse;
        joint.holdImpulse = joint.stepHold;
    }
    for (SolverBody& body : bodies) {
        body.position += body.travel;
        // The fast-body hold follows one turn about one axis to where the solve left the body: the sub-steps' turns composed, and as many whole turns past that as their spins summed, which a top's spin, turning as it goes, does not end at.
        if (body.invMass == 0.0f) continue;
        const glm::vec3 composed = rotationBetween(glm::quat(1.0f, 0.0f, 0.0f, 0.0f), body.turnSoFar);
        const float angle = glm::length(composed);
        if (angle == 0.0f) continue;
        const glm::vec3 axis = composed / angle;
        const float whole    = std::floor((glm::dot(body.turn, axis) - angle) / glm::two_pi<float>() + 0.5f);
        body.turn = axis * (angle + glm::two_pi<float>() * whole);
    }
}

void coast(SolverBody& body, int subSteps, float dt, float share) {
    const float h       = dt / static_cast<float>(subSteps);
    const float most    = MAX_TURN / dt;
    const float through = share * static_cast<float>(subSteps);
    const int whole = static_cast<int>(through);
    for (int step = 0; step < whole; ++step) {
        integrateVelocity(body, h);
        integratePosition(body, h, most);
    }
    const float rest = (through - static_cast<float>(whole)) * h;
    if (rest > 0.0f) {
        integrateVelocity(body, rest);
        integratePosition(body, rest, most);
    }
    body.position += body.travel;
}

} // namespace Vkm::Physics
