#include "vkm_physics/detail/solver.h"

#include <algorithm>
#include <cmath>
#include <limits>

#include <glm/glm.hpp>
#include <glm/gtc/constants.hpp>
#include <glm/gtc/quaternion.hpp>

#include "vkm_log/assert.h"

#include "vkm_physics/body.h"
#include "vkm_physics/detail/body_frame.h"
#include "vkm_physics/detail/joint_solver.h"
#include "vkm_physics/detail/perpendicular.h"
#include "vkm_physics/detail/solver_math.h"
#include "vkm_physics/geometry/rotation.h"
#include "vkm_physics/tolerance.h"

namespace Vkm::Physics {

namespace {

constexpr double BLOCK_COMPLIANCE = std::numeric_limits<float>::epsilon();  ///< The share of a push that a manifold's block leaves unstopped: as small as a push kept in a float can show. It raises the diagonal, which leaves one answer where the block is singular. A push or a speed below zero by less than this share counts as zero

float combineRestitution(const SolverBody& a, const SolverBody& b) {
    return std::max(a.restitution, b.restitution);
}

float combineFriction(const SolverBody& a, const SolverBody& b) {
    // The geometric mean. Were the product infinite, a contact with no push would get infinity times zero as its friction.
    return std::sqrt(std::min(a.friction * b.friction, std::numeric_limits<float>::max()));
}

// Not two sleeping bodies, or one and a static floor: solving them would let their load leak away.
[[maybe_unused]] bool movable(const SolverBody& a, const SolverBody& b) {
    return a.invMass > 0.0f || b.invMass > 0.0f;
}

// The manifold's block at the pose its bodies have now, good for every pass at that pose.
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
    // The inverse inertias in the bodies' own axes, as in spinOf, but in double: a float's rounding would lose the block's answer.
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

// The speed along the normal at one of the block's points.
double speedAlong(
    const ContactBlock& block,
    int point,
    const glm::dvec3& movingA,
    const glm::dvec3& spinA,
    const glm::dvec3& movingB,
    const glm::dvec3& spinB
) {
    const double along = glm::dot(block.normal[point], movingB - movingA) + glm::dot(block.armB[point], spinB);
    return along - glm::dot(block.armA[point], spinA);
}

// The speed along the normal at each of the block's points, without what the pushes in @p pushed gave it.
void approachOf(
    ContactBlock& block,
    const glm::dvec3& movingA,
    const glm::dvec3& spinA,
    const glm::dvec3& movingB,
    const glm::dvec3& spinB,
    const float* pushed
) {
    block.scale = 0.0;
    for (int i = 0; i < block.count; ++i) {
        block.unpushed[i] = speedAlong(block, i, movingA, spinA, movingB, spinB);
        for (int j = 0; j < block.count; ++j) block.unpushed[i] -= block.response[i][j] * pushed[j];
        block.scale = std::max(block.scale, std::fabs(block.unpushed[i]));
    }
}

// The impulses that stop the points in @p set, all but BLOCK_COMPLIANCE's share, with none at the other points.
void solvedOn(const ContactBlock& block, int set, double* impulse) {
    int point[MAX_CONTACTS_PER_MANIFOLD];
    int size = 0;
    for (int i = 0; i < block.count; ++i) {
        impulse[i] = 0.0;
        if (set & (1 << i)) point[size++] = i;
    }
    // Gaussian elimination, with the right-hand side in the last column. The block with its raised diagonal is symmetric and positive definite, so every pivot is positive.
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

// How far the impulses found for a set are from a valid answer: one of them pulls, as a share of them all, or a point outside the set still approaches, as a share of the block's scale.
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

// The impulses, on top of each point's bound, that stop every point they push and leave no other point approaching. The sets are tried from all the points down; when rounding keeps every one from a valid answer, the closest is taken.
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

// What the passes of a sub-step read.
struct SubStep {
    SoftConstraint contact;
    SoftConstraint joint;
    float          inverse = 0.0f;
    bool           first   = true;
};

// How far apart a contact's two surfaces are now, meters, negative when they overlap.
float separationOf(const SolverBody& a, const SolverBody& b, const Contact& contact, const ContactRow& row) {
    const glm::vec3 movedA = a.travel + (row.rA - row.beganA);
    const glm::vec3 movedB = b.travel + (row.rB - row.beganB);
    return glm::dot(movedB - movedA, contact.normal) - contact.penetration;
}

// Push B with @p pushed along the contact's normal and @p rubbed1 and @p rubbed2 along its tangents, and A with the opposite.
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

// The two masses of friction at a contact, from the matrix k, whose entries say how far an impulse along each tangent moves the point along each. The one for sliding is from the mean of the two directions.
void frictionMass(float k11, float k12, float k22, ContactRow& row) {
    const float mean = 0.5f * (k11 + k22);
    // Above zero, because the solve moves at least one of the two bodies.
    row.slideMass = 1.0f / mean;
    // Where rounding leaves k without an inverse, both directions use the mass for sliding.
    const float det = k11 * k22 - k12 * k12;
    const glm::vec3 sliding(row.slideMass, 0.0f, row.slideMass);
    row.tangentMass = det > 0.0f ? glm::vec3(k22, -k12, k11) / det : sliding;
}

// Solve friction at each point of a manifold. The two impulses are limited as one vector to the friction cone: a limit for each axis would let a box slide faster corner first. What slides is the surfaces.
void rubManifold(
    SolverBody& a,
    SolverBody& b,
    const ContactManifold& manifold,
    ManifoldRows& rows,
    float friction
) {
    // With no push its limit is zero, so friction that it does not carry stays at zero.
    bool idle = true;
    for (int c = 0; c < manifold.count; ++c) {
        const ContactRow& row = rows.contacts[c];
        idle = idle && manifold.contacts[c].normalImpulse == 0.0f && row.tangentImpulse1 == 0.0f && row.tangentImpulse2 == 0.0f;
    }
    if (idle) return;
    for (int c = 0; c < manifold.count; ++c) {
        const Contact& contact = manifold.contacts[c];
        ContactRow& row = rows.contacts[c];

        const glm::vec3 slip = velocityAt(b, row.rB) - velocityAt(a, row.rA);
        const float slide1 = glm::dot(slip, row.tangent1) + row.drift1;
        const float slide2 = glm::dot(slip, row.tangent2) + row.drift2;
        float wanted1 = row.tangentImpulse1 - (row.tangentMass.x * slide1 + row.tangentMass.y * slide2);
        float wanted2 = row.tangentImpulse2 - (row.tangentMass.y * slide1 + row.tangentMass.z * slide2);

        // Past the cone the contact slides. Its friction is found again with the single mass, so that it acts straight against the slip, and is then cut to the cone.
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

// Cut the friction a manifold carries to the cone of the push it has now. The manifold is cut as a whole, because its block shares the push among its points differently in each pass: cut at each point, a box held on a slope by friction would creep down.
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

// What a contact asks of a pass. Surfaces that overlap are lifted apart by the contact's spring, in a biased pass only. Surfaces that are apart may close the gap within this sub-step and no more, in either pass, unless it carries a load.
struct Ask {
    float bias         = 0.0f;
    float massScale    = 1.0f;
    float impulseScale = 0.0f;
    bool  apart        = false;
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
    // A gap that carries a load is held still in the relax pass, or the body reports a fall that the next biased pass takes back. A point that touched as the step began is not: held, a capsule's end lifts off triangles.
    const bool carries = !useBias && contact.penetration < 0.0f && contact.normalImpulse > (sub.first ? row.leastImpulse : 0.0f);
    if (separation > 0.0f) return Ask{carries ? 0.0f : separation * sub.inverse, 1.0f, 0.0f, true};
    if (!useBias) return Ask{};
    // The spring goes on from the speed it was already lifting at, or it would lift slower the shorter the sub-steps are. A spring step keeps impulseScale's share of the speed it starts with, so that share of the lift is asked for on top.
    const SoftConstraint& soft = sub.contact;
    const float out = std::max(soft.biasRate * separation, -MAX_RECOVERY_SPEED) - soft.impulseScale / soft.massScale * row.lift;
    return Ask{out, soft.massScale, soft.impulseScale, false};
}

// After a relax pass, keep the separating speed it took back as the lift of the contact's spring. @p was is the speed along the normal before the pass. No more is kept than the spring itself could cause, its rate times the depth: the rest, given back in every sub-step, would throw a stack apart.
void keepLift(const SolverBody& a, const SolverBody& b, const Contact& contact, ContactRow& row, const Ask& ask, float was, const SubStep& sub) {
    if (ask.apart) {
        row.lift = 0.0f;
        return;
    }
    const float now   = glm::dot(velocityAt(b, row.rB) - velocityAt(a, row.rA), contact.normal);
    const float creep = std::min(-sub.contact.biasRate * separationOf(a, b, contact, row), MAX_RECOVERY_SPEED);
    row.lift = std::clamp(was - now, 0.0f, creep);
}

// Solve the push of a manifold with one point. The impulse collected so far never falls below zero, or in the first sub-step below the least push of a bounce.
void pushPoint(
    SolverBody& a,
    SolverBody& b,
    ContactManifold& manifold,
    ManifoldRows& rows,
    const SubStep& sub,
    bool useBias
) {
    Contact& contact = manifold.contacts[0];
    ContactRow& row = rows.contacts[0];
    const Ask ask = askOf(a, b, contact, row, sub, useBias);
    const float vn  = glm::dot(velocityAt(b, row.rB) - velocityAt(a, row.rA), contact.normal);
    const float old = contact.normalImpulse;
    const float jn  = -row.normalMass * ask.massScale * (vn + ask.bias) - ask.impulseScale * old;
    contact.normalImpulse = std::max(sub.first ? row.leastImpulse : 0.0f, old + jn);
    pushAt(a, b, contact.normal, row, contact.normalImpulse - old, 0.0f, 0.0f);
    if (!useBias) keepLift(a, b, contact, row, ask, vn, sub);
}

// Solve the pushes of all points of a manifold at once: one at a time, a pass would push a face unevenly and turn the body. In the first sub-step no push falls below the least push of a bounce.
void pushTogether(
    SolverBody& a,
    SolverBody& b,
    ContactManifold& manifold,
    ManifoldRows& rows,
    ContactBlock& block,
    const SubStep& sub,
    bool useBias
) {
    float floor[MAX_CONTACTS_PER_MANIFOLD]  = {};
    float pushed[MAX_CONTACTS_PER_MANIFOLD] = {};
    float vn[MAX_CONTACTS_PER_MANIFOLD]     = {};
    Ask asked[MAX_CONTACTS_PER_MANIFOLD];
    for (int c = 0; c < manifold.count; ++c) {
        const ContactRow& row = rows.contacts[c];
        floor[c]  = sub.first ? row.leastImpulse : 0.0f;
        pushed[c] = manifold.contacts[c].normalImpulse - floor[c];
        vn[c]     = glm::dot(velocityAt(b, row.rB) - velocityAt(a, row.rA), manifold.contacts[c].normal);
    }
    const glm::dvec3 spinA(a.angularVelocity);
    const glm::dvec3 spinB(b.angularVelocity);
    approachOf(block, glm::dvec3(a.linearVelocity), spinA, glm::dvec3(b.linearVelocity), spinB, pushed);
    block.scale = 0.0;
    for (int c = 0; c < manifold.count; ++c) {
        asked[c] = askOf(a, b, manifold.contacts[c], rows.contacts[c], sub, useBias);
        // Each point asks for the share of its speed that its pass takes: a spring its massScale, a gap all of it. Shared out after the solve, a gap would keep the push that the springs beside it give up.
        const double ask = block.unpushed[c] + static_cast<double>(asked[c].bias);
        block.unpushed[c] = static_cast<double>(asked[c].massScale) * ask;
        block.scale = std::max(block.scale, std::fabs(block.unpushed[c]));
    }
    // Where no point approaches, the answer is no push.
    bool idle = true;
    for (int c = 0; c < manifold.count; ++c) idle = idle && block.unpushed[c] >= 0.0;
    double nearest[MAX_CONTACTS_PER_MANIFOLD] = {};
    if (!idle) answerOf(block, nearest);
    for (int c = 0; c < manifold.count; ++c) {
        Contact& contact = manifold.contacts[c];
        const float old  = contact.normalImpulse;
        contact.normalImpulse = floor[c] + static_cast<float>(std::max(0.0, nearest[c]));
        pushAt(a, b, contact.normal, rows.contacts[c], contact.normalImpulse - old, 0.0f, 0.0f);
    }
    if (useBias) return;
    for (int c = 0; c < manifold.count; ++c) keepLift(a, b, manifold.contacts[c], rows.contacts[c], asked[c], vn[c], sub);
}

// In a biased pass friction comes first and the push last, so that the surfaces decide where the bodies end up. In a relax pass the push comes first and takes back the speed of the lift, and friction follows within what is left: lifting is no load that friction could hold by.
void solvePass(
    std::vector<SolverBody>& bodies,
    std::vector<ContactManifold>& manifolds,
    std::vector<ManifoldRows>& rows,
    std::vector<ContactBlock>& faces,
    const SubStep& sub,
    bool useBias
) {
    for (size_t k = 0; k < manifolds.size(); ++k) {
        ContactManifold& manifold = manifolds[k];
        ManifoldRows& own = rows[k];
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

// pushAt along the normal, in the velocities of a bounce.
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

// Stop all points of a manifold at once: one at a time they would not get there when the block is hard to solve, as on the end of a rod, or singular. Returns the largest change of a speed at one of them, m/s.
double compressTogether(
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
    // Where it has stopped nothing yet and no point approaches, it would change no speed.
    bool idle = true;
    for (int c = 0; c < manifold.count; ++c) idle = idle && past[c] == 0.0f && block.unpushed[c] >= 0.0;
    if (idle) return 0.0;
    double nearest[MAX_CONTACTS_PER_MANIFOLD];
    answerOf(block, nearest);
    double pushed[MAX_CONTACTS_PER_MANIFOLD] = {};
    for (int c = 0; c < manifold.count; ++c) {
        ContactRow& row = rows.contacts[c];
        const float old = row.leastImpulse;
        row.leastImpulse = row.bound + static_cast<float>(std::max(0.0, nearest[c]));
        const float more = row.leastImpulse - old;
        pushBounce(a, b, bodyA, bodyB, manifold.contacts[c].normal, row, more);
        pushed[c] = static_cast<double>(more);
    }
    double most = 0.0;
    for (int i = 0; i < block.count; ++i) {
        double changed = 0.0;
        for (int j = 0; j < block.count; ++j) changed += block.response[i][j] * pushed[j];
        most = std::max(most, std::fabs(changed));
    }
    return most;
}

// Stop the island's joints once, in float: they take the velocities of the bounce, and what they change is added back. Only their anchors: a hold pulls with a limited torque, which gives nothing in the instant of a bounce. Returns the largest change of a speed at an anchor, m/s.
double compressJoints(
    const std::vector<SolverBody>& bodies,
    std::vector<JointConstraint>& joints,
    SolveScratch& scratch
) {
    if (joints.empty()) return 0.0;
    std::vector<SolverBody>& approach = scratch.approach;
    for (size_t i = 0; i < bodies.size(); ++i) {
        if (bodies[i].invMass == 0.0f) continue;
        approach[i].linearVelocity  = glm::vec3(scratch.bounce[i].linear);
        approach[i].angularVelocity = glm::vec3(scratch.bounce[i].angular);
    }
    float most = 0.0f;
    for (JointConstraint& joint : joints) {
        most = std::max(most, slipOf(approach, joint));
        solveAnchors(approach, joint, SoftConstraint{}, false);
    }
    for (size_t i = 0; i < bodies.size(); ++i) {
        if (bodies[i].invMass == 0.0f) continue;
        const SolverBody& solved = approach[i];
        BounceVelocity& kept     = scratch.bounce[i];
        kept.linear  += glm::dvec3(solved.linearVelocity) - glm::dvec3(glm::vec3(kept.linear));
        kept.angular += glm::dvec3(solved.angularVelocity) - glm::dvec3(glm::vec3(kept.angular));
    }
    return static_cast<double>(most);
}

// Stop the approach at every contact of an island while its joints hold, pass after pass, until one changes no speed by more than @p still, m/s, or for at most @p passes.
void compressIsland(
    const std::vector<SolverBody>& bodies,
    const std::vector<ContactManifold>& manifolds,
    std::vector<ManifoldRows>& rows,
    std::vector<JointConstraint>& joints,
    SolveScratch& scratch,
    double still,
    int passes
) {
    std::vector<BounceVelocity>& bounce = scratch.bounce;
    for (int pass = 0; pass < passes; ++pass) {
        double most = compressJoints(bodies, joints, scratch);
        for (size_t k = 0; k < manifolds.size(); ++k) {
            const ContactManifold& manifold = manifolds[k];
            const uint32_t a = manifold.bodyA;
            const uint32_t b = manifold.bodyB;
            const double changed = compressTogether(
                bounce[a],
                bounce[b],
                bodies[a],
                bodies[b],
                manifold,
                rows[k],
                scratch.faces[k]
            );
            most = std::max(most, changed);
        }
        if (most <= still) return;
    }
}

// The pushes of an island's contacts and joints times the speeds at them. Along the change of velocity that the pushes made, this is the slope of the energy.
double slopeOf(
    const std::vector<ContactManifold>& manifolds,
    const std::vector<ManifoldRows>& rows,
    const std::vector<JointConstraint>& joints,
    const SolveScratch& scratch,
    const std::vector<BounceVelocity>& velocities
) {
    double slope = 0.0;
    for (size_t k = 0; k < manifolds.size(); ++k) {
        const ContactManifold& manifold = manifolds[k];
        const ContactBlock& block = scratch.faces[k];
        const BounceVelocity& a   = velocities[manifold.bodyA];
        const BounceVelocity& b   = velocities[manifold.bodyB];
        for (int c = 0; c < manifold.count; ++c) {
            const double pushed = static_cast<double>(rows[k].contacts[c].leastImpulse);
            slope += pushed * speedAlong(block, c, a.linear, a.angular, b.linear, b.angular);
        }
    }
    for (const JointConstraint& joint : joints) {
        const BounceVelocity& a = velocities[joint.bodyA];
        const BounceVelocity& b = velocities[joint.bodyB];
        const glm::dvec3 atA = a.linear + glm::cross(a.angular, glm::dvec3(joint.anchorA));
        const glm::dvec3 atB = b.linear + glm::cross(b.angular, glm::dvec3(joint.anchorB));
        slope += glm::dot(glm::dvec3(joint.impulse), atB - atA);
    }
    return slope;
}

// Give restitution's share on top of what stopped an island, in a way that makes no energy however far the passes got. The change of velocity is first cut to where the energy is least along it, which counts only where a contact was pushed past its stop. Grown from there by one restitution of at most 1, it gives back no more than the approach brought. Where the contacts of an island bounce by different shares, all start from the largest, and the passes let them down to their own.
void raiseIsland(
    const std::vector<SolverBody>& bodies,
    const std::vector<ContactManifold>& manifolds,
    std::vector<ManifoldRows>& rows,
    std::vector<JointConstraint>& joints,
    SolveScratch& scratch
) {
    const double came = -slopeOf(manifolds, rows, joints, scratch, scratch.came);
    const double past = std::max(0.0, slopeOf(manifolds, rows, joints, scratch, scratch.bounce));
    const double cut  = past > 0.0 ? came / (came + past) : 1.0;
    float most = 0.0f;
    for (const ManifoldRows& own : rows) most = std::max(most, own.restitution);

    const double grown = cut * (1.0 + static_cast<double>(most));
    for (size_t i = 0; i < bodies.size(); ++i) {
        if (bodies[i].invMass == 0.0f) continue;
        const BounceVelocity& from = scratch.came[i];
        BounceVelocity& to         = scratch.bounce[i];
        to.linear  = from.linear + (to.linear - from.linear) * grown;
        to.angular = from.angular + (to.angular - from.angular) * grown;
    }
    for (size_t k = 0; k < manifolds.size(); ++k) {
        ManifoldRows& own = rows[k];
        const double least = cut * (1.0 + static_cast<double>(own.restitution));
        for (int c = 0; c < manifolds[k].count; ++c) {
            ContactRow& row = own.contacts[c];
            const double stopped = static_cast<double>(row.leastImpulse);
            row.bound        = static_cast<float>(stopped * least);
            row.leastImpulse = static_cast<float>(stopped * grown);
        }
    }
    for (JointConstraint& joint : joints) joint.impulse *= static_cast<float>(grown);
}

// Work out the island's bounces by Poisson's law, over the whole island, and leave the least push of each contact in its row (leastImpulse): the impulses that stop the approach while the joints hold, then restitution's share on top, then what stops the approach this share causes elsewhere. What the joints held with meanwhile goes to SolveScratch::held, and they leave with the impulses they came with. It works on a copy of the velocities, before gravity's pull. @p h is the length of a sub-step, seconds, and @p passes the most that each half of it takes.
void compress(
    const std::vector<SolverBody>& bodies,
    const std::vector<ContactManifold>& manifolds,
    std::vector<ManifoldRows>& rows,
    std::vector<JointConstraint>& joints,
    SolveScratch& scratch,
    float h,
    int passes
) {
    // The joints start from zero, as the contacts do. What they carried waits in held and is put back afterward.
    const auto swapHeld = [&] {
        for (size_t j = 0; j < joints.size(); ++j) std::swap(joints[j].impulse, scratch.held[j]);
    };
    scratch.held.assign(joints.size(), glm::vec3(0.0f));
    swapHeld();

    // aimContacts built the blocks of manifolds with several points, at the pose the step began in.
    for (size_t k = 0; k < manifolds.size(); ++k) {
        const ContactManifold& manifold = manifolds[k];
        if (manifold.count != 1) continue;
        scratch.faces[k] = blockOf(bodies[manifold.bodyA], bodies[manifold.bodyB], manifold, rows[k]);
    }
    if (!joints.empty()) scratch.approach = bodies;
    // Damped as the first sub-step damps them, or a bounce would give back the speed that damping took.
    scratch.came.resize(bodies.size());
    for (size_t i = 0; i < bodies.size(); ++i) {
        const SolverBody& body = bodies[i];
        const bool damped = body.invMass > 0.0f;
        const float linear  = damped ? 1.0f / (1.0f + body.linearDamping * h) : 1.0f;
        const float angular = damped ? 1.0f / (1.0f + body.angularDamping * h) : 1.0f;
        scratch.came[i].linear  = glm::dvec3(body.linearVelocity * linear);
        scratch.came[i].angular = glm::dvec3(body.angularVelocity * angular);
    }
    scratch.bounce = scratch.came;

    // A speed that moves less than CONTACT_TOLERANCE in the longest step.
    const double still = static_cast<double>(CONTACT_TOLERANCE / MAX_DT);
    compressIsland(bodies, manifolds, rows, joints, scratch, still, passes);
    raiseIsland(bodies, manifolds, rows, joints, scratch);
    compressIsland(bodies, manifolds, rows, joints, scratch, still, passes);
    swapHeld();
}

// The part of a lever arm that turns with its body: the whole arm, or on a single capsule the point of the axis under the contact, which then stays opposite its normal as the capsule rolls or tips. On a single ball it is nothing.
glm::vec3 spineOf(const SolverBody& body, const glm::vec3& arm) {
    if (body.freeAxis == glm::vec3(0.0f)) return arm;
    const float along = std::clamp(glm::dot(arm, body.freeAxis), -body.spine, body.spine);
    return body.freeAxis * along;
}

// Set up the rows of each manifold at the pose the step began in. True when any of them bounces.
bool prepareRows(
    const std::vector<SolverBody>& bodies,
    const std::vector<ContactManifold>& manifolds,
    const std::vector<HeldManifold>& held,
    std::vector<ManifoldRows>& rows
) {
    rows.resize(manifolds.size());
    bool bounces = false;
    for (size_t k = 0; k < manifolds.size(); ++k) {
        const ContactManifold& manifold = manifolds[k];
        const SolverBody& a = bodies[manifold.bodyA];
        const SolverBody& b = bodies[manifold.bodyB];
        VKM_ASSERT(movable(a, b), "manifold %zu joins two bodies that the solve does not move", k);
        float fastest = 0.0f;
        for (int c = 0; c < manifold.count; ++c) {
            const Contact& contact = manifold.contacts[c];
            const HeldContact& from = held[k].contacts[c];
            ContactRow& row = rows[k].contacts[c];
            row.leastImpulse = 0.0f;
            row.bound        = 0.0f;
            row.stepImpulse  = glm::vec3(0.0f);
            row.lift         = from.lift;

            // Friction is held as a vector and solved alike in every direction across the normal, so any two such directions serve.
            row.tangent1 = perpendicularTo(contact.normal);
            row.tangent2 = glm::cross(contact.normal, row.tangent1);

            row.tangentImpulse1 = glm::dot(from.friction, row.tangent1);
            row.tangentImpulse2 = glm::dot(from.friction, row.tangent2);
            row.drift1          = glm::dot(b.surface - a.surface, row.tangent1);
            row.drift2          = glm::dot(b.surface - a.surface, row.tangent2);

            // The contact point lies halfway between the surfaces, and each body's arm reaches its own.
            const glm::vec3 half = contact.normal * (contact.penetration * 0.5f);
            row.rA           = contact.point + half - a.position;
            row.rB           = contact.point - half - b.position;
            row.beganA       = row.rA;
            row.beganB       = row.rB;
            row.spineA       = spineOf(a, row.rA);
            row.spineB       = spineOf(b, row.rB);

            // Before this step's pull, or a body at rest would seem to hit its floor with the speed one step of gravity gives.
            const glm::vec3 relVel = velocityAt(b, row.rB) - velocityAt(a, row.rA);
            fastest = std::max(fastest, -glm::dot(relVel, contact.normal));
        }

        // All points of a manifold bounce alike, or one that bounces would throw one that does not back faster than it came in.
        rows[k].struck      = fastest > RESTITUTION_THRESHOLD;
        rows[k].restitution = rows[k].struck ? combineRestitution(a, b) : 0.0f;
        if (rows[k].restitution > 0.0f) bounces = true;
    }
    return bounces;
}

// Work out each contact's arms and masses as its bodies have turned.
void aimContacts(
    const std::vector<SolverBody>& bodies,
    const std::vector<ContactManifold>& manifolds,
    std::vector<ManifoldRows>& rows,
    std::vector<ContactBlock>& faces
) {
    faces.resize(manifolds.size());
    for (size_t k = 0; k < manifolds.size(); ++k) {
        const ContactManifold& manifold = manifolds[k];
        const SolverBody& a = bodies[manifold.bodyA];
        const SolverBody& b = bodies[manifold.bodyB];
        // A body that nothing turns takes no turn from a push.
        const bool turnsA = turnable(a);
        const bool turnsB = turnable(b);
        for (int c = 0; c < manifold.count; ++c) {
            ContactRow& row = rows[k].contacts[c];
            row.rA = a.turnedBy * row.spineA + (row.beganA - row.spineA);
            row.rB = b.turnedBy * row.spineB + (row.beganB - row.spineB);
            // The turning effect of a unit push in each direction, in each body's own axes.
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
            // Above zero, as in frictionMass.
            row.normalMass = 1.0f / (straight + turns(0, 0));
            frictionMass(straight + turns(1, 1), turns(1, 2), straight + turns(2, 2), row);
        }
        if (manifold.count > 1) faces[k] = blockOf(a, b, manifold, rows[k]);
    }
}

// The warm start: apply the impulses each contact already has, the last sub-step's or a share of the last step's.
void warmStart(
    std::vector<SolverBody>& bodies,
    const std::vector<ContactManifold>& manifolds,
    const std::vector<ManifoldRows>& rows
) {
    for (size_t k = 0; k < manifolds.size(); ++k) {
        const ContactManifold& manifold = manifolds[k];
        SolverBody& a = bodies[manifold.bodyA];
        SolverBody& b = bodies[manifold.bodyB];
        for (int c = 0; c < manifold.count; ++c) {
            const Contact& contact = manifold.contacts[c];
            const ContactRow& row  = rows[k].contacts[c];
            const float pushed     = contact.normalImpulse;
            pushAt(a, b, contact.normal, row, pushed, row.tangentImpulse1, row.tangentImpulse2);
        }
    }
}

// Add a sub-step's gravity and damping to a body's velocities.
void integrateVelocity(SolverBody& body, float h) {
    // With gravity added, a body moved by another program would press on what holds it with a speed the solver cannot take back.
    if (body.invMass == 0.0f) return;
    body.linearVelocity += body.pull * h;
    body.linearVelocity *= 1.0f / (1.0f + body.linearDamping * h);
    body.angularVelocity *= 1.0f / (1.0f + body.angularDamping * h);
}

// Apply what held the anchors of the joints through a bounce. The least pushes of its contacts were found with them held: without this the passes of the step would have to find it again, and would leave the bodies with more energy than came in. It stays out of the joints' own impulses, of which the spring lets go of a share.
void holdBounce(std::vector<SolverBody>& bodies, const std::vector<JointConstraint>& joints, const SolveScratch& scratch) {
    for (size_t j = 0; j < joints.size(); ++j) {
        const JointConstraint& joint = joints[j];
        applyImpulse(bodies[joint.bodyA], scratch.held[j], joint.anchorA, -1.0f);
        applyImpulse(bodies[joint.bodyB], scratch.held[j], joint.anchorB, +1.0f);
    }
}

// Limit the spin that moves a Dynamic body's surface to @p most, rad/s. Spin about the center of a single ball, or about the axis of a single capsule, stays as it is. The cut takes energy only out of the body, because a capsule has the same inertia about every axis across its own; a body on joints drifts off them by it.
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

// Whether a body keeps the axis it spins about: any but a single capsule, and one that its caller moves.
bool turnsAboutItsSpin(const SolverBody& body) {
    return body.spine == 0.0f || body.invInertiaLocal.y == 0.0f;
}

// Move a body by one sub-step. @p most limits its spin, rad/s.
void moveAlong(SolverBody& body, float h, float most) {
    if (body.invMass != 0.0f) holdTurn(body, most);
    body.travel += body.linearVelocity * h;
    body.turn   += body.angularVelocity * h;
}

// Move the pose of a body by one sub-step, one its caller moves too, so that contacts see it come nearer. The whole turn of its spin is taken and not a first-order update, which falls far short of a large one.
void integratePosition(SolverBody& body, float h, float most) {
    const glm::vec3 still(0.0f);
    if (body.invMass == 0.0f && body.linearVelocity == still && body.angularVelocity == still) return;
    moveAlong(body, h, most);
    const float inverseAcross = body.invInertiaLocal.x;
    const float inverseAlong  = body.invInertiaLocal.y;
    if (turnsAboutItsSpin(body)) {
        body.turnSoFar = turned(body.turnSoFar, body.angularVelocity, h);
        body.turnedBy  = glm::mat3_cast(body.turnSoFar);
    } else {
        // A single capsule turns as a spinning top that nothing pushes: its axis circles around its angular momentum (precession), and it spins about its own axis with what is left (twist). Turned about its whole spin at once, the axis of a thin capsule would circle instead of tipping over.
        const glm::vec3 axis = body.turnedBy * body.freeAxis;
        const float spun     = glm::dot(body.angularVelocity, axis);
        // The inertia about the axis over the inertia across it: almost zero for a thin rod, one for a ball.
        const float ratio = inverseAcross / inverseAlong;
        const float twist = spun * (1.0f - ratio);
        const glm::vec3 precession = body.angularVelocity - axis * twist;
        body.turnSoFar = turned(turned(body.turnSoFar, axis * twist, h), precession, h);
        body.turnedBy  = glm::mat3_cast(body.turnSoFar);
        // The same angular momentum: the precession, plus the twist about the axis where it points now.
        body.angularVelocity = precession + body.turnedBy * body.freeAxis * twist;
    }
    body.rotation = glm::normalize(body.turnSoFar * body.began);
}

// Work out each body's axes at the rotation it has now.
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
    std::vector<HeldManifold>& held,
    std::vector<JointConstraint>& joints,
    SolveScratch& scratch,
    int subSteps,
    int bouncePasses,
    float dt
) {
    std::vector<ManifoldRows>& rows = scratch.rows;
    const bool bounces = prepareRows(bodies, manifolds, held, rows);

    const float h    = dt / static_cast<float>(subSteps);
    const float most = MAX_TURN / dt;
    SubStep sub;
    sub.contact = softness(CONTACT_HERTZ, CONTACT_DAMPING, h);
    sub.inverse = 1.0f / h;

    // At the pose the step began in. A bounce pushes with them too.
    aimContacts(bodies, manifolds, rows, scratch.faces);

    // The joints are prepared before the bounce, because they hold while its contacts stop.
    sub.joint = prepareJoints(bodies, joints, dt, h);
    if (bounces) compress(bodies, manifolds, rows, joints, scratch, h, bouncePasses);

    // The impulses carried in are a whole step's, so each sub-step starts from its share. The least push of a bounce is applied whole with the first warm start: left to the passes, it would reach only part of the way through the bodies behind. A struck manifold drops what it carried, the push of a landing or of a resting load, which would throw the bodies apart.
    const float share = 1.0f / static_cast<float>(subSteps);
    for (size_t k = 0; k < manifolds.size(); ++k) {
        ContactManifold& manifold = manifolds[k];
        const float carried = rows[k].struck ? 0.0f : share;
        for (int c = 0; c < manifold.count; ++c) {
            ContactRow& row  = rows[k].contacts[c];
            Contact& contact = manifold.contacts[c];
            contact.normalImpulse = contact.normalImpulse * carried + row.leastImpulse;
            row.tangentImpulse1 *= carried;
            row.tangentImpulse2 *= carried;
            if (rows[k].struck) row.lift = 0.0f;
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
        warmStart(bodies, manifolds, rows);
        warmStartJoints(bodies, joints);
        if (bounces && sub.first) holdBounce(bodies, joints, scratch);
        solveJointPass(bodies, joints, sub.joint, true);
        solvePass(bodies, manifolds, rows, scratch.faces, sub, true);
        for (SolverBody& body : bodies) integratePosition(body, h, most);
        // Bodies, contacts and joints are all worked out again at the pose the move left.
        aimBodies(bodies);
        aimContacts(bodies, manifolds, rows, scratch.faces);
        aimJoints(bodies, joints, sub.joint);
        // The relax pass must come after the move, so that the speed that lifting the bodies apart added does not stay in their velocities.
        solveJointPass(bodies, joints, sub.joint, false);
        solvePass(bodies, manifolds, rows, scratch.faces, sub, false);

        for (size_t k = 0; k < manifolds.size(); ++k) {
            const ContactManifold& manifold = manifolds[k];
            for (int c = 0; c < manifold.count; ++c) {
                ContactRow& row    = rows[k].contacts[c];
                const float pushed = manifold.contacts[c].normalImpulse;
                row.stepImpulse += glm::vec3(pushed, row.tangentImpulse1, row.tangentImpulse2);
            }
        }
        for (JointConstraint& joint : joints) {
            if (!joint.active) continue;
            joint.stepImpulse += joint.impulse;
            joint.stepHold    += joint.holdImpulse;
        }

        // The bounce belongs to the first sub-step alone. The next one starts from what each contact held beyond its least push, and from the same share of its friction.
        if (!sub.first) continue;
        sub.first = false;
        for (size_t k = 0; k < manifolds.size(); ++k) {
            ContactManifold& manifold = manifolds[k];
            for (int c = 0; c < manifold.count; ++c) {
                ContactRow& row  = rows[k].contacts[c];
                Contact& contact = manifold.contacts[c];
                if (row.leastImpulse == 0.0f) continue;
                const float past = contact.normalImpulse - row.leastImpulse;
                const float kept = contact.normalImpulse > 0.0f ? past / contact.normalImpulse : 0.0f;
                contact.normalImpulse = past;
                row.tangentImpulse1 *= kept;
                row.tangentImpulse2 *= kept;
            }
        }
    }

    // Each contact reports the push of the whole step and hands the next step what it starts from.
    for (size_t k = 0; k < manifolds.size(); ++k) {
        ContactManifold& manifold = manifolds[k];
        for (int c = 0; c < manifold.count; ++c) {
            const ContactRow& row = rows[k].contacts[c];
            HeldContact& kept     = held[k].contacts[c];
            manifold.contacts[c].normalImpulse = row.stepImpulse.x;

            kept.friction      = row.stepImpulse.y * row.tangent1 + row.stepImpulse.z * row.tangent2;
            kept.normalImpulse = row.stepImpulse.x - row.leastImpulse;
            kept.lift          = row.lift;
        }
    }
    for (JointConstraint& joint : joints) {
        if (!joint.active) continue;
        joint.impulse     = joint.stepImpulse;
        joint.holdImpulse = joint.stepHold;
    }
    for (SolverBody& body : bodies) {
        body.position += body.travel;
        // The single turn about one axis to where the solve left the body, for the fast-body hold: the turns of all sub-steps put together, plus as many whole turns as their spins add up to. The spin of a top turns on the way, so its sum alone does not end where the body does.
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
    const int whole  = static_cast<int>(through);
    const float rest = (through - static_cast<float>(whole)) * h;
    // For less than a whole step, a body that keeps the axis it spins about is turned once, by the sum of its sub-steps' turns.
    if (whole < subSteps && turnsAboutItsSpin(body)) {
        for (int step = 0; step < whole; ++step) {
            integrateVelocity(body, h);
            moveAlong(body, h, most);
        }
        if (rest > 0.0f) {
            integrateVelocity(body, rest);
            moveAlong(body, rest, most);
        }
        body.turnSoFar = turned(body.turnSoFar, body.turn, 1.0f);
        body.rotation  = glm::normalize(body.turnSoFar * body.began);
        body.position += body.travel;
        return;
    }
    for (int step = 0; step < whole; ++step) {
        integrateVelocity(body, h);
        integratePosition(body, h, most);
    }
    if (rest > 0.0f) {
        integrateVelocity(body, rest);
        integratePosition(body, rest, most);
    }
    body.position += body.travel;
}

} // namespace Vkm::Physics
