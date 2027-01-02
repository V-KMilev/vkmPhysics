#pragma once

#include <cstddef>
#include <vector>

#include <glm/glm.hpp>

#include "vkm_physics/collision/contact.h"
#include "vkm_physics/detail/shapes.h"

namespace Vkm::Physics {

struct SupportShape;

/**
 * @brief Find the contact points between two boxes in world space, their normals from @p a to @p b.
 *
 * @param a      First box.
 * @param b      Second box.
 * @param out    Room for MAX_CONTACTS_PER_MANIFOLD contacts.
 * @param margin How far apart two points may lie and still be found, meters. Such a point has a penetration below zero.
 * @return How many contacts were written; 0 when the two lie further apart than @p margin.
 */
int contactBoxes(const BoxShape& a, const BoxShape& b, Contact* out, float margin = 0.0f);

/**
 * @brief Find the contact points between a capsule and a box in world space, their normals from the capsule to the box (docs/how-it-works.md, "Two shapes").
 *
 * @param a      Capsule.
 * @param b      Oriented box.
 * @param out    Room for MAX_CONTACTS_PER_MANIFOLD contacts.
 * @param margin How far apart two points may lie and still be found, meters. Such a point has a penetration below zero.
 * @return How many contacts were written; 0 when the two lie further apart than @p margin.
 */
int contactCapsuleBox(const CapsuleShape& a, const BoxShape& b, Contact* out, float margin = 0.0f);

/// Whether a contact of capsule @p a with box @p b that has the normal @p normal is a face's, and not one of an edge or a corner that the capsule meets sideways.
bool isHeldByFace(const CapsuleShape& a, const BoxShape& b, const glm::vec3& normal);

/**
 * @brief Find the contact points between two capsules in world space, their normals from @p a to @p b (docs/how-it-works.md, "Two shapes").
 *
 * @param a      First capsule.
 * @param b      Second capsule.
 * @param out    Room for MAX_CONTACTS_PER_MANIFOLD contacts.
 * @param margin How far apart two points may lie and still be found, meters. Such a point has a penetration below zero.
 * @return How many contacts were written; 0 when the two lie further apart than @p margin.
 */
int contactCapsuleCapsule(const CapsuleShape& a, const CapsuleShape& b, Contact* out, float margin = 0.0f);

/// A triangle that a part touches.
struct MetTriangle {
    glm::vec3 corners[3];  ///< In world space, counter-clockwise seen from the front
    glm::vec3 sides[3];    ///< For each edge, the direction out of the triangle in its plane
    glm::vec3 normal;      ///< Points out of its front
};

/// Working memory of contactTriangles.
struct TriangleScratch {
    std::vector<MetTriangle> met;       ///< The triangles the shape touches that no manifold holds yet
    std::vector<MetTriangle> pastEdge;  ///< Those that the shape met from the side, or whose plane the side of the shape facing them reaches only past their edges
    std::vector<glm::vec3>   points;    ///< Points of the shape's side that lie over the triangles of a plane
    std::vector<glm::vec3>   outline;   ///< Corners of the outline of those points, the ones below the plane first
    std::vector<float>       depths;    ///< How deep each of those lies below the plane, meters
};

/// How a shape meets a triangle.
enum class Meeting {
    Apart,     ///< They do not touch, or the shape lies behind the triangle
    Face,      ///< The shape came through the face, which pushes it unless it is the far side of a thin wall (contactTriangles)
    PastEdge,  ///< The shape met the triangle from the side: the face does not push it, and only an edge or a corner can
};

/**
 * @brief How a convex shape meets a triangle (docs/how-it-works.md, "Ground made of triangles").
 *
 * A triangle pushes only out of its front. Its face does not push a shape that reached in past its edge by less than it lies below the face, unless the shape came through the face: its center stands over the face in front of it, or its core touches the face from in front.
 *
 * @param shape            World space.
 * @param[in,out] triangle Its corners are read. Its sides and its normal are written unless the two are apart.
 * @param margin           How far apart the two may lie and still meet, meters.
 * @return Apart for a triangle whose corners lie almost on a line.
 */
Meeting meetTriangle(const SupportShape& shape, MetTriangle& triangle, float margin = 0.0f);

/**
 * @brief Whether a convex shape touches a triangle, from either side, as a trigger asks it.
 *
 * Which triangles push a shape is another question (contactTriangles).
 *
 * @param corners  Three, in world space.
 * @param shape    World space.
 * @param[out] out The triangle's point nearest to the middle of the shape, and the way from there to it. Written only on true.
 */
bool senseTriangle(const glm::vec3* corners, const SupportShape& shape, Contact& out);

/**
 * @brief Find the contacts between a convex shape and the triangles of a mesh near it (docs/how-it-works.md, "Ground made of triangles").
 *
 * The triangles that lie in one plane give one manifold. Of the two sides of a wall that the shape reaches through, only the one that its center is in front of or nearer to pushes it. A triangle that the shape touches only past its edge gives one of its own, where the two overlap least, if that way leads out of the mesh. A point of the shape gets a contact from one plane only, unless it lies deeper below the next by more than DEEPEST_SINK. Normals point from the triangles to the shape.
 *
 * @param corners   Three for each triangle, in world space, counter-clockwise seen from the front. Triangles share a corner where they hold it to the bit; an edge whose corners differ in a bit is a free edge.
 * @param count     How many triangles.
 * @param shape     World space.
 * @param scratch   What it held before does not matter.
 * @param[in,out] manifolds Those with a contact are added at the end.
 * @param margin    How far apart a point of the shape may lie from the triangles and still be found, meters. Such a point has a penetration below zero.
 * @return How many of those added hold the shape on a face. They come first, and the others hold it on an edge or a corner.
 */
size_t contactTriangles(
    const glm::vec3* corners,
    size_t count,
    const SupportShape& shape,
    TriangleScratch& scratch,
    std::vector<ContactManifold>& manifolds,
    float margin = 0.0f
);

} // namespace Vkm::Physics
