#pragma once

#include <glm/glm.hpp>

#include "vkm_physics/collision/contact.h"
#include "vkm_physics/detail/shapes.h"

namespace Vkm::Physics {

struct SupportShape;

/**
 * @brief Generate contact points between two oriented boxes in world space.
 *
 * Normals point from box A toward box B.
 *
 * @param a First box, world space.
 * @param b Second box, world space.
 * @param out Room for MAX_CONTACTS_PER_MANIFOLD entries.
 * @return Contacts written; 0 means no overlap.
 */
int contactBoxes(const BoxShape& a, const BoxShape& b, Contact* out);

/**
 * @brief Generate contact points between a capsule and an oriented box.
 *
 * Against a face, a point at each end of where the segment runs over it and at each of the face's corners that reaches into the capsule, and the closest point too where it lies deeper than them all, at most four kept, so a lying capsule does not roll forever on one point, one falling over rock from end to end, nor a box lying on a log far longer than itself, or far wider, rock on whichever end a step found; running along an edge (ALONG_SINE_SQ) and beside it, its nearest point outside the box across both of the edge's other axes, a point at each end of where it runs beside the edge, when both are within reach, and the closest point too where it lies between them, as two capsules lying along each other; elsewhere one point at the closest feature. Every point lies midway between the two surfaces. Normals point from capsule to box; a caller whose capsule is body B negates them, as the test is not symmetric.
 *
 * @param a Capsule, world space.
 * @param b Oriented box, world space.
 * @param out Room for MAX_CONTACTS_PER_MANIFOLD entries.
 * @return Contacts written; 0 means no overlap.
 */
int contactCapsuleBox(const CapsuleShape& a, const BoxShape& b, Contact* out);

/**
 * @brief Generate the contacts between two capsules in world space.
 *
 * One point, midway between the surface points at the segments' closest approach; running along each other (ALONG_SINE_SQ), a point at each end of where their lengths overlap, when both are within reach, as one would be a pivot they rock on, and that first point too where it lies between them, as crossing it is the deepest.
 *
 * @param a First capsule, world space.
 * @param b Second capsule, world space.
 * @param out Room for MAX_CONTACTS_PER_MANIFOLD entries.
 * @return Contacts written; 0 means no overlap.
 */
int contactCapsuleCapsule(const CapsuleShape& a, const CapsuleShape& b, Contact* out);

/**
 * @brief Generate the contacts between one triangle and any convex shape.
 *
 * GJK decides overlap; the manifold is the shape's feature facing the triangle (a box's face, a capsule's two ends, else its deepest point) clipped to the triangle's edges and kept below its plane, or the deepest point below the plane when the feature misses the interior.
 *
 * A shape reaching in past some edge less than below the face meets the triangle from the side and gets nothing: a neighboring face (a ledge's riser) holds it. One whose center stands over the face in front of it, or whose fast-body core touches the face from in front, came through the face, and is pushed out of it however it reaches.
 *
 * The winding decides the front, and depth is along the face normal: a zero-thickness hull is symmetric, so a body sunk through a floor would otherwise be pushed on down. Normals point from triangle to shape; a caller whose mesh is body B negates them.
 *
 * @param triangle Three corners, world space, wound counter-clockwise about the front.
 * @param shape The convex shape, world space.
 * @param out Room for MAX_CONTACTS_PER_MANIFOLD entries.
 * @return Contacts written; 0 means no overlap, or a triangle with no face to speak of.
 */
int contactTriangle(const glm::vec3* triangle, const SupportShape& shape, Contact* out);

} // namespace Vkm::Physics
