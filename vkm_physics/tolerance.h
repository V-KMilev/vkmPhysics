#pragma once

namespace Vkm::Physics {

// Not `glm::epsilon`, which asks whether a float can be divided by: these ask when two quantities count as one. Units are stated.

inline constexpr float COINCIDENT_SHARE = 1e-3f;  ///< Two points nearer than this share of the radius about them count as one, and the direction from one to the other is not to be trusted: a thousandth. A share, as a fixed length would make every touch of two small parts a coincidence. Never what makes a capsule a sphere: that is halfHeight 0 (Part).

inline constexpr float UNIT_SLACK = 1e-3f;  ///< How far the squared length of a rotation or a direction said to be of unit length may stray from 1: a caller's products of unit rotations stay far inside it, one scaled by mistake does not.

inline constexpr float CONTACT_TOLERANCE = 1e-4f;  ///< How near two quantities must be to count as the same, in meters: a tenth of a millimeter, below anything visible and above single precision's noise at level scale.

} // namespace Vkm::Physics
