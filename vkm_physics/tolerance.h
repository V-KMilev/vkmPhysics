#pragma once

#include <limits>

#include "vkm_physics/part.h"

namespace Vkm::Physics {

// When two quantities count as the same.

inline constexpr float COINCIDENT_SHARE = 0x1.6a09e6p-12f;  ///< Two points count as one when they are nearer than this share of the radius around them: the square root of a float's epsilon. Nearer, the rounding of the direction between them moves a point at the radius further than they are apart

inline constexpr float UNIT_SLACK = 1e-3f;  ///< How far the squared length of a unit rotation or direction may be from 1

inline constexpr float CONTACT_TOLERANCE = MAX_EXTENT * std::numeric_limits<float>::epsilon();  ///< Two lengths or positions nearer than this count as the same, meters: a float's epsilon at the world's edge, more than the distance between two floats there

// How far two bodies in touch overlap.

inline constexpr float MAX_SINK = (1.0f - CORE_SIZE) * MIN_SIZE;  ///< How deep a body that rests under its own weight sinks into another at most, meters: the outer quarter of the least part, which its core leaves out. A load, a wedge or a single corner it stands on sinks it deeper, and far from the origin what rounding leaves is added (docs/how-it-works.md, "The domain")

} // namespace Vkm::Physics
