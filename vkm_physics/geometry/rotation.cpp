#include "vkm_physics/geometry/rotation.h"

#include <cmath>

#include <glm/gtc/constants.hpp>

namespace Vkm::Physics {

namespace {

constexpr float TAN_EIGHTH_PI = 0.4142135623730950f;  ///< Past it, the reduction about a quarter turn

// A quarter turn in three parts, Cody and Waite's: the first two hold few enough bits that a whole number of quarter turns up to 2^10 times them is exact.
constexpr float QUARTER_TURN_HIGH = 1.5703125f;
constexpr float QUARTER_TURN_MID  = 4.837512969970703125e-4f;
constexpr float QUARTER_TURN_LOW  = 7.54978995489188216e-8f;

float atanOfUnit(float t) {
    // For t in [0, 1], within three parts in ten million: Moshier's single-precision polynomial.
    float base = 0.0f;
    if (t > TAN_EIGHTH_PI) {
        base = glm::quarter_pi<float>();
        t    = (t - 1.0f) / (t + 1.0f);
    }
    const float t2   = t * t;
    const float poly = ((8.05374449538e-2f * t2 - 1.38776856032e-1f) * t2 + 1.99777106478e-1f) * t2
        - 3.33329491539e-1f;
    return base + (poly * t2 * t + t);
}

float angleOf(float sine, float cosine) {
    // Sine and cosine both at least zero, and not both zero.
    if (sine <= cosine) return atanOfUnit(sine / cosine);
    return glm::half_pi<float>() - atanOfUnit(cosine / sine);
}

// Sine and cosine of an angle at least zero, within a part in ten million up to about 1600 radians: reduced to within an eighth of a turn, then Moshier's single-precision polynomials.
void sineCosine(float angle, float& sine, float& cosine) {
    const float quarters = std::floor(angle * glm::two_over_pi<float>() + 0.5f);
    const float high     = angle - quarters * QUARTER_TURN_HIGH;
    const float r        = (high - quarters * QUARTER_TURN_MID) - quarters * QUARTER_TURN_LOW;

    const float z = r * r;
    const float s = ((-1.9515295891e-4f * z + 8.3321608736e-3f) * z - 1.6666654611e-1f) * z * r + r;
    const float c = ((2.443315711809948e-5f * z - 1.388731625493765e-3f) * z + 4.166664568298827e-2f) * z * z
        - 0.5f * z + 1.0f;
    switch (static_cast<int>(quarters) & 3) {
        case 0:  sine = s;  cosine = c;  break;
        case 1:  sine = c;  cosine = -s; break;
        case 2:  sine = -s; cosine = -c; break;
        default: sine = -c; cosine = s;  break;
    }
}

} // namespace

glm::vec3 rotationBetween(const glm::quat& from, const glm::quat& to) {
    glm::quat delta = to * glm::conjugate(from);
    if (delta.w < 0.0f) delta = -delta;
    const glm::vec3 axis(delta.x, delta.y, delta.z);
    const float sine = glm::length(axis);
    if (sine <= glm::epsilon<float>()) return axis * 2.0f;
    return axis * (2.0f * angleOf(sine, delta.w) / sine);
}

glm::quat turned(const glm::quat& rotation, const glm::vec3& spin, float seconds) {
    const float rate = glm::length(spin);
    if (rate == 0.0f || seconds == 0.0f) return rotation;
    // Half the angle, as a quaternion turns by twice its own; its sign carried by the axis, so the reduction sees no negative.
    float sine   = 0.0f;
    float cosine = 1.0f;
    sineCosine(0.5f * rate * std::abs(seconds), sine, cosine);
    const glm::vec3 axis = spin * ((seconds < 0.0f ? -sine : sine) / rate);
    return glm::normalize(glm::quat(cosine, axis.x, axis.y, axis.z) * rotation);
}

} // namespace Vkm::Physics
