#pragma once

#include <cstdint>

namespace Vkm::Physics {

/**
 * @brief The next number for a mesh or a grid, which share one count: higher than every one before and never 0.
 *
 * Any thread may call it.
 */
uint64_t nextSerial();

} // namespace Vkm::Physics
