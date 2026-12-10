#pragma once

#include <cstdint>

namespace Vkm::Physics {

/// A number no TriangleMesh or HeightGrid built before has had, from one count for both, safe on any thread; never 0, which marks one with nothing in it.
uint64_t nextSerial();

} // namespace Vkm::Physics
