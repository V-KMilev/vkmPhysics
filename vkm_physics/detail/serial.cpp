#include "vkm_physics/detail/serial.h"

#include <atomic>

namespace Vkm::Physics {

uint64_t nextSerial() {
    static std::atomic<uint64_t> s_count{0};
    return ++s_count;
}

} // namespace Vkm::Physics
