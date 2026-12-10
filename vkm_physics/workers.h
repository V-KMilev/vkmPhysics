#pragma once

#include <cstddef>

namespace Vkm::Physics {

/// One loop body a step hands its caller's threads: run(state, index) for each index.
struct Job {
    void (*run)(const void* state, size_t index) = nullptr;
    const void* state = nullptr;
};

/// The caller's threads, as a step asks for them.
class Workers {
    public:
        Workers() = default;
        virtual ~Workers() = default;

        Workers(const Workers& other) = delete;
        Workers& operator=(const Workers& other) = delete;

        Workers(Workers && other) = delete;
        Workers& operator=(Workers && other) = delete;

    public:
        /**
         * @brief Run @p job for every index in [0, @p count), on any threads in any order, and return when all have run.
         *
         * Each index writes only its own state, so who runs which decides nothing.
         *
         * @param count How many indices.
         * @param job   What to run for each.
         */
        virtual void forEach(size_t count, const Job& job) = 0;
};

} // namespace Vkm::Physics
