#pragma once

#include <cstddef>

namespace Vkm::Physics {

/// A loop: run(state, index) is called once for each index.
struct Job {
    void (*run)(const void* state, size_t index) = nullptr;
    const void* state = nullptr;
};

/**
 * @brief What a step runs its parallel work on.
 *
 * As it is, that is the calling thread. Override forEach to use threads of your own.
 */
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
         * @brief Run @p job for every index from 0 to @p count - 1, in any order, and return when all have finished.
         *
         * The result is the same in any order and on any number of threads. Of the islands the costliest come first, so a thread that takes the next index as it finishes one ends with a small one; the chunks of pairs come in no such order.
         *
         * @param count How many indices there are.
         * @param job   Each index writes only its own data.
         */
        virtual void forEach(size_t count, const Job& job) {
            for (size_t i = 0; i < count; ++i) job.run(job.state, i);
        }
};

} // namespace Vkm::Physics
