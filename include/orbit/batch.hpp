#pragma once
#include <orbit/engine.hpp>
#include <atomic>

namespace orbit {

// Per-batch compute budget. Counts include the calling thread. Zero workers
// means automatic, zero cpu_budget means the available logical CPU count.
struct BatchOptions {
    std::size_t workers{};
    std::size_t cpu_budget{};
    unsigned threads_per_world=1;
};

class WorldBatch {
public:
    // A slot belongs to exactly one thread until run() returns. Distinct
    // jobs may finish in any order. Store outputs by job index, not slot.
    using Task=std::function<void(std::size_t index,std::size_t slot,unsigned lanes)>;
    using Trial=std::function<void(std::size_t index,World& branch)>;
    static std::size_t concurrency(std::size_t count,const BatchOptions& options);
    // For independent worlds or host sessions constructed by the callback.
    // Use lanes as the upper bound on each job's internal compute threads.
    static std::size_t run(std::size_t count,const BatchOptions&,const Task&,
                           const std::atomic<bool>* stop=nullptr);
    // Each task receives a fresh private branch of the same checkpoint.
    // The branch keeps its contact policy and scheduled inputs. Its internal
    // parallelism is capped at threads_per_world. Never retain the reference.
    static std::size_t fork(const Checkpoint&,std::size_t count,const BatchOptions&,
                            const Trial&,const std::atomic<bool>* stop=nullptr);
};

} // namespace orbit
