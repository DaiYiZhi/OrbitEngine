#include <orbit/batch.hpp>
#include <algorithm>
#include <exception>
#include <mutex>
#include <stdexcept>
#include <thread>
#ifdef __linux__
#include <sched.h>
#endif

namespace orbit {
namespace {
std::size_t available_cpus() {
#ifdef __linux__
    cpu_set_t mask;
    if (sched_getaffinity(0,sizeof(mask),&mask)==0 && CPU_COUNT(&mask)>0)
        return static_cast<std::size_t>(CPU_COUNT(&mask));
#endif
    return std::max(1u,std::thread::hardware_concurrency());
}
struct Layout { std::size_t width; unsigned lanes; };
Layout layout(std::size_t count,const BatchOptions& options) {
    if (!options.threads_per_world || options.threads_per_world>max_gravity_threads)
        throw std::invalid_argument("Expected 1 to "+std::to_string(max_gravity_threads)+" integration threads per world");
    const auto available=available_cpus();
    const auto budget=options.cpu_budget ? std::min(available,options.cpu_budget) : available;
    const auto lanes=std::min<std::size_t>(options.threads_per_world,budget);
    const auto capacity=budget/lanes;
    return {std::min({count,capacity,options.workers ? options.workers : capacity}),
            static_cast<unsigned>(lanes)};
}
}

std::size_t WorldBatch::concurrency(std::size_t count,const BatchOptions& options) {
    return layout(count,options).width;
}

std::size_t WorldBatch::run(std::size_t count,const BatchOptions& options,const Task& task,
                            const std::atomic<bool>* stop) {
    if (!task) throw std::invalid_argument("Missing world batch task");
    const auto plan=layout(count,options);
    const auto width=plan.width;
    if (!width || (stop && stop->load())) return 0;
    // A cursor bounds storage by the worker count, even for a very long batch.
    // No detached threads or shared World. Claim and failure are serialized.
    std::mutex mutex;
    std::size_t next=0;
    std::exception_ptr failure;
    const auto work=[&](std::size_t slot) {
        try {
            for (;;) {
                std::size_t index;
                {
                    std::lock_guard<std::mutex> lock(mutex);
                    if (next==count || failure || (stop && stop->load())) return;
                    index=next++;
                }
                task(index,slot,plan.lanes);
            }
        } catch (...) {
            std::lock_guard<std::mutex> lock(mutex);
            if (!failure) failure=std::current_exception();
        }
    };
    std::vector<std::thread> threads;
    threads.reserve(width-1);
    try {
        for (std::size_t i=1;i<width;++i) threads.emplace_back(work,i);
        work(0);
    } catch (...) {
        std::lock_guard<std::mutex> lock(mutex);
        if (!failure) failure=std::current_exception();
    }
    for (auto& t:threads) t.join();
    if (failure) std::rethrow_exception(failure);
    return next;
}
} // namespace orbit
