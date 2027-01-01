#pragma once

#include "mission.hpp"
#include <condition_variable>
#include <deque>
#include <exception>
#include <mutex>
#include <stdexcept>
#include <thread>

namespace orbit_planner::detail {

// One coordinator, at most width reusable workers and one additional
// window of completed results behind a slow earlier route.
class ReviewQueue {
public:
    struct Result {
        Publish publish;
        std::exception_ptr error;
    };
private:
    struct Slot {
        std::function<Publish()> work;
        Result result;
        bool ready=false;
    };
    const std::size_t width_;
    std::vector<std::thread> threads_;
    std::mutex mutex_;
    std::condition_variable work_,changed_;
    // References into a deque survive pushes at the back. Only a completed
    // front slot can be removed, after the worker's last access.
    std::deque<Slot> ordered_;
    std::deque<Slot*> waiting_;
    std::size_t running_=0,successful_=0;
    bool closing_=false,fatal_=false;

    void worker() {
        for (;;) {
            std::unique_lock<std::mutex> lock(mutex_);
            work_.wait(lock,[&]{return closing_ || !waiting_.empty();});
            if (closing_) return;
            auto* slot=waiting_.front();
            waiting_.pop_front();
            lock.unlock();
            bool fatal=false;
            try { slot->result.publish=slot->work(); }
            catch (const std::invalid_argument&) { slot->result.error=std::current_exception(); }
            catch (...) { slot->result.error=std::current_exception(); fatal=true; }
            slot->work={};
            lock.lock();
            --running_;
            fatal_|=fatal;
            if (!slot->result.error) ++successful_;
            slot->ready=true;
            changed_.notify_one();
        }
    }
public:
    explicit ReviewQueue(std::size_t width):width_(width) {
        if (!width || width>max_workers) throw std::invalid_argument("Invalid review width");
        threads_.reserve(width);
    }
    ~ReviewQueue() { close(); }

    // Nonzero demand: return a ready prefix item or nullopt to admit a
    // replacement. Demand zero drains in rank order without admitting work.
    std::optional<Result> take(std::size_t demand) {
        std::unique_lock<std::mutex> lock(mutex_);
        if (ordered_.empty()) return {};
        changed_.wait(lock,[&] {
            return ordered_.front().ready || (!fatal_ && running_<width_ &&
                   ordered_.size()<2*width_ && running_+successful_<demand);
        });
        if (!ordered_.front().ready) return {};
        auto result=std::move(ordered_.front().result);
        ordered_.pop_front();
        if (!result.error) --successful_;
        return result;
    }

    void submit(std::function<Publish()> task) {
        std::lock_guard<std::mutex> lock(mutex_);
        if (closing_ || running_>=width_ || ordered_.size()>=2*width_)
            throw std::logic_error("Review queue full or closed");
        if (running_==threads_.size()) threads_.emplace_back([this]{worker();});
        ordered_.emplace_back();
        ordered_.back().work=std::move(task);
        waiting_.push_back(&ordered_.back());
        ++running_;
        work_.notify_one();
    }

    // On cancellation, never start queued jobs. Join in-flight reviews
    // before inspecting completed results or releasing the search inputs.
    void close() {
        {
            std::lock_guard<std::mutex> lock(mutex_);
            closing_=true;
        }
        work_.notify_all();
        for (auto& t:threads_) if (t.joinable()) t.join();
    }
    void publish_completed() {
        close();
        for (auto& slot:ordered_) if (slot.ready && slot.result.publish)
            slot.result.publish();
    }
};
} // namespace orbit_planner::detail
