#pragma once
#include <algorithm>
#include <atomic>
#include <mutex>
#include <stdexcept>
#include <thread>

namespace rt::detail {
    template <typename Function>
    void parallel_for(std::size_t count, int threads, Function fn) {
        if (threads < 0) throw std::invalid_argument("Thread count must be nonnegative");
        const unsigned int available = std::max(1u,std::thread::hardware_concurrency());
        const auto n = std::min<std::size_t>({count, available, threads ? static_cast<std::size_t>(threads)
                                                                      : (count < 32 ? 1u : available)});
        if (n <= 1) {
            for (std::size_t i=0; i<count; ++i) fn(i);
            return;
        }
        std::exception_ptr failure;
        std::mutex lock;
        std::atomic_bool stop{false};
        {
            std::vector<std::jthread> workers;
            for (std::size_t j=0; j<n; ++j)
                workers.emplace_back([&,j] {
                    try {
                        for (auto i = count*j/n; i < count*(j+1)/n && !stop.load(); ++i) fn(i);
                    } catch (...) {
                        std::scoped_lock guard(lock);
                        if (!failure) failure = std::current_exception();
                        stop = true;
                    }
                });
        }
        if (failure) std::rethrow_exception(failure);
    }
}
