#pragma once

#include <chrono>
#include <cstdint>

// RAII timer: records elapsed wall-clock time in milliseconds into
// output_ms when the ScopedTimer goes out of scope.
class ScopedTimer {
public:
    using Clock = std::chrono::steady_clock;

    explicit ScopedTimer(int64_t& output_ms) noexcept : output(&output_ms), start(Clock::now()) {}

    // Times a single call to func, writing the elapsed milliseconds into
    // output_ms.  Timing is recorded even if func throws.
    template <typename Func>
    static void time(int64_t& output_ms, Func&& func) {
        ScopedTimer timer(output_ms);
        func();
    }

    ~ScopedTimer() noexcept {
        auto end = Clock::now();
        *output = std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count();
    }

    // Non-copyable/movable: a ScopedTimer's lifetime is tied to a single
    // stack frame and a single output reference.
    ScopedTimer(const ScopedTimer&) = delete;
    ScopedTimer& operator=(const ScopedTimer&) = delete;
    ScopedTimer(ScopedTimer&&) = delete;
    ScopedTimer& operator=(ScopedTimer&&) = delete;

private:
    int64_t* const output;
    const Clock::time_point start;
};