#pragma once

#include <cstdint>

// A container for tracking search space volume and execution progress
struct SolverCounters {
    int64_t iterations = 0;
    int64_t targets_evaluated = 0;

    // Resets all counters to zero.
    void reset() {
        iterations = 0;
        targets_evaluated = 0;
    }

    // Adds other's counters into this one (e.g.  merging thread-local counters
    // into a shared total).
    void accumulate(const SolverCounters& other) {
        iterations += other.iterations;
        targets_evaluated += other.targets_evaluated;
    }
};