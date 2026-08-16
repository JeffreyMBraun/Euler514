#pragma once

#include <cstdint>

// A container for tracking running times.  total covers the full run; the other
// fields break total down by pipeline stage, for callers granular enough to
// populate them.
struct SolverTimings {
    int64_t powers = 0;         // Computing powers and deriving valid e values.
    int64_t sums = 0;           // Computing pairwise power sums.
    int64_t sort = 0;           // Sorting the pairwise power sums.
    int64_t init_eval = 0;      // Initializing the evaluation step.
    int64_t diff_encoding = 0;  // Difference-encoding the sorted sums.
    int64_t eval = 0;           // Searching for solutions.
    int64_t total = 0;          // The entire run.

    // Resets all timing values to zero.
    void reset() {
        powers = 0;
        sums = 0;
        sort = 0;
        init_eval = 0;
        diff_encoding = 0;
        eval = 0;
        total = 0;
    }

    // Adds other's timings into this one; intended for aggregating multi-pass runs.
    void accumulate(const SolverTimings& other) {
        powers += other.powers;
        sums += other.sums;
        sort += other.sort;
        init_eval += other.init_eval;
        diff_encoding += other.diff_encoding;
        eval += other.eval;
        total += other.total;
    }
};
