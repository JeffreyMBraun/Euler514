#pragma once

#include <cstdint>

#include "results/BenchmarkResult.h"

class PriorityQueue514Benchmark {
public:
    // Runs a priority-queue search for solutions to a^power + b^power + c^power +
    // d^power = e^power with 0 <= a <= b, 0 <= c <= d, min <= e <= max.  For each candidate
    // e, merges the triangular set of pair-sums {a^power + b^power : 0 <= b <= a < e} in
    // increasing order via a min-heap, and the same set in decreasing order via a max-heap,
    // then advances the two streams inward until they cross.
    static BenchmarkResult run(int power, int min, int max);

private:
    // Element for the lower pair stream (ascending order)
    struct RowMinPair {
        int64_t sum;
        int a;  // Row: a^power is the larger (or equal) term.
        int b;  // Column: b^power is the smaller (or equal) term, 0 <= b <= a.

        bool operator>(const RowMinPair& other) const { return sum > other.sum; }
    };

    // Element for the upper pair stream (descending order)
    struct RowMaxPair {
        int64_t sum;
        int a;  // Row: a^power is the larger (or equal) term.
        int b;  // Column: b^power is the smaller (or equal) term, 0 <= b <= a.

        bool operator<(const RowMaxPair& other) const { return sum < other.sum; }
    };

    static int64_t power64(int base, int exp);
};