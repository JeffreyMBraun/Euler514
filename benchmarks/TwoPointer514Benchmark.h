#pragma once

#include <cstdint>

#include "results/BenchmarkResult.h"

class TwoPointer514Benchmark {
public:
    // Runs a two-pointer search for solutions to a^power + b^power + c^power +
    // d^power = e^power with min <= e <= max.  Precomputes and sorts all pairwise sums
    // x^power + y^power for 0 <= x <= y <= max, then for each candidate e uses a
    // two-pointer scan over the sorted sums to test whether two of them sum to e^power.
    static BenchmarkResult run(int power, int min, int max);

private:
    static int64_t power64(int base, int exp);
};