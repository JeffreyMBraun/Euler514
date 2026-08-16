#pragma once

#include <cstdint>

#include "results/BenchmarkResult.h"

class HashBased514Benchmark {
public:
    // Runs a hash-based search for solutions to a^power + b^power + c^power + d^power
    // = e^power with min <= e <= max.  Precomputes and stores all pairwise sums
    // a^power + b^power in a hash table, then for each candidate (c, d, e) with c <= d < e,
    // checks whether the remaining two-term sum exists in the table.  Only records e values,
    // for discovered solutions, not full (a, b, c, d, e) tuples.
    static BenchmarkResult run(int power, int min, int max);

private:
    static int64_t power64(int base, int exp);
};