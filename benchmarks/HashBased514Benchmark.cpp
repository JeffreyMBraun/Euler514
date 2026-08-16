#include "benchmarks/HashBased514Benchmark.h"

#include <chrono>
#include <cstdint>
#include <stdexcept>
#include <unordered_set>
#include <vector>

#include "results/BenchmarkResult.h"
#include "results/SolverCounters.h"
#include "results/SolverSolutions.h"
#include "results/SolverTimings.h"

BenchmarkResult HashBased514Benchmark::run(int power, int min, int max) {
    if (min < 0) {
        throw std::invalid_argument("min must be >= 0");
    }
    if (max < 0) {
        throw std::invalid_argument("max must be >= 0");
    }
    if (min > max) {
        throw std::invalid_argument("min must be <= max");
    }
    if (power < 1) {
        throw std::invalid_argument("power must be >= 1");
    }

    auto start = std::chrono::high_resolution_clock::now();

    // Stage 1: precompute i^power for all i in [0, max].
    std::vector<int64_t> powers(max + 1);
    for (int i = 0; i <= max; i++) {
        powers[i] = power64(i, power);
    }

    // Stage 2: precompute all pairwise sums a^power + b^power for a, b in [1, max].  Zero is
    // excluded here since the c, d loop below already covers zero-valued terms; including it
    // would only add redundant single-power entries.
    std::unordered_set<int64_t> two_power_sums;
    for (int i = 1; i <= max; i++) {
        for (int j = 1; j <= i; j++) {
            two_power_sums.insert(powers[i] + powers[j]);
        }
    }

    // Stage 3: for each candidate e, d, c, check whether the remaining two-term
    // sum a^power + b^power (computed above) can complete a solution.
    SolverCounters counters;
    SolverSolutions solutions;

    for (int e = min; e <= max; e++) {
        counters.targets_evaluated++;

        for (int d = 0; d < e; d++) {
            int64_t outer_diff = powers[e] - powers[d];

            for (int c = 0; c <= d; c++) {
                int64_t inner_diff = outer_diff - powers[c];

                if (two_power_sums.find(inner_diff) != two_power_sums.end()) {
                    solutions.unclassifieds.push_back(e);
                }

                counters.iterations++;
            }
        }
    }

    auto end = std::chrono::high_resolution_clock::now();
    int64_t millis = std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count();

    SolverTimings timings;
    timings.total += millis;

    // Assemble the benchmark results
    BenchmarkResult result;
    result.timings.accumulate(timings);
    result.counters.accumulate(counters);
    result.solutions.accumulate(solutions);

    return result;
}

int64_t HashBased514Benchmark::power64(int base, int exp) {
    int64_t result = 1;
    for (int i = 0; i < exp; ++i) {
        result *= base;
    }
    return result;
}