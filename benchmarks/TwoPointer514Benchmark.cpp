#include "benchmarks/TwoPointer514Benchmark.h"

#include <algorithm>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <vector>

#include "results/BenchmarkResult.h"
#include "results/SolverCounters.h"
#include "results/SolverSolutions.h"
#include "results/SolverTimings.h"

BenchmarkResult TwoPointer514Benchmark::run(int power, int min, int max) {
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

    // Stage 2: precompute all pairwise sums a^power + b^power for a, b in [0, max].
    std::vector<int64_t> two_power_sums;
    for (int i = 0; i <= max; i++) {
        for (int j = 0; j <= i; j++) {
            int64_t power_sum = powers[i] + powers[j];

            two_power_sums.push_back(power_sum);
        }
    }

    // Stage 3: sort all pairwise sums, enabling two-pointer traversal below.
    std::sort(two_power_sums.begin(), two_power_sums.end());

    // Stage 4: difference-encode the sorted sums so the two-pointer search below can adjust
    // its running total by a single precomputed delta per step, and test for a solution via
    // comparison to the compile-time constant zero, rather than to a runtime-computed
    // target value.
    std::vector<int64_t> two_power_sum_diffs(two_power_sums.size());
    for (size_t i = 0; i < two_power_sums.size(); i++) {
        if (i == 0) {
            two_power_sum_diffs[i] = 0;
        } else {
            two_power_sum_diffs[i] = two_power_sums[i] - two_power_sums[i - 1];
        }
    }

    // Stage 5: for each candidate e, use a two-pointer scan over the sorted pairwise sums to
    // test whether some pair of two-power-sums (i.e., four terms a^power + b^power +
    // c^power + d^power) equals e^power.  Pointers start at the smallest sum and the
    // largest sum below e^power (located via binary search), and move inward: if the
    // current combined value is >= 0, advance left_index (shrinking the sum); if negative,
    // retreat right_index (growing the sum).  delta tracks e^power minus the two
    // pointers' sums incrementally, updated via the precomputed diffs from Stage 4 rather
    // than recomputed from the raw sums each step.
    SolverCounters counters;
    SolverSolutions solutions;

    for (int e = min; e <= max; e++) {
        counters.targets_evaluated++;

        int64_t left_index = 0;
        int64_t initial_left_sum = two_power_sums[left_index];

        auto it = std::lower_bound(two_power_sums.begin(), two_power_sums.end(), powers[e]);
        int64_t right_index = it - two_power_sums.begin() - 1;
        int64_t initial_right_sum = two_power_sums[right_index];

        int64_t delta = powers[e] - initial_left_sum - initial_right_sum;

        while (left_index <= right_index) {
            if (delta == 0) {
                solutions.unclassifieds.push_back(e);
            }

            if (delta >= 0) {
                left_index++;

                // Guard against reading past the end once left_index has advanced past
                // right_index.  The while condition will end the loop next iteration.
                if (left_index <= right_index) {
                    delta -= two_power_sum_diffs[left_index];
                }

            } else {
                // No bounds guard needed here: right_index is read before being decremented,
                // so the access always occurs at a still-valid index.
                delta += two_power_sum_diffs[right_index];
                right_index--;
            }

            counters.iterations++;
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

int64_t TwoPointer514Benchmark::power64(int base, int exp) {
    int64_t result = 1;
    for (int i = 0; i < exp; ++i) {
        result *= base;
    }
    return result;
}