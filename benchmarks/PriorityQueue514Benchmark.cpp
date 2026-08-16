#include "benchmarks/PriorityQueue514Benchmark.h"

#include <chrono>
#include <functional>
#include <queue>
#include <stdexcept>
#include <vector>

#include "results/BenchmarkResult.h"
#include "results/SolverCounters.h"
#include "results/SolverSolutions.h"
#include "results/SolverTimings.h"

BenchmarkResult PriorityQueue514Benchmark::run(int power, int min, int max) {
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

    // Stage 2: for each candidate e, merge the triangular set of pair-sums a^power + b^power
    // (0 <= b <= a < e) in increasing order via a min-heap and in decreasing order via a
    // max-heap, then advance the two streams inward until they cross, checking for a
    // combined sum equal to e^power along the way.
    SolverCounters counters;
    SolverSolutions solutions;

    for (int e = min; e <= max; e++) {
        counters.targets_evaluated++;
        int64_t target = powers[e];

        // Initialize the lower stream at the left-most element in each row.
        std::priority_queue<RowMinPair, std::vector<RowMinPair>, std::greater<RowMinPair>>
            lower_pair_stream;
        for (int i = 0; i < e; i++) {
            lower_pair_stream.push(RowMinPair{powers[i] + powers[0], i, 0});
        }

        // Initialize the upper stream heap at the diagonal in each row.
        std::priority_queue<RowMaxPair, std::vector<RowMaxPair>, std::less<RowMaxPair>>
            upper_pair_stream;
        for (int i = e - 1; i >= 0; i--) {
            upper_pair_stream.push(RowMaxPair{powers[i] + powers[i], i, i});
        }

        // Perform the search for this target
        while (!lower_pair_stream.empty() && !upper_pair_stream.empty()) {
            RowMinPair low = lower_pair_stream.top();
            RowMaxPair high = upper_pair_stream.top();

            // Exit once the two streams have crossed:
            // the smallest remaining lower-pair sum exceeds the
            // largest remaining upper-pair sum.
            if (low.sum > high.sum) {
                break;
            }

            int64_t combined_sum = low.sum + high.sum;

            if (combined_sum == target) {
                solutions.unclassifieds.push_back(e);
            }

            if (combined_sum <= target) {
                // Sum too low: lower stream advances rightward along its row, toward the diagonal.
                lower_pair_stream.pop();
                if (low.b < low.a) {
                    lower_pair_stream.push(
                        RowMinPair{powers[low.a] + powers[low.b + 1], low.a, low.b + 1});
                }
            } else {
                // Sum too high: upper stream retreats leftward along its row, toward zero.
                upper_pair_stream.pop();
                if (high.b > 0) {
                    upper_pair_stream.push(
                        RowMaxPair{powers[high.a] + powers[high.b - 1], high.a, high.b - 1});
                }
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

int64_t PriorityQueue514Benchmark::power64(int base, int exp) {
    int64_t result = 1;
    for (int i = 0; i < exp; ++i) {
        result *= base;
    }
    return result;
}