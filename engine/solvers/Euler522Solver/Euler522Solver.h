#pragma once

#include <chrono>
#include <cstdint>
#include <optional>
#include <queue>
#include <string>
#include <vector>

#include "results/Euler522Result.h"
#include "results/SolverCounters.h"
#include "results/SolverSolutions.h"
#include "results/SolverTimings.h"

struct Euler522ConfigV3 {
    // Core problem definition
    Euler522Result result;
    int power;
    // Selects which equation is searched: a^power + b^power + c^power = d^power
    // when true, a^power + b^power = c^power + d^power when false.
    bool three_vs_one;
    int max;

    // Execution settings
    std::optional<int> max_threads;

    // Parallelization settings: only residues in [partition_rem_begin, partition_rem_end]
    // (mod partition_mod) are searched, letting a large search be sharded across
    // multiple parallel/distributed runs.  partition_mod must be injective for
    // x -> x^power, which is enforced at construction.
    std::optional<int> partition_mod;
    std::optional<int> partition_rem_begin;
    std::optional<int> partition_rem_end;

    // Output settings
    std::optional<std::string> output_location;

    // Environment metadata
    std::optional<std::string> instance_type;
};

// Algorithm overview
//
// Searches for a^power + b^power = c^power + d^power (two_vs_two) or
// a^power + b^power + c^power = d^power (three_vs_one) for 0 <= a, b, c, d <= max.
//
// For each admissible residue class:
//   1. Construct one monotone row for every fixed first index.
//   2. Merge all such rows into a single stream via a priority queue.
//   3. Simultaneously merge a second stream (the "upper" stream) of monotone rows.
//   4. Walk both streams in increasing value order; every tie between the two
//      streams is a candidate match.
//   5. Filter trivial candidates down to genuine solutions.
//
// Each row is advanced only after its current value has been processed, so
// every value in a stream is examined exactly once, guaranteeing an exhaustive
// search within each stream.
//
// See merge_streams for how many times a given solution is discovered and logged.
class Euler522Solver {
    // Grant the reporter access to private fields
    friend class Euler522SolverReport;

private:
    // Validates all config fields, throwing std::invalid_argument on the first
    // violation found.  Returns the config unchanged so it can be chained
    // directly into the config member's initializer.
    static Euler522ConfigV3 validate_config(Euler522ConfigV3 config);

    // Immutable configuration and references
    const Euler522ConfigV3 config;

    const int& power = config.power;
    const int& max = config.max;
    const bool& three_vs_one = config.three_vs_one;
    const std::optional<int>& max_threads = config.max_threads;
    const std::optional<std::string>& output_location = config.output_location;
    const std::optional<std::string>& instance_type = config.instance_type;
    const int partition_mod;
    const int partition_rem_begin;
    const int partition_rem_end;

    // State variables
    Euler522Result result;

    // Instrumentation & performance profiles
    SolverTimings timings;
    SolverCounters counters;
    SolverSolutions solutions;

    // Initialization metadata
    const std::chrono::system_clock::time_point constructed_at;

    // Static constants
    static const std::string solver_version;

    // Data containers
    std::vector<__int128> powers;
    // inverse_power_add[r] / inverse_power_sub[r] = the unique x in [0, partition_mod)
    // such that x^power / -x^power respectively is congruent to r (mod partition_mod);
    // see populate_inverse_power_map.
    std::vector<int> inverse_power_add;
    std::vector<int> inverse_power_sub;

    // Element for a pair stream; paired with std::greater<RowMinPair> so the
    // priority_queue pops smallest sum first, i.e., in ascending order.
    struct RowMinPair {
        __int128 sum;
        int a;  // Row: a^power is the larger (or equal) term.
        int b;  // Column: b^power is the smaller (or equal) term, 0 <= b <= a.

        bool operator>(const RowMinPair& other) const { return sum > other.sum; }
    };

    // Core solver functions
    void populate_powers();
    void populate_inverse_power_map();
    void run_solver();
    void run_partition(int r, SolverCounters& local_counters,
                       SolverSolutions& local_solutions) const;
    void run_partition_two_vs_two(int r, SolverCounters& local_counters,
                                  SolverSolutions& local_solutions) const;
    void run_partition_three_vs_one(int r, SolverCounters& local_counters,
                                    SolverSolutions& local_solutions) const;

    // Subroutines
    void write_output_file() const;
    std::priority_queue<Euler522Solver::RowMinPair, std::vector<Euler522Solver::RowMinPair>,
                        std::greater<Euler522Solver::RowMinPair>>
    build_pair_sum_heap(int) const;
    std::optional<int> find_matching_index(__int128 fixed_term, int rem, int limit, int sign) const;
    std::optional<RowMinPair> next_pair_sum_row(const RowMinPair& p) const;
    std::optional<RowMinPair> next_upper_three_vs_one(const RowMinPair& p) const;
    std::string get_solution_report(const RowMinPair& l, const RowMinPair& h) const;
    static bool is_trivial_two_vs_two(const RowMinPair& l, const RowMinPair& h);
    static bool is_trivial_three_vs_one(const RowMinPair& l, const RowMinPair& h);

    template <typename IsTrivialFn, typename NextUpperFn>
    void merge_streams(
        std::priority_queue<RowMinPair, std::vector<RowMinPair>, std::greater<RowMinPair>> lower,
        std::priority_queue<RowMinPair, std::vector<RowMinPair>, std::greater<RowMinPair>> upper,
        SolverCounters& local_counters, SolverSolutions& local_solutions, IsTrivialFn is_trivial,
        NextUpperFn next_upper) const;

public:
    Euler522Solver(Euler522ConfigV3 config);

    // Runs the search and returns the accumulated result.  Writes an output CSV
    // file if output_location is set.
    Euler522Result get_result();
};