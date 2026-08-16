#pragma once

#include <chrono>
#include <cstdint>
#include <optional>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include "engine/RangeVector.h"
#include "engine/no_init_allocator.h"
#include "engine/solvers/Euler514Solver/ResidueClassFilter.h"
#include "engine/solvers/Euler514Solver/SolutionTable.h"
#include "results/Euler514Result.h"
#include "results/SolverCounters.h"
#include "results/SolverSolutions.h"
#include "results/SolverTimings.h"

struct Euler514Config {
    // Core problem definition
    Euler514Result result;
    int power;
    // If true, allows a, b, c, and d to be negative.
    bool allow_negative_terms;
    int min;
    int max;

    // Execution settings
    //
    // Number of pieces to split each target e's two-pointer sweep into, letting a
    // single target's evaluation run across multiple threads within one run.
    // Distinct from partition_mod/partition_rem1/partition_rem2 below, which shard
    // the whole search across separate parallel/distributed runs.
    std::optional<int> eval_partitions;
    // Caps the number of OS threads used across the whole run.
    std::optional<int> max_threads;

    // Parallelization settings: restrict the search to target values satisfying
    // e^power mod partition_mod == (partition_rem1 + partition_rem2), letting a
    // large search be sharded across multiple parallel/distributed runs.
    // partition_mod must be injective for x -> x^power (enforced at construction).
    std::optional<int> partition_mod;
    std::optional<int> partition_rem1;
    std::optional<int> partition_rem2;

    // Residue class filter settings
    std::set<int> res_filter_moduli;
    std::optional<int> res_filter_range_begin;
    std::optional<int> res_filter_range_end;

    // Output settings
    std::optional<std::string> output_location;

    // Environment metadata
    std::optional<std::string> instance_type;
};

// Precomputed, per-target search-window bounds into the sorted array power_sums (see
// Euler514Solver::initialize_evaluation), letting the rest of the solver avoid
// re-deriving them on every access.
struct EInitCache {
    // Value of power_sums at lower_sum_offset_from_begin.
    __int128 lower_sum_value = 0;
    // Value of power_sums at (size() - 1 - upper_sum_offset_from_end).
    __int128 upper_sum_value = 0;
    // Distance from power_sums.begin() to the lower end.
    int64_t lower_sum_offset_from_begin = 0;
    // Distance from power_sums.rbegin() to the upper end.
    int64_t upper_sum_offset_from_end = 0;
    // False if no power_sums pair can possibly sum to e^power.
    bool has_valid_range = false;
};

// One thread's share of a single target's two-pointer search window: the lower pointer's
// starting position (from power_sums.begin()) and the upper pointer's starting and
// ending positions (from power_sums.rbegin()), segmented from the full window
// established by EInitCache (see Euler514Solver::initialize_evaluation).
struct PartitionMetadata {
    int partition_num;
    int e;
    // power_sums value where this partition's upper pointer starts
    __int128 upper_sum_start_value;
    // power_sums value where this partition's upper pointer ends
    __int128 upper_sum_end_value;
    // Distance from power_sums.rbegin() to the upper pointer's start
    int64_t upper_sum_start_offset_from_end;
    // Distance from power_sums.rbegin() to the upper pointer's end
    int64_t upper_sum_end_offset_from_end;
    // Distance from power_sums.begin() to the lower pointer's start
    int64_t lower_sum_start_offset_from_begin;
    // power_sums value where this partition's lower pointer starts
    __int128 lower_sum_start_value;
    // Whether this is the final (highest-index) partition for this e
    bool is_last_partition;

    // Facilitate sorting of partitions
    bool operator<(const PartitionMetadata& other) const {
        if (partition_num != other.partition_num) {
            return partition_num < other.partition_num;
        }
        return e < other.e;
    }
};

// Two structures for restricting the pairwise-sum search to (i, j) whose residues
// mod partition_mod are reachable for this run's partition_rem1/partition_rem2.
struct ResidueStructures {
    // residue_classes[r] lists every i in range with i^power mod partition_mod == r.
    std::vector<std::vector<int>> residue_classes;
    // Every (a, b), a <= b, such that a + b matches one of partition_rem1/
    // partition_rem2 (mod partition_mod).
    std::set<std::pair<int, int>> valid_residue_pairs;
};

// Algorithm overview
//
// Searches for a^power + b^power + c^power + d^power = e^power, for
// min <= e <= max.
//
//   1. Precompute i^power for every i in range (populate_powers).
//   2. Precompute every valid pairwise sum a^power + b^power into a single sorted
//      array, power_sums (populate_power_sums, sort_power_sums).  res_filter_moduli
//      (see Euler514Config) prunes pairs that provably cannot be part of a solution,
//      while partition_mod/partition_rem1/partition_rem2 shard the whole search
//      across separate parallel or distributed runs.
//   3. For each candidate e, two pointers walk power_sums inward from both ends:
//      a lower and upper pointer starting at the smallest and largest sums,
//      respectively, that can form a solution.  At each step, if the two pointers' sums
//      add to e^power, a solution has been found; if their sum is too small the lower
//      pointer advances, if too large the upper pointer retreats
//      (Euler514Solver::evaluate_solutions).  The search parallelizes by giving each
//      candidate e its own thread; eval_partitions can optionally split a single e's
//      sweep across multiple threads (initialize_evaluation).
//   4. Every discovered solution is checked against a table of known primitive
//      solutions to filter out simple integer-multiple duplicates
//      (is_known_imprimitive_duplicate), and, for power == 5, its two pair sums are
//      independently re-decomposed back into (a, b, c, d).  The left-hand side is then
//      recomputed from these terms and its difference from e^power is printed to the
//      report for manual inspection (process_solution).
class Euler514Solver {
    // Grant the reporter access to private fields
    friend class Euler514SolverReport;

private:
    // Distinguishes what passes_res_filters is checking: TwoPowerSum for a
    // candidate pairwise sum a^power + b^power (checked against a per-residue
    // exclusion list), EToTheFifthPower for a candidate e^power (checked against a
    // single required target remainder).
    enum class ResidueFilterValueType { TwoPowerSum, EToTheFifthPower };

    // Validates all config fields, throwing std::invalid_argument on the first
    // violation found.  Returns the config unchanged so it can be chained
    // directly into the config member's initializer.
    static Euler514Config validate_config(Euler514Config config);

    // Immutable configuration and references
    const Euler514Config config;

    const int& power = config.power;
    const int& min = config.min;
    const int& max = config.max;
    const bool& allow_negative_terms = config.allow_negative_terms;
    const std::optional<int>& max_threads = config.max_threads;
    const std::set<int>& res_filter_moduli = config.res_filter_moduli;
    const std::optional<int>& res_filter_range_begin = config.res_filter_range_begin;
    const std::optional<int>& res_filter_range_end = config.res_filter_range_end;
    const std::optional<std::string>& output_location = config.output_location;
    const std::optional<std::string>& instance_type = config.instance_type;

    // Configuration set by the solver
    const int partition_mod;
    const int partition_rem1;
    const int partition_rem2;
    const int eval_partitions;

    // Initialization metadata
    const std::chrono::system_clock::time_point constructed_at;

    // Data containers
    // i^power for every i in range
    RangeVector<__int128> powers;
    // Candidate e values that survive the residue filter and partition_mod check
    std::vector<int> valid_e_values;
    // Every valid pairwise sum a^power + b^power, sorted ascending and
    // difference-encoded in place by difference_encoding()
    std::vector<__int128, no_init_allocator<__int128>> power_sums;
    // Every combination of one filter per res_filter_moduli entry; get_result()
    // runs the whole search once per combination
    std::vector<std::vector<ResidueClassFilter>> all_res_filters;
    // The single combination from all_res_filters currently being searched
    std::vector<ResidueClassFilter> res_filters_current_comb;
    // Per-e search-window bounds, indexed by e; see initialize_evaluation
    std::vector<EInitCache> e_init_cache;
    // Per-thread work assignments for evaluate_solutions; see initialize_evaluation
    std::vector<PartitionMetadata> partitions;
    // Lookup table of known primitive solutions to a^5 + b^5 + c^5 + d^5 + e^5 = 0.
    // Only built when power == 5, since it's only ever consulted then; see
    // is_known_imprimitive_duplicate.
    std::optional<SolutionTable> solution_table;

    // State variables
    Euler514Result result;
    int res_filter_current_comb_num = 0;
    int res_filter_total_comb_num = 0;

    // Core solver functions
    void populate_powers();
    void populate_valid_e_values();
    void populate_power_sums();
    void sort_power_sums();
    void initialize_evaluation();
    void difference_encoding();
    void evaluate_solutions();

    // Subroutines
    auto get_eval_meet_point(int e) const;
    bool passes_res_filters(ResidueFilterValueType value_type,
                            const __int128& value_to_check) const;
    void write_output_file() const;
    bool is_known_imprimitive_duplicate(int e, __int128 lower_power_sum) const;
    [[gnu::always_inline]] inline bool is_valid_combination(int i, int j, __int128 sum) const;
    __int128 get_lower_power_sum(const PartitionMetadata& partition, auto iterator_destination);
    __int128 get_upper_power_sum(const PartitionMetadata& partition, auto iterator_destination);
    void process_solution(const PartitionMetadata& partition, auto lower_iterator,
                          auto upper_reverse_iterator);
    ResidueStructures precompute_residue_structures() const;
    void validate_partitions() const;

    // Instrumentation & performance profiles
    SolverTimings timings;
    SolverCounters counters;
    SolverSolutions solutions;

    // Static constants
    static const std::string solver_version;
    static const int left_side_terms;

public:
    Euler514Solver(Euler514Config config);

    // Runs the search (once per residue-filter combination, if res_filter_moduli
    // configures more than one) and returns the accumulated result.  Writes an
    // intermediate CSV file after each combination if output_location is set.
    Euler514Result get_result();
};