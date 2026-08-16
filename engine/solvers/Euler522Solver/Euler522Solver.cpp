#include "engine/solvers/Euler522Solver/Euler522Solver.h"

#include <omp.h>

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <filesystem>
#include <format>
#include <iostream>
#include <optional>
#include <queue>
#include <stdexcept>
#include <utility>
#include <vector>

#include "results/Euler522SolverReport.h"
#include "utils/MathUtils.h"
#include "utils/ScopedTimer.h"
#include "utils/TimeUtils.h"

const std::string Euler522Solver::solver_version = "Euler522Solver";

Euler522ConfigV3 Euler522Solver::validate_config(Euler522ConfigV3 config) {
    if (config.max < 0) {
        throw std::invalid_argument("max must be >= 0");
    }
    if (config.power < 1) {
        throw std::invalid_argument("power must be >= 1");
    }
    if (MathUtils::would_overflow_int128(2, config.max, config.power)) {
        throw std::invalid_argument("Values for max = " + std::to_string(config.max) +
                                    " and power = " + std::to_string(config.power) +
                                    " could overflow the 128-bit integer datatype used");
    }

    int partition_mod = config.partition_mod.value_or(1);
    if (partition_mod < 1) {
        throw std::invalid_argument("partition_mod must be >= 1");
    }

    int partition_rem_begin = config.partition_rem_begin.value_or(0);
    int partition_rem_end = config.partition_rem_end.value_or(partition_mod - 1);
    if (partition_rem_begin > partition_rem_end) {
        throw std::invalid_argument("partition_rem_begin must be <= partition_rem_end");
    }

    if (config.max_threads && *config.max_threads < 1) {
        throw std::invalid_argument("max_threads must be >= 1");
    }

    if (!MathUtils::is_injective_power_map(partition_mod, config.power)) {
        throw std::invalid_argument(
            "partition_mod must be injective for x -> x^power, or the partitioned "
            "search will silently produce incomplete results");
    }

    if (config.output_location && !std::filesystem::is_directory(*config.output_location)) {
        throw std::invalid_argument("output_location is not a directory: " +
                                    *config.output_location);
    }

    return config;
}

Euler522Solver::Euler522Solver(Euler522ConfigV3 config)
    : config(validate_config(config)),
      partition_mod(config.partition_mod.value_or(1)),
      partition_rem_begin(config.partition_rem_begin.value_or(0)),
      partition_rem_end(config.partition_rem_end.value_or(partition_mod - 1)),
      constructed_at(std::chrono::system_clock::now()),
      powers(max + 1) {
    if (max_threads) {
        std::cerr << "\nRunning with a maximum of " << *max_threads << " thread(s)\n\n";
        omp_set_num_threads(*max_threads);
    }

    if (output_location) {
        std::string output_file_name =
            TimeUtils::format_utc_timestamp(constructed_at, TimeUtils::TimestampFormat::FileName);
        std::cerr << "\nOutput will be written to " << *output_location << "/" << output_file_name
                  << ".csv\n\n";
    }
}

void Euler522Solver::write_output_file() const { Euler522SolverReport::generate(*this); }

void Euler522Solver::populate_powers() {
    for (int i = 0; i <= max; i++) {
        powers[i] = MathUtils::power(i, power);
    }
}

void Euler522Solver::run_partition(int rem, SolverCounters& local_counters,
                                   SolverSolutions& local_solutions) const {
    if (three_vs_one) {
        run_partition_three_vs_one(rem, local_counters, local_solutions);
    } else {
        run_partition_two_vs_two(rem, local_counters, local_solutions);
    }
}

// inverse_power[r] = the unique x in [0, partition_mod) such that
// (sign_pos ? x^power : -x^power) mod partition_mod == r.
// Since x -> x^power mod partition_mod is a bijection (checked in the
// constructor), this table fully replaces the linear scan in
// find_matching_index.
void Euler522Solver::populate_inverse_power_map() {
    inverse_power_add.assign(partition_mod, -1);  // for sign = +1
    inverse_power_sub.assign(partition_mod, -1);  // for sign = -1
    for (int x = 0; x < partition_mod; x++) {
        int add_residue = MathUtils::mod(powers[x], partition_mod);
        int sub_residue = MathUtils::mod(-powers[x], partition_mod);
        inverse_power_add[add_residue] = x;
        inverse_power_sub[sub_residue] = x;
    }
}

// Finds the unique x in [lower_bound, limit] such that (fixed_term + sign * powers[x])
// is congruent to rem (mod partition_mod), where lower_bound = max(0, limit -
// partition_mod + 1) is the start of the one-period window ending at limit.
// Uniqueness follows from partition_mod's injectivity (enforced at construction)
// combined with the window being capped at one period.
// Callers pass sign = +1 to find a b completing a^n + b^n; sign = -1 to find a b
// completing d^n - b^n for the three_vs_one upper stream.
// Returns std::nullopt if no such x exists.
std::optional<int> Euler522Solver::find_matching_index(__int128 fixed_term, int rem, int limit,
                                                       int sign) const {
    int lower_bound = std::max(0, limit - partition_mod + 1);

    // Residue that powers[x] (sign=+1) or -powers[x] (sign=-1) must hit.
    int target_residue =
        MathUtils::mod(rem - MathUtils::mod(fixed_term, partition_mod), partition_mod);

    int x0 = (sign == 1) ? inverse_power_add[target_residue] : inverse_power_sub[target_residue];

    // Smallest value >= lower_bound congruent to x0 mod partition_mod.  Since the
    // window spans at most one period, at most one such value can also be <= limit.
    int x = lower_bound + MathUtils::mod(x0 - lower_bound, partition_mod);

    if (x <= limit) {
        return x;
    }
    return std::nullopt;
}

// Builds a heap of rows x^n + y^n (0 <= y <= x) whose sum is congruent to rem
// (mod partition_mod).  Each row starts at the smallest valid y and is strided
// by partition_mod via next_pair_sum_row().  Used for the lower stream in both
// two_vs_two and three_vs_one, and for the upper stream in two_vs_two.
std::priority_queue<Euler522Solver::RowMinPair, std::vector<Euler522Solver::RowMinPair>,
                    std::greater<Euler522Solver::RowMinPair>>
Euler522Solver::build_pair_sum_heap(int rem) const {
    std::priority_queue<RowMinPair, std::vector<RowMinPair>, std::greater<RowMinPair>> heap;
    for (int a = 0; a <= max; a++) {
        int b_limit = std::min(a, partition_mod - 1);
        if (std::optional<int> b = find_matching_index(powers[a], rem, b_limit, 1)) {
            heap.push(RowMinPair{powers[a] + powers[*b], a, *b});
        }
    }
    return heap;
}

// Advances a pair-sum row (a^n + b^n) to its next candidate by striding b forward
// by partition_mod, staying within the same residue class.  Returns std::nullopt
// once b would exceed a, since valid rows require 0 <= b <= a.
std::optional<Euler522Solver::RowMinPair> Euler522Solver::next_pair_sum_row(
    const RowMinPair& p) const {
    int next_b = p.b + partition_mod;
    if (next_b <= p.a) {
        return RowMinPair{powers[p.a] + powers[next_b], p.a, next_b};
    }
    return std::nullopt;
}

// Advances a subtractive row (d^n - b^n) to its next candidate by striding b
// backward by partition_mod, staying within the same residue class.
// Returns std::nullopt once b would drop below 0, since valid rows require
// 0 <= b <= d.
std::optional<Euler522Solver::RowMinPair> Euler522Solver::next_upper_three_vs_one(
    const RowMinPair& p) const {
    int next_b = p.b - partition_mod;
    if (next_b >= 0) {
        return RowMinPair{powers[p.a] - powers[next_b], p.a, next_b};
    }
    return std::nullopt;
}

// Walks the lower stream (rows l.a^n + l.b^n) and an upper stream in increasing
// value order until one is exhausted, cross-checking every tied pair against
// is_trivial and recording genuine solutions.
// next_upper advances the upper stream; the lower stream always uses next_pair_sum_row.
//
// Each solution is discovered and logged more than once.
// two_vs_two logs each solution twice (once with each pair as "lower"); three_vs_one
// logs each solution three times (once for each choice of which of the three
// summed terms is singled out as h.b).
template <typename IsTrivialFn, typename NextUpperFn>
void Euler522Solver::merge_streams(
    std::priority_queue<RowMinPair, std::vector<RowMinPair>, std::greater<RowMinPair>> lower,
    std::priority_queue<RowMinPair, std::vector<RowMinPair>, std::greater<RowMinPair>> upper,
    SolverCounters& local_counters, SolverSolutions& local_solutions, IsTrivialFn is_trivial,
    NextUpperFn next_upper) const {
    while (!lower.empty() && !upper.empty()) {
        RowMinPair low = lower.top();
        RowMinPair high = upper.top();

        if (low.sum == high.sum) {
            // Found a matching value.  Pull out every row on each side that currently
            // shares this exact value, since multiple rows can tie at the same value.
            __int128 tie_sum = low.sum;

            std::vector<RowMinPair> low_run;
            while (!lower.empty() && lower.top().sum == tie_sum) {
                low_run.push_back(lower.top());
                lower.pop();
                local_counters.iterations++;
            }

            std::vector<RowMinPair> high_run;
            while (!upper.empty() && upper.top().sum == tie_sum) {
                high_run.push_back(upper.top());
                upper.pop();
                local_counters.iterations++;
            }

            // Cross-check every combination of tied lower/upper rows.
            for (const auto& l : low_run) {
                for (const auto& h : high_run) {
                    if (is_trivial(l, h)) {
                        continue;
                    }

                    // Recompute the equation directly from the reported terms, rather than
                    // trusting l.sum/h.sum, to guard against a bug in the sum tracking above.
                    bool equation_holds =
                        three_vs_one ? (powers[l.a] + powers[l.b] + powers[h.b] == powers[h.a])
                                     : (powers[l.a] + powers[l.b] == powers[h.a] + powers[h.b]);
                    if (!equation_holds) {
                        throw std::runtime_error(
                            "Search found a solution whose recomputed terms do not satisfy "
                            "the equation; this indicates an internal logic error");
                    }

                    // Log the largest term in the solution
                    local_solutions.unclassifieds.push_back(std::max({l.a, l.b, h.a, h.b}));

#pragma omp critical(console_output)
                    {
                        std::cerr << get_solution_report(l, h);
                    }
                }
            }

            // Advance every row involved in this tie to its next candidate
            for (const auto& l : low_run) {
                if (auto next = next_pair_sum_row(l)) {
                    lower.push(*next);
                }
            }
            for (const auto& h : high_run) {
                if (auto next = next_upper(h)) {
                    upper.push(*next);
                }
            }

        } else if (low.sum < high.sum) {
            // Lower stream is behind; consume its smallest value and advance that row.
            lower.pop();
            local_counters.iterations++;
            if (auto next = next_pair_sum_row(low)) {
                lower.push(*next);
            }
        } else {
            // Upper stream is behind; consume its smallest value and advance that row.
            upper.pop();
            local_counters.iterations++;
            if (auto next = next_upper(high)) {
                upper.push(*next);
            }
        }
    }
}

std::string Euler522Solver::get_solution_report(const RowMinPair& l, const RowMinPair& h) const {
    return std::format("Found solution {}^{} + {}^{} = {}^{} {} {}^{}\n", l.a, power, l.b, power,
                       h.a, power, three_vs_one ? "-" : "+", h.b, power);
}

// two_vs_two solutions have the form l.a^n + l.b^n = h.a^n + h.b^n.  This is
// trivial only when the two sides are the same pair (l.a == h.a and l.b == h.b).
// Any other tie is a non-trivial solution.
bool Euler522Solver::is_trivial_two_vs_two(const RowMinPair& l, const RowMinPair& h) {
    return l.a == h.a && l.b == h.b;
}

void Euler522Solver::run_partition_two_vs_two(int rem, SolverCounters& local_counters,
                                              SolverSolutions& local_solutions) const {
    // Build the lower and upper streams: rows a^n + b^n congruent to rem (mod partition_mod).
    auto lower = build_pair_sum_heap(rem);
    auto upper = build_pair_sum_heap(rem);

    // Both streams are pair-sum rows, advanced via next_pair_sum_row.
    // See is_trivial_two_vs_two for the triviality derivation.
    merge_streams(std::move(lower), std::move(upper), local_counters, local_solutions,
                  is_trivial_two_vs_two,
                  [this](const RowMinPair& p) { return next_pair_sum_row(p); });
}

// three_vs_one solutions satisfy l.a^n + l.b^n + h.b^n = h.a^n (derived from
// l.a^n + l.b^n = h.a^n - h.b^n).  This is a trivial solution when one of the following
// cancellations occurs:
//   h.a == h.b  =>  h.a^n - h.b^n = 0, reducing to l.a^n + l.b^n = 0
//   l.a == h.a  =>  h.a^n cancels, reducing to l.b^n = -h.b^n
//   l.b == h.a  =>  h.a^n cancels, reducing to l.a^n = -h.b^n.
// Note that l.a == h.b or l.b == h.b do not cancel (e.g.  l.a == h.b gives
// 2*l.a^n + l.b^n = h.a^n, a non-trivial solution), and so those cases
// are intentionally not flagged as trivial.
bool Euler522Solver::is_trivial_three_vs_one(const RowMinPair& l, const RowMinPair& h) {
    return h.a == h.b || l.a == h.a || l.b == h.a;
}

void Euler522Solver::run_partition_three_vs_one(int rem, SolverCounters& local_counters,
                                                SolverSolutions& local_solutions) const {
    // Build the lower stream: rows a^n + b^n congruent to rem (mod partition_mod).
    auto lower = build_pair_sum_heap(rem);

    // Build the upper stream: rows h.a^n - h.b^n whose difference is congruent to
    // rem (mod partition_mod), with h.b descending from h.a down to 0 within each row.
    std::priority_queue<RowMinPair, std::vector<RowMinPair>, std::greater<RowMinPair>> upper;
    for (int a = 0; a <= max; a++) {
        if (std::optional<int> b = find_matching_index(powers[a], rem, a, -1)) {
            upper.push(RowMinPair{powers[a] - powers[*b], a, *b});
        }
    }

    // The lower stream is pair-sum rows, advanced via next_pair_sum_row; the upper
    // stream is subtractive rows, advanced via next_upper_three_vs_one.  See
    // is_trivial_three_vs_one for the triviality derivation.
    merge_streams(std::move(lower), std::move(upper), local_counters, local_solutions,
                  is_trivial_three_vs_one,
                  [this](const RowMinPair& p) { return next_upper_three_vs_one(p); });
}

// Runs one partition per residue in [partition_rem_begin, partition_rem_end], parallelized
// via OpenMP with dynamic scheduling.  Each thread accumulates into thread-local counters
// and solutions, merged into the shared totals under a critical section.
void Euler522Solver::run_solver() {
    int num_residues = partition_rem_end - partition_rem_begin + 1;

#pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < num_residues; i++) {
        int rem = partition_rem_begin + i;

        SolverCounters local_counters;
        SolverSolutions local_solutions;

        run_partition(rem, local_counters, local_solutions);

#pragma omp critical(result_merge)
        {
            counters.accumulate(local_counters);
            solutions.accumulate(local_solutions);
        }
    }
}

Euler522Result Euler522Solver::get_result() {
    {
        ScopedTimer timer(timings.total);

        populate_powers();
        populate_inverse_power_map();
        run_solver();
    }

    result.timings.accumulate(timings);
    result.counters.accumulate(counters);
    result.solutions.accumulate(solutions);

    // Write the intermediate output file
    if (config.output_location) {
        write_output_file();
    }

    return result;
}