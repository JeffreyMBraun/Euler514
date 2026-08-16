#include "engine/solvers/Euler514Solver/Euler514Solver.h"

#include <omp.h>

#include <algorithm>
#include <filesystem>
#include <iostream>
#include <ips4o.hpp>
#include <iterator>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_set>
#include <vector>

#include "engine/solvers/Euler514Solver/ResidueClassFilter.h"
#include "engine/solvers/Euler514Solver/ResidueClassFilterData.h"
#include "engine/solvers/Euler514Solver/SolutionTable.h"
#include "results/Euler514Result.h"
#include "results/Euler514SolverReport.h"
#include "results/SolverTimings.h"
#include "utils/MathUtils.h"
#include "utils/ScopedTimer.h"
#include "utils/StringUtils.h"
#include "utils/TimeUtils.h"

const int Euler514Solver::left_side_terms = 4;
const std::string Euler514Solver::solver_version = "Euler514Solver";

Euler514Config Euler514Solver::validate_config(Euler514Config config) {
    if (config.max < 0) {
        throw std::invalid_argument("max must be >= 0");
    }
    if (config.min < 0) {
        throw std::invalid_argument("min must be >= 0");
    }
    if (config.min > config.max) {
        throw std::invalid_argument("min must be <= max");
    }
    if (config.power < 1) {
        throw std::invalid_argument("power must be >= 1");
    }
    if (MathUtils::would_overflow_int128(left_side_terms / 2, config.max, config.power)) {
        throw std::invalid_argument("Values for max = " + std::to_string(config.max) +
                                    " and power = " + std::to_string(config.power) +
                                    " could overflow the 128-bit integer datatype used");
    }
    if (config.partition_mod.value_or(1) < 1) {
        throw std::invalid_argument("partition_mod must be >= 1");
    }
    if (config.res_filter_range_begin && config.res_filter_range_end &&
        *config.res_filter_range_begin > *config.res_filter_range_end) {
        throw std::invalid_argument("res_filter_range_begin must be <= res_filter_range_end");
    }
    if (config.max_threads && *config.max_threads < 1) {
        throw std::invalid_argument("max_threads must be >= 1");
    }

    const auto& filter_map = ResidueClassFilterData::get(config.power);
    for (int modulus : config.res_filter_moduli) {
        if (!filter_map.contains(modulus)) {
            throw std::invalid_argument("No residue class filter data for power " +
                                        std::to_string(config.power) + ", modulus " +
                                        std::to_string(modulus));
        }
    }

    if (!MathUtils::is_injective_power_map(config.partition_mod.value_or(1), config.power)) {
        throw std::invalid_argument(
            "partition_mod must be injective for x -> x^power, or the partitioned "
            "search may run out of memory");
    }

    if (config.output_location && !std::filesystem::is_directory(*config.output_location)) {
        throw std::invalid_argument("output_location is not a directory: " +
                                    *config.output_location);
    }

    return config;
}

Euler514Solver::Euler514Solver(Euler514Config config)
    : config(validate_config(config)),
      partition_mod(config.partition_mod.value_or(1)),
      partition_rem1(config.partition_rem1.value_or(0)),
      partition_rem2(config.partition_rem2.value_or(0)),
      eval_partitions(config.eval_partitions.value_or(1)),
      constructed_at(std::chrono::system_clock::now()),
      powers(allow_negative_terms ? -max : 0, max),
      result(config.result) {
    if (power == 5) {
        solution_table.emplace(allow_negative_terms);
    }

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

    const auto& filter_map = ResidueClassFilterData::get(power);
    for (int modulus : res_filter_moduli) {
        all_res_filters.push_back(filter_map.at(modulus));
    }
}

bool Euler514Solver::passes_res_filters(ResidueFilterValueType value_type,
                                        const __int128& value_to_check) const {
    for (const ResidueClassFilter& res_filter : res_filters_current_comb) {
        int mod = MathUtils::mod(value_to_check, res_filter.modulus);

        switch (value_type) {
            case ResidueFilterValueType::TwoPowerSum:
                if (res_filter.power_sum_excluded_remainders[mod]) {
                    return false;
                }
                break;

            case ResidueFilterValueType::EToTheFifthPower:
                if (mod != res_filter.target_remainder) {
                    return false;
                }
                break;
        }
    }

    return true;
}

void Euler514Solver::write_output_file() const { Euler514SolverReport::generate(*this); }

void Euler514Solver::populate_powers() {
    int start_value = allow_negative_terms ? -max : 0;

    // Replace all elements in powers
    for (int i = start_value; i <= max; i++) {
        powers[i] = MathUtils::power(i, power);
    }
}

void Euler514Solver::populate_valid_e_values() {
    valid_e_values.clear();

    for (int e = min; e <= max; ++e) {
        // Skip e if it fails the residue filter
        if (!passes_res_filters(ResidueFilterValueType::EToTheFifthPower, powers[e])) {
            continue;
        }

        // Skip e if it isn't part of this subproblem
        if ((powers[e] % partition_mod) != ((partition_rem1 + partition_rem2) % partition_mod)) {
            continue;
        }

        valid_e_values.push_back(e);
    }
}

// Returns true if (e, lower_power_sum) is an integer-multiple scaling of a
// smaller known primitive solution, rather than a new solution.
bool Euler514Solver::is_known_imprimitive_duplicate(int e, __int128 lower_power_sum) const {
    if (power != 5) {
        return false;
    }

    for (const auto& [known_solution_e, valid_sums] : solution_table->targets) {
        // If known_solution_e does not divide e, our candidate is not a multiple of this entry.
        if (e % known_solution_e != 0) {
            continue;
        }

        // If our candidate is (primitive_divisor * known solution), where primitive_divisor
        // = (e / known_solution_e)^power, then lower_power_sum must be evenly divisible by
        // primitive_divisor; if not, this candidate cannot be a scaled copy of this entry.
        __int128 primitive_divisor = MathUtils::power((e / known_solution_e), power);

        if (lower_power_sum % primitive_divisor != 0) {
            continue;
        }

        // Check whether the normalized lower power sum is the pair sum from a known primitive
        // solution.
        __int128 normalized_lower_power_sum = lower_power_sum / primitive_divisor;
        if (std::find(valid_sums.begin(), valid_sums.end(), normalized_lower_power_sum) !=
            valid_sums.end()) {
            // A match means the candidate is a duplicate, unless e == known_solution_e, in
            // which case the candidate is this known primitive solution itself, not a copy;
            // when this happens, we still continue checking the remaining known solutions.
            if (e != known_solution_e) {
                return true;
            }
        }
    }

    return false;
}

[[gnu::always_inline]] inline bool Euler514Solver::is_valid_combination(int i, int j,
                                                                        __int128 sum) const {
    if (!allow_negative_terms) {
        if (sum > powers[max]) return false;
    } else {
        // Excludes trivial solutions arising from a zero term
        // when negative terms are allowed.  Non-trivial solutions involving
        // a zero term are searched for separately by Euler522Solver.
        if (i == 0 || j == 0) return false;
    }

    return passes_res_filters(ResidueFilterValueType::TwoPowerSum, sum);
}

// See ResidueStructures for what this computes.
ResidueStructures Euler514Solver::precompute_residue_structures() const {
    std::vector<std::vector<int>> residue_classes(partition_mod);
    int start_value = allow_negative_terms ? -max : 0;

    for (int i = start_value; i <= max; ++i) {
        int r = !allow_negative_terms
                    ? static_cast<int>(powers[i] % partition_mod)
                    : static_cast<int>((powers[i] % partition_mod + partition_mod) % partition_mod);
        residue_classes[r].push_back(i);
    }

    std::set<std::pair<int, int>> valid_residue_pairs;
    for (int r : {partition_rem1, partition_rem2}) {
        for (int a = 0; a < partition_mod; ++a) {
            int b = (r - a + partition_mod) % partition_mod;
            valid_residue_pairs.emplace(std::min(a, b), std::max(a, b));
        }
    }

    return {residue_classes, valid_residue_pairs};
}

void Euler514Solver::populate_power_sums() {
    int num_threads = omp_get_max_threads();
    std::vector<int64_t> local_counts(num_threads, 0);

    auto [residue_classes, valid_residue_pairs] = precompute_residue_structures();

    // Two-pass, per-thread strategy: the first pass only counts, privately per thread, how many
    // valid sums it will produce.  The second pass then writes those sums directly into
    // power_sums, each thread into its own non-overlapping region derived from those counts, so
    // no locks or atomics are needed.  This avoids writing to separate per-thread buffers and
    // copying them into one contiguous vector afterward, which would spike peak memory by
    // requiring both the buffers and the final vector to coexist.  Both passes give each
    // thread the identical (i, j) pairs, via the same tid/num_threads striding below.
#pragma omp parallel
    {
        int tid = omp_get_thread_num();
        int64_t localCount = 0;

        // Since (i^power + j^power) mod partition_mod == (a + b) mod partition_mod whenever i
        // is in residue_classes[a] and j is in residue_classes[b], every (a, b) in
        // valid_residue_pairs guarantees every (i, j) pair drawn from those two buckets
        // already has a matching sum residue.  No per-pair residue check is needed here.
        for (const auto& [a, b] : valid_residue_pairs) {
            const auto& class_a = residue_classes[a];
            const auto& class_b = residue_classes[b];

            const bool check_symmetry = (a == b);

            for (size_t ia = tid; ia < class_a.size(); ia += num_threads) {
                int i = class_a[ia];
                for (int j : class_b) {
                    // Skips duplicate pairs
                    if (check_symmetry && j > i) continue;

                    __int128 sum = powers[i] + powers[j];
                    if (is_valid_combination(i, j, sum)) {
                        ++localCount;
                    }
                }
            }
        }
        local_counts[tid] = localCount;
    }

    // Each thread's starting offset in power_sums is the sum of all earlier threads' local
    // counts (an exclusive prefix sum), so every thread's writes in the second pass land in
    // a disjoint region of the array.
    std::vector<int64_t> global_offsets(num_threads, 0);
    int64_t total_size = 0;
    for (int i = 0; i < num_threads; ++i) {
        global_offsets[i] = total_size;
        total_size += local_counts[i];
    }

    // Allocate result vector
    power_sums.clear();
    power_sums.resize(total_size);

    // Repeats the first pass's exact per-thread work distribution, so each thread writes
    // precisely the sums it counted above, starting at its own offset from global_offsets.
#pragma omp parallel
    {
        int tid = omp_get_thread_num();
        int64_t writeIndex = global_offsets[tid];

        for (const auto& [a, b] : valid_residue_pairs) {
            const auto& class_a = residue_classes[a];
            const auto& class_b = residue_classes[b];

            const bool check_symmetry = (a == b);

            for (size_t ia = tid; ia < class_a.size(); ia += num_threads) {
                int i = class_a[ia];
                for (int j : class_b) {
                    // Skips duplicate pairs
                    if (check_symmetry && j > i) continue;

                    __int128 sum = powers[i] + powers[j];
                    if (is_valid_combination(i, j, sum)) {
                        power_sums[writeIndex++] = sum;
                    }
                }
            }
        }
    }

    std::cerr << "  Number of power sums: " << power_sums.size() << "\n\n";
}

void Euler514Solver::sort_power_sums() {
    ips4o::parallel::sort(power_sums.begin(), power_sums.end());
}

// Finds where an ascending sweep from the lower end of e's window and a descending
// sweep from the upper end would first cross, i.e. the point past which every
// remaining lower/upper sum pair would overshoot e^power.  This seeds the
// partition boundaries computed below in initialize_evaluation.
auto Euler514Solver::get_eval_meet_point(int e) const {
    // Get the beginning and ending iterator for this e.
    auto block_begin = power_sums.begin();
    std::advance(block_begin, e_init_cache[e].lower_sum_offset_from_begin);

    auto block_rbegin = power_sums.rbegin();
    std::advance(block_rbegin, e_init_cache[e].upper_sum_offset_from_end);

    auto block_end = block_rbegin.base() - 1;

    // Handle cases where every element is entirely above or below half of the target value.
    if (2 * *block_begin > powers[e]) {
        // Every element is above half of the target value.
        // The meeting point is therefore the first element.
        return block_begin;
    }
    if (2 * *block_rbegin < powers[e]) {
        // Every element is below half of the target value.
        // The meeting point is therefore the last element.
        return block_end;
    }

    // The smallest possible upper power sum is half of the target value, rounded up.
    __int128 min_upper_sum = (powers[e] + 1) / 2;

    auto min_upper_sum_iterator = std::lower_bound(block_begin, block_end, min_upper_sum);

    // The largest possible lower power sum is one less than min_upper_sum, keeping the two
    // boundaries adjacent so sum_spanning_midpoint below compares genuinely neighboring elements.
    __int128 max_lower_sum = (powers[e] - 1) / 2;

    auto max_lower_sum_iterator = std::upper_bound(block_begin, block_end, max_lower_sum);
    // upper_bound returns one past the target element, so step back to it.
    --max_lower_sum_iterator;

    // If the sum spanning the midpoint is <= the target, it will meet at the upper iterator,
    // else it will meet at the lower iterator.
    __int128 sum_spanning_midpoint = *min_upper_sum_iterator + *max_lower_sum_iterator;
    auto meet_point =
        (sum_spanning_midpoint <= powers[e]) ? min_upper_sum_iterator : max_lower_sum_iterator;

    return meet_point;
}

// For each e in range, computes the search-window bounds within power_sums (e_init_cache).
// Then, for each valid e, splits that window into eval_partitions independent segments
// (partitions) that evaluate_solutions can process in parallel.
void Euler514Solver::initialize_evaluation() {
    // Reset state
    e_init_cache.assign(max + 1, EInitCache{});
    partitions.clear();

    // Populate e_init_cache
    for (int e = min; e <= max; e++) {
        __int128 target = powers[e];

        std::vector<__int128, no_init_allocator<__int128>>::iterator lower_sum_bound;
        std::vector<__int128, no_init_allocator<__int128>>::iterator upper_sum_bound;

        if (!allow_negative_terms) {
            lower_sum_bound = power_sums.begin();
            upper_sum_bound = std::lower_bound(power_sums.begin(), power_sums.end(), target);
        } else {
            // The largest a power sum can be is target multiplied by the number of terms
            // in a power sum (left_side_terms / 2).
            __int128 max_upper_term = target * (left_side_terms / 2);
            lower_sum_bound =
                std::lower_bound(power_sums.begin(), power_sums.end(), target - max_upper_term);
            upper_sum_bound =
                std::lower_bound(power_sums.begin(), power_sums.end(), max_upper_term);
        }

        auto upper_sum_bound_rev = std::make_reverse_iterator(upper_sum_bound);

        // There are no elements to iterate through for this e; later methods will know this
        // because has_valid_range stays false (its default from the assign() reset above).
        if (upper_sum_bound_rev == power_sums.rend()) continue;

        int64_t lower_sum_offset_from_begin = std::distance(power_sums.begin(), lower_sum_bound);
        int64_t upper_sum_offset_from_end = std::distance(power_sums.rbegin(), upper_sum_bound_rev);

        // Update cache entry for this e
        e_init_cache[e] = {.lower_sum_value = power_sums[lower_sum_offset_from_begin],
                           .upper_sum_value = *upper_sum_bound_rev,
                           .lower_sum_offset_from_begin = lower_sum_offset_from_begin,
                           .upper_sum_offset_from_end = upper_sum_offset_from_end,
                           .has_valid_range = true};
    }

    // Generate partitions: split each e's two-pointer window into num_partitions_for_this_e
    // segments, one per thread that evaluate_solutions will run.  Partitions are generated here
    // in sequence, each depending on the one before it, but once built they can run independently.
    for (int e : valid_e_values) {
        const auto& e_init = e_init_cache[e];

        // There is no range to partition for this e.
        if (!e_init.has_valid_range) continue;

        auto meet_point = get_eval_meet_point(e);
        int64_t upper_sum_end_idx = std::distance(power_sums.cbegin(), meet_point);
        int64_t upper_sum_start_idx = power_sums.size() - 1 - e_init.upper_sum_offset_from_end;

        int64_t total_upper_sums = upper_sum_start_idx - upper_sum_end_idx;

        // Ensure every partition has at least one element to process,
        // while clamping the minimum number of partitions to 1.
        int num_partitions_for_this_e = eval_partitions;
        num_partitions_for_this_e =
            std::max<int>(1, std::min<int>(num_partitions_for_this_e, total_upper_sums));

        for (int partition_num = 0; partition_num < num_partitions_for_this_e; partition_num++) {
            // Divide the upper sum range into num_partitions_for_this_e equal-sized segments
            // (subject to integer-division rounding), moving from the largest upper sums
            // (partition 0) inward toward the meet point found above.
            int64_t part_upper_sum_end_idx =
                upper_sum_start_idx -
                (total_upper_sums * (partition_num + 1)) / num_partitions_for_this_e;
            int64_t part_upper_sum_start_idx =
                upper_sum_start_idx -
                (total_upper_sums * partition_num) / num_partitions_for_this_e;

            bool is_last_partition = partition_num == (num_partitions_for_this_e - 1);

            PartitionMetadata pm;
            pm.partition_num = partition_num;
            pm.e = e;
            pm.upper_sum_start_value = power_sums[part_upper_sum_start_idx];
            pm.upper_sum_end_value = power_sums[part_upper_sum_end_idx];
            pm.upper_sum_end_offset_from_end = power_sums.size() - part_upper_sum_end_idx - 1;
            pm.upper_sum_start_offset_from_end = power_sums.size() - part_upper_sum_start_idx - 1;
            pm.is_last_partition = is_last_partition;

            // This partition's lower-sum starting point:
            if (partition_num == 0) {
                // The first partition starts at the same point a non-partitioned search would.
                pm.lower_sum_start_value = e_init.lower_sum_value;
                pm.lower_sum_start_offset_from_begin = e_init.lower_sum_offset_from_begin;
            } else {
                // This partition's lower pointer must start just past the point where pairing
                // with prev_partition's last upper value would exceed the target, so this
                // partition picks up exactly where the previous partition's sweep left off,
                // without re-checking any pairs it already covered.
                const auto& prev_partition = partitions.back();

                auto prev_partition_last_upper_iterator = power_sums.rbegin();
                std::advance(prev_partition_last_upper_iterator,
                             prev_partition.upper_sum_end_offset_from_end - 1);

                __int128 lower_value_to_be_greater_than =
                    powers[e] - *prev_partition_last_upper_iterator;
                auto lower_sum_start_iterator = std::upper_bound(
                    power_sums.begin(), power_sums.end(), lower_value_to_be_greater_than);

                pm.lower_sum_start_offset_from_begin =
                    std::distance(power_sums.begin(), lower_sum_start_iterator);
                pm.lower_sum_start_value = *lower_sum_start_iterator;
            }

            partitions.push_back(pm);
        }
    }

    validate_partitions();
}

// Verifies that, for every e with a valid search window, this e's partitions exactly cover
// its upper sum range: starting at e_init_cache's outer boundary, ending at the meet point
// found by get_eval_meet_point, with no gaps or overlaps between partitions, and with
// lower-sum starting points that never regress.  Throws std::logic_error if any of these
// invariants is violated.
void Euler514Solver::validate_partitions() const {
    // Partitions are generated one e at a time, in valid_e_values order (see
    // initialize_evaluation), so each e's partitions form a contiguous, partition_num-ordered
    // run within the partitions vector.
    size_t cursor = 0;
    for (int e : valid_e_values) {
        const EInitCache& e_init = e_init_cache[e];
        if (!e_init.has_valid_range) continue;

        size_t run_begin = cursor;
        while (cursor < partitions.size() && partitions[cursor].e == e) {
            ++cursor;
        }
        size_t run_end = cursor;

        if (run_begin == run_end) {
            throw std::logic_error("No partitions generated for e = " + std::to_string(e));
        }

        // The first partition must start at e_init's outer boundary.
        if (partitions[run_begin].upper_sum_start_offset_from_end !=
            e_init.upper_sum_offset_from_end) {
            throw std::logic_error("Partition gap at the outer boundary for e = " +
                                   std::to_string(e));
        }

        // Consecutive partitions must cover the upper sum range with no gaps or overlaps.
        for (size_t p = run_begin + 1; p < run_end; ++p) {
            if (partitions[p].upper_sum_start_offset_from_end !=
                partitions[p - 1].upper_sum_end_offset_from_end) {
                throw std::logic_error("Partition gap or overlap for e = " + std::to_string(e));
            }
        }

        // The last partition must end exactly at the meet point.
        auto meet_point = get_eval_meet_point(e);
        int64_t meet_point_idx = std::distance(power_sums.cbegin(), meet_point);
        int64_t expected_last_end_offset_from_end = power_sums.size() - meet_point_idx - 1;
        if (partitions[run_end - 1].upper_sum_end_offset_from_end !=
            expected_last_end_offset_from_end) {
            throw std::logic_error("Partition gap at the meet point for e = " + std::to_string(e));
        }

        // is_last_partition must be set on exactly the last partition of this run.
        for (size_t p = run_begin; p < run_end; ++p) {
            bool expected_is_last = (p == run_end - 1);
            if (partitions[p].is_last_partition != expected_is_last) {
                throw std::logic_error("is_last_partition inconsistent for e = " +
                                       std::to_string(e));
            }
        }

        // Each partition's lower-sum start must not regress across partitions.
        for (size_t p = run_begin + 1; p < run_end; ++p) {
            if (partitions[p].lower_sum_start_offset_from_begin <
                partitions[p - 1].lower_sum_start_offset_from_begin) {
                throw std::logic_error("Lower sum start regressed for e = " + std::to_string(e));
            }
        }
    }

    if (cursor != partitions.size()) {
        throw std::logic_error("Unexpected leftover partitions after validation");
    }
}

// Performs an in-place parallel difference encoding of power_sums: element i
// becomes power_sums[i] - power_sums[i-1] rather than the raw sum.  The two-pointer
// sweep in evaluate_solutions tracks delta = e^power - (current lower sum +
// current upper sum) and updates it by the value at each pointer's new position
// on every step.  With the array difference-encoded, the update saves one arithmetic
// operation per iteration.
void Euler514Solver::difference_encoding() {
    const size_t total_size = power_sums.size();

    // power_sums is already in difference-encoded form.
    if (total_size <= 1) {
        return;
    }

    // Threads are bounded so that no thread is assigned an empty chunk.
    int num_threads = std::min<int>(omp_get_max_threads(), static_cast<int>(total_size));

    // Rounding up ensures complete coverage of indices [0, total_size).
    const size_t chunk_size = (total_size + num_threads - 1) / num_threads;

    // Calculate chunk start values as the current value in power_sums
    // at the element preceding the start index.
    std::vector<__int128> chunk_start_values(num_threads);
    for (int i = 0; i < num_threads; ++i) {
        size_t chunk_start_idx = i * chunk_size;

        if (chunk_start_idx == 0) {
            chunk_start_values[i] = 0;
        } else if (chunk_start_idx >= total_size) {
            // Unused trailing entries
            chunk_start_values[i] = 0;
        } else {
            chunk_start_values[i] = power_sums[chunk_start_idx - 1];
        }
    }

    // Perform difference encoding of each chunk, using the start values calculated above.
#pragma omp parallel for num_threads(num_threads)
    for (int i = 0; i < num_threads; ++i) {
        size_t chunk_start_idx = i * chunk_size;

        // Clamp the chunk end to the total size of power_sums.
        size_t chunk_end_idx = std::min(chunk_start_idx + chunk_size, total_size);

        __int128 prev = chunk_start_values[i];

        for (size_t j = chunk_start_idx; j < chunk_end_idx; ++j) {
            __int128 current = power_sums[j];
            power_sums[j] = current - prev;
            prev = current;
        }
    }
}

// power_sums holds differences, not raw values (see difference_encoding), so
// reconstructing the actual sum at stopping_point means walking forward from the
// partition's cached starting value and accumulating each difference in between.
__int128 Euler514Solver::get_lower_power_sum(const PartitionMetadata& partition,
                                             auto stopping_point) {
    // Initialize at the cached lower sum start value.
    __int128 return_value = partition.lower_sum_start_value;

    auto iterator = power_sums.begin();
    std::advance(iterator, partition.lower_sum_start_offset_from_begin);

    // Iterate through power_sums until we reach the stopping point.
    while (iterator != stopping_point) {
        ++iterator;
        if (iterator != power_sums.end()) {
            return_value += *iterator;
        }
    }

    return return_value;
}

// Same reconstruction as get_lower_power_sum, but walking backward (in decreasing
// value order) from the partition's cached upper starting value.
__int128 Euler514Solver::get_upper_power_sum(const PartitionMetadata& partition,
                                             auto stopping_point) {
    // Initialize at the cached upper sum start value.
    __int128 return_value = partition.upper_sum_start_value;

    auto iterator = power_sums.rbegin();
    std::advance(iterator, partition.upper_sum_start_offset_from_end);

    // Iterate through power_sums until we reach the stopping point.
    while (iterator != stopping_point) {
        return_value -= *iterator;
        iterator++;
    }

    return return_value;
}

void Euler514Solver::evaluate_solutions() {
    // Sort the partitions from lowest to highest partition number, where the
    // lowest partition number starts at the end of power_sums.  Low partition numbers
    // are expected to have more iterations than high partition numbers, due to
    // the density of power sums decreasing as the sums increase, thus meaning
    // more expected iterations of the lower pointer for higher values of the upper pointer,
    // given partitions are equally-sized for upper sums.
    // Ordering larger partitions at the start and smaller partitions at the end
    // improves load balancing by avoiding large assignments at the end.
    std::sort(partitions.begin(), partitions.end());

    // Count the number of e values processed
    std::unordered_set<int> unique_e_values_processed;
    for (const PartitionMetadata& partition : partitions) {
        unique_e_values_processed.insert(partition.e);
    }

#pragma omp parallel for schedule(dynamic)
    for (size_t i = 0; i < partitions.size(); i++) {
        const PartitionMetadata& partition = partitions[i];

        // Set up iterators for this partition range
        auto upper_iterator = power_sums.rbegin();
        std::advance(upper_iterator, partition.upper_sum_start_offset_from_end);

        auto upper_end = power_sums.rbegin();
        std::advance(upper_end, partition.upper_sum_end_offset_from_end);

        auto lower_iterator = power_sums.begin();
        std::advance(lower_iterator, partition.lower_sum_start_offset_from_begin);

        // delta = e^power - (current lower sum + current upper sum).  delta == 0 is a
        // solution.  The lower pointer advances whenever delta >= 0 (too small, or a
        // solution that still needs to continue); the upper pointer retreats when
        // delta < 0, since the pair sum is too large.
        __int128 delta =
            powers[partition.e] - partition.upper_sum_start_value - partition.lower_sum_start_value;

        int64_t local_iterations = 0;

        const bool is_last_partition = partition.is_last_partition;

        bool finished = false;

        // If it's not the last partition and the upper_iterator
        // is already at the end, the partition is finished.
        if (!is_last_partition && upper_iterator == upper_end) {
            finished = true;
        }

        while (!finished) {
            if (delta == 0) {
                process_solution(partition, lower_iterator, upper_iterator);
            }

            if (delta >= 0) {
                ++lower_iterator;
                // Ensure the iterator is not at the end, because we advance the iterator
                // and then dereference.
                if (lower_iterator != power_sums.end()) {
                    delta -= *lower_iterator;
                }
            } else {
                // No need to ensure the iterator is at the rend, because if the iterator
                // were at the rend, then the finished condition would have applied on the
                // previous iteration.
                delta += *upper_iterator;
                ++upper_iterator;
            }

            local_iterations++;

            // If it's not the last partition and the iterator is at the end, we are finished.
            if (!is_last_partition && upper_iterator == upper_end) {
                finished = true;
            }
            // If it's the last partition and we have done the extra iteration
            // such that the pointers have crossed, we are finished.
            if (is_last_partition && lower_iterator == upper_iterator.base()) {
                finished = true;
            }
        }

#pragma omp atomic
        counters.iterations += local_iterations;
    }

    counters.targets_evaluated += unique_e_values_processed.size();
}

// Called when the two-pointer sweep in evaluate_solutions finds a lower sum + upper sum
// pair matching the target.  Classifies the match as a known-imprimitive
// duplicate or a unique solution, and for power == 5, re-decomposes both sums back
// into (a, b, c, d).  For other powers, records the solution using the lower and upper
// sums directly, without decomposing them further.
void Euler514Solver::process_solution(const PartitionMetadata& partition, auto lower_iterator,
                                      auto upper_reverse_iterator) {
    __int128 lower_power_sum = get_lower_power_sum(partition, lower_iterator);

    bool is_unique_solution = !is_known_imprimitive_duplicate(partition.e, lower_power_sum);

    if (!is_unique_solution) {
#pragma omp critical
        {
            solutions.known_duplicates.push_back(partition.e);
        }
    }

    if (is_unique_solution) {
        __int128 upper_power_sum = get_upper_power_sum(partition, upper_reverse_iterator);

        if (lower_power_sum + upper_power_sum != powers[partition.e]) {
            throw std::runtime_error(
                "Search found a solution for target " + std::to_string(partition.e) +
                " whose lower and upper power sums do not add up to e^power; this "
                "indicates an internal logic error");
        }

        std::ostringstream report;

        // Decompose power sums into i^5 + j^5, using the same code construct as
        // for generation of power sums.
        if (power == 5) {
            // This validation uses a single thread.
            int num_threads = 1;

            auto [residue_classes, valid_residue_pairs] = precompute_residue_structures();

            // Returns every (i, j) pair whose power sum equals target_sum.  A single sum value
            // could be reached by more than one pair, and each such pair yields a
            // genuinely distinct solution below.
            auto find_power_sum_decompositions =
                [&](__int128 target_sum) -> std::vector<std::pair<int, int>> {
                std::vector<std::pair<int, int>> decompositions;
                int tid = 0;

                for (auto [a, b] : valid_residue_pairs) {
                    const auto& class_a = residue_classes[a];
                    const auto& class_b = residue_classes[b];

                    const bool check_symmetry = (a == b);

                    for (size_t ia = tid; ia < class_a.size(); ia += num_threads) {
                        int i = class_a[ia];
                        for (int j : class_b) {
                            // Skips duplicate pairs
                            if (check_symmetry && j > i) continue;

                            if (powers[i] + powers[j] == target_sum) {
                                decompositions.emplace_back(j, i);
                            }
                        }
                    }
                }
                return decompositions;
            };

            auto lower_decompositions = find_power_sum_decompositions(lower_power_sum);
            auto upper_decompositions = find_power_sum_decompositions(upper_power_sum);

            if (lower_decompositions.empty() || upper_decompositions.empty()) {
                throw std::runtime_error(
                    "Search found a solution for target " + std::to_string(partition.e) +
                    " but failed to decompose the lower and/or upper power sum back into "
                    "terms; this indicates a residue mismatch or other internal logic error");
            }

            for (const auto& [a, b] : lower_decompositions) {
                for (const auto& [c, d] : upper_decompositions) {
#pragma omp critical
                    {
                        solutions.uniques.push_back(partition.e);
                    }

                    __int128 lhs = powers[a] + powers[b] + powers[c] + powers[d];
                    __int128 rhs = powers[partition.e];

                    if (lhs != rhs) {
                        throw std::runtime_error(
                            "Search found a solution for target " + std::to_string(partition.e) +
                            " whose recomputed left-hand side does not equal the right-hand "
                            "side; this indicates an internal logic error");
                    }

                    __int128 gcd = MathUtils::gcd({a, b, c, d, partition.e});

                    report << "  Found solution " << a << "^" << power << " + " << b << "^" << power
                           << " + " << c << "^" << power << " + " << d << "^" << power << " = "
                           << partition.e << "^" << power << "\n";
                    report << "  The left hand side = " << StringUtils::to_string(lhs)
                           << ", the right hand side = " << StringUtils::to_string(rhs)
                           << ", the difference = " << StringUtils::to_string(rhs - lhs) << "\n";
                    report << "  The terms have gcd = " << StringUtils::to_string(gcd) << "\n\n";
                }
            }
        } else {
#pragma omp critical
            {
                solutions.uniques.push_back(partition.e);
            }
            report << "  Found a solution for e = " << partition.e
                   << " with lower sum = " << StringUtils::to_string(lower_power_sum)
                   << ", upper sum = " << StringUtils::to_string(upper_power_sum) << "\n\n";
        }

#pragma omp critical(console_output)
        {
            std::cerr << report.str();
        }
    }
}

Euler514Result Euler514Solver::get_result() {
    // Gather all residue filter combinations
    std::vector<std::vector<ResidueClassFilter>> all_res_filter_combs =
        MathUtils::cartesian_product(all_res_filters);
    res_filter_total_comb_num = all_res_filter_combs.size();

    if (res_filter_range_begin && *res_filter_range_begin > res_filter_total_comb_num) {
        throw std::invalid_argument("res_filter_range_begin (" +
                                    std::to_string(*res_filter_range_begin) +
                                    ") exceeds the number of residue filter combinations (" +
                                    std::to_string(res_filter_total_comb_num) + ")");
    }
    if (res_filter_range_end && *res_filter_range_end > res_filter_total_comb_num) {
        throw std::invalid_argument("res_filter_range_end (" +
                                    std::to_string(*res_filter_range_end) +
                                    ") exceeds the number of residue filter combinations (" +
                                    std::to_string(res_filter_total_comb_num) + ")");
    }

    // An unset bound imposes no restriction on that side of the range.
    int resolved_range_begin = res_filter_range_begin.value_or(1);
    int resolved_range_end = res_filter_range_end.value_or(res_filter_total_comb_num);

    std::cerr << "There are a total of " << res_filter_total_comb_num
              << " residue filter combinations\n\n\n";

    res_filter_current_comb_num = 0;

    // Iterate through each residue filter combination
    for (const std::vector<ResidueClassFilter>& combination_of_power_sum_mod_filters :
         all_res_filter_combs) {
        res_filter_current_comb_num++;

        if (res_filter_current_comb_num < resolved_range_begin ||
            res_filter_current_comb_num > resolved_range_end) {
            std::cerr << "Residue filter combination " << res_filter_current_comb_num << " of "
                      << all_res_filter_combs.size() << ": skipped\n\n";

            continue;
        }

        std::cerr << "Residue filter combination " << res_filter_current_comb_num << " of "
                  << all_res_filter_combs.size() << ": running\n\n";

        // Set the residue filters to use for this iteration.
        res_filters_current_comb = combination_of_power_sum_mod_filters;

        // Reset timings, counters and solutions
        timings.reset();
        counters.reset();
        solutions.reset();

        // Run the solver
        {
            ScopedTimer timer(timings.total);

            ScopedTimer::time(timings.powers, [&] {
                populate_powers();
                populate_valid_e_values();
            });

            if (valid_e_values.size() == 0) {
                std::cerr << "  There are no valid e values, skipping remaining steps\n\n";
            } else {
                ScopedTimer::time(timings.sums, [&] { populate_power_sums(); });
                ScopedTimer::time(timings.sort, [&] { sort_power_sums(); });
                ScopedTimer::time(timings.init_eval, [&] { initialize_evaluation(); });
                ScopedTimer::time(timings.diff_encoding, [&] { difference_encoding(); });
                ScopedTimer::time(timings.eval, [&] { evaluate_solutions(); });
            }
        }

        // Update results
        result.timings.accumulate(timings);
        result.counters.accumulate(counters);
        result.solutions.accumulate(solutions);

        // Solutions arrive in an unpredictable order due to multithreading,
        // sort solutions before reporting for determinism.
        result.solutions.sort();

        std::cerr << "  Total e values evaluated thus far: " << result.counters.targets_evaluated
                  << "\n\n\n";

        // Write the results to an output file.
        if (output_location) {
            write_output_file();
        }
    }

    return result;
}
