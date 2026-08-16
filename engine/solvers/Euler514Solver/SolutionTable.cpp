#include "engine/solvers/Euler514Solver/SolutionTable.h"

#include <cstdlib>

#include "utils/MathUtils.h"

// Known primitive solutions to a^5 + b^5 + c^5 + d^5 + e^5 = 0 (signed terms,
// sum of all five terms' 5th powers is zero).
const std::vector<SolutionTable::SourceSolution> SolutionTable::source_solutions = {
    {{27, 84, 110, 133, -144}},
    {{-220, 5027, 6237, 14068, -14132}},
    {{55, 3183, 28969, 85282, -85359}},
    {{719115, 1331622, -1340632, 1956213, -1956878}}};

SolutionTable::SolutionTable(bool allow_negative_terms)
    : targets(build_runtime_table(allow_negative_terms)) {}

// Validates that the actual pair count matches the pair_count formula, guarding
// against future edits to term_count or the pair-generation loop silently
// falling out of sync with each other.  Checked at compile time so the guarantee
// holds regardless of whether a SolutionTable is ever actually constructed.
static_assert(
    [] {
        std::size_t count = 0;
        for (std::size_t i = 0; i < SolutionTable::lhs_count; ++i) {
            for (std::size_t j = i + 1; j < SolutionTable::lhs_count; ++j) {
                ++count;
            }
        }
        return count;
    }() == SolutionTable::pair_count,
    "pair_count formula does not match actual pair generation loop");

SolutionTable::TargetMap SolutionTable::build_runtime_table(bool allow_negative_terms) {
    TargetMap staging_map;

    for (const auto& source_solution : source_solutions) {
        int negative_count = 0;
        for (int val : source_solution.terms) {
            if (val < 0) negative_count++;
        }

        // Skip solutions with more than one negative term when only
        // positive-target lookups are requested; see the constructor's
        // allow_negative_terms parameter.
        if (!allow_negative_terms && negative_count > 1) {
            continue;
        }

        // Which term indices get tried as the target below.  With negative terms
        // allowed, every term is tried, since any term could be the target regardless
        // of sign.  With negative terms disallowed, only the solution's one negative
        // term can be the target, since it's the only one that becomes positive while
        // leaving the other four terms positive on the LHS.
        std::size_t target_idx_begin;
        std::size_t target_idx_end;

        if (allow_negative_terms) {
            target_idx_begin = 0;
            target_idx_end = term_count;
        } else {
            // Exactly one term is negative (guaranteed by the negative_count <= 1 check
            // above, combined with the fact that 5 positive 5th powers can't sum to
            // zero).
            std::size_t negative_idx = 0;
            for (std::size_t i = 0; i < term_count; ++i) {
                if (source_solution.terms[i] < 0) {
                    negative_idx = i;
                    break;
                }
            }
            target_idx_begin = negative_idx;
            target_idx_end = negative_idx + 1;
        }

        for (std::size_t target_idx = target_idx_begin; target_idx < target_idx_end; ++target_idx) {
            int raw_target = source_solution.terms[target_idx];
            int target = std::abs(raw_target);

            // Collect the 5th powers of every term except the target.
            std::array<__int128, lhs_count> lhs_powers;
            std::size_t count = 0;
            for (std::size_t i = 0; i < term_count; ++i) {
                if (i != target_idx) {
                    lhs_powers[count++] =
                        MathUtils::power(static_cast<__int128>(source_solution.terms[i]), exponent);
                }
            }

            // Negate the left-hand-side terms whenever target^5 is positive, so that
            // target^5 + pair sums = 0 holds for every entry regardless of
            // the target's original sign in the source data.
            __int128 target_pow = MathUtils::power(static_cast<__int128>(raw_target), exponent);
            if (target_pow > 0) {
                for (auto& val : lhs_powers) val = -val;
            }

            auto& valid_sums = staging_map[target];
            for (std::size_t i = 0; i < lhs_count; ++i) {
                for (std::size_t j = i + 1; j < lhs_count; ++j) {
                    valid_sums.push_back(lhs_powers[i] + lhs_powers[j]);
                }
            }
        }
    }
    return staging_map;
}