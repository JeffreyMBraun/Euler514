#pragma once

#include <array>
#include <cstdlib>
#include <unordered_map>
#include <vector>

// Precomputed lookup table mapping the target for each known primitive solution
// to all possible sums of pairs of left-hand-side terms.  Used by the solver to detect
// known imprimitive solutions via table lookup.
class SolutionTable {
public:
    static constexpr std::size_t term_count = 5;
    static constexpr std::size_t lhs_count = term_count - 1;
    static constexpr std::size_t pair_count = (lhs_count * (lhs_count - 1)) / 2;
    // The exponent in a^exponent + b^exponent + ... = 0.  Numerically equal to
    // term_count here, but a distinct, unrelated quantity.
    static constexpr int exponent = 5;

    // The terms comprising a known primitive solution, where sum(term^power) = 0.
    struct SourceSolution {
        std::array<int, term_count> terms;
    };

    // Maps a positive target to a list of achievable pair-sums of the other four terms'
    // 5th powers.  Pair-sums are sign-adjusted to be directly comparable
    // against target^5; see build_runtime_table for the exact convention.
    using TargetMap = std::unordered_map<int, std::vector<__int128>>;

    // Builds the lookup table from source_solutions.  If allow_negative_terms is
    // false, only solutions with at most one negative term are included, and only
    // the term with the largest absolute value is used as the target.
    explicit SolutionTable(bool allow_negative_terms);

    const TargetMap targets;

private:
    static const std::vector<SourceSolution> source_solutions;
    static TargetMap build_runtime_table(bool allow_negative_terms);
};