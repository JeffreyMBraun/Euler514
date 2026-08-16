#pragma once

#include <cstdint>
#include <utility>
#include <vector>

// Computes the dominance ratio rho = (2nd-largest term / largest term)^n (see
// DominanceRatioBaseline) for known primitive solutions to sums-of-powers
// equations, for comparison against DominanceRatioBaseline's null-model
// distribution of rho.
class DominanceRatioSolutionReport {
public:
    struct Solution {
        std::vector<int64_t> lhs_terms;
        int64_t target;
    };

    struct SolutionSet {
        int n;
        int k;
        std::vector<Solution> solutions;
    };

    DominanceRatioSolutionReport();

    void print(int n, int k) const;

private:
    static double dominance_ratio(const Solution& s, int n);
    // Returns (target, dominance ratio) pairs, sorted by target ascending.
    static std::vector<std::pair<int64_t, double>> dominance_ratios(
        const SolutionSet& solution_set);
    // Returns the known SolutionSet for this (n, k).
    const SolutionSet& find_solution_set(int n, int k) const;
    // Ensure solution sets will not overflow the dominance ratio calculation.
    void validate_solution_sets() const;
    static void write_report(int n, int k, const std::vector<std::pair<int64_t, double>>& data);
    static double median(std::vector<double>);

    std::vector<SolutionSet> solution_sets;
};