#pragma once

#include <cstdint>
#include <string>
#include <vector>

// Monte Carlo baseline for the dominance ratio rho = (2nd-largest term / largest term)^n,
// computed over the full system {inputs..., implied target}, where target is the real n-th
// root of sum(sign_pow(x_i, n)).  Estimates the empirical distribution of rho under a null
// model of uniformly distributed reals, for comparison against rho at actual integer solutions.
class DominanceRatioBaseline {
public:
    struct RunOutput {
        int num_terms;
        int power;
        bool is_signed;
        uint64_t trials;
        uint64_t seed;
        std::vector<double> sorted_samples;
    };

    explicit DominanceRatioBaseline(uint64_t trials, uint64_t seed = 0);

    RunOutput run(int num_terms, int power, bool is_signed) const;
    static void print_cdf(const RunOutput& output, int num_points);

private:
    const uint64_t trials;
    const uint64_t seed;

    // Computes base^exp, preserving the sign of base for negative inputs (i.e.
    // sign(base) * |base|^exp), since std::pow returns NaN for a negative base with a
    // non-integer exponent.  Used here to get the real n-th root of a possibly-negative
    // sum (base^(1/power)).
    static double sign_pow(double base, double exp);

    static double compute_dominance_ratio(const std::vector<double>& lhs_terms, int power);
    static std::string format_quantile_coordinates(const std::vector<double>& sorted_results,
                                                   int num_points);
};