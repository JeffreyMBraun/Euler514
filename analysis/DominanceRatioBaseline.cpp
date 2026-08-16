#include "analysis/DominanceRatioBaseline.h"

#include <algorithm>
#include <cmath>
#include <format>
#include <iostream>
#include <random>
#include <sstream>
#include <stdexcept>
#include <utility>

DominanceRatioBaseline::DominanceRatioBaseline(uint64_t trials, uint64_t seed)
    : trials(trials), seed(seed) {
    if (trials == 0) {
        throw std::invalid_argument("trials must be positive");
    }
}

double DominanceRatioBaseline::sign_pow(double base, double exp) {
    if (base < 0 && std::fmod(exp, 2.0) != 0.0) {
        return -std::pow(-base, exp);
    }
    return std::pow(base, exp);
}

// Computes rho for a single trial: lhs_terms are the n-1 random inputs, target is
// their implied real n-th root (see sign_pow), and rho = (2nd-largest / largest)^n
// over the full system {lhs_terms..., target}, matching the class-level formula.
double DominanceRatioBaseline::compute_dominance_ratio(const std::vector<double>& lhs_terms,
                                                       int power) {
    double sum = 0.0;
    for (double x : lhs_terms) {
        sum += sign_pow(x, power);
    }

    double target = sign_pow(sum, 1.0 / power);

    std::vector<double> all_terms_abs;
    all_terms_abs.reserve(lhs_terms.size() + 1);
    for (double x : lhs_terms) {
        all_terms_abs.push_back(std::abs(x));
    }
    all_terms_abs.push_back(std::abs(target));

    std::sort(all_terms_abs.begin(), all_terms_abs.end());
    double largest = all_terms_abs.back();
    double second_largest = all_terms_abs[all_terms_abs.size() - 2];

    if (largest == 0.0) {
        return 0.0;
    }

    return std::pow(second_largest / largest, power);
}

// Builds the empirical CDF by reading off sorted_results at each evenly-spaced
// quantile's order-statistic index, from 0 to num_points inclusive.
std::string DominanceRatioBaseline::format_quantile_coordinates(
    const std::vector<double>& sorted_results, int num_points) {
    std::ostringstream out;

    uint64_t total_trials = sorted_results.size();

    for (int i = 0; i <= num_points; ++i) {
        double quantile = static_cast<double>(i) / num_points;
        int64_t idx = static_cast<int64_t>(quantile * (total_trials - 1));
        out << std::format("    ({:.6f}, {:.3f})\n", sorted_results[idx], quantile);
    }

    return out.str();
}

void DominanceRatioBaseline::print_cdf(const RunOutput& output, int num_points) {
    if (num_points < 1) {
        throw std::invalid_argument("cdf_points must be >= 1");
    }

    std::string label =
        std::format("Dominance ratio baseline CDF (n = {}, k = {}, domain = {})\n\n", output.power,
                    output.num_terms, output.is_signed ? "Z" : "Z>=0");
    std::cout << label << format_quantile_coordinates(output.sorted_samples, num_points) << "\n\n";
}

DominanceRatioBaseline::RunOutput DominanceRatioBaseline::run(int num_terms, int power,
                                                              bool is_signed) const {
    std::mt19937_64 rng(seed);
    // The dominance ratio is scale-invariant: scaling every input by a constant scales
    // the implied target by the same constant, leaving the ratio between any two terms
    // unchanged.  So sampling from the unit interval is exact, not an approximation of
    // realistic solution-scale magnitudes.
    std::uniform_real_distribution<double> dist(is_signed ? -1.0 : 0.0, 1.0);

    std::vector<double> dominance_ratios;
    dominance_ratios.reserve(trials);

    std::vector<double> terms(num_terms - 1);
    for (uint64_t i = 0; i < trials; ++i) {
        for (int j = 0; j < num_terms - 1; ++j) {
            terms[j] = dist(rng);
        }

        double rho = compute_dominance_ratio(terms, power);
        dominance_ratios.push_back(rho);
    }

    std::sort(dominance_ratios.begin(), dominance_ratios.end());

    return RunOutput{num_terms, power, is_signed, trials, seed, std::move(dominance_ratios)};
}