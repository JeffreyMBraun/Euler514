#include "analysis/DominanceRatioSolutionReport.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <format>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include "utils/MathUtils.h"

DominanceRatioSolutionReport::DominanceRatioSolutionReport() {
    // Known primitive solutions to a^4 + b^4 + c^4 = d^4 with d < 2e9.
    solution_sets.push_back({4,
                             4,
                             {{{95800, 217519, 414560}, 422481},
                              {{673865, 1390400, 2767624}, 2813001},
                              {{1705575, 5507880, 8332208}, 8707481},
                              {{5870000, 8282543, 11289040}, 12197457},
                              {{4479031, 12552200, 14173720}, 16003017},
                              {{3642840, 7028600, 16281009}, 16430513},
                              {{2682440, 15365639, 18796760}, 20615673},
                              {{2164632, 31669120, 41084175}, 44310257},
                              {{10409096, 42878560, 65932985}, 68711097},
                              {{34918520, 87865617, 106161120}, 117112081},
                              {{1841160, 121952168, 122055375}, 145087793},
                              {{27450160, 108644015, 146627384}, 156646737},
                              {{186668000, 260052385, 582665296}, 589845921},
                              {{219076465, 275156240, 630662624}, 638523249},
                              {{558424440, 606710871, 769321280}, 873822121},
                              {{588903336, 859396455, 1166705840}, 1259768473},
                              {{50237800, 632671960, 1670617271}, 1679142729},
                              {{686398000, 1237796960, 1662997663}, 1787882337},
                              {{92622401, 1553556440, 1593513080}, 1871713857}}});

    // Known primitive solutions to a^5 + b^5 + c^5 + d^5 = e^5.
    solution_sets.push_back({5,
                             5,
                             {{{27, 84, 110, 133}, 144},
                              {{-220, 5027, 6237, 14068}, 14132},
                              {{55, 3183, 28969, 85282}, 85359},
                              {{719115, 1331622, -1340632, 1956213}, 1956878}}});

    validate_solution_sets();
}

void DominanceRatioSolutionReport::validate_solution_sets() const {
    for (const auto& set : solution_sets) {
        for (const auto& sol : set.solutions) {
            // Find the largest term in the solution.
            int64_t max_abs = std::abs(sol.target);
            for (int64_t v : sol.lhs_terms) {
                max_abs = std::max(max_abs, std::abs(v));
            }

            // Ensure the largest term, raised to the n-th power, fits in int128.
            if (MathUtils::would_overflow_int128(max_abs, set.n)) {
                throw std::overflow_error(
                    std::format("Solution term {} too large for n = {} using 128-bit arithmetic",
                                max_abs, set.n));
            }
        }
    }
}

void DominanceRatioSolutionReport::print(int n, int k) const {
    const SolutionSet& solution_set = find_solution_set(n, k);
    auto results = dominance_ratios(solution_set);
    write_report(n, k, results);
}

const DominanceRatioSolutionReport::SolutionSet& DominanceRatioSolutionReport::find_solution_set(
    int n, int k) const {
    for (const auto& set : solution_sets) {
        if (set.n == n && set.k == k) {
            return set;
        }
    }
    throw std::invalid_argument(std::format("No known solution set for n = {}, k = {}", n, k));
}

// Computes rho = (2nd-largest / largest)^n over the full system {lhs_terms...,
// target}, matching DominanceRatioBaseline's definition.  target is guaranteed to
// be the largest-magnitude term for every known solution here, so unlike the
// baseline (which must rank all terms since its inputs are arbitrary), this can
// directly divide the largest lhs term by target rather than re-ranking.
double DominanceRatioSolutionReport::dominance_ratio(const Solution& s, int n) {
    int64_t max_abs = 0;

    for (int64_t v : s.lhs_terms) {
        int64_t abs_v = std::abs(v);
        if (abs_v > max_abs) {
            max_abs = abs_v;
        }
    }

    int64_t denom = std::abs(s.target);

    __int128_t num_pow = MathUtils::power(max_abs, n);
    __int128_t den_pow = MathUtils::power(denom, n);

    double ratio = static_cast<double>(num_pow) / static_cast<double>(den_pow);

    return ratio;
}

std::vector<std::pair<int64_t, double>> DominanceRatioSolutionReport::dominance_ratios(
    const SolutionSet& solution_set) {
    std::vector<std::pair<int64_t, double>> out;
    out.reserve(solution_set.solutions.size());

    for (const auto& s : solution_set.solutions) {
        out.emplace_back(s.target, dominance_ratio(s, solution_set.n));
    }

    std::sort(out.begin(), out.end(),
              [](const auto& a, const auto& b) { return a.first < b.first; });

    return out;
}

double DominanceRatioSolutionReport::median(std::vector<double> v) {
    std::sort(v.begin(), v.end());

    const size_t n = v.size();
    if (n == 0) {
        return 0.0;
    }

    if (n % 2 == 1) {
        return v[n / 2];
    } else {
        return 0.5 * (v[n / 2 - 1] + v[n / 2]);
    }
}

void DominanceRatioSolutionReport::write_report(
    int n, int k, const std::vector<std::pair<int64_t, double>>& data) {
    std::cout << std::format("Dominance ratio data for n = {}, k = {}\n\n", n, k);
    std::cout << "  Known solutions and dominance ratios\n\n";

    std::vector<double> ratios;

    for (const auto& p : data) {
        std::cout << std::format("    ({}, {:.4f})\n", p.first, p.second);
        ratios.push_back(p.second);
    }

    double med = median(ratios);

    std::cout << std::format("\n  Median dominance ratio: {:.4f}\n\n\n", med);
}