#include "analysis/ModularResidueReachabilityAnalyzer.h"

#include <cstddef>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>

ModularResidueReachabilityAnalyzer::ModularResidueReachabilityAnalyzer(std::int64_t power)
    : power(power) {
    if (power < 1) {
        throw std::invalid_argument("power must be >= 1");
    }
}

// Compute base^exp mod mod using repeated multiplication.
// Use 128-bit intermediates to avoid overflow before reduction.
std::int64_t ModularResidueReachabilityAnalyzer::mod_pow(std::int64_t base, std::int64_t exp,
                                                         std::int64_t mod) {
    std::int64_t result = 1 % mod;

    for (std::int64_t i = 0; i < exp; ++i) {
        result = static_cast<std::int64_t>(static_cast<__int128>(result) * base % mod);
    }

    return result;
}

bool ModularResidueReachabilityAnalyzer::is_prime(std::int64_t n) {
    if (n <= 1) {
        return false;
    }

    // Check every divisor up to sqrt(n)
    for (std::int64_t i = 2; i * i <= n; ++i) {
        if (n % i == 0) {
            return false;
        }
    }

    return true;
}

bool ModularResidueReachabilityAnalyzer::is_exact_power_of(std::int64_t base, std::int64_t n) {
    // Repeatedly divide by base.  If the result reaches exactly 1,
    // then n was composed entirely of factors of base.
    while (n > 1 && n % base == 0) {
        n /= base;
    }

    return n == 1;
}

bool ModularResidueReachabilityAnalyzer::is_prime_power(std::int64_t n) {
    if (n <= 1) {
        return false;
    }

    if (is_prime(n)) {
        return true;
    }

    // The first divisor found is necessarily prime.  If n is a prime power, then it
    // must be a power of this prime; otherwise, n has at least two distinct prime
    // factors and is not a prime power.
    for (std::int64_t p = 2; p * p <= n; ++p) {
        if (n % p == 0) {
            return is_exact_power_of(p, n);
        }
    }

    return false;
}

// Let P = {x^power mod m}, and S = P + P.  For each t in P, determine which
// elements s of S have no complementary s' in S with s + s' = t (mod m),
// i.e., which pair sums can never combine with another pair sum to reach t.
void ModularResidueReachabilityAnalyzer::analyze(std::int64_t mod) const {
    // Compute the image of x -> x^power mod mod.
    std::vector<std::uint8_t> is_power_residue(mod, 0);

    for (std::int64_t i = 0; i < mod; ++i) {
        std::int64_t r = mod_pow(i, power, mod);
        is_power_residue[r] = 1;
    }

    // Extract the power image as a list of distinct residues.
    std::vector<std::int64_t> power_image;
    for (std::int64_t r = 0; r < mod; ++r) {
        if (is_power_residue[r]) {
            power_image.push_back(r);
        }
    }

    // Compute the set of reachable sums P + P, where P is the power image.
    std::vector<std::uint8_t> pair_exists(mod, 0);
    for (std::size_t i = 0; i < power_image.size(); ++i) {
        for (std::size_t j = 0; j <= i; ++j) {
            pair_exists[(power_image[i] + power_image[j]) % mod] = 1;
        }
    }

    // Extract the distinct reachable pair sums.
    std::vector<std::int64_t> pair_image;
    for (std::int64_t x = 0; x < mod; ++x) {
        if (pair_exists[x]) {
            pair_image.push_back(x);
        }
    }

    // For each target residue, find pair sums that cannot participate in
    // a decomposition target = pair_sum_1 + pair_sum_2 (mod mod).
    bool has_exclusions = false;

    struct Result {
        std::int64_t target;
        std::vector<std::int64_t> excluded_pair_sums;
    };

    std::vector<Result> results;

    for (std::int64_t target : power_image) {
        std::vector<std::uint8_t> is_reachable(mod, 0);

        for (std::int64_t pair_sum : pair_image) {
            // For a fixed target and reachable pair sum, check whether the required
            // complementary pair sum is also reachable.
            std::int64_t complement = (target - pair_sum + mod) % mod;

            if (pair_exists[complement]) {
                is_reachable[pair_sum] = 1;
                is_reachable[complement] = 1;
            }
        }

        std::vector<std::int64_t> excluded_pair_sums;

        for (std::int64_t pair_sum : pair_image) {
            if (!is_reachable[pair_sum]) {
                excluded_pair_sums.push_back(pair_sum);
            }
        }

        if (!excluded_pair_sums.empty()) {
            has_exclusions = true;
        }

        results.push_back({target, excluded_pair_sums});
    }

    if (!has_exclusions) {
        return;
    }

    // Output nontrivial exclusion rules for this modulus, formatted as
    // {target_remainder, {excluded_pair_sum_remainders...}} entries meant to be
    // hand-copied into a make_filters(mod, {...}) block in ResidueClassFilterData.
    std::cout << "mod = " << mod << "\n\n";

    for (const auto& r : results) {
        std::cout << "    {" << r.target << ", { ";

        for (std::size_t i = 0; i < r.excluded_pair_sums.size(); ++i) {
            std::cout << r.excluded_pair_sums[i];
            if (i + 1 < r.excluded_pair_sums.size()) std::cout << ", ";
        }

        std::cout << " }},\n";
    }

    std::cout << "\n";
}

void ModularResidueReachabilityAnalyzer::analyze_range(std::int64_t mod_start,
                                                       std::int64_t mod_end) const {
    if (mod_start > mod_end) {
        throw std::invalid_argument("mod_start must be <= mod_end");
    }

    for (std::int64_t m = mod_start; m <= mod_end; ++m) {
        if (!is_prime(m) && !is_prime_power(m)) {
            continue;
        }
        analyze(m);
    }
}