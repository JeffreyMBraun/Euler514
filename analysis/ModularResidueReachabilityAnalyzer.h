#pragma once

#include <cstdint>

// Analyzes, for a given exponent (power), which residues mod m are reachable as
// sums of two n-th-power residues, for primes and prime powers m in a given range.
class ModularResidueReachabilityAnalyzer {
public:
    explicit ModularResidueReachabilityAnalyzer(std::int64_t power);

    // Given a modulus m, determine which pair sums of power residues
    // can be ruled out for each possible target residue.
    void analyze(std::int64_t mod) const;

    void analyze_range(std::int64_t modStart, std::int64_t modEnd) const;

private:
    const std::int64_t power;

    // Computes base^exp mod mod.
    static std::int64_t mod_pow(std::int64_t base, std::int64_t exp, std::int64_t mod);

    static bool is_prime(std::int64_t n);
    static bool is_prime_power(std::int64_t n);
    static bool is_exact_power_of(std::int64_t base, std::int64_t n);
};