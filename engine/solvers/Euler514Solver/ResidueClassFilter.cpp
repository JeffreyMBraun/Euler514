#include "engine/solvers/Euler514Solver/ResidueClassFilter.h"

#include <format>
#include <stdexcept>

ResidueClassFilter::ResidueClassFilter(int modulus, int target_remainder,
                                       const std::vector<int>& power_sum_excluded_remainders)
    : modulus(modulus), target_remainder(target_remainder) {
    if (modulus <= 0) {
        throw std::invalid_argument(std::format("modulus must be positive: {}", modulus));
    }
    if (target_remainder < 0 || target_remainder >= modulus) {
        throw std::invalid_argument(std::format(
            "target_remainder {} out of range for modulus {}", target_remainder, modulus));
    }

    // Populate excluded remainders
    this->power_sum_excluded_remainders.assign(modulus, false);
    for (int remainder : power_sum_excluded_remainders) {
        if (remainder < 0 || remainder >= modulus) {
            throw std::invalid_argument(std::format(
                "remainder {} out of range for modulus {}", remainder, modulus));
        }
        this->power_sum_excluded_remainders[remainder] = true;
    }
}