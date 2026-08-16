#pragma once

#include <cstdint>
#include <vector>

// One modular constraint used to prune the search in Euler514Solver: a candidate e
// is only considered if e^power is congruent to target_remainder (mod modulus),
// and a candidate pairwise sum a^power + b^power is only considered if its residue
// (mod modulus) is not in power_sum_excluded_remainders.  Instances are generated
// by ModularResidueReachabilityAnalyzer and stored in ResidueClassFilterData.
class ResidueClassFilter {
public:
    int modulus;
    // Required residue of e^power (mod modulus) for this filter to admit e
    int target_remainder;

    // power_sum_excluded_remainders[r] is true iff residue r mod modulus is
    // excluded from consideration by this filter.  A plain vector<uint8_t> rather than
    // vector<bool>: vector<bool>'s bit-packing saves memory that's irrelevant at these
    // small moduli, while its bit-extraction on every access costs more than a plain
    // byte load in this hot loop.
    std::vector<std::uint8_t> power_sum_excluded_remainders;

    ResidueClassFilter(int modulus, int target_remainder,
                       const std::vector<int>& power_sum_excluded_remainders);
};