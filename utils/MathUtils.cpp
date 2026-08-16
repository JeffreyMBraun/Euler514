#include "utils/MathUtils.h"

#include <cassert>
#include <cstddef>
#include <limits>
#include <utility>

__int128 MathUtils::power(__int128 value, int exponent) {
    assert(exponent >= 0 && "Exponent must be non-negative");

    __int128 return_value = 1;
    for (int i = 0; i < exponent; i++) {
        return_value *= value;
    }

    return return_value;
}

unsigned __int128 MathUtils::abs(__int128 x) {
    return (x < 0) ? -static_cast<unsigned __int128>(x) : static_cast<unsigned __int128>(x);
}

// gcd of all terms (magnitude-based, always non-negative).
// Returns 0 for an empty input.
__int128 MathUtils::gcd(const std::vector<__int128>& terms) {
    if (terms.empty()) return 0;

    unsigned __int128 current_gcd = abs(terms[0]);
    for (size_t i = 1; i < terms.size(); ++i) {
        unsigned __int128 b = abs(terms[i]);
        while (b != 0) {
            current_gcd %= b;
            std::swap(current_gcd, b);
        }
    }

    return static_cast<__int128>(current_gcd);
}

// Always returns a value in [0, modulus)
int MathUtils::mod(__int128 value, int modulus) {
    assert(modulus > 0 && "Modulus must be positive");

    int r = static_cast<int>(value % modulus);
    if (r < 0) {
        r += modulus;
    }

    return r;
}

// Test whether x -> x^exponent (mod modulus) is injective, i.e. no two
// different values of x in [0, modulus) give the same result mod modulus.
bool MathUtils::is_injective_power_map(int modulus, int exponent) {
    std::vector<bool> seen(modulus, false);
    for (int x = 0; x < modulus; x++) {
        int r = MathUtils::mod(MathUtils::power(x, exponent), modulus);
        if (seen[r]) {
            return false;
        }
        seen[r] = true;
    }
    return true;
}

bool MathUtils::would_overflow_int128(int64_t base, int exp) {
    assert(exp >= 0 && "Exponent must be non-negative");

    unsigned __int128 abs_base = abs(static_cast<__int128>(base));

    // Zero base cannot overflow
    if (abs_base == 0) {
        return false;
    }

    constexpr unsigned __int128 kMax =
        static_cast<unsigned __int128>(std::numeric_limits<__int128>::max());
    unsigned __int128 result = 1;

    for (int i = 0; i < exp; ++i) {
        // Check whether result * abs_base would overflow before multiplying.
        // result > kMax / abs_base  <=>  result * abs_base > kMax.
        if (result > kMax / abs_base) {
            return true;
        }
        result *= abs_base;
    }
    return false;
}

bool MathUtils::would_overflow_int128(int64_t coefficient, int64_t base, int exp) {
    unsigned __int128 abs_coefficient = abs(static_cast<__int128>(coefficient));

    // A zero coefficient always yields zero
    if (abs_coefficient == 0) return false;

    if (would_overflow_int128(base, exp)) {
        return true;
    }

    // base^exp is known safe here, so compute it directly (no overflow risk) and
    // check whether multiplying by coefficient overflows.
    unsigned __int128 power_result = abs(power(base, exp));

    constexpr unsigned __int128 kMax =
        static_cast<unsigned __int128>(std::numeric_limits<__int128>::max());
    return power_result > kMax / abs_coefficient;
}