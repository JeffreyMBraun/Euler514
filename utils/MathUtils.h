#pragma once

#include <cstdint>
#include <vector>

class MathUtils {
public:
    // Returned as unsigned to correctly represent the case value == INT128_MIN,
    // whose magnitude overflows signed __int128.
    static unsigned __int128 abs(__int128 value);
    static __int128 power(__int128 value, int exponent);
    static __int128 gcd(const std::vector<__int128>& terms);
    static int mod(__int128 value, int modulus);
    static bool is_injective_power_map(int modulus, int exponent);

    // Returns true if base^exp would exceed the max value representable in a signed __int128.
    static bool would_overflow_int128(int64_t base, int exp);

    // Returns true if coefficient * (base^exp) would exceed the max value representable
    // in a signed __int128.
    static bool would_overflow_int128(int64_t coefficient, int64_t base, int exp);

    // Compute the Cartesian product of the given sets.
    // If any input set is empty, the result is empty.
    template <typename T>
    static std::vector<std::vector<T>> cartesian_product(const std::vector<std::vector<T>>& sets) {
        std::vector<std::vector<T>> result = {{}};

        for (const auto& set : sets) {
            if (set.empty()) {
                return {};
            }

            std::vector<std::vector<T>> temp_result;
            temp_result.reserve(result.size() * set.size());

            for (const auto& existing_combination : result) {
                for (const auto& element : set) {
                    auto new_combination = existing_combination;
                    new_combination.push_back(element);
                    temp_result.push_back(std::move(new_combination));
                }
            }
            result = std::move(temp_result);
        }

        return result;
    }
};