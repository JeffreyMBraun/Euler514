#include "utils/StringUtils.h"

#include <algorithm>

#include "utils/MathUtils.h"

// Converts n to its base-10 string representation.
// Needed because std::to_string does not support __int128.
std::string StringUtils::to_string(__int128 n) {
    if (n == 0) {
        return "0";
    }

    bool negative = n < 0;
    unsigned __int128 magnitude = MathUtils::abs(n);

    std::string s;
    while (magnitude > 0) {
        s += static_cast<char>('0' + magnitude % 10);
        magnitude /= 10;
    }
    if (negative) {
        s += '-';
    }
    std::reverse(s.begin(), s.end());

    return s;
}

std::string StringUtils::optional_to_string(const std::optional<std::string>& value) {
    return value.value_or("");
}