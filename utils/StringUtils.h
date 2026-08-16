#pragma once

#include <optional>
#include <sstream>
#include <string>

class StringUtils {
public:
    static std::string to_string(__int128 n);

    template <typename Container>
    static std::string to_delimited_string(const Container& c, const std::string& delimiter);

    // Converts an optional value to its string representation, or "" if empty.
    // A dedicated std::string overload is needed because std::to_string has
    // no overload for std::string
    template <typename T>
    static std::string optional_to_string(const std::optional<T>& value);

    static std::string optional_to_string(const std::optional<std::string>& value);
};

// Joins the elements of any container into a single string, separated
// by delimiter.  Returns "" for an empty container.
// Elements must support operator <<.
template <typename Container>
std::string StringUtils::to_delimited_string(const Container& c, const std::string& delimiter) {
    auto it = std::begin(c);
    auto end = std::end(c);
    if (it == end) {
        return "";
    }

    std::stringstream ss;
    ss << *it;
    for (++it; it != end; ++it) {
        ss << delimiter << *it;
    }
    return ss.str();
}

template <typename T>
std::string StringUtils::optional_to_string(const std::optional<T>& value) {
    return value.has_value() ? std::to_string(*value) : "";
}