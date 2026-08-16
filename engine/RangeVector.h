#pragma once

#include <cassert>
#include <cstddef>
#include <stdexcept>
#include <vector>

// Vector indexed over an integer range [min_index, max_index].
// Internally stored as a 0-based array with offset = -min_index.
// Supports direct indexing (including negative indices) without hashing.
template <typename T>
class RangeVector {
private:
    std::vector<T> data;
    const int offset;

public:
    // Constructs a RangeVector covering [min_index, max_index] (inclusive).
    // Requires max_index >= min_index, which is checked for before allocating memory.
    RangeVector(int min_index, int max_index)
        : data(min_index <= max_index
                   ? static_cast<size_t>(max_index - min_index + 1)
                   : throw std::invalid_argument("max_index must be >= min_index")),
          offset(-min_index) {}

    T& operator[](int i) {
        assert(i + offset >= 0 && static_cast<size_t>(i + offset) < data.size());
        return data[i + offset];
    }

    const T& operator[](int i) const {
        assert(i + offset >= 0 && static_cast<size_t>(i + offset) < data.size());
        return data[i + offset];
    }

    size_t size() const { return data.size(); }
};
