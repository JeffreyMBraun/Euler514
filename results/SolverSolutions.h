#pragma once

#include <algorithm>
#include <cstdint>
#include <vector>

// A container for tracking discovered solutions
struct SolverSolutions {
    // e values classified by Euler514Solver as new solutions (i.e. not a
    // multiple of a known smaller primitive solution)
    std::vector<int64_t> uniques;
    // e values classified by Euler514Solver as imprimitive multiples of a known
    // primitive solution; see Euler514Solver::is_known_imprimitive_duplicate
    std::vector<int64_t> known_duplicates;
    // e values for discovered matches with no primitivity classification applied;
    // used by callers which do not classify solutions as uniques/known_duplicates.
    std::vector<int64_t> unclassifieds;

    // Clears all recorded solutions
    void reset() {
        uniques.clear();
        known_duplicates.clear();
        unclassifieds.clear();
    }

    // Adds other's solutions into this one (e.g.  merging thread-local solutions
    // into a shared total).
    void accumulate(const SolverSolutions& other) {
        uniques.insert(uniques.end(), other.uniques.begin(), other.uniques.end());
        known_duplicates.insert(known_duplicates.end(), other.known_duplicates.begin(),
                                other.known_duplicates.end());
        unclassifieds.insert(unclassifieds.end(), other.unclassifieds.begin(),
                             other.unclassifieds.end());
    }

    // Sorts solutions for deterministic reporting in multi-threaded contexts,
    // where solutions are not discovered in deterministic order
    void sort() {
        std::sort(uniques.begin(), uniques.end());
        std::sort(known_duplicates.begin(), known_duplicates.end());
        std::sort(unclassifieds.begin(), unclassifieds.end());
    }
};