#pragma once

#include <string>
#include <utility>
#include <vector>

// Forward declaration so we don't create circular include dependencies.
class Euler514Solver;

class Euler514SolverReport {
public:
    // Writes a single-row CSV summarizing solver's configuration, timings,
    // counters, and solutions to a timestamped file under solver.output_location.
    static void generate(const Euler514Solver& solver);

private:
    // Returns the CSV fields (name, value) for solver, in output column order.
    static std::vector<std::pair<std::string, std::string>> get_fields(
        const Euler514Solver& solver);
};