#pragma once

#include <string>

#include "results/SolverCounters.h"
#include "results/SolverSolutions.h"
#include "results/SolverTimings.h"

class BenchmarkResult {
public:
    BenchmarkResult() = default;

    // Returns a summary of the solver run.
    std::string get_status_report() const;

    SolverTimings timings;
    SolverCounters counters;
    SolverSolutions solutions;
};