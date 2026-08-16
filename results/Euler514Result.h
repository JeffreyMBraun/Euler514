#pragma once

#include <string>

#include "results/SolverCounters.h"
#include "results/SolverSolutions.h"
#include "results/SolverTimings.h"

class Euler514Result {
public:
    Euler514Result() = default;

    // Returns a summary of the solver run.
    std::string get_status_report() const;

    SolverTimings timings;
    SolverCounters counters;
    SolverSolutions solutions;
};