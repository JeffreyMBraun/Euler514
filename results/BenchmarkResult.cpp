#include "results/BenchmarkResult.h"

#include <string>
#include <vector>

#include "results/SolverCounters.h"
#include "results/SolverSolutions.h"
#include "results/SolverTimings.h"
#include "utils/StringUtils.h"

std::string BenchmarkResult::get_status_report() const {
    std::string status_report;

    status_report += "  Millis total: " + std::to_string(timings.total) + "\n\n";
    status_report += "  Number of iterations: " + std::to_string(counters.iterations) + "\n";
    status_report +=
        "  Number of e values evaluated: " + std::to_string(counters.targets_evaluated) + "\n\n";
    status_report +=
        "  Solutions found: " + StringUtils::to_delimited_string(solutions.unclassifieds, " ") +
        "\n\n\n";

    return status_report;
}