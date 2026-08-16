#include "results/Euler522Result.h"

#include <string>
#include <vector>

#include "results/SolverCounters.h"
#include "results/SolverSolutions.h"
#include "results/SolverTimings.h"
#include "utils/StringUtils.h"

std::string Euler522Result::get_status_report() const {
    std::string status_report = "\n\nFinal results\n\n";

    status_report += "  Millis total: " + std::to_string(timings.total) + "\n\n";
    status_report += "  Number of iterations: " + std::to_string(counters.iterations) + "\n\n";
    status_report +=
        "  Solutions found: " + StringUtils::to_delimited_string(solutions.unclassifieds, " ") +
        "\n";

    return status_report;
}