#include "results/Euler514Result.h"

#include <string>
#include <vector>

#include "results/SolverCounters.h"
#include "results/SolverSolutions.h"
#include "results/SolverTimings.h"
#include "utils/StringUtils.h"

std::string Euler514Result::get_status_report() const {
    std::string status_report = "\nFinal results\n\n";

    status_report += "  Millis getting powers: " + std::to_string(timings.powers) + "\n";
    status_report += "  Millis getting power sums: " + std::to_string(timings.sums) + "\n";
    status_report += "  Millis sorting power sums: " + std::to_string(timings.sort) + "\n";
    status_report +=
        "  Millis initializing evaluation: " + std::to_string(timings.init_eval) + "\n";
    status_report +=
        "  Millis difference encoding: " + std::to_string(timings.diff_encoding) + "\n";
    status_report += "  Millis evaluating: " + std::to_string(timings.eval) + "\n";
    status_report += "  Millis total: " + std::to_string(timings.total) + "\n\n";
    status_report += "  Number of iterations: " + std::to_string(counters.iterations) + "\n";
    status_report +=
        "  Number of e values evaluated: " + std::to_string(counters.targets_evaluated) + "\n\n";
    status_report +=
        "  Unique solutions found: " + StringUtils::to_delimited_string(solutions.uniques, " ") +
        "\n";
    status_report += "  Number of known duplicate solutions found: " +
                     std::to_string(solutions.known_duplicates.size()) + "\n\n";

    return status_report;
}