#include "results/Euler522SolverReport.h"

#include <fstream>
#include <optional>
#include <stdexcept>

#include "engine/solvers/Euler522Solver/Euler522Solver.h"
#include "results/Euler522Result.h"
#include "results/SolverCounters.h"
#include "results/SolverSolutions.h"
#include "results/SolverTimings.h"
#include "utils/StringUtils.h"
#include "utils/TimeUtils.h"

std::vector<std::pair<std::string, std::string>> Euler522SolverReport::get_fields(
    const Euler522Solver& solver) {
    return {
        {"time", TimeUtils::format_utc_timestamp(solver.constructed_at,
                                                 TimeUtils::TimestampFormat::FileInternal)},
        {"power", std::to_string(solver.power)},
        {"max", std::to_string(solver.max)},
        {"three_vs_one", solver.three_vs_one ? "true" : "false"},
        {"partition_mod", StringUtils::optional_to_string(solver.config.partition_mod)},
        {"partition_rem_begin", StringUtils::optional_to_string(solver.config.partition_rem_begin)},
        {"partition_rem_end", StringUtils::optional_to_string(solver.config.partition_rem_end)},
        {"solutions", StringUtils::to_delimited_string(solver.result.solutions.unclassifieds, " ")},
        {"iterations", std::to_string(solver.result.counters.iterations)},
        {"total_ms", std::to_string(solver.result.timings.total)},
        {"solver_version", solver.solver_version},
        {"instance_type", StringUtils::optional_to_string(solver.instance_type)},
    };
}

void Euler522SolverReport::generate(const Euler522Solver& solver) {
    if (!solver.output_location.has_value()) {
        throw std::runtime_error("generate() must only be called when output_location is set");
    }

    std::string output_file_name = TimeUtils::format_utc_timestamp(
        solver.constructed_at, TimeUtils::TimestampFormat::FileName);
    std::string output_path = *solver.output_location + "/" + output_file_name + ".csv";

    std::ofstream output_file(output_path);
    if (!output_file.is_open()) {
        throw std::runtime_error("Could not open output file for writing: " + output_path);
    }

    auto fields = get_fields(solver);

    std::vector<std::string> headers, values;
    for (const auto& [name, value] : fields) {
        headers.push_back(name);
        values.push_back(value);
    }

    output_file << StringUtils::to_delimited_string(headers, ",") << "\n";
    output_file << StringUtils::to_delimited_string(values, ",") << "\n";
}