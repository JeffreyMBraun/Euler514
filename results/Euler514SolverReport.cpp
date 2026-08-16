#include "results/Euler514SolverReport.h"

#include <fstream>
#include <optional>
#include <stdexcept>

#include "engine/solvers/Euler514Solver/Euler514Solver.h"
#include "results/Euler514Result.h"
#include "results/SolverCounters.h"
#include "results/SolverSolutions.h"
#include "results/SolverTimings.h"
#include "utils/StringUtils.h"
#include "utils/TimeUtils.h"

std::vector<std::pair<std::string, std::string>> Euler514SolverReport::get_fields(
    const Euler514Solver& solver) {
    // res_filter_range_begin defaults to 1 (the natural starting value for this
    // range) when unset.
    int range_begin = solver.res_filter_range_begin.value_or(1);

    return {
        {"time", TimeUtils::format_utc_timestamp(solver.constructed_at,
                                                 TimeUtils::TimestampFormat::FileInternal)},
        {"power", std::to_string(solver.power)},
        {"left_side_terms", std::to_string(solver.left_side_terms)},
        {"include_neg", solver.allow_negative_terms ? "true" : "false"},
        {"min", std::to_string(solver.min)},
        {"max", std::to_string(solver.max)},
        {"partition_mod", StringUtils::optional_to_string(solver.config.partition_mod)},
        {"partition_rem1", StringUtils::optional_to_string(solver.config.partition_rem1)},
        {"partition_rem2", StringUtils::optional_to_string(solver.config.partition_rem2)},
        {"eval_partitions", StringUtils::optional_to_string(solver.config.eval_partitions)},
        {"res_filter_moduli", StringUtils::to_delimited_string(solver.res_filter_moduli, " ")},
        {"res_filter_combinations", std::to_string(solver.res_filter_total_comb_num)},
        {"res_filter_range_begin", std::to_string(range_begin)},
        // Reports progress (the combination reached so far), not config.res_filter_range_end.
        {"res_filter_range_end", std::to_string(solver.res_filter_current_comb_num)},
        {"unique_solutions",
         StringUtils::to_delimited_string(solver.result.solutions.uniques, " ")},
        {"num_known_duplicate_solutions",
         std::to_string(solver.result.solutions.known_duplicates.size())},
        {"targets_evaluated", std::to_string(solver.result.counters.targets_evaluated)},
        {"iterations", std::to_string(solver.result.counters.iterations)},
        {"powers_ms", std::to_string(solver.result.timings.powers)},
        {"power_sums_ms", std::to_string(solver.result.timings.sums)},
        {"sort_ms", std::to_string(solver.result.timings.sort)},
        {"init_eval_ms", std::to_string(solver.result.timings.init_eval)},
        {"diff_encoding_ms", std::to_string(solver.result.timings.diff_encoding)},
        {"eval_ms", std::to_string(solver.result.timings.eval)},
        {"total_ms", std::to_string(solver.result.timings.total)},
        {"solver_version", solver.solver_version},
        {"instance_type", StringUtils::optional_to_string(solver.instance_type)},
    };
}

void Euler514SolverReport::generate(const Euler514Solver& solver) {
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