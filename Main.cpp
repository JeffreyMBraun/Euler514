#include <cstddef>
#include <cstdint>
#include <exception>
#include <iostream>
#include <map>
#include <optional>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>

#include "analysis/DominanceRatioBaseline.h"
#include "analysis/DominanceRatioSolutionReport.h"
#include "analysis/ModularResidueReachabilityAnalyzer.h"
#include "benchmarks/HashBased514Benchmark.h"
#include "benchmarks/PriorityQueue514Benchmark.h"
#include "benchmarks/TwoPointer514Benchmark.h"
#include "engine/solvers/Euler514Solver/Euler514Solver.h"
#include "engine/solvers/Euler522Solver/Euler522Solver.h"
#include "results/BenchmarkResult.h"
#include "results/Euler514Result.h"
#include "results/Euler522Result.h"

namespace {

// A simple "--flag value" / "--flag=value" parser for the solver subcommands.
class ArgMap {
public:
    static ArgMap parse(int argc, char** argv, int start) {
        ArgMap args;
        for (int i = start; i < argc; i++) {
            std::string arg = argv[i];
            if (arg.rfind("--", 0) != 0) {
                throw std::invalid_argument("Unexpected argument '" + arg +
                                            "' (expected --flag value)");
            }
            std::string key = arg.substr(2);
            auto eq = key.find('=');
            if (eq != std::string::npos) {
                args.values[key.substr(0, eq)] = key.substr(eq + 1);
            } else {
                if (i + 1 >= argc) {
                    throw std::invalid_argument("Missing value for --" + key);
                }
                args.values[key] = argv[++i];
            }
        }
        return args;
    }

    // Required: throws if --key was not passed.
    int get_int(const std::string& key) const {
        queried_keys.insert(key);
        auto it = values.find(key);
        if (it == values.end()) {
            throw std::invalid_argument("Missing required argument: --" + key);
        }
        return parse_int(key, it->second);
    }

    int get_int(const std::string& key, int default_value) const {
        queried_keys.insert(key);
        auto it = values.find(key);
        return it != values.end() ? parse_int(key, it->second) : default_value;
    }

    std::optional<int> get_optional_int(const std::string& key) const {
        queried_keys.insert(key);
        auto it = values.find(key);
        if (it == values.end()) {
            return std::nullopt;
        }
        return parse_int(key, it->second);
    }

    // Required: throws if --key was not passed.
    bool get_bool(const std::string& key) const {
        queried_keys.insert(key);
        auto it = values.find(key);
        if (it == values.end()) {
            throw std::invalid_argument("Missing required argument: --" + key);
        }
        return parse_bool(key, it->second);
    }

    bool get_bool(const std::string& key, bool default_value) const {
        queried_keys.insert(key);
        auto it = values.find(key);
        if (it == values.end()) {
            return default_value;
        }
        return parse_bool(key, it->second);
    }

    std::optional<std::string> get_optional_string(const std::string& key) const {
        queried_keys.insert(key);
        auto it = values.find(key);
        if (it == values.end()) {
            return std::nullopt;
        }
        return it->second;
    }

    std::set<int> get_int_set(const std::string& key) const {
        queried_keys.insert(key);
        std::set<int> result;
        auto it = values.find(key);
        if (it == values.end()) {
            return result;
        }
        std::stringstream ss(it->second);
        std::string token;
        while (std::getline(ss, token, ',')) {
            if (!token.empty()) {
                result.insert(parse_int(key, token));
            }
        }
        return result;
    }

    // Throws if any --flag actually passed on the command line was never queried
    // by one of the get_* methods above (e.g.  a misspelled or malformed flag
    // name).  Call once, after every expected get_*() call has been made.
    void check_no_unrecognized_args() const {
        for (const auto& [key, value] : values) {
            if (!queried_keys.count(key)) {
                throw std::invalid_argument("Unrecognized argument: --" + key);
            }
        }
    }

private:
    static bool parse_bool(const std::string& key, const std::string& value) {
        if (value == "true") {
            return true;
        }
        if (value == "false") {
            return false;
        }
        throw std::invalid_argument("Invalid boolean value for --" + key + ": '" + value +
                                    "' (expected 'true' or 'false')");
    }

    // Requires the entire string to be a valid integer; unlike a bare std::stoi
    // call, this rejects trailing garbage (e.g.  "100abc") instead of silently
    // parsing just the numeric prefix.
    static int parse_int(const std::string& key, const std::string& value) {
        size_t chars_consumed = 0;
        try {
            int result = std::stoi(value, &chars_consumed);
            if (chars_consumed == value.size()) {
                return result;
            }
        } catch (const std::exception&) {
            // Falls through to the throw below.
        }
        throw std::invalid_argument("Invalid integer value for --" + key + ": '" + value + "'");
    }

    std::map<std::string, std::string> values;
    mutable std::set<std::string> queried_keys;
};

void print_usage(std::ostream& out, const std::string& program_name) {
    out << "Usage: " << program_name
        << " <command> [options]\n"
           "\n"
           "Commands:\n"
           "  euler514solver [options]\n"
           "      Searches for solutions to a^power + b^power + c^power + d^power = e^power.\n"
           "      Required options:\n"
           "        --allow-negative-terms <bool>\n"
           "        --min <int>\n"
           "        --max <int>\n"
           "      Optional options:\n"
           "        --power <int>                        (default: 5)\n"
           "        --eval-partitions <int>              (default: unset, splits each e's "
           "evaluation across threads)\n"
           "        --max-threads <int>                  (default: unset, uses all available "
           "cores)\n"
           "        --partition-mod <int>                (default: unset, the modulus for "
           "partitioning the search;\n"
           "                                                       see partition-rem1/2)\n"
           "        --partition-rem1 <int>               (default: unset, this run's residue, "
           "with partition-rem2)\n"
           "        --partition-rem2 <int>               (default: unset, this run's residue, "
           "with partition-rem1)\n"
           "        --res-filter-moduli <comma ints>     (default: empty, e.g. 11,25,31,41,61)\n"
           "        --res-filter-range-begin <int>       (default: unset, this run's slice of "
           "the\n"
           "                                                       res-filter-moduli "
           "combinations)\n"
           "        --res-filter-range-end <int>         (default: unset, this run's slice of "
           "the\n"
           "                                                       res-filter-moduli "
           "combinations)\n"
           "        --output-location <directory>        (default: unset, disables CSV output;\n"
           "                                                       writes a timestamped file "
           "here)\n"
           "        --instance-type <string>             (default: unset, recorded in CSV "
           "output)\n"
           "\n"
           "  euler522solver [options]\n"
           "      Searches for solutions to a^power + b^power = c^power + d^power.\n"
           "      Required options:\n"
           "        --three-vs-one <bool>\n"
           "        --max <int>\n"
           "      Optional options:\n"
           "        --power <int>                        (default: 5)\n"
           "        --max-threads <int>                  (default: unset, uses all available "
           "cores)\n"
           "        --partition-mod <int>                (default: unset, the modulus for "
           "partitioning the search;\n"
           "                                                       see partition-rem-begin/end)\n"
           "        --partition-rem-begin <int>          (default: unset, this run's residue "
           "range,\n"
           "                                                       with partition-rem-end)\n"
           "        --partition-rem-end <int>            (default: unset, this run's residue "
           "range,\n"
           "                                                       with partition-rem-begin)\n"
           "        --output-location <directory>        (default: unset, disables CSV output;\n"
           "                                                       writes a timestamped file "
           "here)\n"
           "        --instance-type <string>             (default: unset, recorded in CSV "
           "output)\n"
           "\n"
           "  benchmarks [options]\n"
           "      Runs three independent search strategies (two-pointer, hash-based,\n"
           "      and priority-queue) for comparison.\n"
           "      Optional options:\n"
           "        --power <int>                        (default: 5)\n"
           "        --min <int>                          (default: 1)\n"
           "        --max <int>                          (default: 1024)\n"
           "\n"
           "  dominance-ratio-solution-report\n"
           "      Prints dominance ratio reports for the known primitive solution\n"
           "      sets (n=4,k=4) and (n=5,k=5).\n"
           "\n"
           "  dominance-ratio-baseline [options]\n"
           "      Runs a Monte Carlo null model for (n=4,unsigned), (n=5,unsigned),\n"
           "      and (n=5,signed), printing the empirical CDF for each.\n"
           "      Optional options:\n"
           "        --trials <int>                       (default: 10000000)\n"
           "        --cdf-points <int>                   (default: 200)\n"
           "\n"
           "  modular-residue-reachability-analyzer [options]\n"
           "      Analyzes which residues are reachable as sums of two n-th-power\n"
           "      residues, for primes and prime powers over a range of moduli.\n"
           "      Optional options:\n"
           "        --power <int>                        (default: 5)\n"
           "        --min <int>                          (default: 1)\n"
           "        --max <int>                          (default: 100)\n";
}

void run_euler514solver(const ArgMap& args) {
    Euler514Config config;
    config.result = Euler514Result();
    config.power = args.get_int("power", 5);
    config.allow_negative_terms = args.get_bool("allow-negative-terms");
    config.min = args.get_int("min");
    config.max = args.get_int("max");
    config.eval_partitions = args.get_optional_int("eval-partitions");
    config.max_threads = args.get_optional_int("max-threads");
    config.partition_mod = args.get_optional_int("partition-mod");
    config.partition_rem1 = args.get_optional_int("partition-rem1");
    config.partition_rem2 = args.get_optional_int("partition-rem2");
    config.res_filter_moduli = args.get_int_set("res-filter-moduli");
    config.res_filter_range_begin = args.get_optional_int("res-filter-range-begin");
    config.res_filter_range_end = args.get_optional_int("res-filter-range-end");
    config.output_location = args.get_optional_string("output-location");
    config.instance_type = args.get_optional_string("instance-type");
    args.check_no_unrecognized_args();

    Euler514Solver solver(config);
    Euler514Result result = solver.get_result();
    std::cout << result.get_status_report() << "\n";
}

void run_euler522solver(const ArgMap& args) {
    Euler522ConfigV3 config;
    config.result = Euler522Result();
    config.power = args.get_int("power", 5);
    config.three_vs_one = args.get_bool("three-vs-one");
    config.max = args.get_int("max");
    config.max_threads = args.get_optional_int("max-threads");
    config.partition_mod = args.get_optional_int("partition-mod");
    config.partition_rem_begin = args.get_optional_int("partition-rem-begin");
    config.partition_rem_end = args.get_optional_int("partition-rem-end");
    config.output_location = args.get_optional_string("output-location");
    config.instance_type = args.get_optional_string("instance-type");
    args.check_no_unrecognized_args();

    Euler522Solver solver(config);
    Euler522Result result = solver.get_result();
    std::cout << result.get_status_report() << "\n";
}

void run_benchmarks(const ArgMap& args) {
    const int power = args.get_int("power", 5);
    const int min = args.get_int("min", 1);
    const int max = args.get_int("max", 1024);
    args.check_no_unrecognized_args();

    std::cout << "Two-pointer search (power=" << power << ", min=" << min << ", max=" << max
              << ")\n\n";
    std::cout << TwoPointer514Benchmark::run(power, min, max).get_status_report();

    std::cout << "Hash-based search (power=" << power << ", min=" << min << ", max=" << max
              << ")\n\n";
    std::cout << HashBased514Benchmark::run(power, min, max).get_status_report();

    std::cout << "Priority-queue search (power=" << power << ", min=" << min << ", max=" << max
              << ")\n\n";
    std::cout << PriorityQueue514Benchmark::run(power, min, max).get_status_report();
}

void run_dominance_ratio_solution_report() {
    DominanceRatioSolutionReport solution_report;
    solution_report.print(4, 4);
    solution_report.print(5, 5);
}

void run_dominance_ratio_baseline(const ArgMap& args) {
    const uint64_t trials = static_cast<uint64_t>(args.get_int("trials", 10000000));
    const int cdf_points = args.get_int("cdf-points", 200);
    args.check_no_unrecognized_args();

    DominanceRatioBaseline baseline(trials);

    DominanceRatioBaseline::print_cdf(baseline.run(4, 4, false), cdf_points);
    DominanceRatioBaseline::print_cdf(baseline.run(5, 5, false), cdf_points);
    DominanceRatioBaseline::print_cdf(baseline.run(5, 5, true), cdf_points);
}

void run_modular_residue_reachability_analyzer(const ArgMap& args) {
    const int power = args.get_int("power", 5);
    const int min = args.get_int("min", 1);
    const int max = args.get_int("max", 100);
    args.check_no_unrecognized_args();

    ModularResidueReachabilityAnalyzer analyzer(power);
    analyzer.analyze_range(min, max);
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 2) {
        print_usage(std::cerr, argv[0]);
        return 1;
    }

    std::string command = argv[1];

    if (command == "--help" || command == "-h" || command == "help") {
        print_usage(std::cout, argv[0]);
        return 0;
    }

    if (command != "euler514solver" && command != "euler522solver" && command != "benchmarks" &&
        command != "dominance-ratio-solution-report" && command != "dominance-ratio-baseline" &&
        command != "modular-residue-reachability-analyzer") {
        std::cerr << "Unknown command: " << command << "\n\n";
        print_usage(std::cerr, argv[0]);
        return 1;
    }

    try {
        std::cout << "\n";

        if (command == "euler514solver") {
            run_euler514solver(ArgMap::parse(argc, argv, 2));
        } else if (command == "euler522solver") {
            run_euler522solver(ArgMap::parse(argc, argv, 2));
        } else if (command == "benchmarks") {
            run_benchmarks(ArgMap::parse(argc, argv, 2));
        } else if (command == "dominance-ratio-solution-report") {
            run_dominance_ratio_solution_report();
        } else if (command == "dominance-ratio-baseline") {
            run_dominance_ratio_baseline(ArgMap::parse(argc, argv, 2));
        } else if (command == "modular-residue-reachability-analyzer") {
            run_modular_residue_reachability_analyzer(ArgMap::parse(argc, argv, 2));
        }
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n";
        return 1;
    }

    return 0;
}
