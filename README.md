# Euler514

This repository contains the companion code needed to reproduce the results in
[The fourth known primitive solution to a^5 + b^5 + c^5 + d^5 = e^5](https://arxiv.org/abs/2603.05549)
by Jeffrey M. Braun.  It covers power-sum equations of the form
a^5 + b^5 + c^5 + d^5 = e^5 and related, and includes:

- `euler514solver` / `euler522solver`: the search solvers for each problem, with residue-class
  filtering and partitioning for large/distributed searches.
- `benchmarks`: three different strategies for the 514 solver (two-pointer, hash-based, priority-queue)
  for comparison.
- `dominance-ratio-solution-report` / `dominance-ratio-baseline`: the known-solution and Monte
  Carlo null-model dominance-ratio analysis referenced in the paper.
- `modular-residue-reachability-analyzer`: generates the residue-class filter data used by
  `euler514solver`.

All six are exposed as subcommands of a single `Euler514` executable; run it with `--help` for
full option documentation.

## Prerequisites

- Linux.  The code does not compile on Windows, and has not been tested on macOS.
- CMake 3.16+
- A C++20 compiler (built and tested with GCC 13)
- OpenMP
- TBB (e.g.  `apt install libtbb-dev` on Debian/Ubuntu)

The Release build compiles with `-march=native`, tuning the binary for the machine it's built on;
rebuild rather than copy the binary if you move to different hardware.  The paper's own computations
instead used a fixed `-march=x86-64-v3`, to produce a single binary that could run across the many
different instance types used for these computations.

## Getting the code

This repo uses a git submodule for its `ips4o` sorting dependency, so clone with submodules:

```
git clone --recurse-submodules https://github.com/JeffreyMBraun/Euler514.git
```

## Building

```
cmake -S . -B build
cmake --build build -j$(nproc)
```

This produces `build/Euler514`.

## Usage

```
./build/Euler514 --help
```

### euler514solver

Searches for solutions to a^power + b^power + c^power + d^power = e^power.  `--allow-negative-terms`,
`--min`, and `--max` are required; everything else is optional:

```
./build/Euler514 euler514solver --allow-negative-terms false --min 1 --max 1024
```

### euler522solver

Searches for solutions to a^power + b^power = c^power + d^power, or (with `--three-vs-one`)
a^power + b^power + c^power = d^power.  `--three-vs-one` and `--max` are required:

```
./build/Euler514 euler522solver --three-vs-one false --max 1024
```

### benchmarks

Runs all three search strategies (two-pointer, hash-based, priority-queue) for comparison:

```
./build/Euler514 benchmarks
```

### dominance-ratio-solution-report

Prints dominance-ratio reports for the known primitive solution sets (n=4,k=4) and (n=5,k=5):

```
./build/Euler514 dominance-ratio-solution-report
```

### dominance-ratio-baseline

Runs a Monte Carlo null model for (n=4,unsigned), (n=5,unsigned), and (n=5,signed), printing
each empirical CDF:

```
./build/Euler514 dominance-ratio-baseline
```

### modular-residue-reachability-analyzer

Runs the residue-reachability analysis over a range of moduli:

```
./build/Euler514 modular-residue-reachability-analyzer
```

## License

This project is licensed under the MIT License.  See [LICENSE](LICENSE).

`ips4o` (bundled as a git submodule under `third_party/ips4o`) is licensed separately under
BSD-2-Clause.  See `third_party/ips4o/LICENSE`.
