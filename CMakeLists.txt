cmake_minimum_required(VERSION 3.16)
project(Euler514 LANGUAGES CXX)

# ---------------------------
# Platform support
# ---------------------------
# ips4o (vendored below) does not compile on Windows per its own
# documentation, and the compiler flags used throughout this file are
# GCC/Clang-specific, so fail fast with a clear message rather than letting a
# Windows build hit a wall of unrelated errors deep in a third-party header.
# macOS isn't known to be broken, just untested, so it only gets a warning.
if(CMAKE_SYSTEM_NAME STREQUAL "Windows")
    message(FATAL_ERROR "This project does not support Windows (its ips4o dependency does not compile there).  Use Linux, or a Linux VM/WSL.")
elseif(NOT CMAKE_SYSTEM_NAME STREQUAL "Linux")
    message(WARNING "This project has only been tested on Linux (detected: ${CMAKE_SYSTEM_NAME}).  It may not build or behave correctly here.")
endif()

# ---------------------------
# C++ standard
# ---------------------------
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# ---------------------------
# Build type
# ---------------------------
# A bare `cmake -S . -B build` leaves CMAKE_BUILD_TYPE empty, which adds no
# optimization flags at all (not even -O0).  Default to Release so a plain
# configure still produces a fast binary.
if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

# Debug remains buildable (e.g. to step through the solver in a debugger),
# but its timings aren't representative, so warn instead of blocking it.
if(CMAKE_BUILD_TYPE STREQUAL "Debug")
    message(WARNING "Debug build: timings will not be representative.  Use Release for benchmarking and searching.")
endif()

# So a user's pasted CMake output is self-describing.
message(STATUS "Build type: ${CMAKE_BUILD_TYPE}")
message(STATUS "C++ compiler: ${CMAKE_CXX_COMPILER_ID}")
message(STATUS "Compiler version: ${CMAKE_CXX_COMPILER_VERSION}")

# ---------------------------
# Source discovery
# ---------------------------
# Globbed rather than listed explicitly, since the project has no fixed file
# list by convention.  CONFIGURE_DEPENDS re-runs this glob on the next build
# whenever files are added or removed, so a manual reconfigure isn't needed.
file(GLOB_RECURSE SOURCES
    CONFIGURE_DEPENDS
    "${CMAKE_CURRENT_SOURCE_DIR}/*.cpp"
    "${CMAKE_CURRENT_SOURCE_DIR}/*.h"
    "${CMAKE_CURRENT_SOURCE_DIR}/*.hpp"
)

# Exclude any build directory's own output (matched generically by
# "/CMakeFiles/", rather than just ${CMAKE_BINARY_DIR}, so this doesn't break
# if a second/differently-named build directory also exists under the source
# tree) and the vendored ips4o submodule (third-party code, not ours; ips4o
# alone has 20+ headers nested under this source tree that the glob above
# would otherwise pick up).
list(FILTER SOURCES EXCLUDE REGEX "/CMakeFiles/")
list(FILTER SOURCES EXCLUDE REGEX "${CMAKE_CURRENT_SOURCE_DIR}/third_party/.*")

list(LENGTH SOURCES SOURCES_LENGTH)
message(STATUS "Found ${SOURCES_LENGTH} source files across all subdirectories.")

if(NOT SOURCES)
    message(FATAL_ERROR "No source files found! Check your directory structure.")
endif()

# ---------------------------
# Executable
# ---------------------------
add_executable(Euler514 ${SOURCES})

# ---------------------------
# Compiler flags
# ---------------------------
# -march=native tunes for whatever CPU does the build, so a user building
# from source gets the best instructions available on their machine.  The
# resulting binary is tied to the machine it was built on; rebuild after
# moving hardware.
#
# Note: this differs from how the paper's own computations were run.  Those
# used a fixed -march=x86-64-v3 in order to produce a single binary runnable
# on all instance types used by the paper's computation.
#
# Applied via target_compile_options scoped to Release with a generator
# expression, rather than by setting CMAKE_CXX_FLAGS_RELEASE: CMake's own
# GNU/Clang default for that variable is already "-O3 -DNDEBUG", and
# overwriting it would silently discard a user's own
# -DCMAKE_CXX_FLAGS_RELEASE=... if they passed one at configure time.
target_compile_options(Euler514 PRIVATE $<$<CONFIG:Release>:-march=native>)

# ---------------------------
# Warnings
# ---------------------------
# -Wpedantic is deliberately not included: it primarily flags the GCC
# extension __int128, which is load-bearing throughout this codebase's
# 128-bit arithmetic, not a bug.
target_compile_options(Euler514 PRIVATE
    -Wall
    -Wextra
    -Wshadow=compatible-local
    -Wold-style-cast
    -Wuseless-cast
    -Wnull-dereference
    -Wdouble-promotion
    -Wduplicated-cond
    -Wduplicated-branches
    -Wlogical-op
    -Wcast-align
    -Wnon-virtual-dtor
)

# ---------------------------
# Includes & libraries
# ---------------------------
# ips4o is vendored as a git submodule (not fetched at build time or copied
# into the repo), so it's reproducible without network access during the
# build; this check catches a user who forgot to init it, with a clear
# fix instead of a cryptic missing-header compile error.
if(NOT EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/third_party/ips4o/include/ips4o.hpp")
    message(FATAL_ERROR "ips4o submodule not found.  Run: git submodule update --init --recursive")
endif()

target_include_directories(Euler514 PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}   # project root, for root-relative includes, e.g. "results/Foo.h"
)

# SYSTEM suppresses our own warning flags for ips4o's headers, since it's
# third-party code we don't control and can't fix warnings in.
target_include_directories(Euler514 SYSTEM PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/third_party/ips4o/include
)

# OpenMP parallelizes the solvers via #pragma omp.
find_package(OpenMP REQUIRED)
target_link_libraries(Euler514 PRIVATE OpenMP::OpenMP_CXX)

# TBB is required by ips4o's parallel sort.  Unlike ips4o, it's expected to
# already be installed as a system package (e.g. libtbb-dev on Debian/Ubuntu,
# see README) rather than vendored, since it's a much larger dependency.
find_package(TBB REQUIRED)
target_link_libraries(Euler514 PRIVATE TBB::tbb)

# Needed for __int128 atomics used by the OpenMP-parallel solver logic.
# Linux-only: -latomic isn't guaranteed to exist, or be needed the same way,
# on other platforms (e.g.  Apple Clang on macOS builds this in already).
if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
    target_link_libraries(Euler514 PRIVATE atomic)
endif()

# ---------------------------
# Export compile commands
# ---------------------------
# Lets IDEs/language servers (e.g. clangd) resolve this project's include
# paths and compiler flags correctly.
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
