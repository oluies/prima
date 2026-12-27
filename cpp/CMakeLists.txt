# Prima's core in C++, built the way DuckDB 2.0 builds (checked against duckdb v2.0.1): the
# same CMake floor and standard settings, compiler launcher detection, sanitizer and assertion
# switches, and a Makefile wrapper with the same targets.
cmake_minimum_required(VERSION 3.14...3.29)

project(Prima LANGUAGES CXX)

set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

set(CMAKE_CXX_STANDARD
    17
    CACHE STRING "C++ standard")
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT DEFINED CMAKE_CXX_COMPILER_LAUNCHER)
  find_program(COMPILER_LAUNCHER NAMES ccache sccache)
  if(COMPILER_LAUNCHER)
    message(STATUS "Using ${COMPILER_LAUNCHER} as C++ compiler launcher")
    set(CMAKE_CXX_COMPILER_LAUNCHER
        "${COMPILER_LAUNCHER}"
        CACHE STRING "" FORCE)
  endif()
endif()

option(ENABLE_SANITIZER "Enable address sanitizer." TRUE)
option(ENABLE_UBSAN "Enable undefined behavior sanitizer." TRUE)
option(RELEASE_SANITIZER "Enable address sanitizer in release mode." FALSE)
option(FORCE_ASSERT "Enable checking of assertions, even in release mode" FALSE)
# On by default here, unlike DuckDB: the port is small enough to hold to zero warnings always.
option(TREAT_WARNINGS_AS_ERRORS "Treat warnings as errors" TRUE)
option(PRIMA_HIGHS "Build prima_highs, the HiGHS backend. Needs HiGHS installed." FALSE)
option(
  CLANG_TIDY
  "Configure for clang-tidy: export compile commands for the library alone, no tests."
  FALSE)

if(MSVC)
  message(FATAL_ERROR "The bit-for-bit floating-point contract is only set up for GCC and Clang")
endif()

# As DuckDB: the sanitizers go on debug builds, or on every build when assertions are forced
# (relassert) or a release sanitizer is asked for.
set(PRIMA_SANITIZE_FLAGS "")
if(ENABLE_SANITIZER)
  set(PRIMA_SANITIZE_FLAGS "${PRIMA_SANITIZE_FLAGS} -fsanitize=address")
endif()
if(ENABLE_UBSAN)
  set(PRIMA_SANITIZE_FLAGS
      "${PRIMA_SANITIZE_FLAGS} -fsanitize=undefined -fno-sanitize-recover=all")
endif()
if(NOT CLANG_TIDY AND NOT PRIMA_SANITIZE_FLAGS STREQUAL "")
  if(FORCE_ASSERT OR RELEASE_SANITIZER)
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${PRIMA_SANITIZE_FLAGS}")
    set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} ${PRIMA_SANITIZE_FLAGS}")
  else()
    set(CMAKE_CXX_FLAGS_DEBUG "${CMAKE_CXX_FLAGS_DEBUG} ${PRIMA_SANITIZE_FLAGS}")
    set(CMAKE_EXE_LINKER_FLAGS_DEBUG
        "${CMAKE_EXE_LINKER_FLAGS_DEBUG} ${PRIMA_SANITIZE_FLAGS}")
  endif()
endif()

if(FORCE_ASSERT)
  set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -DPRIMA_FORCE_ASSERT")
endif()

set(CMAKE_CXX_FLAGS_DEBUG "${CMAKE_CXX_FLAGS_DEBUG} -g -O0 -DDEBUG")
set(CMAKE_CXX_FLAGS_RELEASE "${CMAKE_CXX_FLAGS_RELEASE} -O3 -DNDEBUG")

# The floating-point contract, for every target: IEEE double arithmetic in source order. No
# fused multiply-add (Clang contracts a*b+c by default on arm64, which changes the last bit),
# no fast-math reassociation. Bit-for-bit agreement with the Scala and Rust results depends on
# this; the conformance tests prove it rather than assume it.
add_compile_options(-ffp-contract=off -fno-fast-math)

set(PRIMA_WARNINGS -Wall -Wextra -Wpedantic)
if(TREAT_WARNINGS_AS_ERRORS)
  list(APPEND PRIMA_WARNINGS -Werror)
endif()

add_library(
  prima STATIC
  src/assert.cpp
  src/certificates.cpp
  src/kernels.cpp
  src/kkt.cpp
  src/mps.cpp
  src/pdhg.cpp
  src/presolve.cpp
  src/problem.cpp
  src/reproducible.cpp
  src/scaling.cpp
  src/solve_status.cpp
  src/sparse.cpp)
target_include_directories(prima PUBLIC src/include)
target_include_directories(prima PRIVATE src)
# The library itself has no exceptions at all (MISRA.md): failures are returned as Status or
# Expected. It is held to stricter conversion warnings than the tests, which include
# third-party headers.
set(PRIMA_LIBRARY_OPTIONS
    ${PRIMA_WARNINGS}
    -fno-exceptions
    -Wconversion
    -Wsign-conversion
    -Wshadow
    -Wold-style-cast
    -Wcast-qual
    -Wundef
    -Wdouble-promotion
    -Wimplicit-fallthrough
    -Wnon-virtual-dtor
    -Woverloaded-virtual
    -Wzero-as-null-pointer-constant
    -Wmissing-declarations
    -Wunreachable-code)
target_compile_options(prima PRIVATE ${PRIMA_LIBRARY_OPTIONS})

# HiGHS behind Prima's types (prima/highs.hpp), in a library of its own so that `prima` never
# depends on it. It takes the HiGHS that is installed: Homebrew's `highs`, or a release from
# https://github.com/ERGO-Code/HiGHS/releases with CMAKE_PREFIX_PATH naming where it is.
if(PRIMA_HIGHS)
  find_package(highs REQUIRED CONFIG)
  add_library(prima_highs STATIC src/highs.cpp)
  target_link_libraries(
    prima_highs
    PUBLIC prima
    PRIVATE highs::highs)
  target_compile_options(prima_highs PRIVATE ${PRIMA_LIBRARY_OPTIONS})
endif()

if(NOT CLANG_TIDY)
  add_subdirectory(test)
endif()
