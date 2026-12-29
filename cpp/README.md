# Prima in C++

A port of Prima's LP core to C++17, held to the same answers as the Scala implementation and
the Rust port: `test/test_conformance.cpp` reads the fixtures in `../fixtures` and requires
Scala's results bit for bit. The model followed is the Rust port in `../rust/prima-core/src`,
function by function and in the same operation order.

```bash
make release && build/release/test/run
```

## What is ported

| Piece | Rust source | C++ | State |
| --- | --- | --- | --- |
| Sparse matrix: CSR from triplets, transpose, products, row and column norms, spectral norm bound | `sparse.rs` | `sparse.hpp` | done |
| `LpProblem` in canonical form, `FromCsr`, and `LpBuilder` with row expansions | `problem.rs` | `problem.hpp` | done |
| fdlibm `pow`, `hypot`, Java's `min`, `max` and `round` | `reproducible.rs` | `reproducible.hpp` | done |
| Ruiz and Pock-Chambolle scaling | `scaling.rs` | `scaling.hpp` | done |
| KKT evaluation | `kkt.rs` | `kkt.hpp` | done, Scala's KKT of Scala's vectors bit for bit |
| Farkas (primal infeasibility) and recession (unboundedness) certificates | `certificates.rs` | `certificates.hpp` | done |
| Restarted PDHG: step-size rule, restarts, primal weight, averages, certificates on the current and the average iterate, warm start, cancellation, time limit | `pdhg.rs`, `kernels.rs` (float64) | `pdhg.hpp`, `src/kernels.hpp` | done, Scala's path and answer on every fixture |
| Presolve, restore with duals, and `PresolveResult::Solve` with its fallback to the original | `presolve.rs` | `presolve.hpp` | done, Scala's reduced problems and restored answers |
| MPS reader | `mps.rs` | `mps.hpp` | done, Scala's checksums on `tiny` and TIMES demo12 |

Not ported: the Halpern method, the float32 and SIMD kernels, mixed precision, branch-and-bound and
the modelling layer. The conformance tests skip the fixture sections that exercise them (`halpern`,
`halpern_float32`, `float32` and `mixed` in each LP fixture, `fixtures/milp`, `fixtures/model`).

## Conformance

Every check the Rust suite makes for this scope, at the Rust suite's bar or stricter:

| Check | Fixtures | Compared |
| --- | --- | --- |
| Each LP fixture is a consistent problem and survives `FromTriplets` unchanged | 31 | structure and values |
| KKT of Scala's primal and dual | 27 optimal | all four fields bit for bit (Rust allows 1e-12) |
| PDHG at 1e-9 | 31 | status, iterations and restarts exactly; for the 27 optima objective, primal, dual and reduced costs bit for bit |
| Presolve | 31 | statistics and flags; for the 30 not proven infeasible, the reduced problem bit for bit |
| Presolve, solve the reduced problem, restore | 30 | status, iterations, restarts; for optima objective, primal, dual and reduced costs bit for bit |
| `PresolveResult::Solve` at `fallback_max_iterations` | 30, one taking the fallback | status, summed iterations, restarts; dual bit for bit for optima |
| MPS reader on `tiny.mps` and `demo12.mps.gz` | 2 | shape and eight checksums, bit for bit (Rust allows 1e-12) |

Two things make that possible, and the build and the code keep both:

- **No fused multiply-add, no fast-math.** The build passes `-ffp-contract=off -fno-fast-math`
  to every target. Clang contracts `a * b + c` into one rounding by default on arm64; built that
  way, 9 of the 28 fixtures there were left Scala's path. That was measured, not assumed.
- **The transcendental functions are computed, not borrowed.** `reproducible::Pow` is fdlibm's
  `e_pow.c` (the algorithm of Java's `StrictMath.pow`), ported from the Rust `libm` crate, and
  `Hypot` uses only correctly rounded operations. `Min` and `Max` are Java's, which treat NaN
  and signed zeros differently from `std::fmin` and `std::fmax`.

## API

Everything is in namespace `prima`; include `prima/prima.hpp`. The library throws nothing and is
compiled with `-fno-exceptions`: a function that can fail on its input returns a `Status` or an
`Expected<T>` with a message.

```cpp
#include "prima/prima.hpp"

prima::LpBuilder b(2);
b.Bounds(0, 0.0, 4.0);  // each returns a Status to check
b.Bounds(1, 0.0, 6.0);
b.LessThan({{0, 3.0}, {1, 2.0}}, 18.0);
b.ObjectiveCoefficient(0, -3.0);
b.ObjectiveCoefficient(1, -5.0);
prima::Expected<prima::BuiltProblem> built = b.Build();
prima::Expected<prima::LpSolution> s = prima::Solve(built.Value().problem, prima::PdhgParams());
// s.Value().status == prima::SolveStatus::OPTIMAL, s.Value().objective_value is about -36
```

`SolveWith` takes an optional `WarmStart` and an optional `std::atomic<bool>` that stops the
solve at its next checkpoint with `SolveStatus::INTERRUPTED`; `PdhgParams::time_limit_millis`
stops it with `TIME_LIMIT`.

### HiGHS

`prima/highs.hpp` solves the same `LpProblem` with [HiGHS](https://highs.dev), a simplex solver,
and returns the same `LpSolution`, duals included. It is the faster choice for small and medium
problems, and a check on Prima's answer.

```cpp
prima::Expected<prima::LpSolution> s = prima::SolveWithHighs(problem, prima::HighsParams());
```

It is a library of its own, `prima_highs`, off by default, and takes the HiGHS that is
installed: Homebrew's `highs`, or an unpacked
[release](https://github.com/ERGO-Code/HiGHS/releases) that `CMAKE_PREFIX_PATH` names.

```bash
make release CMAKE_VARS="-DPRIMA_HIGHS=ON -DCMAKE_PREFIX_PATH=/path/to/highs"
build/release/test/run "[highs]"
```

## Build, test, format, tidy

The tooling is DuckDB 2.0's (checked against duckdb v2.0.1):

| | DuckDB | Here |
| --- | --- | --- |
| CMake | `cmake_minimum_required(VERSION 3.14...3.29)`, C++17 required, extensions off, ccache or sccache as the compiler launcher when found | the same |
| Makefile | `release` (default, also `all` and `opt`), `debug`, `reldebug`, `relassert`, `unittest`, `format-check`, `format-fix`, `tidy-check`; Ninja when `ninja --version` works or `GEN=ninja`; `build/<type>` | the same targets, plus `cppcheck` |
| Sanitizers | `ENABLE_SANITIZER` (ASan) and `ENABLE_UBSAN` on in debug builds, and in every build with `FORCE_ASSERT` (relassert); `DISABLE_SANITIZER=1` turns them off | the same |
| Warnings | `TREAT_WARNINGS_AS_ERRORS` | `-Wall -Wextra -Wpedantic`, with `-Werror` on by default (`TREAT_WARNINGS_AS_ERRORS=0` turns it off); the library adds conversion, shadowing and cast warnings |
| Formatting | `.clang-format` (LLVM base, tabs, width 120), clang-format 11.0.1 driven by `scripts/format.py` | the same file (its C++ sections) and version, `scripts/format.py` |
| clang-tidy | `.clang-tidy`, `WarningsAsErrors: '*'`, `make tidy-check` configures with `-DCLANG_TIDY=1` | DuckDB's checks plus MISRA ones, the same switch; `scripts/tidy.py` runs it |
| Tests | Catch2 v2.13.7 single header, runner `build/<type>/test/run`, no ctest | the same |

```bash
make                      # release build: build/release
make unittest             # debug build with ASan and UBSan, then build/debug/test/run
make relassert            # RelWithDebInfo, assertions forced on, ASan and UBSan
build/relassert/test/run
build/release/test/run "[conformance]"   # just the fixture checks; tags: [pdhg], [presolve], [mps], [kkt]
make format-check         # clang-format 11.0.1, installed into .cache/format-venv with uv
make format-fix
make tidy-check           # clang-tidy 23.1.8, installed into .cache/tidy-venv with uv
make tidy-check CLANG_TIDY=/opt/homebrew/opt/llvm/bin/clang-tidy   # another clang-tidy
make cppcheck             # cppcheck --enable=all --inconclusive, errors fail
```

Requirements: CMake 3.14 or later, a C++17 compiler (Clang or GCC; MSVC is refused, since the
floating-point flags are set up for these two), zlib for the tests (demo12 is gzipped), `uv` for
the format and tidy targets, and cppcheck for `make cppcheck`.

Toolchains it has been checked with: Apple clang 21.0.0 (arm64, macOS 27.4) for debug, release
and relassert with ASan and UBSan; GCC 16 (Homebrew, arm64) for relassert without sanitizers;
clang-tidy 23.1.8 (both PyPI's and Homebrew LLVM's); cppcheck 2.23.0; clang-format 11.0.1; CMake
4.5.2; Ninja 1.13.2. CI runs Ubuntu's GCC on x86_64 (`.github/workflows/ci.yml`, job `cpp`).

## MISRA C++:2023

The library is written to MISRA C++:2023 and checked against the part of it that open tools can
check: clang-tidy with MISRA-oriented checks, the compiler's warnings, cppcheck, and the
sanitizers. [`MISRA.md`](MISRA.md) lists every rule with what enforces it, what was reviewed by
hand, and the deviations. It is a record of what was done, not a certified compliance claim. The
tests and the vendored headers are outside its scope.

## Layout

```
CMakeLists.txt   Makefile   .clang-format   .clang-tidy   MISRA.md
src/include/prima/   public headers (prima.hpp includes them all)
src/                 the library; kernels.hpp is internal
test/                Catch2 tests: test_conformance.cpp (fixtures), test_unit.cpp
third_party/         Catch2 and nlohmann/json, with versions and SHA-256 in its README
scripts/             format.py, tidy.py
```
