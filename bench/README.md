# Benchmarks

`run.py` takes the measurements that <https://oluies.github.io/prima/benchmarks.html> shows and
writes them to `site/benchmarks.json`:

```bash
uv run bench/run.py              # about ten minutes on a fast laptop with nothing else running
uv run bench/run.py --rounds 1 --out /tmp/trial.json
```

## What is timed

**One solve in each implementation.** TIMES demo12 as it stands, without presolve, at the default
tolerance of 1e-8 and stopped at 30,000 iterations, which is short of the optimum. A fixed count
makes every implementation do the same arithmetic. The script compares the status, iterations,
restarts and the bits of the objective, and stops if one differs, so a time is never that of a
different computation. Only the solve is timed, not reading the model.

**The Scala solve on more threads**, 2, 4 and 6, with `ParallelKernels`. It is held to the same bits.

**Prima and HiGHS to an optimum**, through their Python packages, each with its own presolve.

The last chart on the page, kernel by kernel on scigrid-de, is not from here. It was measured in
noaidi, which has that model, and its numbers are in the page.

## How

- Each program solves five times in one process and the first two are dropped, which is when the
  JVM and Node are still compiling.
- The programs take turns, five rounds of them, so that a busy moment falls on all alike.
- The page shows the best of the fifteen, the solve least disturbed by the rest of the machine.
  The median is beside it: where the two are far apart, measure again on a quieter machine.

## What it needs

`cargo`, a C++17 compiler with `cmake` and `ninja`, `node`, `java`, `sbt`, `alr`, `blood` 0.0.26
and `uv` on the PATH. The WebAssembly and Python packages are the published ones, at the version
in `rust/prima-wasm/js/package.json`; the rest is built from the working tree.

The C++ library is built by `CXX`, or `c++`. The programs are `rust/`, `cpp/` and `js/` here,
`ada/tests/src/solve_bench.adb`, `blood/bench.blood`, and `SolveBench.scala` in
`prima-validation`.
