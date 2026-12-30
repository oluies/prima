# Prima in Blood

Prima's LP core in [Blood](https://github.com/anomalyco/blood), a systems language from Anomaly.
It follows the Rust port function by function: the sparse matrix, the LP, KKT evaluation, the
certificates, scaling, restarted PDHG on float64 by either of its methods, and presolve with
postsolve.

This is an experiment. Blood is in early pre-alpha and promises no compatibility between
releases, so the port is tied to one compiler, 0.0.26, and may need changes for the next. It is
not published, and nothing else in Prima depends on it.

## How it is held to Scala

`conformance.blood` runs every fixture in `../fixtures/lp` and compares bits:

- the status, iterations and restarts of each solve, by the default method and by Halpern's; the
  solution of an optimal one; the
  certificate of an infeasible or unbounded one;
- that a Halpern solve of a problem with a solution, kept going after rounding has stopped it, is
  never called infeasible or unbounded;
- presolve's counts, its reduced problem, the restored solution, and the solve that falls back to
  the original problem;
- the KKT error of each optimal answer, evaluated afresh.

```text
fixtures: 32
  solves on Scala's path: 32, by Halpern's method 32, certificates 8
  kept going by Halpern's method after it stalled: 28
  presolve: reduced 31, restored 31, solved 31, fell back 1
  optima compared bit for bit: 112
PASSED
```

It fails if it compared fewer than that. `prima_tests.blood` has the cases no fixture reaches,
from the Rust port's regression tests, and holds `pow` to the C++ port's bits on 200,000
arguments.

## What makes the bits match

- Blood rounds each `+`, `-`, `*` and `/` on its own, in debug and release builds. It fuses a
  multiply and an add only where `std.f64.fma` asks for it. That was measured, on 0.0.23 and 0.0.26. Blood's
  language guide has [said so](https://github.com/anomalyco/blood/issues/7972) since after 0.0.25.
- `reproducible.blood` has fdlibm's `pow`, as every other port does, because Blood's own is a
  different algorithm.
- Each sum in `kernels.blood` adds the same terms in the same order as Rust's, which is why it is
  not vectorised.

## Running it

Take the 0.0.26 release for your system from
<https://github.com/anomalyco/blood/releases/tag/v0.0.26>, put `blood` on the PATH (it needs
Clang 16 or later), and from this directory:

```bash
blood test
blood run --release -- ../fixtures/lp
```

## HiGHS

`highs/` is a second package, `prima_highs`, that solves the same `prima.Problem` with
[HiGHS](https://highs.dev), a simplex solver, and returns the same `prima.Solution`, duals
included: `prima_highs.solve(p)`. It calls HiGHS's C library, which `prima` itself never does.
Checking and testing the port needs no HiGHS; running this does.

Unpack the static build of a [HiGHS release](https://github.com/ERGO-Code/HiGHS/releases) into
`highs/vendor`, so that `highs/vendor/lib/libhighs.a` exists, and from this directory:

```bash
blood run --release prima_highs.conformance.main -- ../fixtures/lp
```

## Speed

It is level with the Rust port: the [benchmark page](https://oluies.github.io/prima/benchmarks.html)
has the numbers, and `bench/run.py` takes them. The first version took half as long again. What
made the difference, in case it helps another numeric program in Blood:

- **Cut slices to one length before a loop.** `let a = x[0..n]` leaves nothing for the bounds
  check inside to find, and without it the loop is vectorised.
- **Keep updates apart from ordered sums.** One loop that does both is as slow as the sum.
- **Read before you branch.** `if step > u[i] { u[i] }` stops a loop being vectorised, where
  `let hi = u[i]` and then `if step > hi { hi }` does not.
- **Check where the hot loop lands.** On Apple silicon the same instructions took
  1.27 s a solve or 1.55 s, by the address of the matrix-vector product's inner loop alone; the
  comment on `kernels.multiply` says more.

`Params { method: Method.Halpern }` solves by restarted Halpern PDHG, which `halpern.blood` describes.
It took TIMES demo12 to 1e-4 in 5.1 s, where the default took 15.3 s.

The compiler's own options (`--opt 3`, `--lto thin`, `BLOOD_CPU=native`) made no difference.
`blood profile prima.bench.main --lines --no-checksum -- FILE.json 2` finds the hot lines.

## Not ported

The MPS reader, warm starts, time limits, cancellation, mixed precision, the SIMD kernels,
branch-and-bound and the modelling layer.
