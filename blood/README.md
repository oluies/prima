# Prima in Blood

Prima's LP core in [Blood](https://github.com/anomalyco/blood), a systems language from Anomaly.
It follows the Rust port function by function: the sparse matrix, the LP, KKT evaluation, the
certificates, scaling, restarted PDHG on float64, and presolve with postsolve.

This is an experiment. Blood is in early pre-alpha and promises no compatibility between
releases, so the port is tied to one compiler, 0.0.23, and may need changes for the next. It is
not published, and nothing else in Prima depends on it.

## How it is held to Scala

`conformance.blood` runs every fixture in `../fixtures/lp` and compares bits:

- the status, iterations and restarts of each solve; the solution of an optimal one; the
  certificate of an infeasible or unbounded one;
- presolve's counts, its reduced problem, the restored solution, and the solve that falls back to
  the original problem;
- the KKT error of each optimal answer, evaluated afresh.

```text
fixtures: 28
  solves on Scala's path: 28, certificates 4
  presolve: reduced 27, restored 27, solved 27, fell back 1
  optima compared bit for bit: 72
PASSED
```

It fails if it compared fewer than that. `prima_tests.blood` has the cases no fixture reaches,
from the Rust port's regression tests, and holds `pow` to the C++ port's bits on 200,000
arguments.

## What makes the bits match

- Blood rounds each `+`, `-`, `*` and `/` on its own, in debug and release builds. It fuses a
  multiply and an add only where `std.f64.fma` asks for it. That was measured, on 0.0.23; its
  documentation does not promise it.
- `reproducible.blood` has fdlibm's `pow`, as every other port does, because Blood's own is a
  different algorithm.
- Kernels are written out in the solver's loops. Each sum still adds the same terms in the same
  order as Rust's.

## Running it

Take the 0.0.23 release for your system from
<https://github.com/anomalyco/blood/releases/tag/v0.0.23>, put `blood` on the PATH (it needs
Clang 16 or later), and from this directory:

```bash
blood test
blood run --release -- ../fixtures/lp
```

## Speed

30,000 iterations on TIMES demo12 (3,233 rows, 18,375 nonzeros), without presolve, on an Apple
silicon Mac: 1.95 s, against 1.29 s for the Rust port, over six interleaved runs that differed by
less than 5%. Both end on the same bits. Nothing here has been tuned.

## Not ported

The MPS reader, warm starts, time limits, cancellation, mixed precision, the SIMD kernels,
branch-and-bound and the modelling layer.
