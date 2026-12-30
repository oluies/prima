# Prima's core in SPARK

A port of Prima's LP core to SPARK, the subset of Ada that gnatprove can verify. The model is
the Rust port in `../rust/prima-core/src/`, which is held bit for bit to the Scala
implementation. This port is held to the same fixtures (`../fixtures/lp/`), also bit for bit,
and gnatprove proves it free of run-time errors at the SPARK Silver level.

## What is ported

| Package | From | Contents |
| --- | --- | --- |
| `Prima.Sparse` | `sparse.rs` | CSR matrices: `From_Triplets` (a stable sort, duplicates summed, exact zeros dropped), `Transpose`, `Multiply`, row maxima, Pock-Chambolle row sums, scaling in place, `Norm_Inf`, `Spectral_Norm_Bound`, row and column norms |
| `Prima.Problems` | `problem.rs` | the LP in canonical form, and `Primal_Objective` |
| `Prima.Scaling` | `scaling.rs` | Ruiz equilibration, then one Pock-Chambolle step |
| `Prima.Kkt` | `kkt.rs` | the KKT error, the restart error, convergence, `Norm2` |
| `Prima.Certificates` | `certificates.rs` | Farkas (primal infeasibility) and recession (unboundedness) certificates, `Classify` |
| `Prima.Kernels` | `kernels.rs` | the float64 kernels (`F64Kernels`, Scala's `ScalaKernels`) |
| `Prima.Pdhg` | `pdhg.rs` | restarted PDHG: the adaptive step-size rule, restarts to the current point or the average, the primal weight, and the certificate test on both the current iterate and the average, as `Pdhg.checkpoint` does |
| `Prima.Presolve` | `presolve.rs` | the four reductions, `Restore` with duals, and `Solve`, which falls back to the original problem when the reduced solve hits its iteration limit |
| `Prima.Reproducible` | `reproducible.rs` | fdlibm's `pow` (Java's `StrictMath.pow`), `hypot`, and Java's `min` and `max` |
| `Prima.Bits` | | the bit patterns of binary64 values, which `pow` works on |

Not ported: the Halpern method, the MPS reader, float32 kernels, mixed precision, SIMD kernels, branch-and-bound,
the modelling layer, warm starts, time limits and cancellation. `PresolveResult` does not keep a
copy of the original problem; `Restore` and `Solve` take it as a parameter.

## HiGHS

`Prima.Highs`, in `highs/`, solves the same `LP` with [HiGHS](https://highs.dev), a simplex
solver, and returns the same `Solution`, duals included. It calls a C library, so it is outside
SPARK and **nothing about it is proved**. It has a project file of its own,
`highs/prima_highs.gpr`; `prima_spark.gpr`, which gnatprove proves, does not include it.

It needs an unpacked [HiGHS release](https://github.com/ERGO-Code/HiGHS/releases), the static
build:

```bash
cd ada/tests
alr exec -- gprbuild -p -P prima_highs_tests.gpr -XHIGHS_DIR=/path/to/highs   # macOS: -XCXX_RUNTIME=c++
./bin/highs_conformance ../../fixtures/lp
```

## Where it differs from Scala and Rust

SPARK models only finite floating-point values, and gnatprove has to show that no operation
overflows. So:

- Every stored value is a `Real`: a binary64 number of magnitude at most `Big` = 2^500, so that
  the product of two, or the sum of two such products, cannot overflow. An operation whose
  result would exceed `Big` is not stored: the solve ends with `Numerical_Error`, and a
  certificate is reported as absent. Scala would carry on with the value, and past 2^1024 with
  an infinity. On an infeasible problem the dual iterate grows without bound: on
  `presolve-slows-infeasibility` the square of the duality gap in the restart error passes
  3e97, so a cap of 2^320 (about 2e96) was too small. 2^500 is about 3e150.
- A divisor must be at least `Tiny` = 2^-500 in magnitude, except where the dividend is known
  to be no larger than it: scaling factors, the primal weight, the curvature interaction in the
  step-size rule, the norm of a certificate's direction. A smaller one is a numerical error
  (for a certificate, an absent one). In presolve it is a reduction not made: see the next
  point.
- Presolve folds nothing whose result is not a `Real`. A fixed column stays in the problem
  when its coefficient times its value would leave any live row a shift, or a right-hand side,
  beyond `Big`; a singleton row stays when the bound it implies is beyond `Big`, or when its
  coefficient is under `Tiny`, so that the division is not known to be finite. Scala and Rust
  apply the same rule at the end of binary64: they keep the column or the row when the
  result is not finite. So where they meet an infinity or a NaN this port returns the same
  reduced problem, and where they fold a finite value beyond `Big` (or divide by a
  coefficient under `Tiny`) this port keeps a row or a column they remove, which is the same
  problem less reduced. Before, each of these was a presolve that reported a numerical error.
- Where the removed columns' share of the objective is beyond `Big`, presolve leaves it out of
  the reduced problem's constant, as Scala does where it is not finite. The reduced problem has
  the same solutions without it. `Restore` then reports a numerical error for an optimal point,
  whose objective cannot be given, and passes every other status on.
- The step size is at most 2^200, and a larger proposal is a numerical error. Below that cap, a
  curvature limit beyond `Big` behaves exactly as an infinite one does in Scala (the rule's
  proposal exceeds the growth cap, and the step is accepted), so such a limit is treated as
  infinite.
- Infinite bounds are `Ext` values (`Neg_Inf`, `Finite`, `Pos_Inf`) rather than IEEE
  infinities, and the operations on them (Java's `max` and `min` in presolve, the clamps in the
  primal step, the tests in the certificates and KKT evaluation) are written case by case.
- `Pow` covers a positive base and |exponent| < 1024, and refuses an overflowing, underflowing
  or subnormal result. The solver asks for `t ** -0.3` and `t ** -0.6` (t an iteration count),
  `x ** 0.5` and `x ** 1` (and, for a Pock-Chambolle alpha other than 1, `|a| ** alpha`).
- `From_Triplets` rejects duplicate entries whose sum leaves the range of `Real`: the matrix
  it returns is not `Valid`. Scala and Rust reject a sum that is not finite. Here the limit is
  `Big`, and it applies to every partial sum of a run of duplicates, so `Big, Big, -Big` is
  rejected although its total is in range.

None of these limits is reached on any fixture: every check below passes bit for bit.

Two differences come from what is not ported rather than from the arithmetic:

- There is no `from_csr`. A problem is a record the caller fills in, and every operation
  requires `Valid` of it, which for the matrix means row pointers that start at 0, never
  decrease and end at the number of entries, and column indices in range. Row pointers that
  stop short of the entries are therefore not a valid problem, as Rust's `from_csr` reports.
  `Valid` does not do the rest of what `from_csr` does: it neither sorts a row's columns nor
  merges duplicates (a caller with such entries builds the matrix with `From_Triplets`), and
  it does not reject a box whose lower bound exceeds its upper bound.
- `Presolve.Solve` keeps the first solve's answer and status whenever the fallback is not
  conclusive. Scala and Rust report `Interrupted` or `TimeLimit` when the fallback was
  cancelled or ran out of time; this port has neither cancellation nor a time limit, so it
  has neither status.

`Restore` is as in Scala and Rust:

- When presolve removed a column along which the objective runs away and the reduced solve is
  `Optimal`, it reports `Dual_Infeasible` with the recession direction in `Primal` (+1 on each
  such column, or -1 where the cost is positive, and zero elsewhere), not the restored feasible
  point. The sign is kept in the column's entry of the undo log (`Undo.Direction`).
- When the reduced solve is itself `Dual_Infeasible`, `Primal` is that solve's direction on
  the columns that survived, the sign on each column removed as unbounded, and zero on every
  other removed column: a fixed column does not move along a direction.
- When the reduced solve is `Primal_Infeasible`, `Dual` is a ray against the original. A
  singleton row is priced from the ray alone (-K_j'y, no cost in it) and against the bound the
  reduced problem had for its column, since the reduced proof may lean on a bound presolve
  made out of that row.
- A column removed as unbounded is restored at 0 clamped into its bounds, so a solve that ends
  at its iteration limit returns a point inside the box.
- `Final_Step_Size` and `Final_Primal_Weight` of a restored solution are zero, for unset, as
  in C++ (Scala and Rust use NaN, which a `Real` cannot hold): the reduced solve's are in the
  reduced problem's scaling.

## Floating-point reproducibility

Bit-for-bit agreement needs the same operations in the same order, rounded the same way:

- `Long_Float` is checked at compile time to be IEEE 754 binary64 (`prima.ads`).
- `-ffp-contract=off` stops GCC from fusing `a * b + c` into one fused multiply-add, which
  rounds once where Java and Rust round twice. `-fno-fast-math` (GCC's default, stated so it
  cannot be lost) forbids reassociating sums. Both are in `prima_spark.gpr`, and the fixtures
  confirm them: every fixture's PDHG path, primal, dual and reduced costs agree to the bit.
  `-gnateF` keeps the floating-point overflow checks on at run time, with the other run-time
  checks. The contracts and loop invariants are proved, and are not executed unless the build
  is given `-XPRIMA_SPARK_ASSERTIONS=on`: executing them made a solve about twelve times
  slower. `-gnatn` inlines the checked arithmetic of `Prima.Arith` across packages, which
  `pragma Inline` alone does not.
- `pow` is fdlibm's `e_pow.c`, the algorithm of `StrictMath.pow` and of the Rust `libm`
  crate. In a one-off check against `libm::pow` it agreed on 50,000 inputs, including
  `t ** -0.3` and `t ** -0.6` for every t up to 5,000. `hypot` uses only correctly rounded
  operations. `sqrt` is the hardware square root, which IEEE 754 requires to be correctly
  rounded.
- The fixtures are read with GNATCOLL.JSON, which converts numbers with `Long_Float'Value`.
  GNAT 15 rounds that conversion correctly: checked against Python's `float()` on all 5,628
  distinct numbers in the fixtures.

## What is proved

`SPARK_Mode => On` for every package of the solver. gnatprove proves, at its level 2, that no
run-time error can occur: no integer or floating-point overflow, no index out of range, no
division by zero, no failed range check or precondition, and no read of an uninitialised
value. That is SPARK Silver. Run:

```bash
cd ada
alr exec -- gnatprove -P prima_spark.gpr -j0
```

The project file carries the switches: cvc5 and Z3, with a budget of 200,000 steps per proof
attempt in place of a timeout, so that the result does not depend on how fast the machine is
(the most any proof has needed is about 138,000 steps); unproved checks and flow warnings as
errors. It takes about five minutes on a ten-core machine. The summary of the last run, from
`obj/gnatprove/gnatprove.out`: 1,831 checks, every one proved, none justified.

Alt-Ergo, which level 2 would add for every file, runs on `prima-reproducible.adb` only. On one
verification condition of `Prima.Pdhg` it sometimes ran without end: its step bound was never
reached and the project sets no time limit, so about one CI run in three sat until the job was
cancelled. It is kept for `Prima.Reproducible` because on Linux one postcondition there is not
proved without it. On macOS it is, so the provers' results do depend on the platform, and CI's
Linux run is the one that counts.

```text
---------------------------------------------------------------------------------------------------------------------------
SPARK Analysis results        Total         Flow                                             Provers   Justified   Unproved
---------------------------------------------------------------------------------------------------------------------------
Data Dependencies                 .            .                                                   .           .          .
Flow Dependencies                 .            .                                                   .           .          .
Initialization                  161          161                                                   .           .          .
Non-Aliasing                     91           91                                                   .           .          .
Run-time Checks                1177            .    1177 (CVC5 20%, Trivial 12%, Z3 65%, altergo 2%)           .          .
Assertions                       91            .                   91 (CVC5 33%, Trivial 1%, Z3 66%)           .          .
Functional Contracts            240            .      240 (CVC5 41%, Trivial 2%, Z3 56%, altergo 1%)           .          .
LSP Verification                  .            .                                                   .           .          .
Termination                      71           68                                3 (CVC5 33%, Z3 67%)           .          .
Concurrency                       .            .                                                   .           .          .
---------------------------------------------------------------------------------------------------------------------------
Total                          1831    320 (17%)                                          1511 (83%)           .          .
```

Silver is about safety, not correctness: the proofs show that the code cannot fail at run
time, not that it computes what Scala computes. The fixtures are what show that.

Several facts that the provers cannot reach are checked at run time instead of proved: that a
value just built from bits lies in the range fdlibm's analysis gives it, that the counting sort
in `From_Triplets` places every entry, that a matrix built by `Transpose` is `Valid`. Each such
check is commented as unreachable where it is, and a failing one reports a numerical error
rather than proceeding. None fires on any fixture.

### What is assumed

One `pragma Assume`, and one package body outside SPARK:

1. `Prima.Reproducible.Sqrt` (`prima-reproducible.adb`): `pragma Assume` that the square root
   of x >= 0 lies between x and 1. IEEE 754 requires the square root to be correctly rounded;
   the exact root lies between x and 1, both representable, and rounding is monotone, so the
   rounded root does too. The library's contract for `Sqrt` says only that the result is
   non-negative.
2. `Prima.Bits` (`prima-bits.adb`, `SPARK_Mode => Off`): the two unchecked conversions
   between `Long_Float` and `Unsigned_64`. SPARK rejects a conversion into a floating-point
   type, since some bit patterns (NaN, the infinities) are values it does not model.
   `From_Bits`'s precondition admits only patterns whose exponent field is not all ones, which
   are exactly the finite values; `To_Bits`'s postcondition states that the pattern of a value
   SPARK admits has such an exponent field.

## Building and testing

The toolchain comes from [Alire](https://alire.ada.dev). Versions used: Alire 2.1.1,
`gnat_native` 15.3.1 (GNAT 15.3.0), `gprbuild` 26.0.1, `gnatprove` 15.1.0 (Alt-Ergo 2.6.0,
cvc5 1.2.1, Z3 4.13.4), and `gnatcoll` 26.0.0 for the tests.

```bash
alr toolchain --select gnat_native=15.3.1 gprbuild=26.0.1

cd ada
alr build                                     # the library, warnings as errors
alr exec -- gnatprove -P prima_spark.gpr -j0  # the proofs

cd tests
alr build
./bin/conformance ../../fixtures/lp           # the fixtures

alr build -- -XPRIMA_SPARK_ASSERTIONS=on      # the tests and the library, with contracts,
./bin/conformance ../../fixtures/lp           # invariants and the two assumed facts executing
```

The switch belongs on the build of a program, as here: it rebuilds the library with assertions
on, and they execute when that program runs. A later `alr build` without it rebuilds without.

The conformance program makes, for every fixture, the checks
`../rust/prima-core/tests/conformance.rs` makes of the core:

- the fixture is a consistent problem, and rebuilding its matrix through `From_Triplets` from
  reversed triplets gives it back;
- PDHG at 1e-9 reaches Scala's status in Scala's number of iterations and restarts, and for an
  optimum the same objective, primal, dual and reduced costs, bit for bit;
- the KKT evaluation of Scala's optimal primal and dual reproduces Scala's (to 1e-12, as the
  Rust suite checks; it also counts the fields that agree to the bit);
- presolve gives Scala's statistics and flags, and the same reduced problem, bit for bit;
- presolve, PDHG on the reduced problem and `Restore` take Scala's path to Scala's answer;
- `Prima.Presolve.Solve`, at the fixture's `fallback_max_iterations`, reaches Scala's verdict
  with Scala's summed iterations, and at least one fixture takes the fallback.

It then makes the checks of `../rust/prima-core/tests/regressions.rs` that apply to this port,
which need no fixture (48 checks, reported as `regressions`):

- min -x over x, u, v >= 0 with u + v = 1 restores to `Dual_Infeasible` with primal (1, 0, 0),
  which `Certificates.Dual_Infeasibility` accepts; and the mirror image, min x over x <= 0,
  with primal (-1, 0, 0);
- `From_Triplets` rejects two entries of `Big` at one position (and of -`Big` and -1e140 in a
  larger matrix), and still merges `Big` and -`Big`/2;
- a problem whose row pointers end at 0 with one entry supplied is not `Valid`, and is once the
  pointer reaches the entry;
- presolve leaves 10 z1 - 10 z2 + x >= 0 with z1 and z2 fixed at `Big` as it is, folds a
  second fixed column beside one it cannot, and leaves the rows 1e-300 x >= 1e10 and
  1e-100 x >= 1e100 as rows;
- min -x - y with x - y + z >= 0 and z fixed at 5, whose reduced solve is `Dual_Infeasible`,
  restores to a direction with 0 on z that `Certificates.Dual_Infeasibility` accepts;
- x >= 1 and -x - y >= 0 with y >= 0, whose reduced solve is `Primal_Infeasible`, restores to a
  dual with the reduced ray's weight on both rows, which `Certificates.Primal_Infeasibility`
  accepts;
- x in [3, inf) with cost -1 in no row is restored at 3 after a solve of three iterations, and
  x in (-inf, -3] with cost 1 gives the direction (-1, 0);
- a restored solution, and what `Presolve.Solve` returns from one, has a step size and a
  primal weight of zero;
- beside a column fixed at 1e100 with cost 1e100, whose share of the objective is beyond `Big`,
  an unbounded problem is still `Dual_Infeasible`, with its direction, an infeasible one still
  `Primal_Infeasible`, and a feasible one a `Numerical_Error` with the optimal point; stopped
  after three iterations, it is `Iteration_Limit`.

The MPS regressions have no counterpart, nor has the warm start built from a restored
solution: neither is ported.

It skips the fixtures' `halpern`, `halpern_float32`, `float32` and `mixed` sections, as the Halpern
method, single-precision kernels and mixed precision are not ported. The last run:

```text
regressions: 53 of 53
fixtures: 32
  CONSISTENT: 32 of 32
  PDHG_PATH: 32 of 32
  PDHG_ANSWER: 28 of 28
  CERTIFICATE: 4 of 4
  KKT_SECTION: 28 of 28
  PRESOLVE_SECTION: 32 of 32
  RESTORED_SECTION: 31 of 31
  SOLVED_SECTION: 31 of 31
  KKT fields bit for bit: 112 of 112
  presolve solves that fell back to the original: 1
  skipped: halpern, halpern_float32, float32 and mixed (the Halpern method, single-precision kernels and mixed precision are not ported)
PASSED
```

The solver allocates its working vectors on the stack, sized by the problem, so a large problem
needs a correspondingly large stack.
