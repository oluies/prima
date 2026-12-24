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

Not ported: the MPS reader, float32 kernels, mixed precision, SIMD kernels, branch-and-bound,
the modelling layer, warm starts, time limits and cancellation. `PresolveResult` does not keep a
copy of the original problem; `Restore` and `Solve` take it as a parameter.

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
  step-size rule, the norm of a certificate's direction, singleton-row coefficients in
  presolve. A smaller one is a numerical error (for a certificate, an absent one).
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

None of these limits is reached on any fixture: every check below passes bit for bit.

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

The project file carries the switches: level 2's provers (cvc5, Z3, Alt-Ergo) with a budget of
200,000 steps per proof attempt in place of level 2's timeout, so that the result does not
depend on the machine (the most any proof has needed is about 138,000 steps); unproved checks
and flow warnings as errors. It takes 10 to 13 minutes on a ten-core machine. The summary of
the last run, from `obj/gnatprove/gnatprove.out`: 1,765 checks, every one proved, none
justified.

```text
---------------------------------------------------------------------------------------------------------------------------
SPARK Analysis results        Total         Flow                                             Provers   Justified   Unproved
---------------------------------------------------------------------------------------------------------------------------
Data Dependencies                 .            .                                                   .           .          .
Flow Dependencies                 .            .                                                   .           .          .
Initialization                  160          160                                                   .           .          .
Non-Aliasing                     92           92                                                   .           .          .
Run-time Checks                1115            .    1115 (CVC5 11%, Trivial 13%, Z3 70%, altergo 5%)           .          .
Assertions                       91            .       91 (CVC5 18%, Trivial 1%, Z3 79%, altergo 3%)           .          .
Functional Contracts            237            .     237 (CVC5 25%, Trivial 2%, Z3 62%, altergo 11%)           .          .
LSP Verification                  .            .                                                   .           .          .
Termination                      70           67                                              3 (Z3)           .          .
Concurrency                       .            .                                                   .           .          .
---------------------------------------------------------------------------------------------------------------------------
Total                          1765    319 (18%)                                          1446 (82%)           .          .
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

It skips the fixtures' `float32` and `mixed` sections, as single-precision kernels and mixed
precision are not ported. The last run:

```text
fixtures: 28
  CONSISTENT: 28 of 28
  PDHG_PATH: 28 of 28
  PDHG_ANSWER: 24 of 24
  KKT_SECTION: 24 of 24
  PRESOLVE_SECTION: 28 of 28
  RESTORED_SECTION: 27 of 27
  SOLVED_SECTION: 27 of 27
  KKT fields bit for bit: 96 of 96
  presolve solves that fell back to the original: 1
  skipped: float32 and mixed (single-precision kernels and mixed precision are not ported)
PASSED
```

The solver allocates its working vectors on the stack, sized by the problem, so a large problem
needs a correspondingly large stack.
