# Proofs about the Scala kernels

[Stainless](https://epfl-lara.github.io/stainless/) is EPFL's verifier for Scala. It proves,
with an SMT solver, that a function meets its contract for every input, where a test shows it
for the inputs it tries.

Every loop of the reference kernels is proved. They are in
`modules/prima-core/src/main/scala/io/github/oluies/prima/kernels/KernelLoops.scala`, which
`ScalaKernels` and `SparseMatrix` call. `ParallelKernels` calls the first three and `axpby` too,
each thread over its own range, and they are proved for every range:

| Loop | What is proved, for inputs of any size |
| --- | --- |
| `multiplyInto`, the matrix-vector product | Every read and write is in bounds and the loops end, for any well-formed CSR matrix. |
| `primalStep` | Every entry written is inside its box or is NaN, wherever each box is one (neither bound NaN, lower <= upper). The numbers may be anything, the infinities and NaN included. |
| `dualStep` | The multiplier written for every inequality row is non-negative and is not NaN. |
| `dot`, `squaredNorm` | The result is the sum of products taken from the left, starting at zero, to the bit. |
| `squaredNormsAndDot`, the three sums in one pass | Its results are those of `squaredNorm(x)`, `squaredNorm(y)` and `dot(y, z)`, to the bit, for `x` of any length and `y` and `z` of any one length. |
| `axpby`, `scale` | Bounds and termination only. |

For all of them, also: no index out of bounds, and termination. That is 336 verification
conditions, all proved, in about two minutes.

"To the bit" is Stainless's `equiv`, `Double.compare(a, b) == 0`: it tells +0 from -0 and takes
one NaN for another.

## How the contracts are written

The contracts are lines of `KernelLoops.scala` that begin `//@`: preconditions, loop
invariants, termination measures, and calls to lemmas. To the Scala compiler they are comments,
so Prima takes no dependency on Stainless and compiles the same bytes with or without them.
`verify.sh` removes the `//@` prefix and gives the result to Stainless. What is proved is
therefore the file that runs, not a copy of it that could drift.

`KernelSpecs.scala`, in this directory, holds the predicates and lemmas the contracts name. It
is read by Stainless only. "For every index from `from` up to `to`" is written there as a recursive
function, and each fact about a single index as a lemma proved by induction, because that is
the form Stainless's solvers handle well.

## Running it

Download a standalone release from <https://github.com/epfl-lara/stainless/releases> (0.11.6 is
the one CI uses; it brings its own cvc5 and needs a JDK), unpack it, and:

```bash
stainless/verify.sh /path/to/stainless
```

The script uses cvc5, since Stainless's default solver answers "unknown" to floating point, and
turns strict arithmetic off: that mode forbids every comparison that might involve a NaN, and
the primal step compares a step that may be NaN on purpose. The same switch turns off
Stainless's separate check for integer overflow. Nothing is lost by that here: integers are
modelled as the 32-bit values they are, wrap-around included, so an index that overflowed
would fail its bounds proof. The cache is off, so each run proves every condition again.

## What this does not show

- **Not that every kernel computes the right numbers.** The reductions are proved to be the sums
  they should be. For the others the contracts are about bounds, boxes and signs; that the
  product is the product is what the tests show, and the fixtures, which CI has Scala compute
  again to see that nothing moved.
- **Only the kernels.** Nothing outside them is proved. Stainless rejects most of the rest of
  the core as written: it wants its own `Option` and `List` in place of Scala's, and no `var`
  fields in classes.
- **Only the loops of `ScalaKernels` and `ParallelKernels`.** `Float32Kernels` and `VectorKernels`
  have their own. How `ParallelKernels` divides the work and hands it to threads is tested, not
  proved.
- **Arrays are taken to be distinct.** Stainless reasons about a function as if no two of its
  array arguments were the same array. The solver does pass `axpby` its output as an input.
  What is claimed of `axpby` is bounds and termination, which depend on the lengths alone, so
  the claim stands; a contract about the values it writes would not cover those calls.
- **The preconditions are trusted at the call.** The lengths, the number of equality rows, the
  boxes and the well-formed matrix are assumed, not checked, where the solver calls these loops. That
  `SparseMatrix` only ever holds a well-formed matrix is up to its constructors, which are not
  proved here.
- **Stainless and cvc5 are trusted**, as any prover is.

The SPARK port in `ada/` proves more: every run-time check in the whole core.
