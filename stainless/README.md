# Proofs about the Scala kernels

[Stainless](https://epfl-lara.github.io/stainless/) is EPFL's verifier for Scala. It proves,
with an SMT solver, that a function meets its contract for every input, where a test shows it
for the inputs it tries.

Three loops of the reference kernels are proved. They are in
`modules/prima-core/src/main/scala/io/github/oluies/prima/kernels/KernelLoops.scala`, which
`ScalaKernels` and `SparseMatrix` call:

| Loop | What is proved, for inputs of any size |
| --- | --- |
| `multiplyInto`, the matrix-vector product | Every read and write is in bounds and the loops end, for any well-formed CSR matrix. |
| `primalStep` | Every entry written is inside its box or is NaN, wherever each box is one (neither bound NaN, lower <= upper). The numbers may be anything, the infinities and NaN included. |
| `dualStep` | The multiplier written for every inequality row is non-negative and is not NaN. |

For all three, also: no index out of bounds, and termination. That is 190 verification
conditions, all proved, in about half a minute.

## How the contracts are written

The contracts are lines of `KernelLoops.scala` that begin `//@`: preconditions, loop
invariants, termination measures, and calls to lemmas. To the Scala compiler they are comments,
so Prima takes no dependency on Stainless and compiles the same bytes with or without them.
`verify.sh` removes the `//@` prefix and gives the result to Stainless. What is proved is
therefore the file that runs, not a copy of it that could drift.

`KernelSpecs.scala`, in this directory, holds the predicates and lemmas the contracts name. It
is read by Stainless only. "For every index below `to`" is written there as a recursive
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

- **Not that the kernels compute the right numbers.** The contracts are about bounds, boxes and
  signs. That the product is the product is what the fixtures and the tests show.
- **Only these three loops.** `axpby`, `scale`, the reductions and everything outside the
  kernels are not proved. Stainless rejects most of the rest of the core as written: it wants
  its own `Option` and `List` in place of Scala's, and no `var` fields in classes.
- **Only `ScalaKernels`.** `Float32Kernels` and `VectorKernels` have their own loops.
- **The precondition is trusted at the call.** `multiplyInto` is proved for a well-formed
  matrix. That `SparseMatrix` only ever holds one is true by its constructors, which are not
  proved here.
- **Stainless and cvc5 are trusted**, as any prover is.

The SPARK port in `ada/` proves more: every run-time check in the whole core.
