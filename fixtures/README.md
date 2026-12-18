# Shared fixtures

What the Scala implementation exports for the Rust one (and any other) to be held to.

## `lp/*.json`

One LP each, in Prima's canonical form: minimise `objective . x + objective_offset` subject to
the first `num_equalities` rows of `A x` equal to `rhs`, the rest at least `rhs`, and
`lower <= x <= upper`. `A` is CSR (`row_ptr`, `col_indices`, `values`). JSON has no infinity,
so `null` in `lower` is minus infinity and in `upper` plus infinity.

Beside the problem:

- `expected`: the answer the fixture was written down with, derived by hand (absent for the
  random instances);
- `scala`: what Scala Prima reached at 1e-9, with its primal, dual and the KKT error of that
  pair. Another implementation's KKT evaluation of the same vectors has to reproduce it.

Regenerate from the repository root:

```bash
sbt "primaCore/Test/runMain io.github.oluies.prima.FixtureExport fixtures/lp"
```

## `mps/`

`tiny.mps`, and `*.summary.json`: what Scala's MPS reader made of each file, as its shape and
position-weighted checksums. A reader that orders rows or columns differently, or swaps a bound,
gets different sums. demo12's MPS lives with its licence in
`modules/prima-validation/src/test/resources/times/demo12/`.

```bash
sbt "primaValidation/Test/runMain io.github.oluies.prima.validation.MpsFixtureExport fixtures/mps \
  fixtures/mps/tiny.mps modules/prima-validation/src/test/resources/times/demo12/demo12.mps.gz"
```
