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
- `presolve`: what presolve reduced the problem to, and the restored solve of that;
- `float32`: PDHG on the single-precision kernels, at 1e-5 and 20,000 iterations;
- `halpern` and `halpern_float32`: as `scala` and `float32`, by the restarted Halpern method;
- `mixed`: the mixed-precision solve, with each pass's iterations and the final answer.

A solve of the problem itself (`scala`, `float32`, `halpern`, `halpern_float32`, `mixed`) that ends `PrimalInfeasible` or
`DualInfeasible` also carries `certificate`: the vector the status was declared on, the dual
for primal infeasibility and the primal for unboundedness. `lean/` re-checks each in exact
rational arithmetic. Presolve's `restored` and `solved` carry none: their status was settled on
the reduced problem, or by presolve itself, so their vectors are not a certificate for this one.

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

## `milp/*.json`

Branch-and-bound searches: a problem as above, its integer columns, the search parameters, and
what Scala's search made of it -- status, incumbent, objective and best bound (written as
numbers, or as `"Infinity"`, `"-Infinity"` or `"NaN"`, since `null` cannot carry a sign), and
the path: nodes explored and relaxations that proved nothing.

```bash
sbt "primaCore/Test/runMain io.github.oluies.prima.MilpFixtureExport fixtures/milp"
```

## `model/*.json`

Models built in code through the modelling layer. A model is a program, so it does not travel
here: each is written in `ModelFixtureExport.scala` and again in the Rust conformance test, line
for line. What travels is what it compiled to -- the problem fields as above -- and the solution
read back through it: objective, primal, the duals one per constraint in the order added, and
the reduced costs, with a maximisation's signs already flipped back.

```bash
sbt "primaModel/Test/runMain io.github.oluies.prima.model.ModelFixtureExport fixtures/model"
```
