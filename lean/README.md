# Lean proofs

Lean 4 and Mathlib proofs that the checks Prima uses to report a status, the certificate tests
in `Certificates.scala` and the KKT quantities in `Kkt.scala`, imply what Prima reports. Beside
them, `fixturecheck` re-checks the answers stored in `fixtures/lp/*.json` in exact rational
arithmetic.

The theorems are about the mathematical checks. They are not a verified extraction of the Scala
or Rust code: they say that if the quantities Prima computes have the values it compares them
with, the conclusion follows. Whether the code computes those quantities correctly in floating
point is a separate question. The fixture checker partly answers it, by recomputing them exactly
from the exported vectors.

## Running

```bash
cd lean
lake exe cache get            # Mathlib's prebuilt files; without them Mathlib builds for hours
lake build                    # the proofs and the checker
lake env lean CheckAxioms.lean
lake exe fixturecheck         # ../fixtures/lp by default; exits 1 on any failure
lake exe fixturecheck --strict
lake exe fixturecheck --decimal
```

The toolchain is pinned in `lean-toolchain` (Lean 4.37.1) and Mathlib in `lakefile.toml` and
`lake-manifest.json` (tag `v4.37.1`). CI runs all of the above except `--decimal`, and requires
`CheckAxioms.lean` to report only `propext`, `Classical.choice` and `Quot.sound` for every
theorem. There is no `sorry`, no `axiom` and no `native_decide` in `PrimaProofs/`.

## The model

`PrimaProofs/LP.lean` defines `LP 𝕜 m n`: minimise `c·x + offset` subject to the first `numEq`
rows of `Kx` equal to `q`, the remaining rows `Kx ≥ q`, and `l ≤ x ≤ u`, as in `LpProblem.scala`.
A bound is an `Option 𝕜`: `none` is `-∞` for `lower` and `+∞` for `upper`. The matrix is dense,
`Fin m → Fin n → 𝕜`; Prima's CSR is a representation of the same matrix and does not enter the
statements. The exact results hold over any ordered field (`Field`, `LinearOrder`,
`IsStrictOrderedRing`); the ones with norms and square roots are over `ℝ`.

The quantities Prima computes appear under these names:

| Lean | Scala | Meaning |
| --- | --- | --- |
| `reduced c' y j` | `c(j) - aty(j)`, `-aty(j)` | `c'_j - (Kᵀy)_j`; `c' = c` for KKT, `c' = 0` for the Farkas test |
| `absorbed l u r` | `value += l * reduced`, `+= u * reduced` | `l·r` if `r > 0` and `l` finite, `u·r` if `r < 0` and `u` finite, else `0` |
| `unabsorbed l u r`, `residual c' y j` | `dualSq +=`, `residualSq +=` | `r` if it pushes towards an infinite bound, else `0` |
| `dualValue 0 y` | `value` in `primalInfeasibility` | `q·y + ∑ absorbed` with `r = -Kᵀy` |
| `dualObjective y` | `dualObj` in `Kkt.evaluate` | `offset + q·y + ∑ absorbed` with `r = c - Kᵀy` |
| `coneNeg y i` | `coneSq +=` | `max(-y_i, 0)` on inequality rows, `0` on equality rows |
| `farkasShortfall y` | `primalInfeasibility`'s result | `√(∑_j (residual_j/‖K_{·j}‖)² + ∑_i coneNeg_i²) / ‖y‖` |
| `dualShortfall d` | `dualInfeasibility`'s result | `√(∑_i (rowViolation_i/‖K_{i·}‖)² + ∑_j boundViolation_j²) / ‖d‖` |
| `primalResidualSq x`, `dualResidualSq y` | `primalSq`, `dualSq` | squared primal and dual residuals |

Where Prima divides by a zero column or row norm it uses `0`, which is also what Lean's `x / 0`
is, and the numerator is zero there anyway (`residual_eq_zero_of_colNorm_eq_zero`,
`Kx_eq_zero_of_rowNorm_eq_zero`). `primalInfeasibility` and `dualInfeasibility` return `None`
for a zero vector or a non-positive (non-negative) value; the theorems take `y ≠ 0` and the sign
of the value as hypotheses instead.

## What is proved

All statements are in the namespace `Prima.LP` unless noted. `P.Feasible x` is: equality rows
hold, inequality rows hold, `x` in its box.

**The inequality underneath** (`LP.lean`)

- `Prima.absorbed_add_unabsorbed_mul_le`: for `x` within bounds `l`, `u`,
  `absorbed l u r + unabsorbed l u r · x ≤ r · x`.
- `master`: for every feasible `x`, every `y` and every cost vector `c'`,
  `dualValue c' y + ∑_j residual_j x_j - ∑_i coneNeg_i · slack_i ≤ c'·x`,
  where `slack_i = (Kx)_i - q_i` on inequality rows. Every result below is this inequality with
  some terms known to vanish.

**Primal infeasibility** (`Farkas.lean`)

- `farkas_exact` (any ordered field): if `y_i ≥ 0` on every inequality row, every component of
  `r = -Kᵀy` is absorbed (`r_j > 0` only where `l_j` is finite, `r_j < 0` only where `u_j` is
  finite), and `dualValue 0 y > 0`, then no `x` is feasible.
- `farkasShortfall_eq_zero_iff`: for `y ≠ 0`, `farkasShortfall y = 0` exactly when `y` is in the
  dual cone and every residual is zero.
- `farkas_of_shortfall_zero`: for `y ≠ 0`, `farkasShortfall y = 0` and `dualValue 0 y > 0` imply
  that no `x` is feasible. This is `primalInfeasibility` returning `Some(0.0)`.
- `farkas_value_le`: for every feasible `x`,
  `dualValue 0 y ≤ √(∑_j (residual_j/‖K_{·j}‖)² + ∑_i coneNeg_i²) · certNorm y x`, where
  `certNorm y x = √(∑_j (‖K_{·j}‖ x_j)² + ∑_{i : coneNeg_i ≠ 0} slack_i²)`.
- `farkas_approx`: for `y ≠ 0` and `farkasShortfall y ≤ ε`, every feasible `x` has
  `dualValue 0 y ≤ ε · ‖y‖ · certNorm y x`.
- `farkas_radius`: if also `ε > 0`, every feasible `x` has
  `certNorm y x ≥ dualValue 0 y / (ε ‖y‖)`.
- `farkas_radius_euclidean`: if also `y` is in the dual cone and every column norm is at most
  `C > 0`, every feasible `x` has `‖x‖₂ ≥ dualValue 0 y / (ε ‖y‖ C)`.

What a tolerance buys, then, is an exclusion radius and not infeasibility. A certificate Prima
accepts at `ε = 1e-8` proves that no feasible point lies within `V / (ε ‖y‖)` of the origin in
the norm `certNorm`; feasible points further out are not ruled out, and the theorems do not
claim they are. The radius is a property of the scaling of `y`'s value against its norm. It is
large on every fixture (see below), which is the evidence a tolerance-based certificate gives;
it is not a proof that the feasible set is empty.

**Unboundedness** (`Unbounded.lean`)

- `feasible_add_smul`: a feasible point moved any distance `t ≥ 0` along a recession direction
  stays feasible.
- `unbounded` (any ordered field): if `P.Feasible x₀`, `d` is a recession direction
  (`IsRecession`: equality rows of `Kd` zero, inequality rows of `Kd` non-negative, `d_j > 0` only
  where `u_j` is infinite, `d_j < 0` only where `l_j` is infinite) and `c·d < 0`, then for every
  `M` there is a feasible `x` with `c·x + offset < M`.
- `isRecession_of_dualShortfall_eq_zero`: `dualShortfall d = 0` implies `IsRecession d`.
- `unbounded_of_dualShortfall_zero`: with a feasible point, `dualShortfall d = 0` and
  `c·d < 0` imply the objective is unbounded below.

The feasible point is a hypothesis. A recession direction on an empty feasible set proves
nothing, which is the point `Presolve.scala` makes about `unboundedIfFeasible`, and
`dualInfeasibility` does not establish one. No tolerance version is proved for unboundedness.

**Weak duality and optimality** (`Duality.lean`)

- `weak_duality_inexact`: for every feasible `x` and every `y`,
  `dualObjective y + ∑_j residual_j x_j - ∑_i coneNeg_i · slack_i ≤ c·x + offset`.
- `weak_duality`: if `y` is in the dual cone and every reduced cost `c - Kᵀy` is absorbed, then
  `dualObjective y ≤ c·x + offset` for every feasible `x`.
- `suboptimality_le_gap`: for such a `y`, a feasible `x'` and any `x`,
  `objective x - objective x' ≤ objective x - dualObjective y`.
- `optimal_of_zero_gap`: a feasible `x` with `objective x = dualObjective y`, for such a `y`, is
  optimal (`IsOptimal`: feasible, and no feasible point is lower).
- `feasible_iff_primalResidualSq_eq_zero`: for `x` in its box, feasible exactly when
  `primalResidualSq x = 0`.
- `dualResidualSq_eq_zero_iff`: `dualResidualSq y = 0` exactly when every reduced cost is
  absorbed.
- `optimal_of_kkt`: if `x` is in its box, `y` in the dual cone, and the primal residual, dual
  residual and gap of `Kkt.evaluate` are all zero, `x` is optimal.

## What is not proved

- Nothing about floating point. The theorems are about exact values. Prima evaluates the same
  formulas in double (or float32) and, in PDHG, from matrix products carried through the
  scaling rather than recomputed; the error of that is not bounded here.
- Nothing about `Kkt.convergence` with tolerances above zero: no bound on how far an
  `ε`-converged pair is from optimal. `weak_duality_inexact` is the inequality such a bound
  would start from.
- Nothing about PDHG itself: convergence, restarts, scaling, presolve and postsolve are not
  modelled.
- `Kkt.evaluate` assumes `x` is in its box and `y` in the dual cone without checking. The
  theorems take both as hypotheses; the fixture checker measures both (see below).
- No tolerance version of the unboundedness test.
- The fixture checker is a program, not a proof. It computes the quantities the theorems are
  stated over, and the correspondence between its definitions and the Lean ones is by
  inspection.

## The fixture checker

`FixtureCheck.lean` imports only Lean's core (`Lean.Data.Json`), so the executable does not
link Mathlib. For each fixture it reads the problem and the `scala`, `float32` and
`mixed.solution` solves:

- `Optimal`: recomputes the primal and dual residuals, both objectives and the gap exactly from
  the exported primal and dual, and compares them with `Kkt.convergence`'s tolerances at the
  `eps` that solve ran at (1e-9 for `scala` and `mixed`, 1e-5 for `float32`). Comparisons
  involving square roots are decided exactly by squaring. It also measures how far `x` leaves
  its box and `y` its cone, which `Kkt.evaluate` does not.
- `PrimalInfeasible`: from the exported `certificate` (the dual), recomputes `dualValue 0 y` and
  the squared `farkasShortfall`, requires the value positive and the shortfall within the
  tolerance, and prints the radii of `farkas_radius` and `farkas_radius_euclidean` with `ε` the
  exact shortfall.
- `DualInfeasible`: from the exported `certificate` (the primal), requires `c·d < 0` and
  `dualShortfall d` within the tolerance, and tests the origin clamped into the box as the
  feasible point `unbounded` needs.

Numbers are read as the doubles Prima held: each decimal is parsed exactly and rounded to the
nearest binary64, ties to even. `--decimal` uses the decimal values as written. Every fixture
passes in both readings.

The `certificate` field is new: `FixtureExport.scala` writes it for a solve of the problem itself
that ends `PrimalInfeasible` or `DualInfeasible`. Presolve's `restored` and `solved` have none,
because their status was settled on the reduced problem or by presolve, so their vectors are not
a certificate for the original.

### What it finds

On the current fixtures, all 28 pass by default. Two things are reported rather than failed,
and `--strict` fails on them:

- **Primal points outside their box.** On the eight `random-feasible-*` instances the exported
  primal leaves its box by up to 2.3e-14 (2-norm) for `scala`, 1.6e-14 for `mixed` and 8.3e-6
  for `float32`. PDHG projects onto the box in the scaled space; mapping back multiplies by the
  column scale and rounds, so a component at a bound can land a rounding error outside it. Each
  violation is within the primal tolerance of its solve. `Kkt.evaluate` does not measure it, and
  `optimal_of_kkt` needs it to be zero.
- **A float32 certificate looser than declared.** `presolve-hides-infeasibility`'s `float32`
  solve declared `PrimalInfeasible` at the default 1e-8, measured from float32 matrix products.
  Recomputed exactly, its shortfall is 7.1e-8. Prima itself does not take a float32 certificate
  at 1e-8: `MixedPrecision` loosens the device's tolerance to 1e-5 and re-tests in double, so by
  default the checker holds `float32` certificates to 1e-5. Its value is positive, and
  `farkas_radius` with `ε = 7.1e-8` still excludes feasible points of `‖x‖₂` below 5e10.

Two certificates are exact. `infeasible`'s `float32` dual has a shortfall of exactly zero, so
that fixture's infeasibility is proved outright by `farkas_of_shortfall_zero`. `unbounded`'s
directions, on every path, are exact recession directions and the origin is feasible, so
`unbounded_of_dualShortfall_zero` proves that fixture unbounded. Every other certificate is
within tolerance and not exact, and what it proves is its exclusion radius: from 2.5e8 (in
`certNorm`) for `infeasible`'s `mixed` dual to 2.7e12 for `presolve-slows-infeasibility`'s
`scala` one.

## Files

- `PrimaProofs/LP.lean`: the model, the quantities, `master`.
- `PrimaProofs/Farkas.lean`: primal infeasibility, exact and with a tolerance.
- `PrimaProofs/Unbounded.lean`: unboundedness.
- `PrimaProofs/Duality.lean`: weak duality and optimality.
- `CheckAxioms.lean`: `#print axioms` for every theorem above.
- `FixtureCheck.lean`: the fixture checker.
