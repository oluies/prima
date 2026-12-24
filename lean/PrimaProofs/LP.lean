import Mathlib

/-!
# Prima's canonical LP, and the quantities its checks compute

`LpProblem.scala` holds an LP as: minimise `c·x + offset` subject to the first `numEq` rows of
`Kx` equal to `q`, the remaining rows `Kx ≥ q`, and `l ≤ x ≤ u`, where `l` may be `-∞` and `u`
may be `+∞`. Here a bound is an `Option`: `none` is the infinite one.

The matrix is dense, `Fin m → Fin n → 𝕜`. Prima stores it as CSR; that is a representation,
and a sum over the stored entries is the same sum over all of them, so it does not enter the
statements.

Everything here is over an ordered field `𝕜`. The tolerance results in `Farkas.lean` need
square roots and are over `ℝ`.
-/

namespace Prima

open Finset

variable {𝕜 : Type*} [Field 𝕜] [LinearOrder 𝕜] [IsStrictOrderedRing 𝕜]

/-- An LP in Prima's canonical form. `lower j = none` is `-∞`, `upper j = none` is `+∞`. -/
structure LP (𝕜 : Type*) (m n : ℕ) where
  K : Fin m → Fin n → 𝕜
  q : Fin m → 𝕜
  c : Fin n → 𝕜
  offset : 𝕜
  numEq : ℕ
  lower : Fin n → Option 𝕜
  upper : Fin n → Option 𝕜

/-- What a reduced cost `r` against the bounds `l`, `u` contributes to a dual objective: `l·r`
when `r > 0` and `l` is finite, `u·r` when `r < 0` and `u` is finite, and `0` otherwise. This is
the `value += l * reduced` / `value += u * reduced` branch of `Kkt.evaluate` and
`Certificates.primalInfeasibility`. -/
def absorbed (l u : Option 𝕜) (r : 𝕜) : 𝕜 :=
  if 0 < r then (match l with | some a => a * r | none => 0)
  else if r < 0 then (match u with | some b => b * r | none => 0)
  else 0

/-- The part of a reduced cost `r` that no finite bound absorbs: `r` itself when it pushes
towards an infinite bound, `0` otherwise. Prima accumulates its square as the dual residual
(`Kkt.evaluate`) or, scaled by the column norm, as the reduced-cost term of the Farkas
shortfall (`Certificates.primalInfeasibility`). -/
def unabsorbed (l u : Option 𝕜) (r : 𝕜) : 𝕜 :=
  if 0 < r then (match l with | some _ => 0 | none => r)
  else if r < 0 then (match u with | some _ => 0 | none => r)
  else 0

/-- `x` lies within the bounds `l`, `u`. -/
def InBounds (l u : Option 𝕜) (x : 𝕜) : Prop :=
  (∀ a, l = some a → a ≤ x) ∧ (∀ b, u = some b → x ≤ b)

/-- The one inequality everything rests on: for `x` within its bounds,
`r·x ≥ absorbed + unabsorbed·x`. -/
theorem absorbed_add_unabsorbed_mul_le {l u : Option 𝕜} {r x : 𝕜} (hx : InBounds l u x) :
    absorbed l u r + unabsorbed l u r * x ≤ r * x := by
  obtain ⟨hl, hu⟩ := hx
  unfold absorbed unabsorbed
  split_ifs with h1 h2
  · cases l with
    | none => simp
    | some a =>
      have := hl a rfl
      simp only [zero_mul, add_zero]
      nlinarith
  · cases u with
    | none => simp
    | some b =>
      have := hu b rfl
      simp only [zero_mul, add_zero]
      nlinarith
  · have : r = 0 := le_antisymm (not_lt.mp h1) (not_lt.mp h2)
    simp [this]

omit [IsStrictOrderedRing 𝕜] in
/-- `unabsorbed` is zero exactly when the reduced cost is absorbed in Prima's sense: positive
only against a finite lower bound, negative only against a finite upper bound. -/
theorem unabsorbed_eq_zero_iff {l u : Option 𝕜} {r : 𝕜} :
    unabsorbed l u r = 0 ↔ (0 < r → l.isSome) ∧ (r < 0 → u.isSome) := by
  unfold unabsorbed
  split_ifs with h1 h2
  · cases l <;> simp [h1, h1.ne', not_lt.mpr h1.le]
  · cases u <;> simp [h1, h2, h2.ne]
  · simp [h1, h2]

namespace LP

variable {m n : ℕ} (P : LP 𝕜 m n)

/-- `(Kx)_i`. -/
def Kx (x : Fin n → 𝕜) (i : Fin m) : 𝕜 := ∑ j, P.K i j * x j

/-- `(Kᵀy)_j`. -/
def Kty (y : Fin m → 𝕜) (j : Fin n) : 𝕜 := ∑ i, P.K i j * y i

/-- `x` lies in the variable box. -/
def InBox (x : Fin n → 𝕜) : Prop := ∀ j, InBounds (P.lower j) (P.upper j) (x j)

/-- The feasible set: equality rows hold, inequality rows hold, `x` is in its box. -/
def Feasible (x : Fin n → 𝕜) : Prop :=
  (∀ i : Fin m, i.val < P.numEq → P.Kx x i = P.q i) ∧
  (∀ i : Fin m, P.numEq ≤ i.val → P.q i ≤ P.Kx x i) ∧
  P.InBox x

/-- The primal objective `c·x + offset`. -/
def objective (x : Fin n → 𝕜) : 𝕜 := ∑ j, P.c j * x j + P.offset

/-- Reduced costs `c' - Kᵀy` for a cost vector `c'`. `Kkt.evaluate` uses `c' = c`;
`Certificates.primalInfeasibility` uses the homogeneous problem, `c' = 0`. -/
def reduced (c' : Fin n → 𝕜) (y : Fin m → 𝕜) (j : Fin n) : 𝕜 := c' j - P.Kty y j

/-- `q·y` plus what each reduced cost contributes against its bounds. With `c' = c` and the
offset added this is `Kkt.evaluate`'s dual objective; with `c' = 0` it is the certificate value
`primalInfeasibility` requires to be positive. -/
def dualValue (c' : Fin n → 𝕜) (y : Fin m → 𝕜) : 𝕜 :=
  ∑ i, P.q i * y i + ∑ j, absorbed (P.lower j) (P.upper j) (P.reduced c' y j)

/-- The unabsorbed part of reduced cost `j`. -/
def residual (c' : Fin n → 𝕜) (y : Fin m → 𝕜) (j : Fin n) : 𝕜 :=
  unabsorbed (P.lower j) (P.upper j) (P.reduced c' y j)

/-- How far an inequality row's multiplier is below zero (`0` on equality rows): the
dual-cone violation `primalInfeasibility` accumulates. -/
def coneNeg (y : Fin m → 𝕜) (i : Fin m) : 𝕜 :=
  if i.val < P.numEq then 0 else max (-y i) 0

/-- `y` is in the dual cone: non-negative on every inequality row. -/
def InDualCone (y : Fin m → 𝕜) : Prop := ∀ i : Fin m, P.numEq ≤ i.val → 0 ≤ y i

/-- An inequality row's slack `(Kx)_i - q_i`, and `0` on equality rows. -/
def slack (x : Fin n → 𝕜) (i : Fin m) : 𝕜 :=
  if i.val < P.numEq then 0 else P.Kx x i - P.q i

/-- `Kkt.evaluate`'s squared primal residual: equality rows count their whole violation,
inequality rows only their shortfall. -/
def primalResidualSq (x : Fin n → 𝕜) : 𝕜 :=
  ∑ i, if i.val < P.numEq then (P.Kx x i - P.q i) ^ 2 else (max (P.q i - P.Kx x i) 0) ^ 2

/-- `Kkt.evaluate`'s squared dual residual. -/
def dualResidualSq (y : Fin m → 𝕜) : 𝕜 := ∑ j, P.residual P.c y j ^ 2

/-- `Kkt.evaluate`'s dual objective. -/
def dualObjective (y : Fin m → 𝕜) : 𝕜 := P.offset + P.dualValue P.c y

theorem coneNeg_eq_zero_iff (y : Fin m → 𝕜) : (∀ i, P.coneNeg y i = 0) ↔ P.InDualCone y := by
  constructor
  · intro h i hi
    have := h i
    simp only [coneNeg, not_lt.mpr hi, ite_false] at this
    have := le_of_max_le_left this.le
    linarith
  · intro h i
    unfold coneNeg
    split_ifs with hi
    · rfl
    · have := h i (not_lt.mp hi)
      simp [this]

omit [LinearOrder 𝕜] [IsStrictOrderedRing 𝕜] in
/-- `∑ y_i (Kx)_i = ∑ (Kᵀy)_j x_j`. -/
theorem sum_y_Kx (x : Fin n → 𝕜) (y : Fin m → 𝕜) :
    ∑ i, y i * P.Kx x i = ∑ j, P.Kty y j * x j := by
  simp only [Kx, Kty, Finset.mul_sum, Finset.sum_mul]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun j _ => Finset.sum_congr rfl fun i _ => ?_
  ring

/-- For feasible `x`, `y·Kx ≥ q·y - ∑ coneNeg_i · slack_i`. -/
theorem q_y_le {x : Fin n → 𝕜} (hx : P.Feasible x) (y : Fin m → 𝕜) :
    ∑ i, P.q i * y i - ∑ i, P.coneNeg y i * P.slack x i ≤ ∑ i, y i * P.Kx x i := by
  obtain ⟨heq, hineq, -⟩ := hx
  rw [← Finset.sum_sub_distrib]
  refine Finset.sum_le_sum fun i _ => ?_
  unfold coneNeg slack
  split_ifs with hi
  · rw [heq i hi]; ring_nf; rfl
  · have h := hineq i (not_lt.mp hi)
    rcases le_total 0 (y i) with hy | hy
    · rw [max_eq_right (by linarith)]
      nlinarith
    · rw [max_eq_left (by linarith)]
      nlinarith

/-- The master inequality. For feasible `x` and any `y` and cost vector `c'`:

`q·y + ∑ absorbed_j + ∑ residual_j · x_j - ∑ coneNeg_i · slack_i ≤ c'·x`.

Every soundness result below is this inequality with some of its terms known to vanish. -/
theorem master {x : Fin n → 𝕜} (hx : P.Feasible x) (c' : Fin n → 𝕜) (y : Fin m → 𝕜) :
    P.dualValue c' y + ∑ j, P.residual c' y j * x j - ∑ i, P.coneNeg y i * P.slack x i
      ≤ ∑ j, c' j * x j := by
  have hbox := hx.2.2
  have h1 := P.q_y_le hx y
  rw [P.sum_y_Kx] at h1
  have h2 : ∑ j, (absorbed (P.lower j) (P.upper j) (P.reduced c' y j)
      + P.residual c' y j * x j) ≤ ∑ j, P.reduced c' y j * x j :=
    Finset.sum_le_sum fun j _ => absorbed_add_unabsorbed_mul_le (hbox j)
  have h3 : ∑ j, c' j * x j = ∑ j, P.reduced c' y j * x j + ∑ j, P.Kty y j * x j := by
    rw [← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun j _ => ?_
    simp only [reduced]; ring
  rw [Finset.sum_add_distrib] at h2
  unfold dualValue
  linarith

end LP

end Prima
