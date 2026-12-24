import PrimaProofs.LP

/-!
# Weak duality, and optimality from the KKT quantities `Kkt.evaluate` reports

`Kkt.evaluate` reports a primal residual, a dual residual, a primal objective and a dual
objective, and assumes (does not check) that `x` is in its box and `y` in the dual cone, which
hold for PDHG's iterates because each comes out of a projection. The theorems here take those
two assumptions as hypotheses.
-/

namespace Prima.LP

open Finset

variable {𝕜 : Type*} [Field 𝕜] [LinearOrder 𝕜] [IsStrictOrderedRing 𝕜]
variable {m n : ℕ} (P : LP 𝕜 m n)

/-- Weak duality with residuals: for any feasible `x` and any `y`,
`c·x + offset ≥ dualObjective y + ∑ residual_j x_j - ∑ coneNeg_i slack_i`. When `y` is not
dual feasible the two correction terms say by how much the dual objective can overstate the
primal one at this `x`. -/
theorem weak_duality_inexact {x : Fin n → 𝕜} (hx : P.Feasible x) (y : Fin m → 𝕜) :
    P.dualObjective y + ∑ j, P.residual P.c y j * x j - ∑ i, P.coneNeg y i * P.slack x i
      ≤ P.objective x := by
  have := P.master hx P.c y
  unfold dualObjective objective
  linarith

/-- **Weak duality.** If `y` is in the dual cone and every reduced cost `c - Kᵀy` is absorbed by
a finite bound (dual residual zero), the dual objective is a lower bound on the objective of
every feasible point. -/
theorem weak_duality {x : Fin n → 𝕜} (hx : P.Feasible x) {y : Fin m → 𝕜}
    (hy : P.InDualCone y) (hres : ∀ j, P.residual P.c y j = 0) :
    P.dualObjective y ≤ P.objective x := by
  have h := P.weak_duality_inexact hx y
  have hc : ∀ i, P.coneNeg y i = 0 := (P.coneNeg_eq_zero_iff y).mpr hy
  simpa [hres, hc] using h

/-- **Sub-optimality is bounded by the gap.** For feasible `x`, any other feasible `x'`, and a
dual feasible `y`: `c·x - c·x' ≤ c·x - dualObjective y`. -/
theorem suboptimality_le_gap {x' : Fin n → 𝕜} (hx' : P.Feasible x') {y : Fin m → 𝕜}
    (hy : P.InDualCone y) (hres : ∀ j, P.residual P.c y j = 0) (x : Fin n → 𝕜) :
    P.objective x - P.objective x' ≤ P.objective x - P.dualObjective y := by
  have := P.weak_duality hx' hy hres
  linarith

/-- An optimal point: feasible, and no feasible point has a lower objective. -/
def IsOptimal (x : Fin n → 𝕜) : Prop := P.Feasible x ∧ ∀ x', P.Feasible x' → P.objective x ≤ P.objective x'

/-- **Zero gap means optimal.** A feasible `x` whose objective equals the dual objective of a
dual feasible `y` is optimal. -/
theorem optimal_of_zero_gap {x : Fin n → 𝕜} (hx : P.Feasible x) {y : Fin m → 𝕜}
    (hy : P.InDualCone y) (hres : ∀ j, P.residual P.c y j = 0)
    (hgap : P.objective x = P.dualObjective y) : P.IsOptimal x := by
  refine ⟨hx, fun x' hx' => ?_⟩
  have := P.weak_duality hx' hy hres
  rw [hgap]; exact this

/-- For `x` in its box, `Kkt.evaluate`'s primal residual is zero exactly when `x` is feasible. -/
theorem feasible_iff_primalResidualSq_eq_zero {x : Fin n → 𝕜} (hbox : P.InBox x) :
    P.Feasible x ↔ P.primalResidualSq x = 0 := by
  have hnn : ∀ i ∈ (univ : Finset (Fin m)),
      0 ≤ (if i.val < P.numEq then (P.Kx x i - P.q i) ^ 2
        else (max (P.q i - P.Kx x i) 0) ^ 2) := by
    intro i _; split_ifs <;> positivity
  unfold primalResidualSq
  rw [Finset.sum_eq_zero_iff_of_nonneg hnn]
  constructor
  · rintro ⟨heq, hineq, -⟩ i _
    split_ifs with hi
    · simp [heq i hi]
    · have := hineq i (not_lt.mp hi)
      simp [max_eq_right (sub_nonpos.mpr this)]
  · intro h
    refine ⟨fun i hi => ?_, fun i hi => ?_, hbox⟩
    · have := h i (mem_univ _)
      simp only [hi, ↓reduceIte] at this
      exact sub_eq_zero.mp ((pow_eq_zero_iff two_ne_zero).mp this)
    · have := h i (mem_univ _)
      simp only [not_lt.mpr hi, ↓reduceIte] at this
      have h0 := (pow_eq_zero_iff two_ne_zero).mp this
      have := le_max_left (P.q i - P.Kx x i) 0
      linarith

/-- `Kkt.evaluate`'s dual residual is zero exactly when every reduced cost is absorbed. -/
theorem dualResidualSq_eq_zero_iff (y : Fin m → 𝕜) :
    P.dualResidualSq y = 0 ↔ ∀ j, P.residual P.c y j = 0 := by
  unfold dualResidualSq
  rw [Finset.sum_eq_zero_iff_of_nonneg (fun j _ => sq_nonneg _)]
  simp

/-- **Optimality from the KKT quantities.** If `x` is in its box and `y` in the dual cone (what
`Kkt.evaluate` assumes), and the primal residual, dual residual and duality gap that
`Kkt.evaluate` reports are all exactly zero, then `x` is feasible and optimal. -/
theorem optimal_of_kkt {x : Fin n → 𝕜} {y : Fin m → 𝕜} (hbox : P.InBox x)
    (hy : P.InDualCone y) (hp : P.primalResidualSq x = 0) (hd : P.dualResidualSq y = 0)
    (hgap : P.objective x - P.dualObjective y = 0) : P.IsOptimal x := by
  have hx := (P.feasible_iff_primalResidualSq_eq_zero hbox).mpr hp
  exact P.optimal_of_zero_gap hx hy ((P.dualResidualSq_eq_zero_iff y).mp hd)
    (sub_eq_zero.mp hgap)

end Prima.LP
