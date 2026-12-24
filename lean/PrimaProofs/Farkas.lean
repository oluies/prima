import PrimaProofs.LP

/-!
# Soundness of the infeasibility test (`Certificates.primalInfeasibility`)

`primalInfeasibility` is handed a dual vector `y`, forms the homogeneous reduced cost
`r = -Kᵀy`, and computes

* the certificate value `q·y + ∑_{r_j>0, l_j finite} l_j r_j + ∑_{r_j<0, u_j finite} u_j r_j`
  (`dualValue 0 y` here), which must be positive, and
* a shortfall: the Euclidean combination of the reduced costs no finite bound absorbs, each
  divided by its column's norm, and of the dual-cone violation, all divided by `‖y‖`
  (`farkasShortfall` here). Prima declares infeasibility when it is at most a tolerance `ε`.

`farkas_exact` is the case of a shortfall of exactly zero, over any ordered field.
`farkas_of_shortfall_zero` restates it in terms of `farkasShortfall`. `farkas_value_le`,
`farkas_approx` and the two radius theorems say what a shortfall `ε > 0` buys: not
infeasibility, but that no feasible point lies within an explicit radius.
-/

namespace Prima.LP

open Finset

section Field

variable {𝕜 : Type*} [Field 𝕜] [LinearOrder 𝕜] [IsStrictOrderedRing 𝕜]
variable {m n : ℕ} (P : LP 𝕜 m n)

/-- **Farkas certificate, exact.** If `y` is non-negative on every inequality row, every
component of `r = -Kᵀy` is absorbed (`r_j > 0` only where `l_j` is finite, `r_j < 0` only where
`u_j` is finite), and the certificate value `dualValue 0 y` is positive, the feasible set is
empty. -/
theorem farkas_exact {y : Fin m → 𝕜} (hcone : P.InDualCone y)
    (habs : ∀ j, (0 < P.reduced 0 y j → (P.lower j).isSome) ∧
      (P.reduced 0 y j < 0 → (P.upper j).isSome))
    (hval : 0 < P.dualValue 0 y) : ¬ ∃ x, P.Feasible x := by
  rintro ⟨x, hx⟩
  have h := P.master hx 0 y
  have hr : ∀ j, P.residual 0 y j = 0 := fun j => unabsorbed_eq_zero_iff.mpr (habs j)
  have hc : ∀ i, P.coneNeg y i = 0 := (P.coneNeg_eq_zero_iff y).mpr hcone
  simp only [hr, hc, zero_mul, Finset.sum_const_zero, add_zero, sub_zero, Pi.zero_apply] at h
  linarith

end Field

noncomputable section Real

variable {m n : ℕ} (P : LP ℝ m n)

/-- A non-zero vector has a positive Euclidean norm. -/
theorem sqrt_sum_sq_pos {ι : Type*} [Fintype ι] {y : ι → ℝ} (hy : y ≠ 0) :
    0 < √(∑ i, y i ^ 2) := by
  apply Real.sqrt_pos.mpr
  obtain ⟨i, hi⟩ := Function.ne_iff.mp hy
  have : 0 < y i ^ 2 := by simpa [sq_pos_iff] using hi
  exact lt_of_lt_of_le this (Finset.single_le_sum (f := fun i => y i ^ 2)
    (fun i _ => sq_nonneg _) (mem_univ i))

/-- `‖K_{·j}‖₂`, the norm of column `j`. -/
noncomputable def colNorm (j : Fin n) : ℝ := √(∑ i, P.K i j ^ 2)

/-- The quantity Prima compares with its tolerance:
`√(∑_j (residual_j / ‖K_{·j}‖)² + ∑_i coneNeg_i²) / ‖y‖`. Division by a zero column norm is `0`
in Lean, as it is in Prima (`scaled` returns `0.0` for an empty column), and the residual of an
empty column is zero anyway (`residual_eq_zero_of_colNorm_eq_zero`). -/
noncomputable def farkasShortfall (y : Fin m → ℝ) : ℝ :=
  √(∑ j, (P.residual 0 y j / P.colNorm j) ^ 2 + ∑ i, P.coneNeg y i ^ 2) / √(∑ i, y i ^ 2)

/-- The norm in which an approximate certificate excludes feasible points:
`√(∑_j (‖K_{·j}‖ x_j)² + ∑_{i : y_i < 0, inequality} ((Kx)_i - q_i)²)`. The second sum is over
the rows where `y` leaves the dual cone, and is empty when `y` is in it. -/
noncomputable def certNorm (y : Fin m → ℝ) (x : Fin n → ℝ) : ℝ :=
  √(∑ j, (P.colNorm j * x j) ^ 2 + ∑ i, (if P.coneNeg y i = 0 then 0 else P.slack x i) ^ 2)

theorem residual_eq_zero_of_colNorm_eq_zero {y : Fin m → ℝ} {j : Fin n}
    (h : P.colNorm j = 0) : P.residual 0 y j = 0 := by
  have hsum : ∑ i, P.K i j ^ 2 = 0 :=
    (Real.sqrt_eq_zero (Finset.sum_nonneg fun i _ => sq_nonneg _)).mp h
  rw [Finset.sum_eq_zero_iff_of_nonneg (fun i _ => sq_nonneg _)] at hsum
  have hK : ∀ i, P.K i j = 0 := fun i => pow_eq_zero_iff two_ne_zero |>.mp (hsum i (mem_univ _))
  have : P.reduced 0 y j = 0 := by simp [reduced, Kty, hK]
  simp [residual, this, unabsorbed]

/-- The core estimate. For every feasible `x`,
`dualValue 0 y ≤ √(∑_j (residual_j/‖K_{·j}‖)² + ∑_i coneNeg_i²) · certNorm y x`. -/
theorem farkas_value_le {x : Fin n → ℝ} (hx : P.Feasible x) (y : Fin m → ℝ) :
    P.dualValue 0 y ≤
      √(∑ j, (P.residual 0 y j / P.colNorm j) ^ 2 + ∑ i, P.coneNeg y i ^ 2) * P.certNorm y x := by
  have h := P.master hx 0 y
  simp only [Pi.zero_apply, zero_mul, Finset.sum_const_zero] at h
  -- Write the right-hand side of `h` as one inner product over columns and rows.
  let f : Fin n ⊕ Fin m → ℝ := Sum.elim (fun j => P.residual 0 y j / P.colNorm j) (P.coneNeg y)
  let g : Fin n ⊕ Fin m → ℝ := Sum.elim (fun j => -(P.colNorm j * x j))
    (fun i => if P.coneNeg y i = 0 then 0 else P.slack x i)
  have hcol : ∀ j, -(P.residual 0 y j * x j) =
      P.residual 0 y j / P.colNorm j * -(P.colNorm j * x j) := by
    intro j
    by_cases hc : P.colNorm j = 0
    · simp [P.residual_eq_zero_of_colNorm_eq_zero hc, hc]
    · field_simp
  have hrow : ∀ i, P.coneNeg y i * P.slack x i =
      P.coneNeg y i * (if P.coneNeg y i = 0 then 0 else P.slack x i) := by
    intro i; split_ifs with hc <;> simp [hc]
  have hfg : ∑ k, f k * g k =
      -(∑ j, P.residual 0 y j * x j) + ∑ i, P.coneNeg y i * P.slack x i := by
    rw [Fintype.sum_sum_type, ← Finset.sum_neg_distrib]
    simp only [f, g, Sum.elim_inl, Sum.elim_inr]
    congr 1
    · exact Finset.sum_congr rfl fun j _ => (hcol j).symm
    · exact Finset.sum_congr rfl fun i _ => (hrow i).symm
  have hcs := Real.sum_mul_le_sqrt_mul_sqrt univ f g
  have hf2 : ∑ k, f k ^ 2 =
      ∑ j, (P.residual 0 y j / P.colNorm j) ^ 2 + ∑ i, P.coneNeg y i ^ 2 := by
    rw [Fintype.sum_sum_type]; rfl
  have hg2 : ∑ k, g k ^ 2 = ∑ j, (P.colNorm j * x j) ^ 2 +
      ∑ i, (if P.coneNeg y i = 0 then 0 else P.slack x i) ^ 2 := by
    rw [Fintype.sum_sum_type]; simp [g]
  rw [hf2, hg2, hfg] at hcs
  unfold certNorm
  linarith

/-- **Farkas certificate with a tolerance.** If `y ≠ 0` and Prima's shortfall is at most `ε`,
every feasible `x` satisfies `dualValue 0 y ≤ ε · ‖y‖ · certNorm y x`. -/
theorem farkas_approx {y : Fin m → ℝ} (hy : y ≠ 0) {ε : ℝ} (hε : P.farkasShortfall y ≤ ε)
    {x : Fin n → ℝ} (hx : P.Feasible x) :
    P.dualValue 0 y ≤ ε * √(∑ i, y i ^ 2) * P.certNorm y x := by
  have hpos := sqrt_sum_sq_pos hy
  have h := P.farkas_value_le hx y
  have heq : √(∑ j, (P.residual 0 y j / P.colNorm j) ^ 2 + ∑ i, P.coneNeg y i ^ 2) =
      P.farkasShortfall y * √(∑ i, y i ^ 2) := by
    unfold farkasShortfall; field_simp
  rw [heq] at h
  have hn : 0 ≤ P.certNorm y x := Real.sqrt_nonneg _
  calc P.dualValue 0 y ≤ P.farkasShortfall y * √(∑ i, y i ^ 2) * P.certNorm y x := h
    _ ≤ ε * √(∑ i, y i ^ 2) * P.certNorm y x := by gcongr

/-- **Exclusion radius.** If `y ≠ 0`, the certificate value `V = dualValue 0 y` is positive and
the shortfall is at most `ε > 0`, then no feasible point has `certNorm y x < V / (ε ‖y‖)`.
This does **not** say the problem is infeasible: feasible points may exist further out. -/
theorem farkas_radius {y : Fin m → ℝ} (hy : y ≠ 0) {ε : ℝ} (hε0 : 0 < ε)
    (hε : P.farkasShortfall y ≤ ε) {x : Fin n → ℝ} (hx : P.Feasible x) :
    P.dualValue 0 y / (ε * √(∑ i, y i ^ 2)) ≤ P.certNorm y x := by
  have hpos := sqrt_sum_sq_pos hy
  rw [div_le_iff₀ (by positivity)]
  have := P.farkas_approx hy hε hx
  linarith

/-- **Exclusion radius in the Euclidean norm**, for `y` in the dual cone (as every PDHG
iterate and every average of them is). If additionally every column norm is at most `C > 0`,
no feasible point has `‖x‖₂ < V / (ε ‖y‖ C)`. -/
theorem farkas_radius_euclidean {y : Fin m → ℝ} (hy : y ≠ 0) (hcone : P.InDualCone y)
    {ε : ℝ} (hε0 : 0 < ε) (hε : P.farkasShortfall y ≤ ε) {C : ℝ} (hC0 : 0 < C)
    (hC : ∀ j, P.colNorm j ≤ C) {x : Fin n → ℝ} (hx : P.Feasible x) :
    P.dualValue 0 y / (ε * √(∑ i, y i ^ 2) * C) ≤ √(∑ j, x j ^ 2) := by
  have hr := P.farkas_radius hy hε0 hε hx
  have hc : ∀ i, P.coneNeg y i = 0 := (P.coneNeg_eq_zero_iff y).mpr hcone
  have hcn : P.certNorm y x ≤ C * √(∑ j, x j ^ 2) := by
    unfold certNorm
    simp only [hc, ↓reduceIte, ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow,
      Finset.sum_const_zero, add_zero]
    rw [← Real.sqrt_sq hC0.le, ← Real.sqrt_mul (sq_nonneg _)]
    apply Real.sqrt_le_sqrt
    rw [Finset.mul_sum]
    refine Finset.sum_le_sum fun j _ => ?_
    have h0 : 0 ≤ P.colNorm j := Real.sqrt_nonneg _
    have := hC j
    rw [mul_pow]
    exact mul_le_mul_of_nonneg_right (pow_le_pow_left₀ h0 this 2) (sq_nonneg _)
  rw [← div_div, div_le_iff₀ hC0]
  linarith [mul_comm C (√(∑ j, x j ^ 2))]

/-- Prima's shortfall is zero exactly when the conditions of `farkas_exact` hold (for
`y ≠ 0`). -/
theorem farkasShortfall_eq_zero_iff {y : Fin m → ℝ} (hy : y ≠ 0) :
    P.farkasShortfall y = 0 ↔ P.InDualCone y ∧ ∀ j, P.residual 0 y j = 0 := by
  have hpos := sqrt_sum_sq_pos hy
  unfold farkasShortfall
  rw [div_eq_zero_iff, or_iff_left hpos.ne',
    Real.sqrt_eq_zero (add_nonneg (Finset.sum_nonneg fun _ _ => sq_nonneg _)
      (Finset.sum_nonneg fun _ _ => sq_nonneg _)),
    add_eq_zero_iff_of_nonneg (Finset.sum_nonneg fun _ _ => sq_nonneg _)
      (Finset.sum_nonneg fun _ _ => sq_nonneg _),
    Finset.sum_eq_zero_iff_of_nonneg (fun _ _ => sq_nonneg _),
    Finset.sum_eq_zero_iff_of_nonneg (fun _ _ => sq_nonneg _), ← P.coneNeg_eq_zero_iff]
  simp only [mem_univ, forall_const, ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true,
    pow_eq_zero_iff, div_eq_zero_iff]
  constructor
  · rintro ⟨hr, hc⟩
    refine ⟨hc, fun j => ?_⟩
    rcases hr j with h | h
    · exact h
    · exact P.residual_eq_zero_of_colNorm_eq_zero h
  · rintro ⟨hc, hr⟩
    exact ⟨fun j => Or.inl (hr j), hc⟩

/-- **`primalInfeasibility` returning shortfall `0` with a positive value proves
infeasibility.** -/
theorem farkas_of_shortfall_zero {y : Fin m → ℝ} (hy : y ≠ 0)
    (h0 : P.farkasShortfall y = 0) (hval : 0 < P.dualValue 0 y) : ¬ ∃ x, P.Feasible x := by
  obtain ⟨hcone, hr⟩ := (P.farkasShortfall_eq_zero_iff hy).mp h0
  exact P.farkas_exact hcone (fun j => unabsorbed_eq_zero_iff.mp (hr j)) hval

end Real

end Prima.LP
