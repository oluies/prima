import PrimaProofs.LP

/-!
# Soundness of the unboundedness test (`Certificates.dualInfeasibility`)

A recession direction with a negative cost proves the objective unbounded below **only on a
non-empty feasible set**: on an empty one there is nothing to be unbounded. `Presolve.scala`
makes the same point (`unboundedIfFeasible`), and `unbounded` below takes a feasible point as a
hypothesis. The test itself does not establish one.
-/

namespace Prima.LP

open Finset

variable {𝕜 : Type*} [Field 𝕜] [LinearOrder 𝕜] [IsStrictOrderedRing 𝕜]
variable {m n : ℕ} (P : LP 𝕜 m n)

/-- `d` is a recession direction of the feasible set, in the sense `dualInfeasibility` tests:
equality rows unchanged, inequality rows non-decreasing, and no component moving towards a
finite bound. -/
def IsRecession (d : Fin n → 𝕜) : Prop :=
  (∀ i : Fin m, i.val < P.numEq → P.Kx d i = 0) ∧
  (∀ i : Fin m, P.numEq ≤ i.val → 0 ≤ P.Kx d i) ∧
  (∀ j, 0 < d j → P.upper j = none) ∧
  (∀ j, d j < 0 → P.lower j = none)

omit [LinearOrder 𝕜] [IsStrictOrderedRing 𝕜] in
theorem Kx_add_smul (x d : Fin n → 𝕜) (t : 𝕜) (i : Fin m) :
    P.Kx (fun j => x j + t * d j) i = P.Kx x i + t * P.Kx d i := by
  simp only [Kx, mul_add, Finset.sum_add_distrib, Finset.mul_sum]
  congr 1
  refine Finset.sum_congr rfl fun j _ => ?_
  ring

/-- Moving any distance `t ≥ 0` along a recession direction keeps a feasible point feasible. -/
theorem feasible_add_smul {x d : Fin n → 𝕜} (hx : P.Feasible x) (hd : P.IsRecession d)
    {t : 𝕜} (ht : 0 ≤ t) : P.Feasible (fun j => x j + t * d j) := by
  obtain ⟨heq, hineq, hbox⟩ := hx
  obtain ⟨deq, dineq, dup, dlo⟩ := hd
  refine ⟨fun i hi => ?_, fun i hi => ?_, fun j => ⟨fun a ha => ?_, fun b hb => ?_⟩⟩
  · rw [P.Kx_add_smul, heq i hi, deq i hi]; ring
  · rw [P.Kx_add_smul]
    have := hineq i hi
    have := dineq i hi
    nlinarith
  · have hxa := (hbox j).1 a ha
    rcases lt_or_ge (d j) 0 with h | h
    · rw [dlo j h] at ha; cases ha
    · nlinarith
  · have hxb := (hbox j).2 b hb
    rcases lt_or_ge 0 (d j) with h | h
    · rw [dup j h] at hb; cases hb
    · nlinarith

/-- **Unboundedness, exact.** If the feasible set is non-empty and `d` is a recession direction
with `c·d < 0`, the objective is unbounded below: every `M` is beaten by some feasible point. -/
theorem unbounded {x₀ d : Fin n → 𝕜} (hx₀ : P.Feasible x₀) (hd : P.IsRecession d)
    (hcd : ∑ j, P.c j * d j < 0) :
    ∀ M : 𝕜, ∃ x, P.Feasible x ∧ P.objective x < M := by
  intro M
  set s := ∑ j, P.c j * d j
  set t := (|P.objective x₀ - M| + 1) / (-s)
  have hs : 0 < -s := neg_pos.mpr hcd
  have ht : 0 ≤ t := div_nonneg (by positivity) hs.le
  refine ⟨_, P.feasible_add_smul hx₀ hd ht, ?_⟩
  have hobj : P.objective (fun j => x₀ j + t * d j) = P.objective x₀ + t * s := by
    simp only [objective, mul_add, Finset.sum_add_distrib, s, Finset.mul_sum]
    have : ∑ j, P.c j * (t * d j) = ∑ j, t * (P.c j * d j) :=
      Finset.sum_congr rfl fun j _ => by ring
    rw [this]; ring
  have hts : t * s = -(|P.objective x₀ - M| + 1) := by
    have hs0 : s ≠ 0 := hcd.ne
    simp only [t]; field_simp
  rw [hobj, hts]
  have := le_abs_self (P.objective x₀ - M)
  linarith

noncomputable section Real

variable {m n : ℕ} (P : LP ℝ m n)

/-- `‖K_{i·}‖₂`, the norm of row `i`. -/
noncomputable def rowNorm (i : Fin m) : ℝ := √(∑ j, P.K i j ^ 2)

/-- How far row `i` of `Kd` is from what a recession direction needs: all of it on an equality
row, its negative part on an inequality row. -/
def rowViolation (d : Fin n → ℝ) (i : Fin m) : ℝ :=
  if i.val < P.numEq then P.Kx d i else min (P.Kx d i) 0

/-- `d_j` where it moves towards a finite bound, `0` otherwise. -/
def boundViolation (d : Fin n → ℝ) (j : Fin n) : ℝ :=
  if 0 < d j then (match P.upper j with | some _ => d j | none => 0)
  else if d j < 0 then (match P.lower j with | some _ => d j | none => 0)
  else 0

/-- The quantity `dualInfeasibility` compares with its tolerance:
`√(∑_i (rowViolation_i / ‖K_{i·}‖)² + ∑_j boundViolation_j²) / ‖d‖`. -/
noncomputable def dualShortfall (d : Fin n → ℝ) : ℝ :=
  √(∑ i, (P.rowViolation d i / P.rowNorm i) ^ 2 + ∑ j, P.boundViolation d j ^ 2) /
    √(∑ j, d j ^ 2)

theorem Kx_eq_zero_of_rowNorm_eq_zero {d : Fin n → ℝ} {i : Fin m} (h : P.rowNorm i = 0) :
    P.Kx d i = 0 := by
  have hsum : ∑ j, P.K i j ^ 2 = 0 :=
    (Real.sqrt_eq_zero (Finset.sum_nonneg fun j _ => sq_nonneg _)).mp h
  rw [Finset.sum_eq_zero_iff_of_nonneg (fun j _ => sq_nonneg _)] at hsum
  have hK : ∀ j, P.K i j = 0 := fun j => pow_eq_zero_iff two_ne_zero |>.mp (hsum j (mem_univ _))
  simp [Kx, hK]

/-- `dualInfeasibility` returning shortfall `0` means `d` is a recession direction. -/
theorem isRecession_of_dualShortfall_eq_zero {d : Fin n → ℝ}
    (h0 : P.dualShortfall d = 0) : P.IsRecession d := by
  unfold dualShortfall at h0
  rcases div_eq_zero_iff.mp h0 with h | h
  · rw [Real.sqrt_eq_zero (add_nonneg (Finset.sum_nonneg fun _ _ => sq_nonneg _)
      (Finset.sum_nonneg fun _ _ => sq_nonneg _)),
      add_eq_zero_iff_of_nonneg (Finset.sum_nonneg fun _ _ => sq_nonneg _)
        (Finset.sum_nonneg fun _ _ => sq_nonneg _),
      Finset.sum_eq_zero_iff_of_nonneg (fun _ _ => sq_nonneg _),
      Finset.sum_eq_zero_iff_of_nonneg (fun _ _ => sq_nonneg _)] at h
    obtain ⟨hr, hb⟩ := h
    have hrow : ∀ i, P.rowViolation d i = 0 := by
      intro i
      have := (pow_eq_zero_iff two_ne_zero).mp (hr i (mem_univ _))
      rcases div_eq_zero_iff.mp this with h | h
      · exact h
      · simp [rowViolation, P.Kx_eq_zero_of_rowNorm_eq_zero h]
    have hbd : ∀ j, P.boundViolation d j = 0 :=
      fun j => (pow_eq_zero_iff two_ne_zero).mp (hb j (mem_univ _))
    refine ⟨fun i hi => ?_, fun i hi => ?_, fun j hj => ?_, fun j hj => ?_⟩
    · have := hrow i; simpa [rowViolation, hi] using this
    · have := hrow i
      simp only [rowViolation, not_lt.mpr hi, ↓reduceIte] at this
      by_contra hneg
      rw [min_eq_left (le_of_lt (not_le.mp hneg))] at this
      exact (not_le.mp hneg).ne this
    · have := hbd j
      simp only [boundViolation, hj, ↓reduceIte] at this
      cases hu : P.upper j with
      | none => rfl
      | some b => rw [hu] at this; exact absurd this hj.ne'
    · have := hbd j
      simp only [boundViolation, not_lt.mpr hj.le, hj, ↓reduceIte] at this
      cases hl : P.lower j with
      | none => rfl
      | some a => rw [hl] at this; exact absurd this hj.ne
  · -- `‖d‖ = 0`: then `d = 0`, which is a recession direction of every LP.
    have hsum := (Real.sqrt_eq_zero (Finset.sum_nonneg fun _ _ => sq_nonneg _)).mp h
    rw [Finset.sum_eq_zero_iff_of_nonneg (fun _ _ => sq_nonneg _)] at hsum
    have hd : ∀ j, d j = 0 := fun j => (pow_eq_zero_iff two_ne_zero).mp (hsum j (mem_univ _))
    have hKx : ∀ i, P.Kx d i = 0 := fun i => by simp [Kx, hd]
    exact ⟨fun i _ => hKx i, fun i _ => (hKx i).ge, fun j hj => absurd (hd j) hj.ne',
      fun j hj => absurd (hd j) hj.ne⟩

/-- **`dualInfeasibility` returning shortfall `0` with `c·d < 0`, on a problem with a feasible
point, proves the objective unbounded below.** -/
theorem unbounded_of_dualShortfall_zero {x₀ d : Fin n → ℝ} (hx₀ : P.Feasible x₀)
    (h0 : P.dualShortfall d = 0) (hcd : ∑ j, P.c j * d j < 0) :
    ∀ M : ℝ, ∃ x, P.Feasible x ∧ P.objective x < M :=
  P.unbounded hx₀ (P.isRecession_of_dualShortfall_eq_zero h0) hcd

end Real

end Prima.LP
