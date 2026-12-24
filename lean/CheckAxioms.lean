import PrimaProofs

/-!
The axioms each main theorem rests on. CI requires every line to name only Lean's three
standard axioms (`propext`, `Classical.choice`, `Quot.sound`): a `sorry` shows up here as
`sorryAx`, and a stray `axiom` under its own name.

    lake env lean CheckAxioms.lean
-/

#print axioms Prima.absorbed_add_unabsorbed_mul_le
#print axioms Prima.unabsorbed_eq_zero_iff
#print axioms Prima.LP.master
#print axioms Prima.LP.farkas_exact
#print axioms Prima.LP.farkas_value_le
#print axioms Prima.LP.farkas_approx
#print axioms Prima.LP.farkas_radius
#print axioms Prima.LP.farkas_radius_euclidean
#print axioms Prima.LP.farkasShortfall_eq_zero_iff
#print axioms Prima.LP.farkas_of_shortfall_zero
#print axioms Prima.LP.feasible_add_smul
#print axioms Prima.LP.unbounded
#print axioms Prima.LP.isRecession_of_dualShortfall_eq_zero
#print axioms Prima.LP.unbounded_of_dualShortfall_zero
#print axioms Prima.LP.weak_duality_inexact
#print axioms Prima.LP.weak_duality
#print axioms Prima.LP.suboptimality_le_gap
#print axioms Prima.LP.optimal_of_zero_gap
#print axioms Prima.LP.feasible_iff_primalResidualSq_eq_zero
#print axioms Prima.LP.dualResidualSq_eq_zero_iff
#print axioms Prima.LP.optimal_of_kkt
