import Mathlib

theorem confutazione :
    (5/3 : ℝ)^2 * (1-(4/5 : ℝ)^2) = 1 ∧
    (5/3 : ℝ)^2 + (4/3 : ℝ)^2 ≠ 1 := by
  constructor <;> norm_num

#print axioms confutazione
