import Mathlib

theorem einstein_check
    (m c β γ : ℝ)
    (h : γ^2 * (1 - β^2) = 1) :
    (γ*m*c^2)^2 +
    (γ*m*β*c)^2*c^2 = m^2*c^4 := by
  calc
    _ = (γ^2 * (1-β^2)) *
        (m^2*c^4) := by ring
    _ = m^2*c^4 := by rw [h, one_mul]

#print axioms einstein_check
