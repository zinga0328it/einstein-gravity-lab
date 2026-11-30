import Mathlib

theorem gravita_parallela
    (G M Mp Md α r : ℝ)
    (h : Md = α * Mp) :
    G * (M + Md) / r =
    G * (M + α * Mp) / r := by
  rw [h]

#print axioms gravita_parallela

theorem massa_effettiva
    (G M Mp α r v : ℝ)
    (hG : G ≠ 0)
    (hr : r ≠ 0)
    (h : v^2 = G * (M + α * Mp) / r) :
    M + α * Mp = v^2 * r / G := by
  apply (eq_div_iff hG).2
  rw [mul_comm]
  exact ((eq_div_iff hr).mp h).symm
