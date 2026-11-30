import Mathlib

noncomputable def deepMOND (a0 g : ℝ) : ℝ :=
  Real.sqrt (a0 * g)

theorem degenerazione
    (a0 g k : ℝ)
    (hk : 0 ≤ k) :
    deepMOND a0 (k^2 * g) =
    k * deepMOND a0 g := by
  unfold deepMOND
  rw [show a0 * (k^2 * g) =
    k^2 * (a0 * g) by ring]
  rw [Real.sqrt_mul (sq_nonneg k)]
  rw [Real.sqrt_sq hk]

theorem separazione_newton
    (k g : ℝ)
    (hk : 1 < k)
    (hg : 0 < g) :
    k * g < k^2 * g := by
  have hp : 0 < k * g :=
    mul_pos (by linarith) hg
  calc
    k * g = 1 * (k * g) := by ring
    _ < k * (k * g) :=
      mul_lt_mul_of_pos_right hk hp
    _ = k^2 * g := by ring

#print axioms degenerazione
#print axioms separazione_newton
