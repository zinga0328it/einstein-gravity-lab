import Mathlib

theorem einstein_nd
    (n R L k T : ℝ)
    (hn : n ≠ 2)
    (h : R - R*n/2 + L*n = k*T) :
    R = (2*(n*L-k*T))/(n-2) := by
  apply (eq_div_iff (sub_ne_zero.mpr hn)).2
  nlinarith [h]

#print axioms einstein_nd
