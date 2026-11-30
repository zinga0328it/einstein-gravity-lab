import Mathlib

theorem einstein_trace
    (R L k T : ℝ)
    (h : R - (1/2)*R*4 + L*4 = k*T) :
    R = 4*L - k*T := by
  linear_combination -h

theorem einstein_vacuum
    (R L : ℝ)
    (h : R - (1/2)*R*4 + L*4 = 0) :
    R = 4*L := by
  linarith

#print axioms einstein_trace
#print axioms einstein_vacuum
