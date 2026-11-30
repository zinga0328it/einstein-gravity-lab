import Mathlib

theorem test_NGC3198
    (k : ℝ)
    (h10 : k * (2 * 2368^2 + 12810^2)
        ≤ 2 * 15800^2)
    (h44 : 2 * 14000^2
        ≤ k * (2 * 4784^2 + 6163^2)) :
    False := by
  norm_num at h10 h44
  linarith

#print axioms test_NGC3198
