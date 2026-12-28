import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/- Scalar estimates only. -/
namespace Trellis254
variable {a b c d h p q r t x y z : ℝ}

theorem cycle (g : 0 ≤ b)
    (hc : c^4 ≤ a*b) (ha : a ≤ x^2) (hb : b ≤ y^2) :
    c^4 ≤ x^2*y^2 :=
  hc.trans (mul_le_mul ha hb g (sq_nonneg _))

theorem truncated_pair (ha : 0 ≤ a) (hb : 0 ≤ b)
    (h : a ≤ p) (g : b ≤ p) : a*b ≤ p*min a b := by
  rcases le_total a b with h1 | h1
  · rw [min_eq_left h1, mul_comm a b]
    exact mul_le_mul_of_nonneg_right g ha
  · rw [min_eq_right h1]
    exact mul_le_mul_of_nonneg_right h hb

theorem schur_entry (h : 0 ≤ x) (g : p*r*t ≤ z*x) :
    p*r*(x*t) ≤ z*x^2 := by nlinarith [mul_le_mul_of_nonneg_right g h]

theorem low_square (h : 0 ≤ x) (g : x ≤ y+z) :
    x^2 ≤ y*x+z*x := by nlinarith [mul_le_mul_of_nonneg_right g h]

theorem repeated (h : 0 < p) (h1 : 0 ≤ a)
    (h2 : a ≤ 1) (hp : p ≤ 1) :
    (a*b - p*p)^2 ≤ 2*((a-p)^2+(b-p)^2) := by
  have ha : (a*(b-p))^2 ≤ (b-p)^2 := by
    nlinarith [mul_nonneg (show 0 ≤ 1-a^2 by nlinarith) (sq_nonneg (b-p))]
  have hb : (p*(a-p))^2 ≤ (a-p)^2 := by
    nlinarith [mul_nonneg (show 0 ≤ 1-p^2 by nlinarith) (sq_nonneg (a-p))]
  nlinarith [sq_nonneg (a*(b-p)-p*(a-p))]

theorem cs_root (g : 0 ≤ y) (a : x^2 ≤ y^2) : x ≤ y := by
  nlinarith

theorem affinity_cost (h : 0 ≤ c) (a : c ≤ 2) (b : 0 ≤ p)
    (i : x ≤ c*y) (j : y ≤ p) : x ≤ 2*p := by
  exact i.trans ((mul_le_mul_of_nonneg_left j h).trans (mul_le_mul_of_nonneg_right a b))

#print axioms cycle
#print axioms truncated_pair
#print axioms schur_entry
#print axioms low_square
#print axioms repeated
#print axioms cs_root
#print axioms affinity_cost
end Trellis254
