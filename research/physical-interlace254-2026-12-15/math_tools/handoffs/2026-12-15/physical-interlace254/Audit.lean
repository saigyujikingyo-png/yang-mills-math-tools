import Mathlib.Analysis.MeanInequalities
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/- Scalar checks only. The positive-operator and conditioning arguments are in the text. -/
noncomputable section
namespace Interlace254

/- No model of the Wilson integrals in this file. -/


variable {a b c d e f g h i j k l m n p q r s t u v w x y z : ℝ}


/- Menu estimates, disjointness tests and signed densities. -/






/- The common denominator, support and two reflected copies. -/
theorem cross_split (ha : x = a + b + 2*c) (hc : 0 ≤ c) :
    a+b ≤ x := by linarith

theorem negative_zero (hn : 0 ≤ a) (hd : 0 ≤ -a) : a = 0 := by linarith

theorem leakage_bound (ha : 0 < a) (hb : a*b ≤ c) : b ≤ c/a :=
  (le_div_iff₀ ha).2 (by linarith)

theorem block_budget (hb : 0 < b) (hc : b*c ≤ a)
    (hn : 0 ≤ n) (hx : x ≤ n*c) : x ≤ n/b*a := by
  rw [div_mul_eq_mul_div]
  apply (le_div_iff₀ hb).2
  nlinarith [mul_le_mul_of_nonneg_left hc hn, mul_le_mul_of_nonneg_right hx hb.le]

theorem square_charge (h : 0 ≤ x) (hk : x ≤ k) : x*x ≤ k*x :=
  mul_le_mul_of_nonneg_right hk h

theorem trace_control (ha : x ≤ a*b) (hb : b ≤ c*d) (h : 0 ≤ a) :
    x ≤ a*c*d := by nlinarith [mul_le_mul_of_nonneg_left hb h]

theorem too_small (hx : x*x ≤ 0) : x = 0 := by nlinarith [sq_nonneg x]

theorem denominator_split (h : x = y + z) (h₁ : 0 ≤ y) (h₂ : 0 ≤ z) :
    0 ≤ x ∧ y ≤ x ∧ z ≤ x := by constructor <;> [linarith; constructor <;> linarith]

theorem mirror_diff
    (hc : x = c*b) (hn : n ≠ 0) :
    ((n-1)/n*v*w + x/n) + ((n-1)/n*w*v + x/n) - v*v - w*w =
    -(v-w)^2 + 2/n*(c*b-v*w) := by rw [hc]; field_simp; ring

theorem zero_mirror (h : 0 ≤ -(v-w)^2 + 2*(0*b-v*w)) : v = 0 ∧ w = 0 := by
  constructor <;> nlinarith [sq_nonneg v, sq_nonneg w]

theorem support_test (h : x*x ≤ a*0) : x = 0 := by nlinarith [sq_nonneg x]

theorem eigenspace_count (hd : 2 ≤ d) (hr : d*d ≤ r) : 4 ≤ r := by nlinarith

theorem trace_count (h : r = x + 2*y) : y = (r - x)/2 := by linarith

theorem pair_contribution (h : r = d^2+d^2) : (r - 0)/2 = d^2 := by linarith

theorem transpose_count (h : r = d^2) : (r-d)/2 = d*(d-1)/2 := by linarith

theorem quaternion_count (h : r = d^2) : (r+d)/2 = d*(d+1)/2 := by linarith

theorem entangled_input : 0 ≤ a*a + 2*a*d + d*d := by nlinarith [sq_nonneg (a+d)]

theorem wrong_transpose : (0:ℝ)*0 + 2*1*(-1) + 0*0 = -2 := by norm_num

theorem off_diagonal_empty (hx : x*x+y*y ≤ 0*b) : x = 0 ∧ y = 0 := by
  constructor <;> nlinarith [sq_nonneg x, sq_nonneg y]

theorem two_bases (h : t*x = x*s) (hx : x ≠ 0) : t = s :=
  mul_right_cancel₀ hx (h.trans (mul_comm x s))

theorem center_negative (h : a = x+y) (hk : b = x-y) :
    y = (a-b)/2 := by linarith

theorem signed_trace (h : a = x+y) (hk : b = x-y) (hy : 0 ≤ y) :
    b ≤ a := by linarith

theorem exchange_cost (h : x+2 ≤ y) (hc : y ≤ x+z) : 2 ≤ z := by linarith

#print axioms cross_split
#print axioms negative_zero
#print axioms leakage_bound
#print axioms block_budget
#print axioms square_charge
#print axioms trace_control
#print axioms too_small
#print axioms denominator_split
#print axioms mirror_diff
#print axioms zero_mirror
#print axioms support_test
#print axioms eigenspace_count
#print axioms trace_count
#print axioms pair_contribution
#print axioms transpose_count
#print axioms quaternion_count
#print axioms entangled_input
#print axioms wrong_transpose
#print axioms off_diagonal_empty
#print axioms two_bases
#print axioms center_negative
#print axioms signed_trace
#print axioms exchange_cost

end Interlace254
