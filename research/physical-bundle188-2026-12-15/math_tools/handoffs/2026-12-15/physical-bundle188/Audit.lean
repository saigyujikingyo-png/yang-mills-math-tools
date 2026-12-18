import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic

/- Scalar checks only. The positive-operator and conditioning arguments are in the text. -/
noncomputable section
namespace Bundle188

theorem product_two (a b c d : ℝ) :
    a*b-c*d = (a-c)*b + c*(b-d) := by ring

theorem product_four (a b c d : ℝ) :
    1-a*b*c*d = 1-a+a*(1-b)+a*b*(1-c)+a*b*c*(1-d) := by ring

theorem row_test (eta k eps d : ℝ) (h : (k+1)*eta = eps/8)
    (g : d ≤ (k+1)*(eta+eta)) : d ≤ eps/4 := by nlinarith

theorem test_back (eta k eps d u : ℝ) (he : 0 < eps)
    (h : (k+1)*eta = eps/8) (g : d - u ≤ (k+1)*eta)
    (hd : eps < d) : eps/2 < u := by linarith

theorem twice_union (a b c e f g : ℝ) (ha : a ≤ b+e) (hb : b ≤ c+f)
    (hc : c ≤ e+g) : a ≤ 2*e+f+g := by linarith

theorem bad_count (x m : ℝ) (h : x < 1/2) (hm : 4*(x-1)^2 ≤ m) : 1 ≤ m := by
  nlinarith [sq_nonneg (x-1/2)]

theorem cut_distance (a b c d e u v z : ℝ) (ha : a ≤ b + u) (hb : b ≤ c+v)
    (hc : c ≤ d+z) (hd : d ≤ e) : a ≤ e+u+v+z := by linarith

theorem remove_bad (e p d : ℝ) (h : d ≤ e+p) (he : p ≤ e) : d ≤ 2*e := by
  linarith

theorem shift_windows (w : ℝ) (hw : w < 1/4) : 0 < 1-4*w := by linarith

theorem two_columns (a b c d : ℝ) :
    (a-b)*(c-d) = a*c - b*c - a*d + b*d := by ring

theorem mix_cancel (a b : ℝ) :
    a^2 - 2*(a*b) + b^2 = (a-b)^2 := by ring

theorem weighted_column (p t h x : ℝ) (h1 : h^2 = p) :
    (h*t)^2*x = p*t^2*x := by rw [mul_pow,h1]

theorem projection (a b z : ℝ) (h : 0 ≤ a) (hb : b ≤ z) : a*b ≤ a*z :=
  mul_le_mul_of_nonneg_left hb h

theorem leverage (a b c d : ℝ) (ha : a^2 ≤ b*c) (hb : 0 ≤ b)
    (hc : c ≤ d) : a^2 ≤ b*d := by nlinarith

theorem tail (a b e s t : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (he : 0 ≤ e) (h : a ≤ b+e) (hu : b ≤ s) (hv : e ≤ t) :
    a^2 ≤ (s+t)^2 := by nlinarith

theorem exact_power (x n t : ℝ) (hn : n = x+1) :
    (n-1)*t^2 = x*t^2 := by rw [hn]; ring

theorem char_orth (x y : ℝ) (hx : x^2 = 1) (hy : y^2 = 1) : (x*y)^2 = 1 := by
  rw [mul_pow,hx,hy]; ring

theorem pair_parity (a b t : ℝ) : (1+t*a)*(1+t*b) = 1+t*(a+b)+t^2*a*b := by ring

theorem one_parity (n : ℝ) (h : 1 < n) :
    1/n+(n-1)/n*(1/(n-1)) = 2/n := by
  have h1 : n-1 ≠ 0 := by linarith
  have h2 : n ≠ 0 := by linarith
  field_simp; ring

theorem score_positive (x : ℝ) (h : 0 < x) (k : x < 1) :
    0 < (1-x)*(1+x) := by nlinarith

theorem score_side (t z e : ℝ) (h : 0 ≤ e) (ht : t ≤ 1)
    (hz : z ≥ (1-e)*t - e) : t ≤ z+2*e := by nlinarith

theorem four_cost (a b c d e : ℝ)
    (h1 : a ≤ e) (h2 : b ≤ e) (h3 : c ≤ e) (h4 : d ≤ e) :
    a+b+c+d ≤ 4*e := by linarith

theorem no_loss (u v w : ℝ) (hp : 0 ≤ u) (hq : v ≤ w) :
    u*v ≤ u*w := by nlinarith

#print axioms product_two
#print axioms product_four
#print axioms row_test
#print axioms test_back
#print axioms twice_union
#print axioms bad_count
#print axioms cut_distance
#print axioms remove_bad
#print axioms shift_windows
#print axioms two_columns
#print axioms mix_cancel
#print axioms weighted_column
#print axioms projection
#print axioms leverage
#print axioms tail
#print axioms exact_power
#print axioms char_orth
#print axioms pair_parity
#print axioms one_parity
#print axioms score_positive
#print axioms score_side
#print axioms four_cost
#print axioms no_loss

end Bundle188
