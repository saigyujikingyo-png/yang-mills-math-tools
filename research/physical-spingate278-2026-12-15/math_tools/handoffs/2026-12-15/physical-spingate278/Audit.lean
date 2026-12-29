import Mathlib.Analysis.SpecialFunctions.ExpDeriv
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

noncomputable section
namespace Spingate278
open Finset
variable {ι : Type} {a b c d e f g l m n p q r t u v x y z : ℝ}

theorem clip_pair (ha : 0 ≤ a) (hx : 0 ≤ x) (hy : 0 ≤ y) (hxy : z ≤ x+y) (hz : z ≤ a) :
    z ≤ min a x + min a y := by
  simp only [min_def]; split_ifs <;> linarith

theorem clip_full (hx : x ≤ 4) (hp : 0 ≤ x) : x/4 ≤ min 1 x := by
  exact le_min (by linarith) (by linarith)

theorem paired_cos (hx : x ≤ 1) (hy : 0 ≤ y) :
    4 * (1-y) ≤ 4 * (1-x*y) := by nlinarith

theorem spin_floor (hp : 1/2 ≤ x) : x * (x+1) ≤ 3*x^2 := by nlinarith

theorem weight_floor (hj : 1/2 ≤ x) (h : x/2 ≤ y) :
    x*(x+1) ≤ 12*y^2 := by nlinarith [spin_floor hj]

theorem center_cap (h : a ≤ b) (h' : b ≤ c+d) (hd : d ≤ 3*c) :
    a ≤ 4*c := by linarith

theorem count_good (h : x+y = n) (hu : y ≤ n/2) :
    n/2 ≤ x := by linarith

theorem retained_mass (h : m ≤ n - u) (he : u ≤ n/2) :
    n/2 ≤ n - u ∧ m ≤ n - u := by constructor <;> linarith

theorem line_budget (h : 4*b*r ≤ c*m) :
    c*m / 2 ≤ c*m - 2*b*r := by linarith

theorem lift_upper (hw : x ≤ n-4*r+1) (hd : -2*r ≤ y) (hr : 1 ≤ r) :
    x - y < n := by linarith

theorem lift_lower (hw : -(n-4*r)-1 ≤ x) (hd : y ≤ 2*r) (hr : 1 ≤ r) :
    -n < x - y := by linarith

theorem ordered_face (h : a ≤ b) (hd : z-y = a-b-1) : z < y := by linarith

theorem ordered_tie (h : a < b) (hd : z-y = a-b) : z < y := by linarith

theorem anchor_avoid (h : a ≤ b) (hd : z-x = a-b) (hy : x < z) :
    False := by linarith

theorem adaptive_step (h0 : 0 ≤ c) (hat : a*v ≤ u)
    (htrace : z ≤ v - c*u) : z ≤ (1-c*a)*v := by
  nlinarith [mul_le_mul_of_nonneg_left hat h0]

theorem adaptive_iter (k : ℕ) (F : ℕ → ℝ) (ha : 0 ≤ a)
    (step : ∀ i, F (i+1) ≤ a * F i) :
    F k ≤ a^k * F 0 := by
  induction k with
  | zero => simp
  | succ k ih =>
    calc
      _ ≤ a * (a^k * F 0) := (step k).trans (mul_le_mul_of_nonneg_left ih ha)
      _ = _ := by ring

theorem exp_step : 1-x ≤ Real.exp (-x) := by
  linarith [Real.add_one_le_exp (-x)]

theorem exp_budget (h : a ≤ b/2) :
    Real.exp a * Real.exp (-b) ≤ Real.exp (-b/2) := by
  rw [← Real.exp_add]; exact Real.exp_le_exp.mpr (by linarith)

theorem coarse_factor (hr : 0 < a) (hn : 0 < r)
    (h : a*r*x ≤ (r+a*r*y)*z) :
    x ≤ (1/a+y)*z := by
  apply (mul_le_mul_iff_right₀ (mul_pos hr hn)).mp
  have he : a*r*((1/a+y)*z) = (r+a*r*y)*z := by field_simp
  rw [he]; exact h

theorem path_square : (x+y)^2 ≤ 2*x^2+2*y^2 := by nlinarith [sq_nonneg (x-y)]

theorem clipped_path (hm : z ≤ (x+y)^2) (hx : x^2 ≤ b)
    (hy : y^2 ≤ a*c) : z ≤ 2*b+2*a*c := by
  linarith [path_square (x := x) (y := y)]

theorem growth_gate (h : 0 ≤ x) (h' : y ≤ z) (e : a ≤ x*y) :
    a ≤ x*z := e.trans (mul_le_mul_of_nonneg_left h' h)

theorem overlap_bounds (ha : 0 ≤ a) (hb : a ≤ b) :
    b^2-a^2 ≤ 2*b*(b-a) ∧ 2*b*(b-a) ≤ 2*(b^2-a^2) := by
  constructor
  · nlinarith [sq_nonneg (a-b)]
  · nlinarith [mul_nonneg ha (sub_nonneg.mpr hb)]

theorem triangular_band (ha : 0 ≤ a) (hb : 0 ≤ b) :
    (a-b)^2*(a^2+b^2) ≤ (a^2-b^2)^2 ∧
     (a^2-b^2)^2 ≤ 2*(a-b)^2*(a^2+b^2) := by
  constructor
  · nlinarith [mul_nonneg (mul_nonneg ha hb) (sq_nonneg (a-b))]
  · nlinarith [sq_nonneg ((a-b)^2)]

theorem joint_degree (s : Finset ι) (f g : ι → ℝ)
    (h : ∀ i ∈ s, f i ≤ c*g i) :
    ∑ i ∈ s, f i ≤ c * ∑ i ∈ s, g i := by
  rw [mul_sum]; exact sum_le_sum h

theorem discarded_tail (hc : 0 < c) (h : c^2*x ≤ y) :
    x ≤ y/c^2 := by
  apply (le_div_iff₀ (by positivity : 0 < c^2)).mpr
  linarith

theorem fourth_identity (h : a + 6*b + 3*c + 4*d + e = 0)
    (hc : 0 ≤ c) (hb : -u ≤ b) (hd : -v ≤ d) (he : -x ≤ e) :
    a ≤ 6*u + 4*v + x := by linarith

theorem third_derivative (h : f = a/2) (hg : g = b/2-a^2/4) :
    c/2 - 3*f*g = c/2 - 3*a*b/4 + 3*a^3/8 := by rw [h,hg]; ring

theorem two_sided_remainder (h : u = v + x/2 + y/8 + a)
    (h' : t = v - x/2 + y/8 + b) (ha : |a| ≤ c) (hb : |b| ≤ c) :
    |u-t-x| ≤ 2*c := by
  rw [abs_le] at *
  constructor <;> linarith

theorem compare_midpoint (h : |x-y/2| ≤ z) :
    x^2 ≤ y^2/2 + 2*z^2 ∧ y^2 ≤ 8*x^2+8*z^2 := by
  have h' : (x-y/2)^2 ≤ z^2 := by
    simpa using pow_le_pow_left₀ (abs_nonneg _) h 2
  constructor <;> nlinarith [sq_nonneg (x-y), sq_nonneg (2*x-y/2)]

theorem window_sandwich (h : y ≤ x) (hc : 0 ≤ c)
    (h' : c*x ≤ a) : c*y ≤ a := by
  exact (mul_le_mul_of_nonneg_left h hc).trans h'

theorem open_bound (h : a^2 ≤ c*x) (h' : x ≤ y) (hc : 0 ≤ c) :
    a^2 ≤ c*y := h.trans (mul_le_mul_of_nonneg_left h' hc)

theorem class_scalar (h : x = a * c) (h' : y = a * (-c)) :
    x-y = 2*a*c := by rw [h,h']; ring

theorem joint_blind (h : p+q=1) :
    (p+q)/2 = (1 : ℝ)/2 := by linarith

#print axioms clip_pair
#print axioms clip_full
#print axioms paired_cos
#print axioms spin_floor
#print axioms weight_floor
#print axioms center_cap
#print axioms count_good
#print axioms retained_mass
#print axioms line_budget
#print axioms lift_upper
#print axioms lift_lower
#print axioms ordered_face
#print axioms ordered_tie
#print axioms anchor_avoid
#print axioms adaptive_step
#print axioms adaptive_iter
#print axioms exp_step
#print axioms exp_budget
#print axioms coarse_factor
#print axioms path_square
#print axioms clipped_path
#print axioms growth_gate
#print axioms overlap_bounds
#print axioms triangular_band
#print axioms joint_degree
#print axioms discarded_tail
#print axioms fourth_identity
#print axioms third_derivative
#print axioms two_sided_remainder
#print axioms compare_midpoint
#print axioms window_sandwich
#print axioms open_bound
#print axioms class_scalar
#print axioms joint_blind

end Spingate278
