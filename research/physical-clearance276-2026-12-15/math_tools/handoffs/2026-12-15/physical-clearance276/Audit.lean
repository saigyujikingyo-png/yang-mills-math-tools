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

/- Finite identities used in the rectangular comparison and the hole test.
   The underlying limiting heat spaces are not assumed to be formalized. -/

noncomputable section

namespace Clearance276

variable {a b c d e f h k l m n p q r s t u v w x y z : ℝ}

theorem two_slants (h₁ : x - t = y - s) (h₂ : x + t = y + s) :
    x = y ∧ t = s := by constructor <;> linarith

theorem order_gap (h₀ : 0 < d) (h₁ : x - y ≤ d / 4)
    (h₂ : y - x ≤ d / 4) : |x - y| < 3 * d / 8 := by
  rw [abs_lt]; constructor <;> linarith

theorem one_strip (h₁ : |x - c| ≤ 3 * d / 8) (h₂ : |y - c| ≤ 3 * d / 8) :
    |x - y| ≤ 3 * d / 4 := by
  rw [abs_le] at *
  constructor <;> linarith

theorem slope_minus (h₁ : |x - c| < 3 * d / 8) :
    |(c + y) - (x + y)| < 3 * d / 8 := by
  rw [abs_lt] at *
  constructor <;> linarith

theorem slope_plus (h₁ : |x - c| < 3 * d / 8) :
    |(c - y) - (x - y)| < 3 * d / 8 := by
  rw [abs_lt] at *
  constructor <;> linarith

theorem mirror_minus (c x y : ℝ) : ((x - c) + c, (y + c) - c) = (x,y) := by
  congr 1 <;> ring

theorem mirror_plus (c x y : ℝ) : (c - (c - x), c - (c - y)) = (x,y) := by
  congr 1 <;> ring

theorem two_tables (h₀ : n ≤ a+b) : n/2 ≤ a ∨ n/2 ≤ b := by
  by_cases h : n/2 ≤ a
  · exact Or.inl h
  · exact Or.inr (by linarith)

theorem hole_cover (hk : h < a)
    (hx : y < x) (hy : x < y+h) :
    y-a > x-3*a ∧ y+h+a < x+3*a := by constructor <;> linarith

theorem count_o (hm : 0 ≤ m) (he : 0 ≤ e)
    (h₁ : m*h ≤ k) (h₂ : p ≤ h*e) : m*p ≤ k*e := by
  calc
    _ ≤ m*(h*e) := mul_le_mul_of_nonneg_left h₂ hm
    _ ≤ k*e := by rw [← mul_assoc]; exact mul_le_mul_of_nonneg_right h₁ he

theorem count_o_strict (hm : 0 < m) (he : 0 ≤ e)
    (h₁ : m*h ≤ k) (h₂ : p < h*e) : m*p < k*e := by
  calc
    _ < m*(h*e) := mul_lt_mul_of_pos_left h₂ hm
    _ ≤ k*e := by rw [← mul_assoc]; exact mul_le_mul_of_nonneg_right h₁ he

theorem symmetric_cost
    (hp : 0 ≤ p) (hq : p ≤ 1) (hz : 0 ≤ z) (hr : z ≤ 1) :
    |p-z| ≤ p*(1-z)+(1-p)*z := by
  rw [abs_le]
  constructor <;> nlinarith [mul_nonneg hp (sub_nonneg.mpr hr),
    mul_nonneg hz (sub_nonneg.mpr hq)]

theorem no_signed_cancellation (h : |x-y| ≤ a) (hk : 0 < k)
    (hc : k*a ≤ 0) : x = y := by
  have ha : a ≤ 0 := by nlinarith
  exact sub_eq_zero.mp (abs_nonpos_iff.mp (le_trans h ha))

theorem squeeze_support (h : a ≤ b) (h' : b ≤ c) (he : c ≤ a) : a = b ∧ b = c :=
  ⟨le_antisymm h (he.trans' h'), le_antisymm h' (he.trans h)⟩

def remexp (x : ℝ) := Real.exp (-x) - 1 + x

theorem rem_nonneg (x : ℝ) : 0 ≤ remexp x := by
  unfold remexp
  linarith [Real.add_one_le_exp (-x)]

theorem rem_positive (hx : x ≠ 0) : 0 < remexp x := by
  unfold remexp
  linarith [Real.add_one_lt_exp (neg_ne_zero.mpr hx)]

theorem rem_zero_iff (x : ℝ) : remexp x = 0 ↔ x = 0 := by
  constructor
  · intro h
    by_contra h₀
    exact (ne_of_gt (rem_positive h₀)) h
  · rintro rfl
    simp [remexp]

theorem heat_pair (a b t : ℝ) :
    Real.exp (-4*a) * remexp (t*(b-a)) =
      Real.exp (-(4-t)*a) * Real.exp (-t*b) -
      Real.exp (-4*a) + Real.exp (-4*a)*t*(b-a) := by
  unfold remexp
  rw [mul_add, mul_sub, ← Real.exp_add, ← Real.exp_add]
  ring_nf

theorem right_sign (x y : ℝ) :
    0 ≤ (x-y)*(Real.exp (-4*y)-Real.exp (-4*x)) := by
  rcases le_total y x with h|h
  · exact mul_nonneg (sub_nonneg.mpr h)
      (sub_nonneg.mpr (Real.exp_le_exp.mpr (by linarith)))
  · exact mul_nonneg_of_nonpos_of_nonpos (sub_nonpos.mpr h)
      (sub_nonpos.mpr (Real.exp_le_exp.mpr (by linarith)))

theorem right_tail (hy : 0 ≤ y) (hx : 2*y ≤ x)
    (he : 2*Real.exp (-4*x) ≤ Real.exp (-4*y)) :
    x*Real.exp (-4*y)/4 ≤ (x-y)*(Real.exp (-4*y)-Real.exp (-4*x)) := by
  have h := mul_le_mul (show x/2 ≤ x-y by linarith)
    (show Real.exp (-4*y)/2 ≤ Real.exp (-4*y)-Real.exp (-4*x) by linarith)
    (by positivity) (by linarith : 0 ≤ x-y)
  linarith

theorem left_tail (hy : 0 ≤ y) (hx : 2*y ≤ x) :
    x^2 / 4 ≤ (x-y)^2 := by nlinarith

section sums
variable {ι : Type*} (s₀ : Finset ι) (p d : ι → ℝ)

theorem mass_shift (h : ∑ i ∈ s₀, p i = 1) (k : ℝ) :
    ∑ i ∈ s₀, p i * (d i - k) = ∑ i ∈ s₀, p i * d i - k := by
  simp_rw [mul_sub]
  rw [Finset.sum_sub_distrib, ← Finset.sum_mul, h, one_mul]

theorem row_identity (h : ∑ i ∈ s₀, p i = 1)
    (hd : ∑ i ∈ s₀, p i*d i = 0) (t : ℝ) :
    ∑ i ∈ s₀, p i * remexp (t*d i) =
      ∑ i ∈ s₀, p i * Real.exp (-(t*d i)) - 1 := by
  have hs : ∑ i ∈ s₀, p i * (t*d i) = 0 := by
    simp_rw [mul_left_comm (p _) t]
    rw [← Finset.mul_sum, hd, mul_zero]
  simp_rw [remexp, mul_add, mul_sub, mul_one]
  rw [Finset.sum_add_distrib, Finset.sum_sub_distrib, hs, h, add_zero]

theorem positive_sum (hw : ∀ i ∈ s₀, 0 ≤ p i) (t : ℝ) :
    0 ≤ ∑ i ∈ s₀, p i * remexp (t*d i) :=
  Finset.sum_nonneg fun i hi => mul_nonneg (hw i hi) (rem_nonneg _)

theorem strict_sum (hw : ∀ i ∈ s₀, 0 ≤ p i) (ht : t ≠ 0)
    {i : ι} (hi : i ∈ s₀) (hp : 0 < p i) (hd : d i ≠ 0) :
    0 < ∑ j ∈ s₀, p j * remexp (t*d j) := by
  apply lt_of_lt_of_le (mul_pos hp (rem_positive (mul_ne_zero ht hd)))
  exact Finset.single_le_sum
    (fun j hj => mul_nonneg (hw j hj) (rem_nonneg (t*d j))) hi

theorem variance (hw : ∀ i ∈ s₀, 0 ≤ p i) (h : ∑ i ∈ s₀, p i = 1)
    (hd : ∑ i ∈ s₀, p i*d i = k) :
    k^2 ≤ ∑ i ∈ s₀, p i*d i^2 := by
  have h₁ : 0 ≤ ∑ i ∈ s₀, p i * (d i ^ 2 - 2*k*d i + k^2) :=
    Finset.sum_nonneg fun i hi => mul_nonneg (hw i hi)
      (by nlinarith [sq_nonneg (d i-k)])
  simp_rw [mul_add, mul_sub, mul_left_comm (p _) (2*k)] at h₁
  rw [Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.sum_mul,
    ← Finset.mul_sum, hd, h, one_mul] at h₁
  nlinarith

end sums


theorem log_extrapolation (h₁ : a < b)
    (hc : (b-s)*y ≤ (b-a)*x+(a-s)*z) :
    y+(a-s)/(b-a)*(y-z) ≤ x := by
  have h : 0 < b-a := sub_pos.mpr h₁
  field_simp
  nlinarith

theorem loss_eta (hs : 0 ≤ s) (hb : a < b)
    (he : a < e*(b-a)) : (a-s)/(b-a) < e := by
  rw [div_lt_iff₀ (sub_pos.mpr hb)]
  linarith

theorem gain_factor (hs : s ≤ a) (hb : a < b) :
    1 ≤ (b-s)/(b-a) := by
  rw [le_div_iff₀ (sub_pos.mpr hb)]
  linarith

theorem log_reserve (hc : (b-s)*y ≤ (b-a)*x+(a-s)*z)
    (hs : s ≤ a) (hb : a < b) (hy : 0 ≤ y) (hz : z ≤ l)
    (hl : 0 ≤ l) (he : a-s ≤ e*(b-a)) :
    y ≤ x+e*l := by
  have hn := mul_le_mul_of_nonneg_left hz (sub_nonneg.mpr hs)
  have ht := mul_le_mul_of_nonneg_right he hl
  apply le_of_mul_le_mul_left _ (sub_pos.mpr hb)
  nlinarith [mul_nonneg (sub_nonneg.mpr hs) hy]

theorem convex_small (hs : 0 ≤ s)
    (he : 4*x ≤ s*y) (hl : y ≤ 4*e*t) : x ≤ s*t*e := by
  nlinarith [mul_le_mul_of_nonneg_left hl hs]

theorem phase_test (hs : 0 < s) (ht : 0 < t) (he : 0 < e)
    (hp : x ≤ a*s^2*t^2*e) (hn : a < x/(s^2*t^2*e)) : False := by
  rw [lt_div_iff₀ (by positivity)] at hn
  linarith

theorem upper_contradiction (hu : a*b < p) (hl : p ≤ a*b) :
    False := not_lt_of_ge hl hu

#print axioms two_slants
#print axioms order_gap
#print axioms one_strip
#print axioms slope_minus
#print axioms slope_plus
#print axioms mirror_minus
#print axioms mirror_plus
#print axioms two_tables
#print axioms hole_cover
#print axioms count_o
#print axioms count_o_strict
#print axioms symmetric_cost
#print axioms no_signed_cancellation
#print axioms squeeze_support
#print axioms rem_nonneg
#print axioms rem_positive
#print axioms rem_zero_iff
#print axioms heat_pair
#print axioms right_sign
#print axioms right_tail
#print axioms left_tail
#print axioms mass_shift
#print axioms row_identity
#print axioms positive_sum
#print axioms strict_sum
#print axioms variance
#print axioms log_extrapolation
#print axioms loss_eta
#print axioms gain_factor
#print axioms log_reserve
#print axioms convex_small
#print axioms phase_test
#print axioms upper_contradiction

end Clearance276
