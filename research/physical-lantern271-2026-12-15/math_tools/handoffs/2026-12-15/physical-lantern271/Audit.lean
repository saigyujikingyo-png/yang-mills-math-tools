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
namespace Lantern271

/- No model of the Wilson integrals in this file. -/


variable {a b c d e f g h i j k l m n p q r s t u v w x y z : ℝ}



theorem double_mirror (a d t x : ℝ) :
    (d-(a-t),d-(a-x))=(t+(d-a),x+(d-a)) := by
  apply Prod.ext <;> simp only <;> ring

theorem period_change (h₁ : l = 2*d) : -l+2*d=0 ∧ l+2*d=2*l :=
  ⟨by linarith, by linarith⟩

theorem signed_shift (a b w : ℝ) :
    (a-b)*(b-a)*w=-(a-b)^2*w := by ring

theorem twisted_weight (hu : 0 < u) (hv : 0 < v) : 0 < u*v :=
  mul_pos hu hv

theorem slant_zero (hw : 0 < w) (h : 0 ≤ -(a-b)^2*w) : a = b := by
  have hz : (a-b)^2 ≤ 0 := by
    by_contra! hh
    nlinarith [mul_pos hh hw]
  nlinarith

theorem ideal_drop (hw : 0 ≤ w) : 0 ≤ (a-b)^2*w :=
  mul_nonneg (sq_nonneg _) hw

theorem ideal_sum {ι : Type} (s : Finset ι) (w d : ι → ℝ)
    (hp : ∀ i ∈ s, 0 < w i)
    (h : (∑ i ∈ s, (d i)^2 * w i) ≤ 0) :
    ∀ i ∈ s, d i = 0 := by
  intro i hi
  have hi' := Finset.single_le_sum (f := fun j => (d j)^2 * w j)
    (fun j hj => mul_nonneg (sq_nonneg _) (hp j hj).le) hi
  have hd := le_trans hi' h
  by_contra hn
  exact (not_lt_of_ge hd) (mul_pos (sq_pos_of_ne_zero hn) (hp i hi))

theorem shift_one (a d : ℝ) : a+(d-a)=d := by ring

theorem zero_frequency (hn : 0 < n) (hc : 0 ≤ c) (h : n*c ≤ 0) :
    c=0 := by nlinarith

theorem polarization (x y : ℝ) :
    (x+y)^2 - (x-y)^2=4*x*y := by ring

theorem cosh_surplus (hx : 0 < x) : 2 ≤ x + x⁻¹ := by
  field_simp
  nlinarith [sq_nonneg (x-1)]

theorem weighted_defect (hu : 0 ≤ u) (hv : v ≤ 1) :
    u*v ≤ u := by nlinarith

theorem tent_two (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : a ≤ 1) (hd : b ≤ 1) :
    |a-b| ≤ a+b-2*a*b := by
  rw [abs_le]
  constructor <;> nlinarith

theorem lost_tent (ha : 0 ≤ a) (hb : b ≤ 1) (hc : c ≤ a*b) :
    c ≤ a := by nlinarith

theorem finite_tents {ι : Type} (s : Finset ι) (f : ι → ℝ)
    (hf : ∀ i ∈ s, f i ≤ d) :
    (∑ i ∈ s, f i) ≤ s.card*d := by
  calc
    _ ≤ ∑ _i ∈ s, d := Finset.sum_le_sum hf
    _ = _ := by simp

theorem micro_failure (ha : a ≤ q)
    (hf : 0 ≤ f) (hx : x ≤ f*a) : x ≤ f*q := by nlinarith

theorem gap_two (h₃ : b < t) :
    0 < (t-b)/2 ∧ (t-b)/2+b+(t-b)/2=t := by constructor <;> linarith

theorem threshold_bad (ha : a ≤ b) (hz : z ≤ 0) :
    a+z ≤ b := by linarith

theorem threshold_good (ha : 0 ≤ a) (hv : 1 ≤ v*g) :
    a ≤ v*(a*g) := by nlinarith

theorem omega_bound (hh : x ≤ a+b) (hg : b ≤ v*g) (hv : 0 ≤ v)
    (ht : g ≤ t*r) : x ≤ a+v*(t*r) := by nlinarith

theorem no_rare_loss (hp : 0 < p) (hq : q*p ≤ x)
    (hw : 1-w ≤ q) : 1-w ≤ x/p := by
  rw [le_div_iff₀ hp]
  nlinarith

theorem energy_shrink (hc : c ≤ b) :
    0 ≤ (b-c)/2 ∧ (b-c)/2+c+(b-c)/2=b := by constructor <;> linarith

theorem widen_limit (hs : s ≤ t) (hr : r ≤ s) :
    p-t ≤ p-r := by linarith

theorem projector_gap (ha : 0 ≤ a) (hb : a ≤ 1) :
    0 ≤ a-a^2 := by nlinarith

theorem projector_bits (h : a^2=a) : a=0 ∨ a=1 := by
  have e : a*(a-1)=0 := by nlinarith
  rcases mul_eq_zero.mp e with hh|hh
  · exact Or.inl hh
  · exact Or.inr (by linarith)

theorem cover_order (ha : 0 ≤ a) (hb : b ≤ 1) :
    a*b ≤ a := by nlinarith

theorem cover_equality (hw : 0 < w) (h : c*w = a*b*w) :
    c=a*b := mul_right_cancel₀ hw.ne' h

theorem positive_residual (ha : 0 ≤ a) (hb : b ≤ 1) (hc : 0 ≤ c) :
    0 ≤ a*(1-b)*c := by exact mul_nonneg (mul_nonneg ha (sub_nonneg.mpr hb)) hc

theorem lost_overlap (ha : a < 1) (hb : 0 < b) (hc : 0 < c) :
    0 < (1-a)*b*c := by exact mul_pos (mul_pos (sub_pos.mpr ha) hb) hc

theorem branch_support
    (hh : p*q=p) : (1-q)*p=0 := by nlinarith

theorem rate_subtract (ha : 0 ≤ a) (hb : b ≤ c) :
    -a*c ≤ -a*b := by nlinarith

theorem rate_one (ha : a ≤ h*e) (hb : 0 ≤ w) (hc : 0 < h) :
    -w*e ≤ -w*a/h := by
  rw [le_div_iff₀ hc]
  nlinarith [mul_nonneg hb (sub_nonneg.mpr ha)]

theorem diverge_test (hu : u ≥ n + b) (hv : v ≤ b) :
    n ≤ u-v := by linarith

theorem mixed_cancel (ha : x = y) :
    (x-z)-(y-z)=0 := by linarith

theorem gap_bound (a b : ℝ) :
    2*a*b ≤ a^2+b^2 := by nlinarith [sq_nonneg (a-b)]

theorem hole_factor (hp : p ≤ a) (hq : -a ≤ p)
    (hr : q ≤ a) (hs : -a ≤ q) : |p-q| ≤ 2*a := by
  rw [abs_le]
  constructor <;> linarith

theorem cutoff_nonnegative (hx : 0 ≤ x) (h : x ≤ n) (hn : 0 < n) :
    0 ≤ 1-x/n ∧ 1-x/n ≤ 1 := by
  constructor
  · rw [sub_nonneg, div_le_iff₀ hn]
    linarith
  · linarith [div_nonneg hx hn.le]

theorem positive_density (hf : f>0) (hg : g>0) (hu : u>0) :
    0 < f*u*g := mul_pos (mul_pos hf hu) hg

theorem mass_difference (hb : b ≤ a) (hf : a ≤ f) :
    0 ≤ a-b ∧ 0 ≤ f-b := by constructor <;> linarith

theorem union_fail (ha : a ≤ b+c) (hb : b ≤ d) (hc : c ≤ e) :
    a ≤ d+e := by linarith

theorem moment_three (a b c : ℝ) :
    a*b*c = c*a*b := by ring

#print axioms double_mirror
#print axioms period_change
#print axioms signed_shift
#print axioms twisted_weight
#print axioms slant_zero
#print axioms ideal_drop
#print axioms ideal_sum
#print axioms shift_one
#print axioms zero_frequency
#print axioms polarization
#print axioms cosh_surplus
#print axioms weighted_defect
#print axioms tent_two
#print axioms lost_tent
#print axioms finite_tents
#print axioms micro_failure
#print axioms gap_two
#print axioms threshold_bad
#print axioms threshold_good
#print axioms omega_bound
#print axioms no_rare_loss
#print axioms energy_shrink
#print axioms widen_limit
#print axioms projector_gap
#print axioms projector_bits
#print axioms cover_order
#print axioms cover_equality
#print axioms positive_residual
#print axioms lost_overlap
#print axioms branch_support
#print axioms rate_subtract
#print axioms rate_one
#print axioms diverge_test
#print axioms mixed_cancel
#print axioms gap_bound
#print axioms hole_factor
#print axioms cutoff_nonnegative
#print axioms positive_density
#print axioms mass_difference
#print axioms union_fail
#print axioms moment_three

end Lantern271
