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
namespace Latticearc272

/- No model of the Wilson integrals in this file. -/


variable {a b c d e f g h i j k l m n p q r s t u v w x y z : ℝ}



/- Conditional ranks and the common decision. -/
theorem product_unit (ha : 0 ≤ a) (hb : b ≤ 1) (hc : a ≤ 1) :
    a * b ≤ 1 := le_trans (mul_le_of_le_one_right ha hb) hc

theorem tensor_square (ha : a ∈ Set.Icc (0:ℝ) 1) (hb : b ∈ Set.Icc (0:ℝ) 1) :
    a^2 * b^2 ≤ a*b := by
  rw [← mul_pow, sq]
  exact mul_le_of_le_one_right (mul_nonneg ha.1 hb.1) (product_unit ha.1 hb.2 ha.2)

theorem product_loss (ha : a ≤ 1) (hb : b ≤ 1) :
    1 - a*b ≤ 1-a+(1-b) := by nlinarith [mul_nonneg (sub_nonneg.mpr ha) (sub_nonneg.mpr hb)]

theorem hs_project (hn : 0 ≤ n) (hf : 0 ≤ f) (h : a^2 ≤ n^2*f^2) :
    a ≤ n*f := by
  rw [← mul_pow] at h
  nlinarith [mul_nonneg hn hf]

theorem two_tails (hx : x ≤ a+b+c) (ha : a ≤ p) (hb : b ≤ p)
    (hc : c ≤ n*t) : x ≤ 2*p+n*t := by linarith

theorem common_test_small (ha : 0 ≤ a) (h : a ≤ b) :
    a^2 ≤ a*b := by nlinarith [mul_nonneg ha (sub_nonneg.mpr h)]

theorem common_test_big (hb : 0 ≤ b) (h : b ≤ a) :
    b^2 ≤ a*b := by nlinarith [mul_nonneg hb (sub_nonneg.mpr h)]

theorem mixture_tail (ha : 0 ≤ a) (hb : b ≤ 1) (h : x^2 ≤ a*b) :
    x^2 ≤ a := le_trans h (mul_le_of_le_one_right ha hb)

theorem strong_indicator (h : a = x) (h' : b = x) :
    a - 2*b+x = 0 := by linarith

theorem projection_trace (ha : a ∈ Set.Icc (0:ℝ) 1) :
    0 ≤ 2*a-2*a^2 := by nlinarith [ha.1, ha.2]

theorem event_scalar (h : a^2 = a) (hp : 0 < a) : a = 1 := by
  have hw : a * (a-1) = 0 := by nlinarith
  rcases mul_eq_zero.mp hw with hw|hw
  · exact False.elim (hp.ne' hw)
  · linarith

/- Positive resolvent comparison. -/
theorem resolvent_entry (ha : 0 ≤ a) (hb : 0 ≤ b) :
    1/(1+a) - 1/(1+b) = (b-a)/((1+a)*(1+b)) := by
  have hp : 0 < 1+a := by linarith
  have hq : 0 < 1+b := by linarith
  field_simp
  ring

theorem inverse_remainder (ha : 0 ≤ a) (hb : 0 ≤ b) :
    1/(1+a) - 1/(1+b) + (a-b)/(1+b)^2 =
      (a-b)^2/((1+b)^2*(1+a)) := by
  have hp : 0 < 1+a := by linarith
  have hq : 0 < 1+b := by linarith
  field_simp
  ring

theorem inverse_unit (ha : 0 ≤ a) : 1-1/(1+a) ≤ a := by
  have hp : 0 < 1+a := by linarith
  rw [sub_le_comm]
  apply (le_div_iff₀ hp).mpr
  nlinarith [sq_nonneg a]

theorem pair_inverse (ha : 0 ≤ a) (hb : 0 ≤ b) :
    1 - 1/((1+a)*(1+b)) ≤ a+b := by
  have h₁ : 1/(1+a) ≤ 1 := by
    apply (div_le_iff₀ (by linarith : (0:ℝ) < 1+a)).mpr
    linarith
  have h₂ : 1/(1+b) ≤ 1 := by
    apply (div_le_iff₀ (by linarith : (0:ℝ) < 1+b)).mpr
    linarith
  rw [show (1:ℝ)/((1+a)*(1+b)) = 1/(1+a)*(1/(1+b)) by rw [div_mul_div_comm, one_mul]]
  linarith [product_loss h₁ h₂, inverse_unit ha, inverse_unit hb]

theorem difference_weight (ha : 0 ≤ a) (hb : 0 ≤ b) :
    |a-b| *(a+b) ≤ (a+b)^2 := by
  rw [sq]
  apply mul_le_mul_of_nonneg_right _ (add_nonneg ha hb)
  exact abs_le.mpr ⟨by linarith, by linarith⟩

theorem resolvent_positive_order (ha : 0 ≤ a) (hb : 0 ≤ b) :
    1+(a-b) ≤ (1+b)^2*(1+a) := by
  have hp : 1 ≤ (1+b)^2 := by nlinarith
  have hx := mul_le_mul_of_nonneg_right hp (show (0:ℝ) ≤ 1+a by linarith)
  linarith

theorem resolvent_negative_order (ha : 0 ≤ a) (hb : 0 ≤ b) :
    1 ≤ (1+b)^2*(1+a) := by
  have hp : 1 ≤ (1+b)^2 := by nlinarith
  nlinarith [mul_nonneg (sq_nonneg (1+b)) ha]

theorem quadratic_bound (hd : 0 < d) (hm : m ≤ d) (hm' : 0 < m)
    (he : x^2 ≤ 2*y*m) : x^2/d ≤ 2*y := by
  have hy : 0 ≤ y := by
    by_contra! h
    nlinarith [mul_neg_of_neg_of_pos h hm', sq_nonneg x]
  exact (div_le_iff₀ hd).mpr (he.trans (mul_le_mul_of_nonneg_left hm (by linarith)))

theorem cross_lower (h : |t-p| ≤ r) :
    max (p-r) 0 ≤ |t| := by
  apply max_le _ (abs_nonneg _)
  linarith [(abs_le.mp h).1, le_abs_self t]

theorem finite_resolvent (hr : 0 ≤ r) (hr' : r ≤ d+h*a)
    (hw : 0 ≤ w) (hw' : w ≤ 2*g) (ht : h^2*t^2 ≤ r*w)
    (hp : |t-p| ≤ h*b) :
    h^2*(max (p-h*b) 0)^2 ≤ 2*(d+h*a)*g := by
  have h₁ : (max (p-h*b) 0)^2 ≤ t^2 := by
    have h₂ := cross_lower hp
    nlinarith [le_max_right (p-h*b) 0, sq_abs t]
  have h₃ := mul_le_mul hr' hw' hw (hr.trans hr')
  linarith [mul_le_mul_of_nonneg_left h₁ (sq_nonneg h)]

theorem count_conversion (hn : n*h=4)
    (hv : h^2*x^2 ≤ 2*(d+h*a)*g) :
    8*x^2 ≤ (n*d+4*a)*(n*g) := by
  rw [← hn, show n*d+n*h*a = n*(d+h*a) by ring]
  have hp : (n*h)^2 = 16 := by rw [hn]; norm_num
  nlinarith only [mul_le_mul_of_nonneg_left hv (sq_nonneg n),
    congrArg (fun y : ℝ => y*x^2) hp]

theorem midpoint (ha : a ≤ 2*b) (ha' : 0 ≤ a) :
    (2*a)^2/2 ≤ 8*b^2 := by nlinarith

theorem scale_product (ha : a ≥ 0) (hb : g ≤ h*p/4)
    (h' : h^2*r^2 ≤ 2*a*g) (hh : 0 < h) : 2*h*r^2 ≤ a*p := by
  apply le_of_mul_le_mul_left _ hh
  nlinarith only [mul_le_mul_of_nonneg_left hb ha, h']

theorem empty_gap (hk : h ≤ 2) (hw : w ≥ 2) :
    max (h-w) 0 = 0 := max_eq_right (by linarith)

theorem truncated_gap (h : 0 ≤ x) (hw : 0 ≤ w) : max (x-w) 0 ≤ x :=
  max_le (by linarith) h

/- Endpoint selection and Fourier weights. -/
theorem flank (a b c : ℝ) :
    a - a*(1-b) - a*(1-c) + a*(1-b)*(1-c) = a*b*c := by ring

theorem disjoint_flank (a b c d : ℝ) :
    (a-a*b-a*c+a*b*c)*d = (a*d)*(1-b)*(1-c) := by ring

theorem midpoint_width (hh : h > 2) (hx : x ≥ h)
    (hy : y ≥ h) : x+y > 4 := by linarith

theorem integer_cut (h : 0 < x) (hn : 0 < n)
    (h' : x < 1/n) : 0 < x*n ∧ x*n < 1 :=
  ⟨mul_pos h hn, (lt_div_iff₀ hn).mp h'⟩

theorem heat_square (p a b : ℝ) :
    p*a^2-2*p*a*b+p*b^2 = p*(a-b)^2 := by ring

theorem positive_weight (hp : 0 < p) (hd : a ≠ b) :
    0 < p*(a-b)^2 := mul_pos hp (sq_pos_of_ne_zero (sub_ne_zero.mpr hd))

theorem angular_tail (h : |k-r| ≤ a+b) (hp : p ≤ |k-r|) :
    p/2 ≤ a ∨ p/2 ≤ b := by by_contra! h'; linarith [h'.1, h'.2]

theorem lateral_drop (ha : 0 ≤ a) (ht : t ≤ 1) :
    0 ≤ a*(1-t) := mul_nonneg ha (sub_nonneg.mpr ht)

theorem two_sides (h : |x-y| ≤ a) (h' : |y-z| ≤ b) :
    |x-z| ≤ a+b := by
  rw [show x-z = (x-y)+(y-z) by ring]
  exact le_trans (abs_add_le _ _) (add_le_add h h')

theorem symmetric_difference (x y z : ℝ) :
    (x-y)^2 + (x-z)^2 - (y-z)^2 = 2*(x-y)*(x-z) := by ring

theorem absorb_dyadic (hf : f ≤ a + t*f) (ht : t ≤ 1/4) (hn : 0 ≤ f) :
    3*f ≤ 4*a := by nlinarith [mul_nonneg (sub_nonneg.mpr ht) hn]

theorem dyadic_weight (x m : ℝ) :
    (x/2)^2 / m^2 = (x/(2*m))^2 := by ring

theorem geometry_cut (hn : 0 ≤ n) (hx : 0 ≤ x) (hc : c ≤ 1) :
    n*x*c ≤ n*x := mul_le_of_le_one_right (mul_nonneg hn hx) hc

theorem norm_budget (x y : ℝ) : (x+y)^2 ≤ 2*(x^2+y^2) := by
  nlinarith [sq_nonneg (x-y)]

theorem tail_dominates {ι : Type} (s : Finset ι) (f g : ι → ℝ)
    (h : ∀ i ∈ s, f i ≤ g i) : ∑ i ∈ s, f i ≤ ∑ i ∈ s, g i :=
  Finset.sum_le_sum h

#print axioms product_unit
#print axioms tensor_square
#print axioms product_loss
#print axioms hs_project
#print axioms two_tails
#print axioms common_test_small
#print axioms common_test_big
#print axioms mixture_tail
#print axioms strong_indicator
#print axioms projection_trace
#print axioms event_scalar
#print axioms resolvent_entry
#print axioms inverse_remainder
#print axioms inverse_unit
#print axioms pair_inverse
#print axioms difference_weight
#print axioms resolvent_positive_order
#print axioms resolvent_negative_order
#print axioms quadratic_bound
#print axioms cross_lower
#print axioms finite_resolvent
#print axioms count_conversion
#print axioms midpoint
#print axioms scale_product
#print axioms empty_gap
#print axioms truncated_gap
#print axioms flank
#print axioms disjoint_flank
#print axioms midpoint_width
#print axioms integer_cut
#print axioms heat_square
#print axioms positive_weight
#print axioms angular_tail
#print axioms lateral_drop
#print axioms two_sides
#print axioms symmetric_difference
#print axioms absorb_dyadic
#print axioms dyadic_weight
#print axioms geometry_cut
#print axioms norm_budget
#print axioms tail_dominates

end Latticearc272
