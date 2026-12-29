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
namespace Canal274

/- No model of the Wilson integrals in this file. -/


variable {a b c d e f g h i j k l m n p q r s t u v w x y z : ℝ}



theorem split_marks (h : a = b+c) (k : d = e+f) :
    a*d-b*e = b*f+c*e+c*f := by rw [h,k]; ring

theorem split_absorb : b*b + (a-b)*b + a*(a-b) = a^2 := by ring

theorem double_cut : a*b*c-a*d*f = (b-d)*a*c + a*d*(c-f) := by ring

theorem first_price (ha : 0 ≤ a)
    (h : c ≤ b) : a*c ≤ a*b := by nlinarith

theorem column_price (ha : 0 < a) (hb : 0 < b) (hk : 0 < k) :
    (a*x*b) * (t/(k*a*b)) = x*t/k := by field_simp

theorem min_weight :
    0 ≤ a+b-2*min a b := by
  rcases le_total a b with h|h
  · rw [min_eq_left h]; linarith
  · rw [min_eq_right h]; linarith

theorem flag_complement (ha : b ≤ a) (hc : 0 ≤ c) :
    0 ≤ (a-b)*c := by exact mul_nonneg (sub_nonneg.mpr ha) hc

theorem charge_positive (hd : 0 < d) (hu : 0 < u) : 0 < d*u := mul_pos hd hu

theorem dual_coeff (ha : 0 ≤ a) (hd : 0 ≤ d) :
    (d-a)^2 ≤ (1+d)^2*(1+a)^2 := by
  have h : 0 ≤ (1+d)*(1+a)-(d-a) := by nlinarith
  have k : 0 ≤ (1+d)*(1+a)+(d-a) := by nlinarith
  nlinarith [mul_nonneg h k]

theorem variance_decompose : (a-b)^2 + 2*a*b = a^2+b^2 := by ring

theorem average_cost (ht : l ≤ t) (hp : 0 ≤ p) :
    2*l*p ≤ 2*t*p := by nlinarith

theorem translate_charge (h : a ≤ b) (h' : 0 ≤ c) : c*a ≤ c*b := by nlinarith

theorem lag_formula (ha : a^2 + w^2 ≠ 0) :
    2 * (l * (a/(a^2+w^2)) - x/((a^2+w^2)^2))
      = (2*l*a*(a^2+w^2)-2*x)/((a^2+w^2)^2) := by field_simp

theorem lag_max (h : -(2*(a^2+w^2)) ≤ x) :
    2*l*a*(a^2+w^2)-2*x ≤ (2*l*a+4)*(a^2+w^2) := by linarith

theorem harmonic_discount (hw : 1 ≤ w) :
    (1+a)^2 ≤ 2*(a^2+w^2) := by nlinarith [sq_nonneg (a-1)]

theorem energy_triangle :
    x^2*y^2 - 2*x*y*z+z^2 = (x*y-z)^2 := by ring

theorem return_mass (h : a ≤ b) (hb : b ≤ c) : a ≤ c := h.trans hb

theorem same_origin (h : x = y) (k : y = z) : x-z = 0 := by linarith

theorem half_lower (h1 : c ≤ p) (h2 : p-q ≤ c/2) : c/2 ≤ q := by linarith

theorem tube_estimate (hu : 0 ≤ u) (hc : 0 ≤ c) (hs : 0 ≤ s)
    (h1 : c/2 ≤ u) (h2 : u^2 ≤ s*a) (h3 : a ≤ b) : c^2/4 ≤ s*b := by
  nlinarith [mul_le_mul_of_nonneg_left h3 hs]

theorem length_price (hb : b ≤ 4) (hl : 0 < l) (hu : l ≤ 1) (hp : 0 < b) :
    b*l ≤ 4*min b l := by
  rcases le_total b l with h|h
  · rw [min_eq_left h]; nlinarith
  · rw [min_eq_right h]; nlinarith

theorem projection_residual (h : c+d = a) (k : c = b) : a-b=d := by linarith

theorem overlap_remainder :
    x*(1-y)+x*(y-z) = x*(1-z) := by ring

theorem one_vector_cost (h : u ≤ v+w) (hd : v ≤ a+b) (he : w ≤ c) :
    u ≤ a+b+c := by linarith

theorem potential_tail (hf : 0 ≤ f) (hp : a ≤ n+c) (hq : b ≤ f*a) :
    b-f*c ≤ f*n := by nlinarith

theorem high_rate (hp : b-f*c ≤ f*n) (hb : k ≤ b) (hc : f*c ≤ k/2) :
    k/2 ≤ f*n := by linarith

theorem weight_cap (ht : 0 ≤ t)
    (h : b ≤ a) : (b+t)*t ≤ (a+t)*t := by nlinarith

theorem short_width (hl : l ≤ h) :
    max 0 (l-w) ≤ max 0 (h-w) := by exact max_le_max le_rfl (by linarith)

theorem energy_tail_linear (ha : 2*a ≤ b) (ht : 0 ≤ t) :
    t*b/2 ≤ t*(b-a) := by nlinarith

theorem gap_interchange :
    (h-x) - (h-y) = y-x := by ring

theorem covering (h : w ≤ z) (hz : 0 < z) (k : z ≤ 1) :
    w*(1/z-1) ≤ 1 := by
  rw [mul_sub, ← mul_div_assoc]
  field_simp
  nlinarith

theorem atoms_merge : a*b+c*d-(a*d+c*b) = (a-c)*(b-d) := by ring

theorem concave_two (h : a ≤ f) (k : b ≤ f) : a+b ≤ 2*f := by linarith

theorem harmonic_minor (hx : 0 ≤ x) (hy : 0 ≤ y) (hp : 0 < x+y) :
    min x y / 2 ≤ x*y/(x+y) := by
  apply (le_div_iff₀ hp).mpr
  rcases le_total x y with h|h
  · rw [min_eq_left h]; nlinarith
  · rw [min_eq_right h]; nlinarith

theorem harmonic_major (hp : 0 < x+y) :
    x*y/(x+y) ≤ min x y := by
  rw [div_le_iff₀ hp]
  rcases le_total x y with h|h
  · rw [min_eq_left h]; nlinarith [sq_nonneg x]
  · rw [min_eq_right h]; nlinarith [sq_nonneg y]

theorem harmonic_resolvent (h : x+y ≠ 0) : x*y/(x+y) = y-y^2/(x+y) := by
  field_simp; ring

theorem negative_charge (h : a ≤ 0) (e : 0 = a-b) (k : 0 ≤ b) : b = 0 := by
  linarith

theorem dual_identity :
    1/(a/b) = b/a := by simp [div_eq_mul_inv, mul_comm]

theorem spectral_discard (ht : r*f ≤ w) (ha : 0 ≤ a) :
    r*f*a ≤ w*a := by nlinarith

theorem core_correction (hb : b ≠ 0) : a - a/b*b = 0 := by field_simp; ring

theorem finite_projection (n : ℕ) (f g : Fin n → ℝ)
    (h : ∀ i, f i ≤ g i) : (∑ i, f i) ≤ (∑ i, g i) := by
  exact Finset.sum_le_sum fun i _ => h i

theorem finite_marks (n : ℕ) (f g : Fin n → ℝ) :
    (∑ i, (f i-g i)) = ∑ i, f i - ∑ i, g i := by
  rw [Finset.sum_sub_distrib]

theorem finite_energy (n : ℕ) (f g : Fin n → ℝ)
    (h : ∑ i, f i = ∑ i, g i) : ∑ i, (f i-g i) = 0 := by
  rw [Finset.sum_sub_distrib, h, sub_self]

#print axioms split_marks
#print axioms split_absorb
#print axioms double_cut
#print axioms first_price
#print axioms column_price
#print axioms min_weight
#print axioms flag_complement
#print axioms charge_positive
#print axioms dual_coeff
#print axioms variance_decompose
#print axioms average_cost
#print axioms translate_charge
#print axioms lag_formula
#print axioms lag_max
#print axioms harmonic_discount
#print axioms energy_triangle
#print axioms return_mass
#print axioms same_origin
#print axioms half_lower
#print axioms tube_estimate
#print axioms length_price
#print axioms projection_residual
#print axioms overlap_remainder
#print axioms one_vector_cost
#print axioms potential_tail
#print axioms high_rate
#print axioms weight_cap
#print axioms short_width
#print axioms energy_tail_linear
#print axioms gap_interchange
#print axioms covering
#print axioms atoms_merge
#print axioms concave_two
#print axioms harmonic_minor
#print axioms harmonic_major
#print axioms harmonic_resolvent
#print axioms negative_charge
#print axioms dual_identity
#print axioms spectral_discard
#print axioms core_correction
#print axioms finite_projection
#print axioms finite_marks
#print axioms finite_energy

end Canal274
