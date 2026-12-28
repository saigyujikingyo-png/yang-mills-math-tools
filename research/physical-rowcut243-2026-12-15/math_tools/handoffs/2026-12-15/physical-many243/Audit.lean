import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset

/- Finite inequalities used in MNY. No Wilson field or limiting steps. -/
noncomputable section
namespace Many243
open Finset

variable {ι : Type*}

theorem first_failure (s : Finset ι) (bad fault : ι → ℝ) (a : ℝ)
    (h : ∀ i ∈ s, bad i ≤ 2 * fault i)
    (hf : ∑ i ∈ s, fault i ≤ a) :
    ∑ i ∈ s, bad i ≤ 2*a := by
  have v := Finset.sum_le_sum h
  rw [← Finset.mul_sum] at v
  linarith

theorem change_law (a b c d : ℝ)
    (h : b ≤ a+d) (e : c ≤ 2*b+b+d) :
    c ≤ 3*a+4*d := by linarith

theorem two_projection_norm (x y z r : ℝ) (hr : 0 ≤ r)
    (h : z ≤ r*x*y) :
    x^2 + 2*z + y^2 ≤ (1+r)*(x^2+y^2) := by
  nlinarith [mul_nonneg hr (sq_nonneg (x-y))]

theorem wall_deficit (v s x y e : ℝ) (h : x+y ≤ (1+s)*v)
    (hx : v-x ≤ 2*e) (hy : v-y ≤ 2*e) :
    (1-s)*v ≤ 4*e := by linarith

theorem tv_weight (p q w : ℝ) (hw : 0 ≤ w) (hu : w ≤ 2) :
    p*w ≤ q*w + 2*max (p-q) 0 := by
  rcases le_total p q with h|h
  · have k := mul_le_mul_of_nonneg_right h hw
    linarith [le_max_right (p-q) (0:ℝ)]
  · have k := mul_le_mul_of_nonneg_left hu (sub_nonneg.mpr h)
    linarith [le_max_left (p-q) (0:ℝ)]

theorem projection_trace (s : Finset ι) (p w : ι → ℝ) (c v r t : ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hu : ∀ i ∈ s, w i ≤ 2)
    (htr : ∑ i ∈ s, c*w i ≤ 1+r)
    (hv : v = 2 - ∑ i ∈ s, p i*w i)
    (ht : ∑ i ∈ s, max (p i-c) 0 ≤ t) :
    1-r-2*t ≤ v := by
  have h := Finset.sum_le_sum
    (fun i hi => tv_weight (p i) c (w i) (hw i hi) (hu i hi))
  rw [Finset.sum_add_distrib, ← Finset.mul_sum] at h
  rw [← Finset.mul_sum] at h htr
  linarith

theorem cut_tail (s v e t : ℝ) (h : (1-s)*v ≤ 4*e)
    (hv : 0 ≤ v) (ht : 0 < t) (hs : s < 1-t) :
    v ≤ 4*e/t := by
  rw [le_div_iff₀ ht]
  nlinarith [mul_le_mul_of_nonneg_right (show t ≤ 1-s by linarith) hv]

theorem combined (v w b r t x y : ℝ)
    (hl : 1-r-2*w ≤ v)
    (hu : v ≤ x + 4*b/t + (y + 4*b/t)) :
    1-r ≤ x+y+8*b/t+2*w := by
  rw [div_eq_mul_inv] at hu ⊢
  linarith

theorem group_mass (m a b : ℝ) (h : b < m) (ha : 0 < a) :
    2*b*a < 2*m*a := by
  nlinarith [mul_lt_mul_of_pos_right h ha]

theorem hash_sum (a b d h : ℝ) (ha : a ≤ d+h) (hb : b ≤ d+h) :
    a+b ≤ 2*d+2*h := by linarith

theorem gate_list (x y r m t : ℝ) (h : x/2 ≤ y)
    (h2 : y ≤ r*m+t) : x ≤ 2*(r*m+t) := by linarith

theorem error_coeff (x y : ℝ) : (x-y)^2 ≤ 2*(x^2+y^2) := by
  nlinarith [sq_nonneg (x+y)]

theorem discard (m b t z e : ℝ) (ht : 0 < t) (hz : 0 < z)
    (he : 160*e ≤ z*t) (h : b*(z*t) ≤ 160*m*e) (hm : 0 ≤ m) :
    b ≤ m := by
  have he' := mul_le_mul_of_nonneg_left he hm
  by_contra! hc
  have u := mul_lt_mul_of_pos_right hc (mul_pos hz ht)
  linarith

theorem subspace (x y z k t : ℝ) (hx : x ≤ t/5) (hy : y ≤ t/5)
    (hz : z ≤ 2*(x+y)) (hk : k = 1-x-z) :
    1-t ≤ k := by linarith

theorem numerator (b d m r : ℝ) :
    320*b + 320*(2*d + 2*(2*m-2)*r) =
    320*b + 640*(d+(2*m-2)*r) := by ring

#print axioms first_failure
#print axioms change_law
#print axioms two_projection_norm
#print axioms wall_deficit
#print axioms tv_weight
#print axioms projection_trace
#print axioms cut_tail
#print axioms combined
#print axioms group_mass
#print axioms hash_sum
#print axioms gate_list
#print axioms error_coeff
#print axioms discard
#print axioms subspace
#print axioms numerator

end Many243
