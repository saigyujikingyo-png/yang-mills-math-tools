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
namespace Needle253

/- No model of the Wilson integrals in this file. -/


variable {a b c d e f g h i j k l m n p q r s t u v w x y z : ℝ}


/- Menu estimates, disjointness tests and signed densities. -/





theorem menu_square {ι : Type*} [Fintype ι] (A : ι → ℝ) :
    (∑ i, A i)^2 ≤ (Fintype.card ι : ℝ) * ∑ i, (A i)^2 := by
  simpa using Finset.sum_mul_sq_le_sq_mul_sq (Finset.univ : Finset ι)
    (fun _ => (1:ℝ)) A

theorem menu_arm (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hu : a ≤ u) (hv : b ≤ v) : a * b ≤ u * v :=
  mul_le_mul hu hv hb (ha.trans hu)

theorem menu_joint (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c)
    (h : a * b^2 ≤ u) (k : a * c^2 ≤ v) :
    a * b * c ≤ Real.sqrt (u*v) := by
  apply (Real.le_sqrt (by positivity) (mul_nonneg (le_trans (by positivity) h)
    (le_trans (by positivity) k))).mpr
  calc
    _ = (a*b^2)*(a*c^2) := by ring
    _ ≤ _ := menu_arm (by positivity) (by positivity) h k

theorem two_ends (ha : 0 ≤ a) (hb : 0 ≤ b)
    (h : a ≤ p * f) (k : b ≤ q * g) : a*b ≤ (p*q)*(f*g) := by
  rw [show (p*q)*(f*g) = p*f*(q*g) by ring]
  exact menu_arm ha hb h k

theorem twice_failure (he : e ≤ x + y) (hx : x ≤ a) (hy : y ≤ b) :
    e ≤ a+b := by linarith

theorem geometric_tail (N : ℕ) (hq : 0 < q) (h : q < 1) (hc : 0 ≤ c)
    (hx : x ≤ c * q^N) : x*(1-q) ≤ c*q^N := by
  nlinarith [mul_le_mul_of_nonneg_right hx (sub_nonneg.mpr h.le),
    mul_nonneg (show 0 ≤ c * q^N by positivity) hq.le]

theorem span_count (hw : w ≤ 1 + d) (hd : d ≤ k + e) :
    w ≤ k + 1 + e := by linarith

theorem tail_product (ha : 0 ≤ a) (hab : a ≤ b) : a^2 ≤ a*b := by
  nlinarith

theorem mistaken (ha : 0 ≤ a) (hab : a ≤ b) : a ≤ Real.sqrt (a*b) :=
  (Real.le_sqrt ha (mul_nonneg ha (ha.trans hab))).mpr (tail_product ha hab)

theorem weighted_mistake {ι : Type*} [Fintype ι]
    (p X Y : ι → ℝ) (hp : ∀ i, 0 ≤ p i)
    (hx : ∀ i, 0 ≤ X i) (hy : ∀ i, 0 ≤ Y i) :
    (∑ i, p i * Real.sqrt (X i*Y i))^2 ≤
       (∑ i, p i) * ∑ i, p i * (X i*Y i) := by
  have H := Finset.sum_mul_sq_le_sq_mul_sq (Finset.univ : Finset ι)
    (fun i => Real.sqrt (p i))
    (fun i => Real.sqrt (p i) * Real.sqrt (X i*Y i))
  simp only [← mul_assoc, Real.mul_self_sqrt (hp _), mul_pow, Real.sq_sqrt (hp _),
    Real.sq_sqrt (mul_nonneg (hx _) (hy _))] at H
  simpa only [mul_assoc] using H

theorem simple_offset {ι : Type*} [Fintype ι] [Nonempty ι] (x : ι → ℝ)
    (h : ∑ i, x i ≤ (Fintype.card ι : ℝ) * y) : ∃ i, x i ≤ y := by
  by_contra! h'
  have he := Finset.sum_lt_sum_of_nonempty (Finset.univ_nonempty : (Finset.univ : Finset ι).Nonempty)
    (s := Finset.univ) (f := fun _ => y) (g := x) (fun i _ => h' i)
  simp at he
  linarith

theorem conditional_density (hs : 0 ≤ s) (hq : q ≤ s/2) :
    s^2 ≤ 4*(s-q)^2 := by nlinarith [sq_nonneg (s-2*q)]

theorem sandwich
    (h : a^2 ≤ c) (k : b^2 ≤ d) : (a*b)^2 ≤ c*d := by
  rw [mul_pow]
  exact menu_arm (sq_nonneg _) (sq_nonneg _) h k

theorem reserve (hu : u ≤ 1) (hv : v ≤ 1) :
    1-u*v ≤ (1-u)+(1-v) := by nlinarith

theorem signed_part (ha : 0 ≤ a) :
    a - min a (max b 0) ≤ (|a-b|+a-b)/2 := by
  have h := le_abs_self (a-b)
  have h' := neg_le_abs (a-b)
  rcases le_total b 0 with hb|hb
  · rw [max_eq_right hb, min_eq_right ha]
    linarith
  rw [max_eq_left hb]
  rcases le_total a b with k|k
  · rw [min_eq_left k]; linarith
  rw [min_eq_right k]
  linarith

theorem gain_density (hx : x ≥ 1-e) (hl : x ≤ p + b) :
    1-e ≤ p + b := le_trans hx hl

theorem high_amplitude (hh : 0 < h) (hu : 0 ≤ u) (hx : x ≤ b*y)
    (hb : 0 ≤ b) (ht : h*y ≤ u) : u*x ≤ b*u^2/h := by
  rw [le_div_iff₀ hh]
  calc
    _ ≤ (u*(b*y))*h :=
      mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left hx hu) hh.le
    _ = b*u*(h*y) := by ring
    _ ≤ b*u*u := mul_le_mul_of_nonneg_left ht (mul_nonneg hb hu)
    _ = _ := by ring

theorem gain_amplitude (hx : x ≤ y + b) (hx' : 0 ≤ x)
    (hb : 0 ≤ b) (hp : y^2 ≤ p) (h1 : y ≤ 1) :
    x^2 ≤ p + 2*b + b^2 := by
  nlinarith

theorem common_price (hx : x ≤ a + e) (hy : y ≤ a + f) :
    max x y ≤ a + max e f := by
  exact max_le (hx.trans (add_le_add_right (le_max_left _ _) _))
    (hy.trans (add_le_add_right (le_max_right _ _) _))

theorem density_loss (h : x+y ≤ 1 + e)
    (ha : 1-a ≤ x) (hb : 1-b ≤ y) : 1-e ≤ a+b := by linarith

theorem observed_union (ha : 0 ≤ a) (hb : 0 ≤ b)
    (h : x ≤ a+c) (k : y ≤ b+d) :
    min x y ≤ a+b+min c d := by
  rcases le_total c d with H|H
  · rw [min_eq_left H]; linarith [min_le_left x y]
  rw [min_eq_right H]; linarith [min_le_right x y]

#print axioms menu_square
#print axioms menu_arm
#print axioms menu_joint
#print axioms two_ends
#print axioms twice_failure
#print axioms geometric_tail
#print axioms span_count
#print axioms tail_product
#print axioms mistaken
#print axioms weighted_mistake
#print axioms simple_offset
#print axioms conditional_density
#print axioms sandwich
#print axioms reserve
#print axioms signed_part
#print axioms gain_density
#print axioms high_amplitude
#print axioms gain_amplitude
#print axioms common_price
#print axioms density_loss
#print axioms observed_union

end Needle253
