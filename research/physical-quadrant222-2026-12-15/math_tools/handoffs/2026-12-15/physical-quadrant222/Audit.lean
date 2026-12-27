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
namespace Quadrant222

open Finset


/- Two independent representations of the renewal on a pair of slots. -/
theorem qd6_increment (z x y : ℝ) :
    z*y^2-z*x^2 = z*(y-x)^2 + 2*x*(z*y-z*x) := by ring

theorem qd6_sum {ι : Type*} (s : Finset ι) (x : ℝ) (y z : ι → ℝ)
    (h : ∑ i ∈ s, (z i*y i-z i*x) = 0) :
    (∑ i ∈ s, z i*y i^2) - ∑ i ∈ s, z i*x^2 =
             ∑ i ∈ s, z i*(y i-x)^2 := by
  rw [← sum_sub_distrib]
  simp_rw [qd6_increment _ x]
  rw [sum_add_distrib, ← mul_sum, h, mul_zero, add_zero]

theorem qd9_factor (a b c d : ℝ) :
    a*c + b*d + (a*d + b*c) = (a+b)*(c+d) := by ring

theorem qd9_sign (a b c d : ℝ) :
    a*c + b*d - (a*d + b*c) = (a-b)*(c-d) := by ring

theorem qd10_sym (x y w : ℝ) (hw : 0 ≤ w) :
    w*x*y ≤ w*(x^2+y^2)/2 := by
  nlinarith [mul_nonneg hw (sq_nonneg (x-y))]

theorem qd10_center {ι : Type*} (s : Finset ι) (m : ℝ) (p f : ι → ℝ)
    (h : ∑ i ∈ s, p i = 1) (g : ∑ i ∈ s, p i*f i = m)
    (q : ∑ i ∈ s, p i*(f i)^2 ≤ 1) :
    ∑ i ∈ s, p i*(f i-m)^2 ≤ 1-m^2 := by
  have e : ∑ i ∈ s, p i*(f i-m)^2 =
      ∑ i ∈ s, p i*(f i)^2 - 2*m*(∑ i ∈ s,p i*f i) + m^2*(∑ i ∈ s,p i) := by
    rw [mul_sum, mul_sum, ← sum_sub_distrib, ← sum_add_distrib]
    apply sum_congr rfl
    intro i _
    ring
  rw [e, h, g]
  linarith

theorem qd10_dual (x : ℝ) (h : x^2 ≤ x) : x ≤ 1 := by nlinarith [sq_nonneg (x-1)]

theorem qd11_test (a b : ℝ) (h : a^2 ≤ b) : a ≤ Real.sqrt b :=
  (le_abs_self a).trans (by rw [← Real.sqrt_sq_eq_abs]; exact Real.sqrt_le_sqrt h)

theorem qd12_flip (a b c d : ℝ) (hp : 0 < a) (hq : 0 < b) :
    a*b*(c/a)*(d/b) = c*d := by field_simp

theorem qd12_tails (x k : ℝ) : 4*k*max (x-k) 0 ≤ x^2 := by
  rcases le_total (x-k) 0 with h|h
  · rw [max_eq_right h, mul_zero]; exact sq_nonneg _
  · rw [max_eq_left h]; nlinarith [sq_nonneg (x-2*k)]

theorem qd12_loss (h : ℝ) : (h-1)^2 = (h^2-1)+2*(1-h) := by ring

theorem qd13_min (x : ℝ) (hx : 0 ≤ x) :
    (if x < 1 then (0:ℝ) else if x = 1 then 1/2 else 1) ≤ min 1 x := by
  split
  · exact le_min zero_le_one hx
  · split
    · subst x; norm_num
    · exact le_min le_rfl (by linarith)

theorem qd13_tail (a s t : ℝ) (hs : 0 ≤ s) (ht : 0 ≤ t)
    (h : a^2 ≤ s*t) : a ≤ Real.sqrt s * Real.sqrt t := by
  rw [← Real.sqrt_mul hs]
  have : 0 ≤ s*t := mul_nonneg hs ht
  exact qd11_test a _ h

theorem qd13_low (a b e : ℝ) (hb : a^4 ≤ b)
    (he : b^2 ≤ 4*e) : a^8/4 ≤ e := by
  have h : (a^4)^2 ≤ b^2 := by
    exact pow_le_pow_left₀ (by positivity) hb 2
  nlinarith

theorem qd17_clip (x k : ℝ) (hk : 1 ≤ k) (hx : 0 ≤ x) :
    min k x ≤ k * min 1 x := by
  rcases le_total x 1 with h|h
  · rw [min_eq_right h]
    exact (min_le_right _ _).trans (by nlinarith)
  · rw [min_eq_left h, mul_one]; exact min_le_left _ _

theorem qd18_odd {ι : Type*} (s : Finset ι) (a b c d : ι → ℝ) :
    (∑ i ∈ s, (a i*c i+b i*d i)) - (∑ i ∈ s, (a i*d i+b i*c i)) =
      ∑ i ∈ s, (a i-b i)*(c i-d i) := by
  rw [← sum_sub_distrib]
  exact sum_congr rfl (fun i _ => qd9_sign _ _ _ _)

theorem qd18_even {ι : Type*} (s : Finset ι) (a b c d : ι → ℝ) :
    (∑ i ∈ s, (a i*c i+b i*d i)) + (∑ i ∈ s, (a i*d i+b i*c i)) =
      ∑ i ∈ s, (a i+b i)*(c i+d i) := by
  rw [← sum_add_distrib]
  exact sum_congr rfl (fun i _ => qd9_factor _ _ _ _)

theorem qd19_incr (a b c d : ℝ) :
    (a+b)/2*((c+d)/2) + (a-b)/2*((c-d)/2) = (a*c+b*d)/2 := by ring

theorem qd20_overlap (a b : ℝ) (hp : 0 < a+b) :
    (a+b)/2 * (1-|((a-b)/(a+b))|) = min a b := by
  rw [abs_div, abs_of_pos hp]
  rcases le_total a b with h|h
  · rw [min_eq_left h, abs_of_nonpos (sub_nonpos.mpr h)]
    field_simp
    ring
  · rw [min_eq_right h, abs_of_nonneg (sub_nonneg.mpr h)]
    field_simp
    ring

theorem qd20_bounds (a b : ℝ) (ha : 0 < a) (hb : 0 < b) :
    |(a-b)/(a+b)| ≤ 1 := by
  rw [abs_div, abs_of_pos (by linarith : 0 < a+b), div_le_iff₀ (by linarith)]
  exact abs_le.mpr ⟨by linarith, by linarith⟩

theorem qd21_ratio (a b c d : ℝ) (hp : 0 < a+b) (hq : 0 < c+d) :
    (a+b)*(c+d)*(((a-b)/(a+b))*((c-d)/(c+d))) = a*c+b*d-(a*d+b*c) := by
  rw [qd9_sign]; field_simp

theorem qd22_hit (x : ℝ) (hx : x ∈ Set.Icc (-1:ℝ) 0) :
    1 ≤ 1-x ∧ 1-x ≤ 2 := by
  obtain ⟨h,k⟩ := hx
  constructor <;> linarith

theorem qd22_union (a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hc : a ≤ 1) (hd : b ≤ 1) :
    1-a*b ≤ min 1 ((1-a)+(1-b)) := by
  exact le_min (by nlinarith) (by nlinarith [mul_nonneg (sub_nonneg.mpr hc) (sub_nonneg.mpr hd)])

theorem qd22_prod {ι : Type*} (s : Finset ι) (f : ι → ℝ)
    (h : ∀ i, 0 ≤ f i ∧ f i ≤ 1) :
    1-∏ i ∈ s, f i ≤ ∑ i ∈ s, (1-f i) := by
  classical
  induction s using Finset.induction_on with
  | empty => simp
  | @insert a s ha ih =>
    rw [sum_insert ha, prod_insert ha]
    have h1 : (∏ i ∈ s, f i) ≤ 1 := prod_le_one (fun i _ => (h i).1) (fun i _ => (h i).2)
    nlinarith [mul_nonneg (sub_nonneg.mpr (h a).2) (sub_nonneg.mpr h1)]

theorem qd23_sq (x : ℝ) (h : |x| ≤ 1) :
    1-|x| ≤ 1-x^2 ∧ 1-x^2 ≤ 2*(1-|x|) := by
  have hx := abs_nonneg x
  constructor <;> nlinarith [sq_abs x, sq_nonneg (1-|x|)]

theorem qd25_mix (a b c d : ℝ) :
    ((a*c+b*d)+(a*d+b*c))/2 = (a+b)*(c+d)/2 := by ring

theorem qd26_test (f t a b : ℝ) 
    (hs : t^2 ≤ f) (he : 2*b = f+t) (hm : a ≤ 2*b) :
    a ≤ f + Real.sqrt f := by
  have z := qd11_test t f hs
  linarith

theorem qd26_rev (f t a b c : ℝ) (ht : 0 ≤ t) (hc : 0 ≤ c)
    (he : 2*b = f+t) (hm : c*b ≤ a) : c*f/2 ≤ a := by nlinarith

theorem qd28_norm (d a : ℝ) (hd : 0 < d) :
    (1-a + a/d)+(d-1)*(a/d) = 1 := by field_simp; ring

theorem qd29_gap (b n : ℝ) (hb : 0 < b) (hn : 2*b ≤ n) (hn1 : 2 ≤ n) :
    b/(2*n) ≤ b/n - b*(b-1)/(n*(n-1)) := by
  have h : 0 < n := by linarith
  have h' : 0 < n-1 := by linarith
  field_simp
  nlinarith

theorem qd30_thin_gap (D t : ℝ) (hD : 2 ≤ D) (ht : t ∈ Set.Icc (0:ℝ) 1) :
    t * (D/2-1)/(D-1) < 1/2 := by
  have H := ht.2
  rw [div_lt_iff₀ (by linarith)]
  nlinarith

theorem qd31_sparse (x y z : ℝ) (hx : 0 ≤ x) (hy : y ≤ 1)
    (hz : z ≤ x*y) (hz' : z ≤ 1) : z ≤ min 1 x := by
  exact le_min hz' (by nlinarith)

theorem qd32_tail (a b : ℝ) (ha : 0 < a) (hb : 0 ≤ b) :
    1-|(a-b)/(a+b)| ≤ 2 * min 1 (b/a) := by
  rcases le_total a b with h|h
  · rw [min_eq_left (by rw [le_div_iff₀ ha]; linarith : 1 ≤ b/a)]
    linarith [abs_nonneg ((a-b)/(a+b))]
  · have hs : 0 < a+b := by linarith
    rw [min_eq_right (by rw [div_le_iff₀ ha]; linarith : b/a ≤ 1),
        abs_of_nonneg (div_nonneg (by linarith) (by linarith))]
    field_simp
    nlinarith [sq_nonneg b]

theorem qd33_qubit (a b c d : ℝ) (h : a+d=1) :
    1-(a^2+b*c+c*b+d^2) = 2*(a*d-b*c) := by
  nlinarith [congrArg (fun x : ℝ => x^2) h]

theorem qd34_rectangle (a b u : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (ha' : a ≤ u^2) (hb' : b ≤ u^2) :
    a*b ≤ u^2*min a b := by
  rcases le_total a b with h|h
  · rw [min_eq_left h]; nlinarith
  · rw [min_eq_right h]; nlinarith

theorem qd35_initial (t x y : ℝ) (h : y^2 ≤ x) (e : t ≤ x+y) :
    t ≤ x + Real.sqrt x := by linarith [qd11_test y x h]

#print axioms qd6_increment
#print axioms qd6_sum
#print axioms qd9_factor
#print axioms qd9_sign
#print axioms qd10_sym
#print axioms qd10_center
#print axioms qd10_dual
#print axioms qd11_test
#print axioms qd12_flip
#print axioms qd12_tails
#print axioms qd12_loss
#print axioms qd13_min
#print axioms qd13_tail
#print axioms qd13_low
#print axioms qd17_clip
#print axioms qd18_odd
#print axioms qd18_even
#print axioms qd19_incr
#print axioms qd20_overlap
#print axioms qd20_bounds
#print axioms qd21_ratio
#print axioms qd22_hit
#print axioms qd22_union
#print axioms qd22_prod
#print axioms qd23_sq
#print axioms qd25_mix
#print axioms qd26_test
#print axioms qd26_rev
#print axioms qd28_norm
#print axioms qd29_gap
#print axioms qd30_thin_gap
#print axioms qd31_sparse
#print axioms qd32_tail
#print axioms qd33_qubit
#print axioms qd34_rectangle
#print axioms qd35_initial

end Quadrant222
