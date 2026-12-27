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
namespace Square223

open Finset


/- SQ2 and the two-sided estimates. -/
theorem overlap_merge (x y u v : ℝ) :
    min x y + min u v ≤ min (x+u) (y+v) :=
  le_min (add_le_add (min_le_left _ _) (min_le_left _ _))
    (add_le_add (min_le_right _ _) (min_le_right _ _))

theorem overlap_test (p q s : ℝ) (hs : 0 ≤ s) (hu : s ≤ 1) :
    min p q ≤ s*p+(1-s)*q := by
  rcases le_total p q with h|h
  · rw [min_eq_left h]
    nlinarith [mul_nonneg (sub_nonneg.mpr hu) (sub_nonneg.mpr h)]
  · rw [min_eq_right h]
    nlinarith [mul_nonneg hs (sub_nonneg.mpr h)]

theorem match_cap (x p q : ℝ) (hp : x ≤ p) (hq : x ≤ q) :
    x ≤ min p q := le_min hp hq

theorem cap_hs (z h j v : ℝ) (hz : 0 < z)
    (hh : h^2 ≤ j^2 * (z*v)) : (h/z)^2 ≤ (j^2/z)*v := by
  rw [div_pow]
  field_simp
  nlinarith

theorem diag_charge (d z h : ℝ) (hd : 0 ≤ d) (hz : 1 ≤ z)
    (hh : h ≤ d/z) : h ≤ d := by
  exact hh.trans (div_le_self hd hz)

theorem cross_event (r h p : ℝ) (hh : 0 ≤ h) (hp : 0 ≤ p)
    (hr : r^2 ≤ h^2*p) : r ≤ h*Real.sqrt p := by
  have h0 : 0 ≤ h*Real.sqrt p := by positivity
  have h1 : r^2 ≤ (h*Real.sqrt p)^2 := by
    rw [mul_pow,Real.sq_sqrt hp]
    exact hr
  nlinarith

theorem cs_cut (m x y v : ℝ) (h : m^2 ≤ x*y)
    (hp : 0 ≤ x) (hy : y ≤ v) : m^2 ≤ x*v :=
  h.trans (mul_le_mul_of_nonneg_left hy hp)

theorem product_shift (a b : ℝ) : 2*a*b ≤ a^2+b^2 := by nlinarith [sq_nonneg (a-b)]

theorem gauge_moment (x y : ℝ) : ((x+y)/2)^2 ≤ (x^2+y^2)/2 := by
  nlinarith [sq_nonneg (x-y)]

theorem half_moment (s : ℝ) : 2*(2*(s/8))=s/2 := by ring

/- SQ7-8 cylinder witness. -/
theorem face_mixed (b a c : ℝ) (h : b+c ≤ a) (hc : 0 ≤ c) : 0 ≤ a-b := by linarith

theorem ring_error (len cost bad : ℝ)
    (h : cost ≤ cost + bad - (len-bad)) : len ≤ 2*bad := by linarith

theorem untouched (s b f : ℝ) (h : s ≤ 2*b) (k : b ≤ 3*f) : s ≤ 6*f := by linarith

theorem greedy (s f m : ℝ) (h : s ≤ 6*f) (k : f ≤ 9*m) : s ≤ 54*m := by linarith

theorem winding (d j w k s : ℝ)
    (hj : d ≤ 2*j) (hw : w = 8*k) (hk : 0 ≤ k) (hs : j*w ≤ s) :
    4*d*k ≤ s := by
  rw [hw] at hs
  nlinarith [mul_le_mul_of_nonneg_right hj hk]

theorem majority_cost (d j k α : ℝ) (hj : d ≤ 2*j)
    (hk : 0 ≤ k) (ha : 0 ≤ α) : α*(d*k) ≤ 2*(α*(j*k)) := by
  nlinarith [mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_right hj hk) ha]

theorem rewrite_budget (dk s b : ℝ) (hs : 4*dk ≤ s) (hb : b ≤ dk/6) :
    s/4 ≤ s/2-6*b := by linarith

theorem greedy_rewrite (s f m : ℝ) (h : s/4 ≤ 3*f) (k : f ≤ 9*m) : s ≤ 108*m := by
  linarith

theorem cipher_exponent (s m β : ℝ) (hb : 0 ≤ β) (h : s ≤ 108*m) :
    s*β/72 ≤ 3*m*β/2 := by nlinarith [mul_le_mul_of_nonneg_right h hb]

theorem choose_budget (s m c : ℝ) (hc : c ≤ 0) (h : s ≤ 54*m) :
    m*c ≤ (s/54)*c := by nlinarith [mul_le_mul_of_nonpos_right h hc]

theorem stable_cost (x y e : ℝ) (hy : |x-y| ≤ e) :
    x^2 ≤ 2*y^2+2*e^2 := by
  have h : (x-y)^2 ≤ e^2 := by
    have := mul_self_le_mul_self (abs_nonneg (x-y)) hy
    simpa [sq,abs_mul_abs_self] using this
  nlinarith [sq_nonneg (x-2*y)]

theorem triangle_quadratic (x y : ℝ) : (x+y)^2 ≤ 2*x^2+2*y^2 := by
  nlinarith [sq_nonneg (x-y)]

theorem two_change (m u v p p' q r : ℝ)
    (a : m ≤ 2*r+q) (b : r ≤ u+v) (c : u ≤ 2*p+q) (d : v ≤ 2*p'+q) :
    m ≤ 4*(p+p')+5*q := by linarith

/- SQ9-16: costs, common numerator and common measure. -/
theorem collision_square {ι : Type*} (s : Finset ι) (f : ι → ℝ)
    (hf : ∑ i ∈ s, f i = 1) : 1 ≤ (s.card : ℝ)*(∑ i ∈ s, f i ^ 2) := by
  have h := Finset.sum_mul_sq_le_sq_mul_sq s (fun _ => (1:ℝ)) f
  simpa [hf] using h

theorem change_volume (a b n m : ℝ)
    (he : a^2+b^2 ≤ n*m) :
    (a+b)^2 ≤ 2*(n*m) := by
  nlinarith [sq_nonneg (a-b)]

theorem good_part (p q r : ℝ) (hp : p ≤ q) (hr : r ≤ p/2) :
    p/2 ≤ q-r := by linarith

theorem match_event (p q w : ℝ) (hp : 0 ≤ p) (hw : w ≤ 1) (hq : w*p ≤ q) :
    w*p ≤ min p q := le_min (by nlinarith) hq

theorem chord_difference (x h : ℝ) :
    (x+h)^2/2-x^2/2=x*h+h^2/2 := by ring

theorem plateau_tail (f c : ℝ) (h : f^2 ≤ c) (h0 : 0 ≤ f) (h1 : 1 ≤ f) :
    1 ≤ c := by nlinarith

theorem folded_cost (b x : ℝ) : b*(2+2*x)/2-2*b= -b*(1-x) := by ring

theorem gram_affinity (n a b : ℝ) (ha : a ≠ 0) (hb : b ≠ 0) :
    n^2/a = (b/a)*(n^2/b) := by field_simp

theorem pair_lower (d c r : ℝ) (hc : c ≤ 1) (hr : 0 ≤ r)
    (hd : d ≤ 1) (he : d = r*c) : d ≤ min 1 r :=
  le_min hd (by nlinarith)

theorem four_low (a b h : ℝ) (hh : 0 < h) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hua : a ≤ h^2) (hub : b ≤ h^2) :
    a*b/h^2 ≤ min a b := by
  rw [div_le_iff₀ (sq_pos_of_pos hh)]
  rcases le_total a b with e|e
  · rw [min_eq_left e]
    exact mul_le_mul_of_nonneg_left hub ha
  · rw [min_eq_right e, mul_comm a b]
    exact mul_le_mul_of_nonneg_left hua hb

theorem low_tail (e q : ℝ) (he : 0 ≤ e) (hq : 3/4 ≤ q) :
    e/32 ≤ e*q^4/2 := by
  have ht := pow_le_pow_left₀ (by norm_num : (0:ℝ) ≤ 3/4) hq 4
  have hm := mul_le_mul_of_nonneg_left ht he
  linarith

theorem signed_cost (p q m : ℝ) (hp : 0 < p) (hq : 0 < q) :
    m^2/min p q ≤ m^2/p+m^2/q := by
  rcases le_total p q with h|h
  · rw [min_eq_left h]; exact le_add_of_nonneg_right (by positivity)
  · rw [min_eq_right h]; exact le_add_of_nonneg_left (by positivity)

theorem importance (x y w : ℝ) (hw : 0 < w) (h : x^2 ≤ w*y) :
    x^2/w ≤ y := by
  rw [div_le_iff₀ hw,mul_comm]; exact h

#print axioms overlap_merge
#print axioms overlap_test
#print axioms match_cap
#print axioms cap_hs
#print axioms diag_charge
#print axioms cross_event
#print axioms cs_cut
#print axioms product_shift
#print axioms gauge_moment
#print axioms half_moment
#print axioms face_mixed
#print axioms ring_error
#print axioms untouched
#print axioms greedy
#print axioms winding
#print axioms majority_cost
#print axioms rewrite_budget
#print axioms greedy_rewrite
#print axioms cipher_exponent
#print axioms choose_budget
#print axioms stable_cost
#print axioms triangle_quadratic
#print axioms two_change
#print axioms collision_square
#print axioms change_volume
#print axioms good_part
#print axioms match_event
#print axioms chord_difference
#print axioms plateau_tail
#print axioms folded_cost
#print axioms gram_affinity
#print axioms pair_lower
#print axioms four_low
#print axioms low_tail
#print axioms signed_cost
#print axioms importance

end Square223
