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
namespace Slit240

/- No model of the Wilson integrals in this file. -/

open Finset
variable {ι κ : Type*}

/- The two endpoint factors form a finite majorant before normalizing. -/
theorem chord_majorant (a b c z : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) (hz : 0 ≤ z)
    (h : c^2 ≤ a^2*b^2) : z*c ≤ z*(a*b) := by
  apply mul_le_mul_of_nonneg_left _ hz
  nlinarith [mul_nonneg ha hb]

theorem majorant_total (s : Finset ι) (p q : ι → ℝ) (z : ℝ)
    (hp : ∑ i ∈ s, p i = 1) (hq : ∑ i ∈ s, q i ≤ 1+z) :
    ∑ i ∈ s, (q i-p i) ≤ z := by
  rw [Finset.sum_sub_distrib]
  linarith

theorem conditional_majorant (x y z : ℝ) (hx : 0 ≤ x) (hz : 0 < z) (hy : y ≤ z) :
    y * (x/z) ≤ x := by
  rw [← mul_div_assoc, div_le_iff₀ hz]
  nlinarith

theorem marginal_residual (s : Finset ι) (p q c : ι → ℝ) (z : ℝ)
    (hc : ∀ i ∈ s, p i ≤ c i) (hq : ∀ i ∈ s, q i ≤ c i)
    (h1 : ∑ i ∈ s, p i = 1) (h2 : ∑ i ∈ s, q i = 1)
    (h3 : ∑ i ∈ s, c i ≤ 1 + z) :
    ∑ i ∈ s, |p i-q i| ≤ 2*z := by
  have h : ∑ i ∈ s, |p i-q i| ≤ ∑ i ∈ s, ((c i-p i)+(c i-q i)) := by
    apply Finset.sum_le_sum
    intro i hi
    exact abs_le.mpr ⟨by linarith [hq i hi], by linarith [hc i hi]⟩
  rw [Finset.sum_add_distrib, Finset.sum_sub_distrib, Finset.sum_sub_distrib] at h
  linarith

theorem transfer_cost (s : Finset ι) (p q f : ι → ℝ) (z b : ℝ)
    (hpq : ∀ i ∈ s, p i ≤ q i) (hf : ∀ i ∈ s, f i ≤ b)
    (hb : 0 ≤ b) (hz : ∑ i ∈ s, (q i-p i) ≤ z) :
    ∑ i ∈ s, q i * f i ≤ (∑ i ∈ s, p i * f i) + b*z := by
  have h : ∑ i ∈ s, (q i - p i)*f i ≤ ∑ i ∈ s, (q i - p i)*b := by
    apply Finset.sum_le_sum
    intro i hi
    exact mul_le_mul_of_nonneg_left (hf i hi) (sub_nonneg.mpr (hpq i hi))
  rw [← Finset.sum_mul] at h
  simp only [sub_mul, Finset.sum_sub_distrib] at h hz
  nlinarith

/- Trimming, tensor distances and the two parts of a Schur bound. -/
theorem trimmed_weight (s : Finset ι) (w p : ι → ℝ) (a e : ℝ)
    (ha : 0 < a) (hw : ∀ i ∈ s, 0 ≤ w i)
    (hp : ∀ i ∈ s, a ≤ p i) (h : ∑ i ∈ s, w i*p i ≤ e*a) :
    ∑ i ∈ s, w i ≤ e := by
  apply le_of_mul_le_mul_right _ ha
  rw [Finset.sum_mul]
  exact le_trans (Finset.sum_le_sum fun i hi =>
    mul_le_mul_of_nonneg_left (hp i hi) (hw i hi)) h

theorem cutoff_loss (t g : ℝ) (hu : t ≤ 1)
    (h : t ≥ 7/8 → g = 1) :
    1-g^2*t^2 ≤ 8*(1-t) := by
  rcases le_total (7/8 : ℝ) t with a|a
  · rw [h a]
    nlinarith
  · nlinarith [mul_nonneg (sq_nonneg g) (sq_nonneg t)]

theorem tensor_chord (u : ℝ) (m : ℕ) (h : 0 ≤ u) (hu : u ≤ 1) :
    1 - u^m ≤ m*(1-u) := by
  induction m with
  | zero => simp
  | succ n ih =>
    rw [pow_succ, Nat.cast_succ]
    nlinarith [show u^n ≤ 1 from pow_le_one₀ h hu]

theorem clipped_tensor (b d e t : ℝ) (hb : 1 ≤ b) (hd : 0 ≤ d)
    (he : 0 ≤ e) (het : e ≤ 22*d+t) (ht : 0 ≤ t) (h : t^2 ≤ (b^2+1)*d^2) :
    e^2 ≤ (24*b)^2*d^2 := by
  have hk : t ≤ 2*b*d := by
    have hh : (b^2+1)*d^2 ≤ (2*b*d)^2 := by
      nlinarith [mul_nonneg (show 0 ≤ 3*b^2-1 by nlinarith) (sq_nonneg d)]
    nlinarith [mul_nonneg (by linarith : 0 ≤ 2*b) hd]
  have hl : e ≤ 24*b*d := by nlinarith
  rw [← mul_pow]
  nlinarith

theorem retained_dot (t x : ℝ) (ht : 3/4 ≤ t) (h : t-1/2 ≤ x) :
    1 ≤ 16*x^2 := by nlinarith

theorem weight_mean (s : Finset ι) (w t : ι → ℝ) (a : ℝ)
    (hw : ∀ i ∈ s, w i ≤ a) (ht : ∀ i ∈ s, 0 ≤ t i)
    (ha : 0 ≤ a) (h : ∑ i ∈ s, t i ≤ 1) :
    ∑ i ∈ s, w i*t i ≤ a := by
  calc
    _ ≤ ∑ i ∈ s, a*t i := Finset.sum_le_sum
        fun i hi => mul_le_mul_of_nonneg_right (hw i hi) (ht i hi)
    _ ≤ a := by rw [← Finset.mul_sum]; nlinarith

theorem row_bound (a c p s t : ℝ) (ha : 0 ≤ a) (hc : c ≤ a)
    (hp : p ≤ 16*c) (hs : s ≤ 4*a+60*p) (ht : t ≤ 2*c) :
    s+t ≤ 1000*a := by linarith

theorem schur_pair (a x y : ℝ) (h : 0 ≤ a) :
    a*x*y ≤ (a*x^2+a*y^2)/2 := by
  nlinarith [mul_nonneg h (sq_nonneg (x-y))]

theorem schur_sum (s : Finset ι) (a : ι → ι → ℝ) (x : ι → ℝ)
    (h : ∀ i ∈ s, ∀ j ∈ s, 0 ≤ a i j)
    (hsym : ∀ i j, a i j = a j i) :
    2*(∑ i ∈ s, ∑ j ∈ s, a i j*x i*x j) ≤
      2*(∑ i ∈ s, (∑ j ∈ s, a i j) * (x i)^2) := by
  have h1 : ∑ i ∈ s, ∑ j ∈ s, 2*(a i j*x i*x j) ≤
      ∑ i ∈ s, ∑ j ∈ s, (a i j*x i^2 + a i j*x j^2) := by
    refine Finset.sum_le_sum fun i hi => Finset.sum_le_sum fun j hj => ?_
    linarith [schur_pair (a i j) (x i) (x j) (h i hi j hj)]
  have h2 : (∑ i ∈ s, ∑ j ∈ s, a i j*x j^2) =
      ∑ i ∈ s, ∑ j ∈ s, a i j*x i^2 := by
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
    rw [hsym j i]
  simp only [← Finset.mul_sum, Finset.sum_add_distrib] at h1
  rw [h2] at h1
  simp only [Finset.sum_mul]
  linarith

theorem trace_cap (s : Finset ι) (a z : ι → ℝ) (c r : ℝ)
    (ha : ∀ i ∈ s, 0 ≤ a i) (hz : ∀ i ∈ s, z i ≤ c)
    (hc : 0 ≤ c) (h : ∑ i ∈ s, a i ≤ r) :
    ∑ i ∈ s, a i*z i ≤ r*c := by
  have h1 := Finset.sum_le_sum (s := s)
    (fun i hi => mul_le_mul_of_nonneg_left (hz i hi) (ha i hi))
  rw [← Finset.sum_mul] at h1
  exact h1.trans (mul_le_mul_of_nonneg_right h hc)

theorem mixture (s : Finset ι) (a : ι → ℝ) (p c : ℝ)
    (h : ∀ i ∈ s, a i ≤ c) :
    p + ∑ i ∈ s, a i ≤ p + (s.card:ℝ)*c := by
  have hk := Finset.sum_le_sum h
  simpa using add_le_add_right hk p

theorem feature_loss (x y z d : ℝ) (h : d = x+y-2*z) :
    2*(1-z) = (1-x)+(1-y)+d := by linarith

theorem squared_test_loss (x : ℝ) : 1-x^2 ≤ 2*(1-x) := by nlinarith [sq_nonneg (1-x)]

/- Disintegration and the spectral threshold. -/
theorem predicted_loss (x y z f : ℝ) (h : 2*f*z ≤ z^2+f^2)
    (h1 : y = x - f^2) : y ≤ x+z^2-2*f*z := by linarith

theorem spectral_threshold (s : Finset ι) (p t : ι → ℝ) (e : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (ht : ∀ i ∈ s, t i ≤ 1-e) :
    e*(∑ i ∈ s, p i) ≤ ∑ i ∈ s, (1-t i)*p i := by
  rw [Finset.mul_sum]
  exact Finset.sum_le_sum fun i hi =>
    mul_le_mul_of_nonneg_right (by linarith [ht i hi]) (hp i hi)

theorem threshold_sum (p x y z t d : ℝ) (ht : 0 < t) (hp : p ≤ x+y+z)
    (hd : t*z ≤ d) : p ≤ x+y+d/t := by
  have : z ≤ d/t := by rw [le_div_iff₀ ht]; nlinarith
  linarith

theorem tuning (s t b c : ℝ) (hs : 0 < s) (ht : 0 < t)
    (h : b^2 = c*t/s) : b^2*s/t = c := by
  rw [h]
  field_simp

theorem rank_scale (a b r m d : ℝ) (ha : 0 < a) (hb : 0 < b)
    (h : r ≤ d*b*a) (hm : 0 ≤ m) :
    m*r/(b*a) ≤ m*d := by
  rw [div_le_iff₀ (by positivity : 0 < b*a)]
  nlinarith

/- TV estimates, including the case of a signed expansion of a positive law. -/
theorem overlap_split (p q x : ℝ) (hx : 0 ≤ x) (hu : x ≤ 1) :
    min p q ≤ p*(1-x)+q*x := by
  rcases le_total p q with h|h
  · rw [min_eq_left h]; nlinarith
  · rw [min_eq_right h]; nlinarith

theorem overlap_monotone (s : Finset ι) (p q : ι → ℝ) :
    ∑ i ∈ s, min (p i) (q i) ≤ min (∑ i ∈ s, p i) (∑ i ∈ s, q i) := by
  exact le_min (Finset.sum_le_sum fun i _ => min_le_left _ _)
    (Finset.sum_le_sum fun i _ => min_le_right _ _)

theorem mark_projection (x l : ℝ) (hl : 0 < l) (hx : l < x) :
    min 1 (x^2/l^2) = 1 := by
  rw [min_eq_left]
  exact (one_le_div (by positivity : 0 < l^2)).2 (by nlinarith)

theorem product_mass (s : Finset ι) (p q : ι → ℝ) (a b : ℝ)
    (ha : ∑ i ∈ s, p i = a) (hb : ∑ i ∈ s, q i = b) :
    ∑ i ∈ s, ∑ j ∈ s, p i*q j = a*b := by
  simp only [← Finset.mul_sum,hb,← Finset.sum_mul,ha]

theorem clamp_post (v w u : ℝ) (hv : v ≤ 1) (hw : v ≤ w) (hu : w ≤ u) :
    v ≤ min 1 u := le_min hv (hw.trans hu)

theorem density_pair (p q r : ℝ) (hp : 0 ≤ p) (hq : 0 ≤ q)
    (hr : p ≤ r) (hqr : q ≤ r) : p*q ≤ r^2 := by
  nlinarith [mul_le_mul hr hqr hq (hp.trans hr)]

theorem mirror_variance (s : Finset ι) (p x : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (h : ∑ i ∈ s, p i = 1) :
    (∑ i ∈ s, p i*x i)^2 ≤ ∑ i ∈ s, p i*x i^2 := by
  let t := ∑ i ∈ s, p i*x i
  have h1 : 0 ≤ ∑ i ∈ s, p i*(x i - t)^2 :=
    Finset.sum_nonneg fun i hi => mul_nonneg (hp i hi) (sq_nonneg _)
  have h2 : ∑ i ∈ s, p i*(x i - t)^2 =
      (∑ i ∈ s, p i*x i^2) - 2*t*(∑ i ∈ s, p i*x i) + t^2*(∑ i ∈ s, p i) := by
    simp only [Finset.mul_sum, ← Finset.sum_sub_distrib, ← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun i _ => ?_
    ring
  rw [h2,h] at h1
  change 0 ≤ (∑ i ∈ s, p i*x i^2)-2*t*t+t^2*1 at h1
  change t^2 ≤ _
  nlinarith

theorem signal_error (x y : ℝ) (h : x ≤ 2*(1-y)) : x ≤ 2-2*y := by linarith

theorem posterior_average (s : Finset ι) (p v f : ι → ℝ) (m : ℝ)
    (h : ∀ i ∈ s, 0 ≤ f i) (hv : ∀ i ∈ s, v i ≤ m*p i)
    (ht : ∑ i ∈ s, v i*f i ≤ 1) :
    ∑ i ∈ s, v i*f i ≤ min 1 (m*∑ i ∈ s, p i*f i) := by
  apply le_min ht
  rw [Finset.mul_sum]
  refine Finset.sum_le_sum fun i hi => ?_
  rw [← mul_assoc]
  exact mul_le_mul_of_nonneg_right (hv i hi) (h i hi)

theorem test_bound (x y d c : ℝ) (h : x ≤ 1-y+c) (h' : 1-y ≤ d) :
    x ≤ d+c := by linarith

theorem bad_likelihood (p a x y z : ℝ) (h : p^2 ≤ a) (ha : a ≤ x+y+z) :
    p^2 ≤ x+y+z := h.trans ha

theorem label_count (n z b v : ℝ) (hn : 0 < n) (hb : 0 < b)
    (h : n ≤ z*b) (hv : v ≤ 1) : v*n/b ≤ z := by
  rw [div_le_iff₀ hb]
  nlinarith

theorem overlap_tail (p a b : ℝ) (hb : 0 ≤ b) :
    min p (a+b) ≤ min p a + b := by
  rcases le_total p a with h|h
  · rw [min_eq_left h]; exact (min_le_left _ _).trans (by linarith)
  · rw [min_eq_right h]; exact min_le_right _ _

theorem weighted_overlap (p q a x : ℝ) (hp : 0 ≤ p) (hq : 0 ≤ q)
    (h : q*p ≤ a^2*x*p) :
    (min p q)^2 ≤ a^2*x*p := by
  have h1 : min p q * min p q ≤ q*p :=
    mul_le_mul (min_le_right _ _) (min_le_left _ _) (le_min hp hq) hq
  rw [sq]
  exact h1.trans h

theorem holder_pair (x y : ℝ) : 2*x*y ≤ x^2+y^2 := by
  nlinarith [sq_nonneg (x-y)]

theorem lambda_upper (o p q r : ℝ) (h : o ≤ p+q+r) (hp : p ≤ r) :
    o ≤ q+2*r := by linarith

theorem svd_mass (p q d : ℝ) (hp : p^2 ≤ d) (hq : q^2 ≤ d) :
    p*q ≤ d := by
  nlinarith [sq_nonneg (p-q)]

theorem replacement_clip (x y : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) :
    min 1 x * min 1 y ≤ min 1 (x*y) := by
  apply le_min
  · simpa using (mul_le_mul (min_le_left 1 x) (min_le_left 1 y)
      (le_min zero_le_one hy) zero_le_one)
  · exact mul_le_mul (min_le_right 1 x) (min_le_right 1 y)
      (le_min zero_le_one hy) hx

theorem rescale_clip (x m : ℝ) (hm : 0 < m) (hx : 0 ≤ x) :
    min 1 x / max 1 m ≤ min 1 (x/m) := by
  have h : 0 < max 1 m := lt_max_of_lt_left zero_lt_one
  apply le_min
  · rw [div_le_iff₀ h, one_mul]
    exact le_trans (min_le_left _ _) (le_max_left _ _)
  · rw [div_le_div_iff₀ h hm]
    exact mul_le_mul (min_le_right 1 x) (le_max_right _ _) hm.le hx

theorem quadratic_gate (a : ℝ) :
    min 1 (max 0 (4*(a-1/4))) ≤ 4*a^2 := by
  apply le_trans (min_le_right _ _)
  exact max_le (by positivity) (by nlinarith [sq_nonneg (2*a-1)])

theorem orbit_moment (x t p : ℝ) :
    4*(x+1024*(2/t)*p)=4*x+8192*p/t := by ring

theorem two_rows (a c p s t : ℝ) (ha : 0 ≤ a) (hc : c ≤ a)
    (hp : p ≤ 16*c) (hs : s ≤ 4*a+8192*p) (ht : t ≤ 3*c) :
    s+t ≤ 132000*a := by linarith

theorem changed_event (a x b u : ℝ) (h : a ≤ b-u)
    (hx : b < x) : a-x < -u := by linarith

theorem changed_tail (p q x t u : ℝ) (hx : 0 < x) (hq : x*q ≤ p)
    (ht : t ≤ q+u) : t ≤ p/x+u := by
  apply le_trans ht
  exact add_le_add_left ((le_div_iff₀ hx).mpr (by linarith)) _

#print axioms chord_majorant
#print axioms majorant_total
#print axioms conditional_majorant
#print axioms marginal_residual
#print axioms transfer_cost
#print axioms trimmed_weight
#print axioms cutoff_loss
#print axioms tensor_chord
#print axioms clipped_tensor
#print axioms retained_dot
#print axioms weight_mean
#print axioms row_bound
#print axioms schur_pair
#print axioms schur_sum
#print axioms trace_cap
#print axioms mixture
#print axioms feature_loss
#print axioms squared_test_loss
#print axioms predicted_loss
#print axioms spectral_threshold
#print axioms threshold_sum
#print axioms tuning
#print axioms rank_scale
#print axioms overlap_split
#print axioms overlap_monotone
#print axioms mark_projection
#print axioms product_mass
#print axioms clamp_post
#print axioms density_pair
#print axioms mirror_variance
#print axioms signal_error
#print axioms posterior_average
#print axioms test_bound
#print axioms bad_likelihood
#print axioms label_count
#print axioms overlap_tail
#print axioms weighted_overlap
#print axioms holder_pair
#print axioms lambda_upper
#print axioms svd_mass
#print axioms replacement_clip
#print axioms rescale_clip
#print axioms quadratic_gate
#print axioms orbit_moment
#print axioms two_rows
#print axioms changed_event
#print axioms changed_tail

end Slit240
