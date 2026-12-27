import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Analysis.MeanInequalities
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite sums, scalar estimates and countable Hölder interpolation for LCT. -/
noncomputable section
namespace Contiguity242
open Finset
variable {ι κ : Type*}

/- Heat tails, gates and the finite span of the low columns. -/
theorem heat_tail (s : Finset ι) (w : ι → ℝ) (z r : ℝ)
    (hr : 0 < r) (hz : 0 ≤ z)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hcap : ∀ i ∈ s, r*w i ≤ z)
    (hsum : ∑ i ∈ s, w i ≤ z) :
    ∑ i ∈ s, w i ^ 2 ≤ z^2/r := by
  rw [le_div_iff₀ hr, Finset.sum_mul]
  calc
    _ ≤ ∑ i ∈ s, w i * z := by
      refine Finset.sum_le_sum fun i hi => ?_
      nlinarith [mul_le_mul_of_nonneg_left (hcap i hi) (hw i hi)]
    _ ≤ z^2 := by rw [← Finset.sum_mul, pow_two]; exact mul_le_mul_of_nonneg_right hsum hz

theorem gated_column (x f d w t : ℝ) (hw : 0 < w) (ht : 0 < t)
    (hx : t*d ≤ x^2) (hf : w*f^2 ≤ d) : f^2 ≤ x^2/(t*w) := by
  rw [le_div_iff₀ (by positivity : 0 < t*w)]
  nlinarith [mul_le_mul_of_nonneg_left hf ht.le]

theorem colliding_gates (x y d t : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (h1 : t*d ≤ x^2) (h2 : t*d ≤ y^2) : t*d ≤ x*y := by
  rcases le_total x y with h|h <;> nlinarith

theorem projection_loss (s : Finset ι) (p x err : ι → ℝ) (t d : ℝ)
    (ht : 0 < t) (hd : 0 < d) (hp : ∀ i ∈ s, t*p i ≤ x i^2)
    (hbad : ∀ i ∈ s, d^2*x i^2 ≤ err i) :
    ∑ i ∈ s, p i ≤ (∑ i ∈ s, err i)/(t*d^2) := by
  rw [le_div_iff₀ (by positivity : 0 < t*d^2), Finset.sum_mul]
  refine Finset.sum_le_sum fun i hi => ?_
  nlinarith [mul_le_mul_of_nonneg_left (hp i hi) (sq_nonneg d), hbad i hi]

theorem covered_arc (x y a b t : ℝ)
    (h1 : x ≤ a) (h2 : b ≤ y+t) :
    ∀ z : ℝ, a ≤ z → z ≤ b → x ≤ z ∧ z ≤ y+t :=
  fun _ ha hb => ⟨h1.trans ha, hb.trans h2⟩

theorem weighted_pair (s : Finset ι) (w f g : ι → ℝ) (a b : ℝ)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hw : ∀ i ∈ s, |w i| ≤ 1)
    (hf : ∑ i ∈ s, f i^2 ≤ a^2) (hg : ∑ i ∈ s, g i^2 ≤ b^2) :
    |∑ i ∈ s, w i*f i*g i| ≤ a*b := by
  have h1 : ∑ i ∈ s, (w i*f i)^2 ≤ a^2 := by
    refine le_trans (Finset.sum_le_sum fun i hi => ?_) hf
    rw [mul_pow]
    have hw2 : w i ^ 2 ≤ 1 := by
      have h := abs_le.mp (hw i hi)
      nlinarith
    exact mul_le_of_le_one_left (sq_nonneg (f i)) hw2
  have h2 := Finset.sum_mul_sq_le_sq_mul_sq s (fun i => w i*f i) g
  have h3 := mul_le_mul h1 hg (Finset.sum_nonneg fun i _ => sq_nonneg (g i)) (sq_nonneg a)
  have h4 : (∑ i ∈ s, w i*f i*g i)^2 ≤ (a*b)^2 := by
    rw [mul_pow]
    exact h2.trans h3
  exact abs_le.mpr ⟨by nlinarith [mul_nonneg ha hb], by nlinarith [mul_nonneg ha hb]⟩

theorem low_columns (s : Finset ι) (w z e f : ι → ℝ) (d : ℝ)
    (hd : 0 ≤ d) (hw : ∀ i ∈ s, |w i| ≤ 1)
    (hz : ∑ i ∈ s, z i^2 = 1)
    (he : ∑ i ∈ s, e i^2 ≤ d^2) (hf : ∑ i ∈ s, f i^2 ≤ d^2) :
    |(∑ i ∈ s, w i*(z i+e i)*(z i+f i)) -
        ∑ i ∈ s, w i*z i*z i| ≤ 2*d+d^2 := by
  have hz' : ∑ i ∈ s, z i^2 ≤ (1:ℝ)^2 := by rw [hz]; norm_num
  have h1 := abs_le.mp (weighted_pair s w e z d 1 hd (by norm_num) hw he hz')
  have h2 := abs_le.mp (weighted_pair s w z f 1 d (by norm_num) hd hw hz' hf)
  have h3 := abs_le.mp (weighted_pair s w e f d d hd hd hw he hf)
  have heq : (∑ i ∈ s, w i*(z i+e i)*(z i+f i)) - (∑ i ∈ s, w i*z i*z i) =
      (∑ i ∈ s, w i*e i*z i) + (∑ i ∈ s, w i*z i*f i) +
      (∑ i ∈ s, w i*e i*f i) := by
    rw [← Finset.sum_sub_distrib, ← Finset.sum_add_distrib, ← Finset.sum_add_distrib]
    exact Finset.sum_congr rfl fun _ _ => by ring
  rw [heq, abs_le]
  constructor <;> nlinarith

theorem diagonal_error (s : Finset ι) (w z : ι → ℝ) (h : ℝ)
    (hz : ∑ i ∈ s, z i^2 = 1)
    (hw : ∀ i ∈ s, z i ≠ 0 → |w i - 1| ≤ h) :
    |(∑ i ∈ s, w i*z i^2)-1| ≤ h := by
  have h1 : ∑ i ∈ s, |(w i-1)*z i^2| ≤ ∑ i ∈ s, h*z i^2 := by
    refine Finset.sum_le_sum fun i hi => ?_
    by_cases e : z i = 0
    · simp [e]
    · rw [abs_mul, abs_of_nonneg (sq_nonneg (z i))]
      exact mul_le_mul_of_nonneg_right (hw i hi e) (sq_nonneg _)
  have h2 := (Finset.abs_sum_le_sum_abs _ _).trans h1
  simpa only [sub_mul, one_mul, Finset.sum_sub_distrib, ← Finset.mul_sum, hz, mul_one] using h2

theorem long_return (s low main tail d h r : ℝ) (hs : 0 ≤ s)
    (hl : |low-main| ≤ 2*d+d^2) (hm : |s*main-1| ≤ h)
    (ht : |s*tail| ≤ r) :
    |s*(low+tail)-1| ≤ s*(2*d+d^2)+h+r := by
  obtain ⟨hl1,hl2⟩ := abs_le.mp hl
  obtain ⟨hm1,hm2⟩ := abs_le.mp hm
  obtain ⟨ht1,ht2⟩ := abs_le.mp ht
  rw [abs_le]
  constructor <;> nlinarith [mul_le_mul_of_nonneg_left hl1 hs,
                              mul_le_mul_of_nonneg_left hl2 hs]

theorem half_lower (x y : ℝ) (hy : 0 < y) (h : |x/y-1| ≤ 1/2) :
    y ≤ 2*x := by
  have h1 : 1/2 ≤ x/y := by linarith [(abs_le.mp h).1]
  rw [le_div_iff₀ hy] at h1
  linarith

theorem short_return (r x y a b t : ℝ) (ht : 0 ≤ t) (hx : 0 ≤ x)
    (hy : 0 ≤ y) (hb : 0 ≤ b) (hu : t*a ≤ x^2) (hv : t*b ≤ y^2)
    (h : r^2 ≤ a*b) : t*r ≤ x*y := by
  have hk := mul_le_mul hu hv (mul_nonneg ht hb) (sq_nonneg _)
  have hl : (t*r)^2 ≤ (x*y)^2 := by
    nlinarith [mul_le_mul_of_nonneg_left h (sq_nonneg t)]
  nlinarith [mul_nonneg hx hy]

/- Domination on every retained projection, with the same weights. -/
theorem raw_return (zT zL t e x a b g : ℝ)
    (hL : 0 < zL) (hz : zL ≤ zT) (ht : 0 < t) (he : 0 ≤ e)
    (hg : 0 ≤ g) (ha : 0 ≤ a) (hs : t*a ≤ x) (hl : e*x ≤ 2*b) :
    e * (g*a/zT) ≤ (2/t)*(g*b/zL) := by
  have hT := hL.trans_le hz
  have h1 : e*(g*a/zT) ≤ e*(g*a/zL) := by
    exact mul_le_mul_of_nonneg_left
      (div_le_div_of_nonneg_left (mul_nonneg hg ha) hL hz) he
  apply h1.trans
  have h2 : e*t*a ≤ 2*b := by nlinarith [mul_le_mul_of_nonneg_left hs he]
  field_simp
  nlinarith [mul_le_mul_of_nonneg_left h2 hg]

theorem disjoint_sum (s : Finset ι) (v w b : ι → ℝ) (c p : ℝ)
    (hc : 0 ≤ c) (h : ∀ i ∈ s, w i*v i ≤ c*b i)
    (hb : ∑ i ∈ s, b i ≤ p) :
    ∑ i ∈ s, w i*v i ≤ c*p := by
  calc
    _ ≤ ∑ i ∈ s, c*b i := Finset.sum_le_sum h
    _ ≤ c*p := by rw [← Finset.mul_sum]; exact mul_le_mul_of_nonneg_left hb hc

theorem lower_weight (s : Finset ι) (v w : ι → ℝ) (t p : ℝ)
    (ht : 0 < t) (hv : ∀ i ∈ s, 0 ≤ v i) (hw : ∀ i ∈ s, t ≤ w i)
    (h : ∑ i ∈ s, w i*v i ≤ p) : ∑ i ∈ s, v i ≤ p/t := by
  rw [le_div_iff₀ ht, mul_comm, Finset.mul_sum]
  exact le_trans (Finset.sum_le_sum fun i hi =>
    mul_le_mul_of_nonneg_right (hw i hi) (hv i hi)) h

theorem push_kernel (s : Finset ι) (p q f : ι → ℝ) (c : ℝ)
    (hf : ∀ i ∈ s, 0 ≤ f i) (h : ∀ i ∈ s, p i ≤ c*q i) :
    ∑ i ∈ s, p i*f i ≤ c*∑ i ∈ s, q i*f i := by
  rw [Finset.mul_sum]
  refine Finset.sum_le_sum fun i hi => ?_
  rw [← mul_assoc]
  exact mul_le_mul_of_nonneg_right (h i hi) (hf i hi)

theorem retained_mass (s : Finset ι) (p sub f : ι → ℝ) (eta b : ℝ)
    (hf : ∀ i ∈ s, f i ≤ 1) (hp : ∀ i ∈ s, sub i ≤ p i)
    (ht : ∑ i ∈ s, (p i - sub i) ≤ eta) (h : ∑ i ∈ s, sub i*f i ≤ b) :
    ∑ i ∈ s, p i*f i ≤ eta+b := by
  have h1 : ∑ i ∈ s, (p i*f i - sub i*f i) ≤ ∑ i ∈ s, (p i - sub i) := by
    refine Finset.sum_le_sum fun i hi => ?_
    nlinarith [mul_le_mul_of_nonneg_left (hf i hi) (sub_nonneg.mpr (hp i hi))]
  rw [Finset.sum_sub_distrib] at h1
  linarith

theorem ratio_cut (x y c : ℝ) (hx : 0 ≤ x) (h : 2*c*y < x) :
    x ≤ 2 * max (x-c*y) 0 := by
  rw [max_eq_left (by linarith : 0 ≤ x-c*y)]
  linarith

/- The exact budget comparison permits randomization at a tied threshold. -/
theorem positive_test (p q c f : ℝ) (hf : 0 ≤ f) (hu : f ≤ 1) :
    p*f - c*(q*f) ≤ max (p-c*q) 0 := by
  rcases le_total (p-c*q) 0 with h|h
  · rw [max_eq_right h]
    nlinarith [mul_nonpos_of_nonpos_of_nonneg h hf]
  · rw [max_eq_left h]
    nlinarith [mul_le_mul_of_nonneg_left hu h]

theorem common_bridge (s : Finset ι) (w : ι → ℝ) (p q c : ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) :
    (∑ i ∈ s, max (p*w i - c*(q*w i)) 0) =
      max (p*(∑ i ∈ s, w i) - c*(q*∑ i ∈ s, w i)) 0 := by
  have h : ∀ x : ℝ, 0 ≤ x → max (p*x-c*(q*x)) 0 = max (p-c*q) 0*x := by
    intro x hx
    rw [← mul_assoc, ← sub_mul]
    rcases le_total (p-c*q) 0 with a|a
    · rw [max_eq_right a, max_eq_right (mul_nonpos_of_nonpos_of_nonneg a hx), zero_mul]
    · rw [max_eq_left a, max_eq_left (mul_nonneg a hx)]
  rw [h _ (Finset.sum_nonneg hw), Finset.mul_sum]
  exact Finset.sum_congr rfl fun i hi => h _ (hw i hi)

theorem budget_upper (s : Finset ι) (p q f : ι → ℝ) (c r : ℝ)
    (hc : 0 ≤ c) (hf : ∀ i ∈ s, 0 ≤ f i) (hu : ∀ i ∈ s, f i ≤ 1)
    (hb : ∑ i ∈ s, q i*f i ≤ r) :
    ∑ i ∈ s, p i*f i ≤ c*r + ∑ i ∈ s, max (p i-c*q i) 0 := by
  have h := Finset.sum_le_sum (s := s) fun i hi =>
    positive_test (p i) (q i) c (f i) (hf i hi) (hu i hi)
  rw [Finset.sum_sub_distrib, ← Finset.mul_sum] at h
  linarith [mul_le_mul_of_nonneg_left hb hc]

theorem threshold_equality (s : Finset ι) (p q f : ι → ℝ) (c r : ℝ)
    (hl : ∀ i ∈ s, p i < c*q i → f i = 0)
    (hh : ∀ i ∈ s, c*q i < p i → f i = 1)
    (hb : c*(∑ i ∈ s, q i*f i) = c*r) :
    ∑ i ∈ s, p i*f i = c*r + ∑ i ∈ s, max (p i-c*q i) 0 := by
  rw [← hb, Finset.mul_sum, ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun i hi => ?_
  rcases lt_trichotomy (p i) (c*q i) with h|h|h
  · rw [hl i hi h, max_eq_right (sub_nonpos.mpr h.le)]
    ring
  · rw [h, sub_self, max_self]
    ring
  · rw [hh i hi h, max_eq_left (sub_nonneg.mpr h.le)]
    ring

/- Signed spectral tests and the two marginal estimates for the uniform modulus. -/
theorem trace_difference (s : Finset ι) (x y f : ι → ℝ)
    (hw : ∀ i ∈ s, y i ≤ x i) (hf : ∀ i ∈ s, |f i| ≤ 1) :
    |(∑ i ∈ s, x i*f i) - ∑ i ∈ s, y i*f i| ≤
      (∑ i ∈ s, x i) - ∑ i ∈ s, y i := by
  rw [← Finset.sum_sub_distrib, ← Finset.sum_sub_distrib]
  apply (Finset.abs_sum_le_sum_abs ..).trans
  refine Finset.sum_le_sum fun i hi => ?_
  rw [← sub_mul, abs_mul, abs_of_nonneg (sub_nonneg.mpr (hw i hi))]
  exact mul_le_of_le_one_right (sub_nonneg.mpr (hw i hi)) (hf i hi)

theorem normalized_difference (p q z w e : ℝ) (hz : 0 < z) (h : w ≤ z)
    (hq : |q| ≤ 1) (hd : |z*p-w*q| ≤ e) :
    |p-q| ≤ (e+z-w)/z := by
  rw [le_div_iff₀ hz, ← abs_of_pos hz, ← abs_mul]
  rw [abs_of_pos hz]
  obtain ⟨hq1,hq2⟩ := abs_le.mp hq
  obtain ⟨hd1,hd2⟩ := abs_le.mp hd
  rw [abs_le]
  constructor <;> nlinarith [mul_le_mul_of_nonneg_left hq1 (sub_nonneg.mpr h),
                              mul_le_mul_of_nonneg_left hq2 (sub_nonneg.mpr h)]

theorem upper_diagonal (k x y m : ℝ) (h : 2*k ≤ x+y) :
    max (k-m) 0 ≤ (max (x-m) 0 + max (y-m) 0)/2 := by
  apply max_le
  · linarith [le_max_left (x-m) 0, le_max_left (y-m) 0]
  · linarith [le_max_right (x-m) 0, le_max_right (y-m) 0]

theorem upper_tail (k f b m : ℝ) (hf : 0 ≤ f) (hb : f ≤ b) :
    f*k ≤ m*f + b*max (k-m) 0 := by
  nlinarith [mul_le_mul_of_nonneg_left (le_max_left (k-m) 0) hf,
    mul_le_mul_of_nonneg_right hb (le_max_right (k-m) 0)]

theorem two_marginals (s : Finset ι) (p : ι → ι → ℝ) (d t : ι → ℝ)
    (h1 : ∀ i ∈ s, ∑ j ∈ s, p i j = d i)
    (h2 : ∀ j ∈ s, ∑ i ∈ s, p i j = d j) :
    (∑ i ∈ s, ∑ j ∈ s, p i j * (t i+t j)) = 2 * ∑ i ∈ s, d i*t i := by
  simp only [mul_add, Finset.sum_add_distrib]
  have hl : (∑ i ∈ s, ∑ j ∈ s, p i j*t i) = ∑ i ∈ s, d i*t i := by
    refine Finset.sum_congr rfl fun i hi => ?_
    rw [← Finset.sum_mul, h1 i hi]
  have hr : (∑ i ∈ s, ∑ j ∈ s, p i j*t j) = ∑ j ∈ s, d j*t j := by
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun j hj => ?_
    rw [← Finset.sum_mul, h2 j hj]
  rw [hl,hr]
  ring

theorem cap_scale (x y t : ℝ) (h : t^2 = x) :
    x/t+y = t+y := by
  rw [← h]
  field_simp

theorem short_distance (s : Finset ι) (w x y : ι → ℝ) :
    2*(∑ i ∈ s, w i*x i*y i) =
    (∑ i ∈ s, w i*x i^2) + (∑ i ∈ s, w i*y i^2) -
    ∑ i ∈ s, w i*(x i - y i)^2 := by
  rw [Finset.mul_sum, ← Finset.sum_add_distrib, ← Finset.sum_sub_distrib]
  exact Finset.sum_congr rfl fun _ _ => by ring

theorem short_mean (s : Finset ι) (p f g : ι → ℝ) (a : ℝ)
    (hf : ∑ i ∈ s, p i*f i^2 = 1) (hg : ∑ i ∈ s, p i*g i^2 = 1)
    (ha : ∑ i ∈ s, p i*f i*g i = a) :
    (∑ i ∈ s, p i*(f i-g i)^2) = 2*(1-a) := by
  linarith [short_distance s p f g]

theorem short_markov (s : Finset ι) (p k d : ι → ℝ) (t e : ℝ)
    (ht : t < 1) (hp : ∀ i ∈ s, 0 ≤ p i)
    (hk : ∀ i ∈ s, k i < t) (hd : ∀ i ∈ s, 1-k i ≤ d i)
    (he : ∑ i ∈ s, p i*d i ≤ e) :
    ∑ i ∈ s, p i ≤ e/(1-t) := by
  rw [le_div_iff₀ (sub_pos.mpr ht), Finset.sum_mul]
  apply le_trans _ he
  refine Finset.sum_le_sum fun i hi => ?_
  exact mul_le_mul_of_nonneg_left (by linarith [hk i hi, hd i hi]) (hp i hi)

theorem markov_average (s : Finset ι) (p f : ι → ℝ) (m : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (ht : ∑ i ∈ s, p i = 1) :
    max (m-∑ i ∈ s, p i*f i) 0 ≤ ∑ i ∈ s, p i*max (m-f i) 0 := by
  apply max_le
  · have h : ∑ i ∈ s, p i*(m-f i) ≤ ∑ i ∈ s, p i*max (m-f i) 0 := by
      exact Finset.sum_le_sum fun i hi =>
        mul_le_mul_of_nonneg_left (le_max_left _ _) (hp i hi)
    simpa only [mul_sub, Finset.sum_sub_distrib, ← Finset.sum_mul, ht, one_mul] using h
  · exact Finset.sum_nonneg fun i hi => mul_nonneg (hp i hi) (le_max_right _ _)

theorem kernel_low (a b t c : ℝ) (ht : 0 < t)
    (ha : t*a ≤ c) (hb : c ≤ 2*t*b) : a ≤ 2*b := by
  apply le_of_mul_le_mul_left _ ht
  nlinarith

theorem lower_cut (f b w t : ℝ) (ht : 0 < t) (hf : 0 ≤ f) (hb : f ≤ b)
    (hw : 0 ≤ w) :
    f ≤ w*f/t + (if w < t then b else 0) := by
  split_ifs with h
  · exact hb.trans (le_add_of_nonneg_left (div_nonneg (mul_nonneg hw hf) ht.le))
  · rw [add_zero, le_div_iff₀ ht]
    nlinarith [mul_le_mul_of_nonneg_right (le_of_not_gt h) hf]

theorem combined_cut (x y q u v m t : ℝ) (hm : 0 ≤ m)
    (hx : x ≤ m*q+u) (hy : q ≤ y/t+v) :
    x ≤ m/t*y + m*v+u := by
  calc
    _ ≤ m*(y/t+v)+u := by nlinarith [mul_le_mul_of_nonneg_left hy hm]
    _ = _ := by ring

theorem power_interpolation (t l : ℝ) (hl : 1 < l) :
    1-(t-1)/(l-1)+((t-1)/(l-1))*l = t := by
  have : l-1 ≠ 0 := by linarith
  field_simp
  ring

theorem interpolate_factor (e x t l : ℝ) (he : 0 < e) (hx : 0 ≤ x)
    (ht : 0 ≤ t) (hu : t ≤ 1) :
    (e*x)^(1-t) * (e^l*x)^t = e^(1-t+t*l)*x := by
  rw [Real.mul_rpow he.le hx, Real.mul_rpow (Real.rpow_nonneg he.le l) hx,
    ← Real.rpow_mul he.le, mul_mul_mul_comm, ← Real.rpow_add he,
    ← Real.rpow_add_of_nonneg hx (sub_nonneg.mpr hu) ht,
    sub_add_cancel, Real.rpow_one, mul_comm l t]

theorem countable_interpolation (f g : ι → ℝ) (t : ℝ)
    (hf : ∀ i, 0 ≤ f i) (hg : ∀ i, 0 ≤ g i)
    (hs : Summable f) (hs' : Summable g) (ht : 0 < t) (hu : t < 1) :
    (Summable fun i => f i^(1-t)*g i^t) ∧
      (∑' i, f i^(1-t)*g i^t) ≤ (∑' i, f i)^(1-t)*(∑' i, g i)^t := by
  have hpq : Real.HolderConjugate (1-t)⁻¹ t⁻¹ := by
    apply Real.holderConjugate_iff.mpr
    exact ⟨(one_lt_inv₀ (sub_pos.mpr hu)).mpr (by linarith), by simp⟩
  have ex : ∀ i, (f i^(1-t))^((1-t)⁻¹) = f i :=
    fun i => Real.rpow_rpow_inv (hf i) (sub_pos.mpr hu).ne'
  have ey : ∀ i, (g i^t)^(t⁻¹) = g i :=
    fun i => Real.rpow_rpow_inv (hg i) ht.ne'
  have hh := Real.summable_and_inner_le_Lp_mul_Lq_tsum_of_nonneg
    (f := fun i => f i^(1-t)) (g := fun i => g i^t) hpq
    (fun i => Real.rpow_nonneg (hf i) _) (fun i => Real.rpow_nonneg (hg i) _)
    (by simpa only [ex] using hs) (by simpa only [ey] using hs')
  simpa only [one_div, inv_inv, ex, ey] using hh

theorem block_combine (s : Finset ι) (v x y lo hi : ι → ℝ) (m c : ℝ)
    (hv : ∀ i ∈ s, 0 ≤ v i)
    (h : ∀ i ∈ s, x i ≤ c*y i + m*lo i + hi i) :
    ∑ i ∈ s, v i*x i ≤ c*(∑ i ∈ s, v i*y i)
      + m*(∑ i ∈ s, v i*lo i) + ∑ i ∈ s, v i*hi i := by
  rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib, ← Finset.sum_add_distrib]
  refine Finset.sum_le_sum fun i hi' => ?_
  nlinarith [mul_le_mul_of_nonneg_left (h i hi') (hv i hi')]

/- The vanishing test uses one fixed trimming tolerance before taking the long limit. -/
theorem excess_limit (x y : ℕ → ℝ) (p : ℝ)
    (hy : ∀ u : ℝ, 0 < u → ∃ N, ∀ n ≥ N, y n ≤ u)
    (hx : ∀ eta : ℝ, 0 < eta → ∃ C : ℝ, 0 < C ∧
         ∃ N, ∀ n ≥ N, x n ≤ p+eta+C*y n) :
    ∀ u : ℝ, 0 < u → ∃ N, ∀ n ≥ N, x n ≤ p+u := by
  intro u hu
  obtain ⟨c,hc,n,hn⟩ := hx (u/2) (by positivity)
  obtain ⟨m,hm⟩ := hy (u/(2*c)) (by positivity)
  refine ⟨max n m, fun i hi => ?_⟩
  have h1 := hn i ((le_max_left _ _).trans hi)
  have h2 := hm i ((le_max_right _ _).trans hi)
  rw [le_div_iff₀ (by positivity : 0 < 2*c)] at h2
  linarith

theorem tail_mass (s : Finset ι) (a b : ι → ℝ) (c z : ℝ)
    (hc : 0 ≤ c) (h : ∀ i ∈ s, a i ≤ c*b i) (hb : ∑ i ∈ s, b i ≤ z) :
    ∑ i ∈ s, a i ≤ c*z := by
  calc
    _ ≤ ∑ i ∈ s, c*b i := Finset.sum_le_sum h
    _ ≤ c*z := by rw [← Finset.mul_sum]; exact mul_le_mul_of_nonneg_left hb hc

theorem two_state_error (t q : ℝ) (ht : 0 ≤ t) (hq : 0 ≤ q) :
    (1+t*q)/((1+t)*(1+q)) - q/(1+q) = (1-q)/((1+t)*(1+q)) := by
  field_simp
  ring

theorem rare_bit (p q : ℝ) (hp : 0 ≤ p) (hq : 0 ≤ q) (hu : q ≤ 1) :
    q/2 ≤ (p+(1-p)*q)/(1+q) ∧ (p+(1-p)*q)/(1+q) ≤ p+q := by
  have hd : 0 < 1+q := by linarith
  rw [le_div_iff₀ hd, div_le_iff₀ hd]
  constructor <;> nlinarith [mul_nonneg hp (sub_nonneg.mpr hu)]

end Contiguity242

#print axioms Contiguity242.heat_tail
#print axioms Contiguity242.gated_column
#print axioms Contiguity242.colliding_gates
#print axioms Contiguity242.projection_loss
#print axioms Contiguity242.covered_arc
#print axioms Contiguity242.weighted_pair
#print axioms Contiguity242.low_columns
#print axioms Contiguity242.diagonal_error
#print axioms Contiguity242.long_return
#print axioms Contiguity242.half_lower
#print axioms Contiguity242.short_return
#print axioms Contiguity242.raw_return
#print axioms Contiguity242.disjoint_sum
#print axioms Contiguity242.lower_weight
#print axioms Contiguity242.push_kernel
#print axioms Contiguity242.retained_mass
#print axioms Contiguity242.ratio_cut
#print axioms Contiguity242.positive_test
#print axioms Contiguity242.common_bridge
#print axioms Contiguity242.budget_upper
#print axioms Contiguity242.threshold_equality
#print axioms Contiguity242.trace_difference
#print axioms Contiguity242.normalized_difference
#print axioms Contiguity242.upper_diagonal
#print axioms Contiguity242.upper_tail
#print axioms Contiguity242.two_marginals
#print axioms Contiguity242.cap_scale
#print axioms Contiguity242.short_distance
#print axioms Contiguity242.short_mean
#print axioms Contiguity242.short_markov
#print axioms Contiguity242.markov_average
#print axioms Contiguity242.kernel_low
#print axioms Contiguity242.lower_cut
#print axioms Contiguity242.combined_cut
#print axioms Contiguity242.power_interpolation
#print axioms Contiguity242.interpolate_factor
#print axioms Contiguity242.countable_interpolation
#print axioms Contiguity242.block_combine
#print axioms Contiguity242.excess_limit
#print axioms Contiguity242.tail_mass
#print axioms Contiguity242.two_state_error
#print axioms Contiguity242.rare_bit
