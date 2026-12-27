import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- 两轴共用一个面核。这里只核有限和、重接和行列式化简所用的标量引理。 -/
noncomputable section

namespace Biaxis223
open Finset

theorem exb1_reset (x a b : ℝ) :
    1 + a * ((1 + b * (x-1))-1) = 1 + a * b * (x-1) := by ring

theorem exb2_center {ι : Type*} (s : Finset ι) (p x y : ι → ℝ) (u : ℝ)
    (hp : ∑ i ∈ s, p i = 1)
    (hx : ∑ i ∈ s, p i * x i = u)
    (hy : ∑ i ∈ s, p i * y i = u) :
    ∑ i ∈ s, p i * (x i-u) * (y i-u) =
        (∑ i ∈ s, p i*x i*y i) - u^2 := by
  calc
    _ = (∑ i ∈ s, p i*x i*y i) - u*(∑ i ∈ s, p i*x i) -
        u*(∑ i ∈ s, p i*y i) + u^2*(∑ i ∈ s, p i) := by
          rw [mul_sum, mul_sum, mul_sum, ← sum_sub_distrib, ← sum_sub_distrib,
            ← sum_add_distrib]
          exact sum_congr rfl (fun i _ => by ring)
    _ = _ := by rw [hp, hx, hy]; ring

theorem exb4_seam (c : ℝ) (a b e : ℕ) :
    c^a * c^b * c^e = c^(a+b+e) := by rw [pow_add, pow_add]

theorem exb6_column (c : ℝ) (a d : ℕ) (h : d ≤ a) :
    c^(a-d) * c^d = c^a := by rw [← pow_add, Nat.sub_add_cancel h]

theorem exb7_trace (r : ℝ) (j : ℕ) :
    2^j*r^(j+1) = r*(2*r)^j := by rw [pow_succ, mul_pow]; ring

theorem exb8_ratio (a b c d : ℝ) (ha : 0 < a) (hb : 0 < b) :
    a*b*(c*d/(a*b)) = c*d := by field_simp

theorem exb10_axis (x y z : ℝ) : (-x)*(-y)*z = x*y*z := by ring

theorem exb12_product {ι : Type*} (s : Finset ι) (v : ι → ℝ)
    (hv : ∀ i, 0 ≤ v i ∧ v i ≤ 1) :
    1-(∏ i ∈ s, v i) ≤ ∑ i ∈ s, (1-v i) := by
  classical
  induction s using Finset.induction_on with
  | empty => simp
  | @insert i s hi ih =>
    rw [sum_insert hi, prod_insert hi]
    have hh : (∏ j ∈ s, v j) ≤ 1 :=
      prod_le_one (fun j _ => (hv j).1) (fun j _ => (hv j).2)
    nlinarith [mul_nonneg (sub_nonneg.mpr (hv i).2) (sub_nonneg.mpr hh)]

theorem exb13_count (u h j l : ℝ) (hu : h-2*j ≤ u)
    (hh : 2*l ≤ h) (hj : j ≤ l/2) : l ≤ u := by linarith

theorem exb14_tails (x l h j : ℝ) (hx : 0.68 ≤ x) (hy : x ≤ 0.7)
    (hl : 0 ≤ l) (hh : 4*l ≤ h) (hj : j ≤ 0.14*l) :
    2*l*x-h/2 ≤ -l/5 ∧ j-l*x/2 ≤ -l/5 := by
  constructor <;> nlinarith

theorem exb15_overlap (p q : ℝ) (A : Prop) [Decidable A] :
    min p q ≤ if A then q else p := by
  split
  · exact min_le_right _ _
  · exact min_le_left _ _

theorem exb16_loss (r : ℝ) (hr : 0 ≤ r) :
    1-|(1-r)/(1+r)| ≤ 2*min 1 r := by
  rcases le_total r 1 with h|h
  · have hd : 0 < 1+r := by linarith
    rw [min_eq_right h, abs_of_nonneg (div_nonneg (by linarith) hd.le)]
    rw [sub_le_comm, le_div_iff₀ hd]
    nlinarith [sq_nonneg r]
  · rw [min_eq_left h]
    linarith [abs_nonneg ((1-r)/(1+r))]

theorem exb16_reverse (r : ℝ) (hr : 0 ≤ r)
    (hs : (1-r)/(1+r) ≤ 0) : 1 ≤ min 1 r := by
  rw [div_le_iff₀ (by linarith : 0 < 1+r)] at hs
  exact le_min le_rfl (by linarith)

theorem exb18_clip {ι : Type*} (s : Finset ι) (p f : ι → ℝ)
    (x : ℝ) (hx : 0 ≤ x) (hp : ∀ i, 0 ≤ p i)
    (h : ∑ i ∈ s, p i = 1) (hf : ∑ i ∈ s, p i*f i ≤ 1) :
    ∑ i ∈ s, p i * min 1 (x*f i) ≤ min 1 x := by
  apply le_min
  · calc
      _ ≤ ∑ i ∈ s, p i * 1 := by
        exact sum_le_sum (fun i _ => mul_le_mul_of_nonneg_left (min_le_left _ _) (hp i))
      _ = _ := by simpa using h
  · calc
      _ ≤ ∑ i ∈ s, p i * (x*f i) :=
        sum_le_sum (fun i _ => mul_le_mul_of_nonneg_left (min_le_right _ _) (hp i))
      _ = x * ∑ i ∈ s, p i*f i := by
        rw [mul_sum]
        exact sum_congr rfl (fun i _ => by ring)
      _ ≤ x := by nlinarith

theorem exb19_switch (a b u v z : ℝ)
    (ha : 0 < a) (hb : 0 < b) (hz : 0 < z)
    (hv : 0 ≤ v) (h : u ≤ z) (i : v ≤ z)
    (j : z^2/2 ≤ a) (k : z^2/2 ≤ b) :
    u*v/(a*b) ≤ 4/z^2 := by
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  have hl := mul_le_mul j k (by positivity) ha.le
  have ht := mul_le_mul h i hv hz.le
  nlinarith [mul_le_mul_of_nonneg_right ht (sq_nonneg z)]

theorem exb19_closed (x h : ℝ) (hh : 0 ≤ h) (hx : x^2 ≤ h^2) : x ≤ h := by
  nlinarith

theorem exb20_floor (n k x : ℝ) (h : k ≤ x) (g : x ≤ n) :
    0 ≤ x-k ∧ x-k ≤ n-k := by constructor <;> linarith

theorem exb22_sup (a b u : ℝ) (h : |a-b| ≤ u) : a ≤ b+u := by
  linarith [(abs_le.mp h).2]

theorem exb24_jump (n e a : ℝ) (hn : 0 ≤ n) (he : 0 ≤ e) :
    n*e*min 1 a ≤ n*e*a := mul_le_mul_of_nonneg_left (min_le_right _ _) (by positivity)

theorem exb25_min (a b c d : ℝ) :
    |min a b-min c d| ≤ |a-c|+|b-d| := by
  have x := abs_le.mp (le_refl |a-c|)
  have y := abs_le.mp (le_refl |b-d|)
  have p := abs_nonneg (a-c)
  have q := abs_nonneg (b-d)
  rcases le_total a b with h|h <;> rcases le_total c d with i|i
  · rw [min_eq_left h, min_eq_left i]; linarith
  · rw [min_eq_left h, min_eq_right i]; exact abs_le.mpr ⟨by linarith,by linarith⟩
  · rw [min_eq_right h, min_eq_left i]; exact abs_le.mpr ⟨by linarith,by linarith⟩
  · rw [min_eq_right h, min_eq_right i]; linarith

theorem exb25_density (p q a b : ℝ) (hp : 0 < p) (hq : 0 < q) (hb : 0 ≤ b) :
    p*|min 1 (a/p)-min 1 (b/q)| ≤ 2*|p-q|+|a-b| := by
  have h1 : p * min 1 (a/p) = min p a := by
    rw [mul_min_of_nonneg _ _ hp.le, mul_one, mul_div_cancel₀ _ hp.ne']
  have h2 : q * min 1 (b/q) = min q b := by
    rw [mul_min_of_nonneg _ _ hq.le, mul_one, mul_div_cancel₀ _ hq.ne']
  have h3 : |(q-p)*min 1 (b/q)| ≤ |p-q| := by
    rw [abs_mul, abs_sub_comm q p,
        abs_of_nonneg (le_min zero_le_one (div_nonneg hb hq.le))]
    exact mul_le_of_le_one_right (abs_nonneg _) (min_le_left _ _)
  rw [← abs_of_pos hp, ← abs_mul, abs_of_pos hp, mul_sub, h1]
  have hc := abs_add_le (min p a-min q b) ((q-p)*min 1 (b/q))
  rw [show min p a-min q b+(q-p)*min 1 (b/q) = min p a - p*min 1 (b/q) by
        rw [sub_mul, h2]; ring] at hc
  linarith [exb25_min p a q b]

theorem exb29_mode (q w : ℝ) (hq : q^2 < 1) (hw : 0 < w) :
    (2*w*q/(1-q^2)) / (w*(1+q^2)/(1-q^2)+w) = q := by
  have hd : 0 < 1-q^2 := by linarith
  have hp : 0 < w*(1+q^2)/(1-q^2)+w := by positivity
  rw [div_eq_iff hp.ne']
  field_simp
  ring

theorem exb30_replica (x y u v : ℝ) :
    (x+y)*(u+v)+(x-y)*(u-v) = 2*(x*u+y*v) ∧
    (x+y)*(u+v)-(x-y)*(u-v) = 2*(x*v+y*u) := by constructor <;> ring

theorem exb31_first (a b : ℝ) :
    a^2+b^2-2*(a*b) = (a-b)^2 := by ring

theorem exb33_cayley (a b : ℝ) :
    (1+a)*(1-b)+(1-a)*(1+b) = 2*(1-a*b) := by ring

theorem exb33_monotone (t u : ℝ) (ht : 1 ≤ t) (h : t ≤ u) :
    4*u/(1+u)^2 ≤ 4*t/(1+t)^2 := by
  have ha : 0 < 1+t := by linarith
  have hb : 0 < 1+u := by linarith
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  nlinarith [mul_nonneg (sub_nonneg.mpr h) (show 0 ≤ t*u - 1 by nlinarith)]

theorem exb34_upper (q z : ℝ) :
    ((1+q^2)+z*(1-q^2)+2*q)*(1-q)*(1+z-q*(1-z)) =
    ((1+q^2)+z*(1-q^2)-2*q)*(1+q)*(1+z+q*(1-z)) := by ring

theorem exb34_factor (x y : ℝ) :
    4*(x+y)*(x-y) = (2*x)^2-4*y^2 := by ring

theorem exb35_residual (p m e : ℝ)
    (hp : p ≤ 0.1802) (hm : m ≤ 1/1500)
    (he : e^2 ≤ 0.0094*0.28) :
    m+2*p+e < 0.413 := by nlinarith

theorem exb35_odd (q z : ℝ) (hq : 0.82 ≤ q) (hz : 0 ≤ z) (hu : z ≤ 0.413) :
    0.34 < q*(1-z)/(1+z) := by
  rw [lt_div_iff₀ (by linarith : 0 < 1+z)]
  nlinarith

theorem exb36_short (x y : ℝ) (hy : 0.34 ≤ y)
    (h : x^2 ≤ 1-y^2) : x < 0.941 := by nlinarith

theorem exb36_long (x z : ℝ) (hx : 0 ≤ x) (hz : 23.1 ≤ z)
    (h : 1-1/(z-1) ≤ x^2) : 0.977 < x := by
  have ha : 1/(z-1) ≤ (10:ℝ)/221 := by
    rw [div_le_div_iff₀ (by linarith) (by norm_num)]
    linarith
  nlinarith

theorem exb36_growth (a b : ℝ) (ha : a < 0.941) (hb : 0.977 < b) :
    0.036 < b-a := by linarith

theorem exb38_pair (x y a b : ℝ) (h : x*y = 0) :
    (a*x+b)*(a*y+b) = a*b*(x+y)+b^2 := by
  calc
    _ = a^2*(x*y)+a*b*(x+y)+b^2 := by ring
    _ = _ := by rw [h]; ring

theorem exb39_gap (p x y : ℝ) (hp : 1/2 ≤ p) (hu : p ≤ 1)
    (hx : x ≤ 2/3) (hy : y ≤ 1) :
    p*x+(1-p)*y ≤ 5/6 := by nlinarith

theorem exb39_stable (x e : ℝ) (hx : x ≤ 5/6) (he : e ≤ 1/20) :
    x+e ≤ 9/10 := by linarith

theorem exb40_cost (n b x y : ℝ) (hn : 0 ≤ n) (hb : 0 ≤ b) (hy : 0 ≤ y)
    (hx : x ≤ 2*Real.sqrt n) (hu : y ≤ 2*Real.sqrt n) :
    x*y*b ≤ 4*n*b := by
  apply mul_le_mul_of_nonneg_right _ hb
  have h := mul_le_mul hx hu hy (by positivity)
  nlinarith [Real.sq_sqrt hn]

theorem exb41_transfer {ι : Type*} (s : Finset ι) (a b : ι → ℝ) (e : ℝ)
    (h : ∀ i, |a i-b i| ≤ e*b i) :
    |(∑ i ∈ s, a i)-(∑ i ∈ s, b i)| ≤ e*(∑ i ∈ s, b i) := by
  rw [← sum_sub_distrib, mul_sum]
  apply (abs_sum_le_sum_abs _ s).trans
  exact sum_le_sum (fun i _ => h i)

theorem exb42_mass {ι : Type*} (s : Finset ι) (a p : ι → ℝ)
    (h : ∑ i ∈ s, p i = 1) (g : ∑ i ∈ s, p i*a i = 1) :
    ∑ i ∈ s, p i*(a i-1)^2 = (∑ i ∈ s, p i*a i^2)-1 := by
  calc
    _ = (∑ i ∈ s, p i*a i^2)-2*(∑ i ∈ s,p i*a i)+∑ i ∈ s,p i := by
      rw [mul_sum, ← sum_sub_distrib, ← sum_add_distrib]
      exact sum_congr rfl (fun i _ => by ring)
    _ = _ := by rw [g, h]; ring

theorem exb43_change (p q : ℝ) (hq : 0 < q) :
    q*|p/q-1| = |p-q| := by
  rw [← abs_of_pos hq, ← abs_mul, abs_of_pos hq, mul_sub, mul_one,
      mul_div_cancel₀ _ hq.ne']

theorem exb46_lower (x y : ℝ) (hy : 0 ≤ y) (h : y ≤ x) :
    (x-y)^2 ≤ x^2-y^2 := by nlinarith

theorem exb48_mixed (a b x y : ℝ)
    (hx : 0 ≤ x) (hy : 0 ≤ y) (ha : x ≤ a) (hb : y ≤ b) :
    0 ≤ (a-x)*(b-y) ∧ (a-x)*(b-y) ≤ a*b-x*y := by
  refine ⟨mul_nonneg (sub_nonneg.mpr ha) (sub_nonneg.mpr hb), ?_⟩
  nlinarith [mul_nonneg hx (sub_nonneg.mpr hb), mul_nonneg hy (sub_nonneg.mpr ha)]

theorem exb49_diagonal (x y : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) :
    (x-y)^4 ≤ ((x-y)*(x+y))^2 := by
  nlinarith [mul_nonneg (mul_nonneg hx hy) (sq_nonneg (x-y))]

theorem exb50_normalize (a b x y d : ℝ) (hb : 0 < b) (h : b ≤ a)
    (hyd : 0 ≤ y) (hy : y ≤ b^2) (hd : a-b ≤ d)
    (hxy : |x-y| ≤ (a+b)*d) : |x/a-y/b| ≤ 3*d := by
  have ha : 0 < a := by linarith
  have hd0 : 0 ≤ d := by linarith
  have p : |(x-y)/a| ≤ 2*d := by
    rw [abs_div, abs_of_pos ha, div_le_iff₀ ha]
    nlinarith
  have q : |y*(a-b)/(a*b)| ≤ d := by
    rw [abs_of_nonneg (div_nonneg (mul_nonneg hyd (sub_nonneg.mpr h))
      (mul_nonneg ha.le hb.le)), div_le_iff₀ (by positivity)]
    exact mul_le_mul hy hd (sub_nonneg.mpr h) (by positivity) |>.trans
      (by nlinarith [mul_le_mul_of_nonneg_right h (mul_nonneg hb.le hd0)])
  rw [show x/a-y/b = (x-y)/a-y*(a-b)/(a*b) by field_simp; ring]
  linarith [abs_sub ((x-y)/a) (y*(a-b)/(a*b))]

theorem exb51_weighted_clip (p q a b c : ℝ) (hp : 0 < p) (hq : 0 < q)
    (hb : 0 ≤ b) (hc : 0 ≤ c) :
    p*|min 1 (c*a/p)-min 1 (c*b/q)| ≤ 2*|p-q|+c*|a-b| := by
  have h := exb25_density p q (c*a) (c*b) hp hq (mul_nonneg hc hb)
  rwa [← mul_sub, abs_mul, abs_of_nonneg hc] at h

theorem exb53_bridge (a b c d x y : ℝ) (hb : 0 ≤ b) (hc : 0 ≤ c)
    (ha : a ≤ c+x) (hd : b ≤ d+y) :
    a*b ≤ c*d+x*b+c*y := by
  nlinarith [mul_le_mul_of_nonneg_right ha hb, mul_le_mul_of_nonneg_left hd hc]

theorem exb54_return (u v : ℝ) :
    1+u*v+(u+v) = (1+u)*(1+v) ∧
    1+u*v-(u+v) = (1-u)*(1-v) := by constructor <;> ring

end Biaxis223

#print axioms Biaxis223.exb1_reset
#print axioms Biaxis223.exb2_center
#print axioms Biaxis223.exb4_seam
#print axioms Biaxis223.exb6_column
#print axioms Biaxis223.exb7_trace
#print axioms Biaxis223.exb8_ratio
#print axioms Biaxis223.exb10_axis
#print axioms Biaxis223.exb12_product
#print axioms Biaxis223.exb13_count
#print axioms Biaxis223.exb14_tails
#print axioms Biaxis223.exb15_overlap
#print axioms Biaxis223.exb16_loss
#print axioms Biaxis223.exb16_reverse
#print axioms Biaxis223.exb18_clip
#print axioms Biaxis223.exb19_switch
#print axioms Biaxis223.exb19_closed
#print axioms Biaxis223.exb20_floor
#print axioms Biaxis223.exb22_sup
#print axioms Biaxis223.exb24_jump
#print axioms Biaxis223.exb25_min
#print axioms Biaxis223.exb25_density
#print axioms Biaxis223.exb29_mode
#print axioms Biaxis223.exb30_replica
#print axioms Biaxis223.exb31_first
#print axioms Biaxis223.exb33_cayley
#print axioms Biaxis223.exb33_monotone
#print axioms Biaxis223.exb34_upper
#print axioms Biaxis223.exb34_factor
#print axioms Biaxis223.exb35_residual
#print axioms Biaxis223.exb35_odd
#print axioms Biaxis223.exb36_short
#print axioms Biaxis223.exb36_long
#print axioms Biaxis223.exb36_growth
#print axioms Biaxis223.exb38_pair
#print axioms Biaxis223.exb39_gap
#print axioms Biaxis223.exb39_stable
#print axioms Biaxis223.exb40_cost
#print axioms Biaxis223.exb41_transfer
#print axioms Biaxis223.exb42_mass
#print axioms Biaxis223.exb43_change
#print axioms Biaxis223.exb46_lower
#print axioms Biaxis223.exb48_mixed
#print axioms Biaxis223.exb49_diagonal
#print axioms Biaxis223.exb50_normalize
#print axioms Biaxis223.exb51_weighted_clip
#print axioms Biaxis223.exb53_bridge
#print axioms Biaxis223.exb54_return
