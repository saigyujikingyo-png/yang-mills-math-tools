import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- 第 224 轮 EXK。核对有限和、局部损失、卷积及两根重配所需的标量关系。 -/
noncomputable section

namespace Corners224
open Finset

theorem exk4_list {ι : Type*} (s : Finset ι) (p q r : ι → ℝ) (a : ℝ)
    (h : ∀ i ∈ s, p i ≤ a * q i + r i) :
    ∑ i ∈ s, p i ≤ a * (∑ i ∈ s, q i) + ∑ i ∈ s, r i := by
  rw [mul_sum, ← sum_add_distrib]
  exact sum_le_sum h

theorem exk5_ratio (p q r a b : ℝ) (ha : 0 ≤ a)
    (h : p ≤ a*q) (k : q ≤ b*r) : p ≤ a*b*r := by
  rw [mul_assoc]
  exact le_trans h (mul_le_mul_of_nonneg_left k ha)

theorem exk6_mid (x y m d : ℝ) (h : m - d ≤ x) (j : m - d ≤ y) :
    m - d ≤ (x+y)/2 := by linarith

theorem exk6_overlap (a t b : ℝ) (ht : 0 ≤ t) (hb : b ≤ 2)
    (h : a^2 ≤ t*b) : a^2/2 ≤ t := by nlinarith

theorem exk7_defect {ι : Type*} (s : Finset ι) (p x : ι → ℝ) (m : ℝ)
    (hp : ∑ i ∈ s, p i = 1) (hm : ∑ i ∈ s, p i * x i = m) :
    ∑ i ∈ s, p i * (x i - m)^2 = (∑ i ∈ s, p i * (x i)^2) - m^2 := by
  calc
    _ = (∑ i ∈ s, p i*(x i)^2) - 2*m*(∑ i ∈ s, p i*x i)
          + m^2 * (∑ i ∈ s, p i) := by
          rw [mul_sum, mul_sum, ← sum_sub_distrib, ← sum_add_distrib]
          exact sum_congr rfl (fun i _ => by ring)
    _ = _ := by rw [hp, hm]; ring

theorem exk8_pair (z x y : ℝ) (hz : 0 ≤ z) (h : z ≤ x+y) :
    z^2 ≤ 2*x^2+2*y^2 := by nlinarith [sq_nonneg (x-y)]

theorem exk8_min (a b x y : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    min a b * (x+y)^2 ≤ 2*(a*x^2+b*y^2) := by
  have hu := mul_le_mul_of_nonneg_right (min_le_left a b) (sq_nonneg x)
  have hv := mul_le_mul_of_nonneg_right (min_le_right a b) (sq_nonneg y)
  nlinarith [mul_nonneg (le_min ha hb) (sq_nonneg (x-y))]

theorem exk8_path {ι : Type*} (s : Finset ι) (x : ι → ℝ) (a : ℝ)
    (h : ∀ i ∈ s, x i ≤ a) : ∑ i ∈ s, x i ≤ s.card * a := by
  simpa using sum_le_sum h

theorem exk9_twist (a b u : ℝ) :
    (2*a+u+ (2*b+u))^2 ≤ 12*(a^2+b^2+u^2) := by
  nlinarith [sq_nonneg (a-b), sq_nonneg (a-u), sq_nonneg (b-u)]

theorem exk9_project (a b d e : ℝ) :
    a^2+b^2+d^2+e^2 - a^2 ≤ (b^2+e^2)+(d^2+e^2) := by
  nlinarith [sq_nonneg e]

theorem exk7_contract (x c : ℝ) (hc : 0 ≤ c) (h : x^2 ≤ c*(1-x^2)) :
    x ≤ 1-1/(2*(1+c)) := by
  have hx : x^2*(1+c) ≤ c := by nlinarith
  have hd : 0 < 2*(1+c) := by linarith
  rw [le_sub_comm, div_le_iff₀ hd]
  nlinarith [mul_nonneg (sq_nonneg (1-x)) (by linarith : 0 ≤ 1+c)]

theorem exk10_one {ι : Type*} (s : Finset ι) (p : ι → ℝ)
    (h : ∀ i ∈ s, 0 ≤ p i ∧ p i ≤ 1) (hu : ∑ i ∈ s, p i = 1) :
    ∑ i ∈ s, (p i)^2 ≤ 1 := by
  rw [← hu]
  exact sum_le_sum (fun i hi => by nlinarith [(h i hi).1, (h i hi).2])

theorem exk10_end (a b t m : ℝ) (ha : a^2 ≤ t) (hb : b^2 ≤ t)
    (hm : 0 ≤ m) : a*m*b ≤ t*m := by
  have hi : a*b ≤ t := by nlinarith [sq_nonneg (a-b)]
  nlinarith [mul_le_mul_of_nonneg_right hi hm]

theorem exk11_l1 (g a : ℝ) (h : a ≤ (1-g)/2) : 2*a ≤ 1-g := by linarith

theorem exk12_bad (d a m c : ℝ) (h : a/2 ≤ m) (hd : 0 ≤ d) (hc : 0 ≤ c) :
    c*d*a/2 ≤ m*(c*d) := by nlinarith [mul_le_mul_of_nonneg_left h (mul_nonneg hc hd)]

theorem exk13_tree (x y z : ℝ) : (x+y+z)^2 ≤ 3*(x^2+y^2+z^2) := by
  nlinarith [sq_nonneg (x-y), sq_nonneg (y-z), sq_nonneg (z-x)]

theorem exk13_norm (r a b s : ℝ) (hr : 0 ≤ r) (hs : 0 ≤ s)
    (ha : a ≤ b) : r*a*s ≤ r*b*s := by
  exact mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left ha hr) hs

theorem exk14_deficit (l g t u : ℝ) (hl : 0 ≤ l)
    (ht : 1-g/4 ≤ t) (hu : u ≤ 1-g+g/4) :
    l*u + (1-l*t) ≤ 1-l*g/2 := by
  nlinarith [mul_le_mul_of_nonneg_left ht hl, mul_le_mul_of_nonneg_left hu hl]

theorem exk14_density (p q a b : ℝ) (hp : |p-q| ≤ a) (hq : |q-1| ≤ b) :
    |p-1| ≤ a+b := by
  rw [abs_le] at hp hq ⊢
  constructor <;> linarith

theorem exk16_tv (a b c d : ℝ) (ha : 0 ≤ a) (hd : 0 ≤ d) :
    |a*b-c*d| ≤ a*|b-d|+|a-c| * d := by
  calc
    _ = |a*(b-d)+(a-c)*d| := by ring_nf
    _ ≤ _ := by simpa [abs_mul, abs_of_nonneg ha, abs_of_nonneg hd]
                        using abs_add_le (a*(b-d)) ((a-c)*d)

theorem exk17_alarm (p q r t e u : ℝ) (hp : 1/2 - 2*t ≤ p)
    (hq : q ≤ u*e) (hr : p ≤ q+r) : 1/2 - 2*t - u*e ≤ r := by linarith

theorem exk20_restrict (p q z a : ℝ) (hz : 0 ≤ z)
    (hp : p ≤ q) (ha : z*q ≤ a) : z*p ≤ a := by
  exact le_trans (mul_le_mul_of_nonneg_left hp hz) ha

theorem exk21_mass {ι : Type*} (s : Finset ι) (p q : ι → ℝ)
    (h : ∑ i ∈ s, p i = ∑ i ∈ s, q i) :
    ∑ i ∈ s, max (p i - q i) 0 = ∑ i ∈ s, max (q i - p i) 0 := by
  refine sub_eq_zero.mp ?_
  rw [← sum_sub_distrib]
  calc
    _ = ∑ i ∈ s, (p i-q i) := by
      refine sum_congr rfl ?_
      intro i _
      rcases le_total (p i) (q i) with hp | hp
      · rw [max_eq_right (by linarith : p i - q i ≤ 0),
            max_eq_left (by linarith : 0 ≤ q i - p i)]
        ring
      · rw [max_eq_right (by linarith : q i - p i ≤ 0),
            max_eq_left (by linarith : 0 ≤ p i - q i)]
        ring
    _ = 0 := by rw [sum_sub_distrib, h]; ring

theorem exk21_direct (t z : ℝ) (h : 1+z ≤ t) :
    z*t ≤ (1+z)*(t-1) := by nlinarith

theorem exk22_trim (p q t : ℝ) (ht : 0 ≤ t) (h : (p-q)^2 ≤ t^2) : p-t ≤ q := by
  nlinarith

theorem exk23_bridge (x y b c t p q : ℝ) (hb : 0 < b) (hc : 0 < c)
    (hp : t*p ≤ x) (hq : t*q ≤ y)
    (hx : 0 ≤ x) (hy : 0 ≤ t*q) : t^2*(p*q/(b*c)) ≤ x*y/(b*c) := by
  rw [← mul_div_assoc, div_le_div_iff_of_pos_right (by positivity : 0 < b*c)]
  have hh := mul_le_mul hp hq hy hx
  nlinarith

theorem exk23_ratio (p q a b t z : ℝ) (hp : 0 ≤ p) (hq : 0 < q)
    (hb : 0 < b) (ht : 0 < t) (hz : 0 < z)
    (h : t^2*p ≤ a) (i : b ≤ z^2*q) :
    (t/z)^2 * (p/q) ≤ a/b := by
  rw [div_pow, div_mul_div_comm, div_le_div_iff₀ (by positivity) hb]
  exact le_trans (mul_le_mul_of_nonneg_left i (by positivity : 0 ≤ t^2*p))
    (mul_le_mul_of_nonneg_right h (by positivity : 0 ≤ z^2*q))

theorem exk24_prod {ι : Type*} (s : Finset ι) (x : ι → ℝ)
    (h : ∀ i ∈ s, 0 ≤ x i ∧ x i ≤ 1) (i : ι) (hi : i ∈ s) :
    ∏ j ∈ s, x j ≤ x i := by
  classical
  rw [← mul_prod_erase s x hi]
  have hle : ∏ j ∈ s.erase i, x j ≤ 1 :=
    prod_le_one (fun j hj => (h j (mem_of_mem_erase hj)).1)
      (fun j hj => (h j (mem_of_mem_erase hj)).2)
  nlinarith [mul_le_mul_of_nonneg_left hle (h i hi).1]

theorem exk25_partner (u p a : ℝ) (ha : 0 < a)
    (h : a^2*u^2 ≤ u*p+a^2*u^2/2) (hu : 0 < u) :
    u ≤ 2*p/a^2 := by
  rw [le_div_iff₀ (by positivity : 0 < a^2)]
  apply le_of_mul_le_mul_left _ hu
  nlinarith

theorem exk26_score (x y u : ℝ) (hu : 1 ≤ u) (h : y ≤ u*x) :
    min 1 y ≤ u * min 1 x := by
  rcases le_total 1 x with hx | hx
  · rw [min_eq_left hx, mul_one]
    exact le_trans (min_le_left _ _) hu
  · rw [min_eq_right hx]
    exact le_trans (min_le_right _ _) h

theorem exk26_fee (a t u : ℝ) (ha : 0 < a)
    (h : a^4/8 ≤ u*t) : 1 ≤ 8*u*t/a^4 := by
  rw [le_div_iff₀ (by positivity : 0 < a^4)]
  nlinarith


theorem exk29_large (x f : ℝ) (hf : f ≤ 1/2)
    (h : x^2 ≤ x + f*x^2) : x ≤ 2 := by
  nlinarith [mul_le_mul_of_nonneg_right hf (sq_nonneg x)]

theorem exk29_center {ι : Type*} (s : Finset ι) (x : ι → ℝ) (u : ℝ) :
    ∑ i ∈ s, (x i-u)^2 =
        (∑ i ∈ s, (x i)^2) - 2*u*(∑ i ∈ s, x i) + s.card*u^2 := by
  calc
    _ = ∑ i ∈ s, ((x i)^2-2*u*x i+u^2) :=
          sum_congr rfl (fun i _ => by ring)
    _ = _ := by rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, sum_const, nsmul_eq_mul]

theorem exk29_rows (x y t : ℝ)
    (h : |x| ≤ t) (i : |y| ≤ t) : |x-y| ≤ 2*t := by
  rw [abs_le] at h i ⊢
  constructor <;> linarith

theorem exk30_mass (p a b c : ℝ) (hp : 0 < p)
    (ha : 0 ≤ a) (hb : b ≤ c) (h : a ≤ c) (h1 : 0 ≤ b) :
    2 + 2*(p-1)*(a*b)/p ≤ 2+2*c^2 := by
  have hx : a*b ≤ c^2 := by nlinarith [mul_le_mul h hb h1 (le_trans ha h)]
  rw [add_le_add_iff_left, div_le_iff₀ hp]
  nlinarith [mul_le_mul_of_nonneg_left hx hp.le, mul_nonneg ha h1]

theorem exk31_submass (x y a : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (h : x ≤ a^2) (i : y ≤ a^2) : x*y ≤ a^2*min x y := by
  rcases le_total x y with hl | hl
  · rw [min_eq_left hl, mul_comm x]
    exact mul_le_mul_of_nonneg_right i hx
  · rw [min_eq_right hl]
    exact mul_le_mul_of_nonneg_right h hy

theorem exk31_fourth (x y z : ℝ) (h : x^2 ≤ y) (i : y^2 ≤ z) :
    x^4 ≤ z := by
  nlinarith [mul_self_le_mul_self (sq_nonneg x) h]

theorem exk32_pivot {ι : Type*} (s : Finset ι) (p q m : ι → ℝ) (c : ℝ)
    (h : ∀ i ∈ s, p i ≤ c*q i)
    (hm : ∀ i ∈ s, 0 ≤ m i) (hn : ∑ i ∈ s, q i*m i = 1) :
    ∑ i ∈ s, p i*m i ≤ c := by
  calc
    _ ≤ ∑ i ∈ s, c*q i*m i :=
        sum_le_sum (fun i hi => mul_le_mul_of_nonneg_right (h i hi) (hm i hi))
    _ = c*(∑ i ∈ s, q i*m i) := by
      rw [mul_sum]
      exact sum_congr rfl (fun i _ => by ring)
    _ = c := by rw [hn, mul_one]

theorem exk33_logs (x y z t : ℝ) :
    |x + y - z - t| ≤ |x| + |y| + |z| + |t| := by
  have h := abs_add_le x y
  have k := abs_sub (x+y) z
  exact le_trans (abs_sub (x+y-z) t) (by linarith)

end Corners224

#print axioms Corners224.exk4_list
#print axioms Corners224.exk5_ratio
#print axioms Corners224.exk6_mid
#print axioms Corners224.exk6_overlap
#print axioms Corners224.exk7_defect
#print axioms Corners224.exk8_pair
#print axioms Corners224.exk8_min
#print axioms Corners224.exk8_path
#print axioms Corners224.exk9_twist
#print axioms Corners224.exk9_project
#print axioms Corners224.exk7_contract
#print axioms Corners224.exk10_one
#print axioms Corners224.exk10_end
#print axioms Corners224.exk11_l1
#print axioms Corners224.exk12_bad
#print axioms Corners224.exk13_tree
#print axioms Corners224.exk13_norm
#print axioms Corners224.exk14_deficit
#print axioms Corners224.exk14_density
#print axioms Corners224.exk16_tv
#print axioms Corners224.exk17_alarm
#print axioms Corners224.exk20_restrict
#print axioms Corners224.exk21_mass
#print axioms Corners224.exk21_direct
#print axioms Corners224.exk22_trim
#print axioms Corners224.exk23_bridge
#print axioms Corners224.exk23_ratio
#print axioms Corners224.exk24_prod
#print axioms Corners224.exk25_partner
#print axioms Corners224.exk26_score
#print axioms Corners224.exk26_fee
#print axioms Corners224.exk29_large
#print axioms Corners224.exk29_center
#print axioms Corners224.exk29_rows
#print axioms Corners224.exk30_mass
#print axioms Corners224.exk31_submass
#print axioms Corners224.exk31_fourth
#print axioms Corners224.exk32_pivot
#print axioms Corners224.exk33_logs
