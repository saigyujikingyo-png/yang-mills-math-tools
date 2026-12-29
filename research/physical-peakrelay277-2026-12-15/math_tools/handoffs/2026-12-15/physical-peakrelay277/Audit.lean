import Mathlib.Analysis.SpecialFunctions.ExpDeriv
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

noncomputable section
namespace Peakrelay277

open Finset

variable {ι : Type*} {x y z r s t a b d e p q w u v h c L X T F R : ℝ}

theorem third_centered (s : Finset ι) (y : ι → ℝ)
    (h1 : ∑ i ∈ s, y i = X) (h2 : ∑ i ∈ s, (y i)^2 = X) :
    ∑ i ∈ s, y i * (y i - 1)^2 = ∑ i ∈ s, (y i)^3 - X := by
  calc
    _ = ∑ i ∈ s, ((y i)^3 - 2 * (y i)^2 + y i) := by
      apply sum_congr rfl
      intros
      ring
    _ = _ := by rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, h1, h2]; ring

theorem rank_cost (s : Finset ι) (a : ι → ℝ) (d : ℝ)
    (h : ∀ i ∈ s, d ≤ a i) (h' : ∑ i ∈ s, a i ≤ X) :
    (s.card : ℝ) * d ≤ X := by
  simpa using (sum_le_sum h).trans h'

theorem peak_head (hx : 1 ≤ x)
    (h : 1 ≤ T * (x - 1)) :
    1 ≤ T^2 * (x * (x - 1)^2) := by
  have h2 := mul_self_le_mul_self (by norm_num : (0 : ℝ) ≤ 1) h
  nlinarith [mul_nonneg (sub_nonneg.mpr hx) (sq_nonneg (T * (x - 1)))]

theorem frob_split (hs : x = p + 2 * y + z) : 2*y = x-p-z := by linarith

theorem discard_cost (hd : 0 ≤ d)
    (hu : |u| ≤ d) (h : 1 ≤ T*d) : |u| ≤ T*d^2 := by
  nlinarith [mul_le_mul_of_nonneg_right h hd]

theorem signed_merge (A s u v q : ℝ)
    (hs : s = A + u - v - q) : s + v + q = A + u := by linarith

theorem asymmetric_merge (ha : a ≤ d^2) (hb : |b| ≤ d^2)
    (he : e = a + u - v - w - b) : e ≤ u - v - w + 2*d^2 := by
  linarith [(abs_le.mp hb).1]

theorem sum_power_le (s : Finset ι) (p : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hw : ∀ i ∈ s, p i ≤ w) :
    ∑ i ∈ s, (p i)^2 ≤ w * ∑ i ∈ s, p i := by
  rw [mul_sum]
  apply sum_le_sum
  intro i hi
  rw [sq]
  exact mul_le_mul_of_nonneg_right (hw i hi) (hp i hi)

theorem rank_remainder (h : x^2 ≤ 1 + d^2 - z)
    (hh : 1 ≤ x^2 + y) :
    z ≤ d^2 + y := by linarith

theorem leading_linear (hr : 1/2 ≤ r) (ha : 0 ≤ a) :
    a + v ≤ 2*r*a + v := by nlinarith

theorem variance_cost (hs : x = R - p) (hp : X - d ≤ p)
    (hr : R ≤ (X + d + X + e)/2) :
    x ≤ (3*d+e)/2 := by linarith

theorem trace_cross (a b : ℝ) : 2*a*b ≤ a^2 + b^2 := by nlinarith [sq_nonneg (a-b)]

theorem translate_bound (hk : x ≤ y) (hg : y ≤ 1) :
    (1-y)^2 ≤ (1-x)^2 := by nlinarith

theorem leak  :
    (x+d)^2 ≤ 2 * (x^2+d^2) := by
  nlinarith [sq_nonneg (x-d)]

theorem low_overlap (h1 : 0 ≤ x) (h2 : 0 ≤ y) :
    |x - y| ≤ |x + y| := by
  rw [abs_of_nonneg (add_nonneg h1 h2)]
  exact abs_le.mpr ⟨by linarith, by linarith⟩

theorem combine_drift (h1 : |x-y| ≤ a) (h2 : |y-z| ≤ b) :
    |x-z| ≤ a + b := by
  rw [abs_le] at *
  constructor <;> linarith

theorem double_count (s : Finset ι) (f g : ι → ℝ)
    (hf : ∀ i ∈ s, 0 ≤ f i) (hg : ∀ i ∈ s, g i ≤ T)
    (he : ∑ i ∈ s, f i ≤ R) (ht : 0 ≤ T) :
    ∑ i ∈ s, g i * f i ≤ T*R := by
  apply le_trans _ (mul_le_mul_of_nonneg_left he ht)
  rw [mul_sum]
  exact sum_le_sum fun i hi => mul_le_mul_of_nonneg_right (hg i hi) (hf i hi)

theorem dilute_weight 
    (h : x ≤ y) (h1 : y ≤ p + T * r * c) (h2 : p ≤ a) :
    x - a ≤ T * r * c := by linarith

theorem transfer_pos 
    (ha : 0 ≤ a) (hb : 0 ≤ b) :
    (a*p + b*q)^2 ≤ (a+b)*(a*p^2+b*q^2) := by
  nlinarith [mul_nonneg (mul_nonneg ha hb) (sq_nonneg (p-q))]

theorem product_error (h : 0 ≤ y) :
    (x+y)^2 - x^2 ≤ 2 * |x| * y + y^2 := by
  nlinarith [mul_le_mul_of_nonneg_right (le_abs_self x) h]

theorem trace_subtract (h : |u - v| ≤ d) (h' : |x - y| ≤ e)
    (hq : x = v) (hb : p = u - y + b) : p ≤ b+d+e := by
  linarith [(abs_le.mp h).2, (abs_le.mp h').2]

theorem conditional_square (hp : 0 < p)
    (he : e = q / p) : p * e = q := by
  rw [he, mul_div_cancel₀ _ hp.ne']

theorem miss_mass (E : ℝ) (hf : F = x + y) (he : E = p + y)
    (h : x ≤ p + d) : F ≤ E + d := by linarith


theorem separated_pair (hn : 1 ≤ h)
    (ht : t ≥ r+5*h) (hx : t - x < h) (hc : c < h + 1) :
    x - 2*c + 1 > r := by linarith

theorem ordered_pair_mass (hh : 0 ≤ h) (ht : h ≤ t)
    (ha : t * h ≤ a) : h^2 ≤ a := by nlinarith

theorem disjoint_code (h1 : 1 - h ≤ x) (h2 : y < r + 5*h)
    (he : e ≤ y + (1-x)) : e < r+6*h := by linarith

theorem code_decode (hk : r + 6*h ≤ t)
    (he : x ≥ t-h) (hy : y < r + 5*h) :
    y < x := by linarith

theorem two_contaminated (he : u < d/2) (he' : v < d/2) : u+v<d := by linarith

theorem markov_cell (hL : 0 < L) (h : p/L^2 ≤ c/L^2) : p ≤ c := by
  exact (div_le_div_iff_of_pos_right (by positivity : 0 < L^2)).mp h

theorem oriented_pair_bound (hR : 0 ≤ r) (h : 0 ≤ w) :
    (1-2*r)*w ≤ w := by nlinarith

theorem cauchy_count (hd : 0 < d) (hp : 0 ≤ p) (h : d^2 ≤ p*(d+w))
    (hw : w ≤ d^2) : d/(1+d) ≤ p := by
  rw [div_le_iff₀ (by linarith : 0 < 1+d)]
  apply le_of_mul_le_mul_left _ hd
  nlinarith [mul_le_mul_of_nonneg_left hw hp]

theorem rank_one_reset (h k : ℝ) : 1 + (h + k + h*k) = (1+h)*(1+k) := by ring

theorem heat_sum (N h q : ℝ) : (N-1)*q + (q+h) = N*q+h := by ring

theorem uniform_rank :
    (L + x)^2 - L*(L+2*x+x^2) = -(L-1)*x^2 := by ring

theorem event_error
    (hv : v = u + s) :
    min u s ≤ v/2 := by
  rcases le_total u s with h | h
  · exact le_trans (min_le_left _ _) (by linarith)
  · exact le_trans (min_le_right _ _) (by linarith)

theorem joint_reset (h : 0 ≤ p) (hq : p ≤ 1) (r : ℝ) :
    p*(1-p)*r^2 ≥ 0 := mul_nonneg (mul_nonneg h (sub_nonneg.mpr hq)) (sq_nonneg _)

theorem collision_exact (p q r : ℝ) :
    (p+q)*(p+r)-p^2=p*(q+r)+q*r := by ring

theorem two_direction (u v a b : ℝ) (h : u + v ≤ a) (h' : b ≤ u - v) :
    v ≤ (a-b)/2 := by linarith

theorem loss_subtract (a b h w : ℝ) (hb : b ≥ a-h) (hw : w ≥ 0) :
    a-b ≤ h+w := by linarith

theorem long_arc_exp (h : s*t = L) :
    Real.exp (s*(t-x)) = Real.exp L / Real.exp (s*x) := by
  rw [mul_sub, h, Real.exp_sub]

#print axioms third_centered
#print axioms rank_cost
#print axioms peak_head
#print axioms frob_split
#print axioms discard_cost
#print axioms signed_merge
#print axioms asymmetric_merge
#print axioms sum_power_le
#print axioms rank_remainder
#print axioms leading_linear
#print axioms variance_cost
#print axioms trace_cross
#print axioms translate_bound
#print axioms leak
#print axioms low_overlap
#print axioms combine_drift
#print axioms double_count
#print axioms dilute_weight
#print axioms transfer_pos
#print axioms product_error
#print axioms trace_subtract
#print axioms conditional_square
#print axioms miss_mass
#print axioms separated_pair
#print axioms ordered_pair_mass
#print axioms disjoint_code
#print axioms code_decode
#print axioms two_contaminated
#print axioms markov_cell
#print axioms oriented_pair_bound
#print axioms cauchy_count
#print axioms rank_one_reset
#print axioms heat_sum
#print axioms uniform_rank
#print axioms event_error
#print axioms joint_reset
#print axioms collision_exact
#print axioms two_direction
#print axioms loss_subtract
#print axioms long_arc_exp

end Peakrelay277
