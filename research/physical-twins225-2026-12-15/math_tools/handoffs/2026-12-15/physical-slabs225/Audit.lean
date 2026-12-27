import Mathlib.Analysis.MeanInequalities
import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Scalar checks only. No probability spaces or lattice limits are formalized here. -/
noncomputable section
namespace Slabs225
open Finset

/- ELS1–9 -/
theorem slope (a e : ℝ) (ha : 0 < a) (he : 0 < e)
    (h : 3 * (1 + e) * a < 1 / 2) :
    a < 1 / 6 ∧ (3 + 4*e)*a < 3 / 2 := by
  constructor <;> nlinarith [mul_pos ha he]

theorem beyond : (1:ℝ)/8 < 3/20 ∧ 3*(1+1/20)*(3/20:ℝ)<1/2 := by
  constructor <;> norm_num

theorem weight_tail (p d v : ℝ) (h : 1 ≤ d) (hp : p ≤ d * v) (hv : 0 ≤ v) :
    p + v ≤ 2 * d * v := by nlinarith

theorem chord_bound (s : ℝ) :
    (1+s)^2 ≤ 2+2*s^2 := by nlinarith [sq_nonneg (s-1)]

theorem coexact_split (v b f err : ℝ) (h : v = b+f+err) :
    v - b = f+err := by linarith

theorem kernel_row {ι : Type*} (t : Finset ι) (a b : ι → ℝ) :
    (∑ i ∈ t, a i * b i)^2 ≤ (∑ i ∈ t, (a i)^2) * (∑ i ∈ t, (b i)^2) :=
  sum_mul_sq_le_sq_mul_sq t a b

theorem stein_smooth (z r s : ℝ) (hr : 0 ≤ r) (hs : 0 < s)
    (hz : s^2 = z^2 + r^2) : |z| ≤ r + z*(z/s) := by
  have hab : |z| ≤ s := by nlinarith [sq_abs z]
  have hre : r ≤ s := by nlinarith [sq_nonneg z]
  apply (mul_le_mul_iff_left₀ hs).mp
  field_simp
  nlinarith [mul_le_mul_of_nonneg_right hab hs.le, mul_le_mul_of_nonneg_left hre hr]

theorem stein_budget (x y R a : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (hr : 0 < R) (ha : a*R^3 ≤ 1) (hxy : 0 < x+y/R) :
    (x^2+a*R*y^2)/(x+y/R) ≤ x+y/R := by
  apply (div_le_iff₀ hxy).mpr
  field_simp
  nlinarith [mul_le_mul_of_nonneg_right ha (sq_nonneg y), mul_nonneg (mul_nonneg hx hy) hr.le]

theorem stein_linear_budget (a R : ℝ) (hr : 0 < R) (ha : a*R^3 ≤ 1) :
    a*R^2 ≤ 1/R := by
  apply (le_div_iff₀ hr).mpr
  nlinarith

/- ELS10–17 -/
theorem scalar_commutator (u b : ℝ) : u * b - b * u = 0 := by ring

theorem ad_trace (x y z a b c : ℝ) :
    x*(b*z-c*y) + y*(c*x-a*z) + z*(a*y-b*x) = 0 := by ring

theorem ad_perturb (x y z a b c u v w l : ℝ) :
    x*(b*(l*z+w)-c*(l*y+v)) + y*(c*(l*x+u)-a*(l*z+w)) +
    z*(a*(l*y+v)-b*(l*x+u)) =
    x*(b*w-c*v)+y*(c*u-a*w)+z*(a*v-b*u) := by ring

theorem cutoff_exact (k χ l d : ℝ) (h : d = k * χ - l) :
    k - d = (1-χ) * k + l := by linarith

theorem gauge_projection (A dθ v w : ℝ) (h : A=dθ+v+w) :
    A-dθ=v+w := by linarith

theorem coherent_split (a A F f : ℝ) :
    a*F = (a-A)*F + A*(F-f) + A*f := by ring

theorem error_product (a b c d : ℝ) :
    a*b-c*d=(a-c)*b+c*(b-d) := by ring

theorem multiplicative_remainder (a R : ℝ)
    (h : 0 ≤ a*R^3) (hu : a*R^3 ≤ 1) : a^2 * R^6 ≤ a*R^3 := by
  nlinarith [mul_le_mul_of_nonneg_left hu h]

theorem rough_product (R h : ℝ) (hr : 0 < R) (hh : 0 ≤ h) (hu : h ≤ R) :
    R*h*(h+h^2/R) ≤ 2*R^3 := by
  have hh2 : h^2 ≤ R^2 := by nlinarith
  have h1 : R*h^2 ≤ R^3 := by nlinarith [mul_le_mul_of_nonneg_left hh2 hr.le]
  have h2 : h^3 ≤ R^3 := by
    nlinarith [mul_le_mul_of_nonneg_left hu (sq_nonneg h)]
  rw [show R*h*(h+h^2/R) = R*h^2 + h^3 by field_simp]
  linarith

theorem inverse_power (R : ℝ) (h : 0 < R) : R * (1/R) = 1 := by field_simp

theorem carry_sign (a b q : ℝ) : q*(a-b) = -(q*(b-a)) := by ring

theorem oriented_path (a b c d : ℝ) :
    (b-a)+(c-b)+(d-c)=d-a := by ring

/- ELS18–23 -/
theorem stein_interp (x y t a b : ℝ) (ht : t ≠ 0) (ha : a ≠ 0)
    (hx : x = t*b) (hy : y = a*b) :
    x/(2*t)-y/(2*a)=0 := by rw [hx,hy]; field_simp; ring

theorem wick_single (v c u : ℝ) :
    (v*u + 2*c^2) - v*u = 2*c^2 := by ring

theorem wick_three (c : ℝ) : 3*(2*c^2)=6*c^2 := by ring

theorem wick_fourth (x y : ℝ) :
    60*(x^4+y^4)+24*x^2*y^2 ≤ 15*(2*(x^2+y^2))^2 := by
  nlinarith [sq_nonneg (x*y)]

theorem wick_induct (m a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) (hm : m ≤ 15*a^2) :
    m+6*a*b+15*b^2 ≤ 15*(a+b)^2 := by nlinarith

theorem wick_positive (x c : ℝ) (hc : 0 ≤ c) (hx : c ≤ x) :
    6*c^2 ≤ 6*x^2 := by nlinarith

theorem clipped_tail (x L : ℝ) (hl : 0 < L) (hx : L ≤ |x|) : x^2 ≤ x^4/L^2 := by
  apply (le_div_iff₀ (sq_pos_of_pos hl)).mpr
  have hs : L^2 ≤ x^2 := by nlinarith [sq_abs x]
  nlinarith [mul_le_mul_of_nonneg_left hs (sq_nonneg x)]

theorem replica_cov (a b u v m n : ℝ) :
    a+b-u*n-v*m = (a-u*m)+(b-v*n)+(u-v)*(m-n) := by ring

theorem replica_same (a u m : ℝ) :
    a+a-u*m-u*m=2*(a-u*m) := by ring

theorem threshold_error (a b c d e : ℝ) (hc : |c| ≤ 2) (hb : |b| ≤ 2)
    (h1 : |a-c| ≤ 2*e) (h2 : |b-d| ≤ 2*e) : |a*b-c*d| ≤ 8*e := by
  rw [error_product a b c d]
  apply le_trans (abs_add_le _ _)
  rw [abs_mul,abs_mul]
  have he : 0 ≤ 2*e := (abs_nonneg _).trans h1
  nlinarith [mul_le_mul h1 hb (abs_nonneg _) he, mul_le_mul hc h2 (abs_nonneg _) (by norm_num)]

/- ELS24–26 -/
theorem unordered_flip (a b c d : ℝ) :
    (a-b)*(c-d)+(b-a)*(c-d)=0 := by ring

theorem contaminated (s t c m r : ℝ) (h : 0 < m)
    (hc : 32*r < 2*c) (he : s+t ≤ 32*r*m) : s ≤ c*m ∨ t ≤ c*m := by
  by_cases hs : s ≤ c*m
  · exact Or.inl hs
  · right
    linarith [mul_lt_mul_of_pos_right hc h]

theorem crossing (s w q e x y : ℝ) (h : w*q ≤ s) (he : e ≤ w*q/16)
    (ha : s ≤ 4*e+x+y) : 3*s/8 ≤ x ∨ 3*s/8 ≤ y := by
  by_cases hx : 3*s/8 ≤ x
  · exact Or.inl hx
  · right
    linarith

theorem menu_cost (s a C L : ℝ) (hs : 0 ≤ s) (hl : 0 ≤ L) (hc : 2*a+1 ≤ C) :
    s*2*a*L-s*C*L ≤ -s*L := by
  nlinarith [mul_le_mul_of_nonneg_right hc (mul_nonneg hs hl)]

theorem density (k h R L : ℝ) (hh : 0 < h) (hr : 0 < R) (hl : 0 < L) :
    k/h*((k/R)^2/((R/h)^2*L))*L=k^3*h/R^4 := by field_simp

theorem many_times (h : ℝ) (hh : 0 < h) : h * h / h^2 = 1 := by field_simp

theorem mass_exponent (h R : ℝ) (hh : 0 < h) (hr : 0 < R) :
    h / (h*R)^4 = 1/(h^3*R^4) := by field_simp

/- ELS27–30 -/
theorem affinity_split (a b p : ℝ) (ha : a^2 ≤ p) (hb : b^2 ≤ p) :
    (a+b)^2 ≤ 4*p := by nlinarith [sq_nonneg (a-b)]

theorem fourth_row {ι : Type*} (t : Finset ι) (u v : ι → ℝ) :
    (∑ i ∈ t, u i*v i)^2 = ∑ i ∈ t, ∑ j ∈ t, u i*v i * (u j*v j) := by
  rw [pow_two, sum_mul]
  exact sum_congr rfl fun _ _ => mul_sum _ _ _

theorem fourth_trace_entry (a b c d : ℝ) :
    (a*b)*(c*d)=(a*c)*(b*d) := by ring

theorem weighted_bound {ι : Type*} (t : Finset ι) (u v : ι → ℝ) (M : ℝ)
    (h : ∑ i ∈ t, (u i)^2 = 1) (hb : (∑ i ∈ t, (v i)^2) ≤ M) :
    (∑ i ∈ t, u i * v i)^2 ≤ M := by
  have he := sum_mul_sq_le_sq_mul_sq t u v
  rw [h,one_mul] at he
  exact he.trans hb

theorem rank_factor (x y m : ℝ) (hx : x^2 ≤ m) (hy : y^2 ≤ m) :
    (x*y)^2 ≤ m^2 := by
  rw [mul_pow, pow_two m]
  exact mul_le_mul hx hy (sq_nonneg _) ((sq_nonneg x).trans hx)

theorem info_small (p r s t : ℝ) (hp : 0 ≤ p) (h : p ≤ t*(r*s)) :
    p^2 ≤ t*(p*(r*s)) := by nlinarith [mul_le_mul_of_nonneg_left h hp]

theorem ratio_affinity (p q : ℝ) (hp : p ≠ 0) : p^2*(q/p)=p*q := by field_simp

theorem min_sq (p q : ℝ) (hp : 0 ≤ p) (hq : 0 ≤ q) :
    (min p q)^2 ≤ p*q := by
  rcases le_total p q with h|h
  · rw [min_eq_left h]
    nlinarith
  · rw [min_eq_right h]
    nlinarith

#print axioms slope
#print axioms beyond
#print axioms weight_tail
#print axioms chord_bound
#print axioms coexact_split
#print axioms kernel_row
#print axioms stein_smooth
#print axioms stein_budget
#print axioms stein_linear_budget
#print axioms scalar_commutator
#print axioms ad_trace
#print axioms ad_perturb
#print axioms cutoff_exact
#print axioms gauge_projection
#print axioms coherent_split
#print axioms error_product
#print axioms multiplicative_remainder
#print axioms rough_product
#print axioms inverse_power
#print axioms carry_sign
#print axioms oriented_path
#print axioms stein_interp
#print axioms wick_single
#print axioms wick_three
#print axioms wick_fourth
#print axioms wick_induct
#print axioms wick_positive
#print axioms clipped_tail
#print axioms replica_cov
#print axioms replica_same
#print axioms threshold_error
#print axioms unordered_flip
#print axioms contaminated
#print axioms crossing
#print axioms menu_cost
#print axioms density
#print axioms many_times
#print axioms mass_exponent
#print axioms affinity_split
#print axioms fourth_row
#print axioms fourth_trace_entry
#print axioms weighted_bound
#print axioms rank_factor
#print axioms info_small
#print axioms ratio_affinity
#print axioms min_sq

end Slabs225
