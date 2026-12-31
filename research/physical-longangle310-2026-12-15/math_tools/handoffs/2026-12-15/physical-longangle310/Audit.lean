import Mathlib.Order.Interval.Finset.Nat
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
namespace Longangle310
open Real

theorem push_first (t v : ℝ) : t * (1 + v) - t * v = t := by ring

theorem push_second (t v : ℝ) : -t * v - t * (1 + v) = -t * (1 + 2*v) := by ring

theorem seam_length (t q v c : ℝ) :
    c * q * t - q * (-c * t * (1 + 2*v)) = 2*c*(q*t)*(1+v) := by ring

theorem seam_ratio (t q v c : ℝ) (ht : 0 < t) (hq : 0 < q)
    (hv : 0 < 1 + v) (hc : 0 < c) :
    (-c * t * (1 + 2*v)) / (2*c*(q*t)*(1+v)) =
      1/(2*q*(1+v)) - 1/q := by
  have hv' : 1 + v ≠ 0 := ne_of_gt hv
  field_simp
  ring

theorem same_pressure (b t T v : ℝ) :
    b*T*(t*(1+v)) = (b/2)*(2*T*(1+v))*t := by ring

theorem same_pressure_back (b t T v : ℝ) :
    (b/2)*T*(t*(1+v)) = b*(T*(1+v))*(t/2) := by ring

theorem pressure_bounds (b T A B D e : ℝ)
    (hA : b*T ≤ A) (hB : B ≤ b*(T/2)+e)
    (hD : A/2 ≤ D) (hD' : D ≤ B) :
    0 ≤ D - b/2*T ∧ D - b/2*T ≤ e := by
  constructor <;> linarith

theorem filter_factor (c d r : ℝ) :
    (1-c*r)*(1-d*r)=1-(c+d)*r+c*d*r^2 := by ring

theorem filter_monomial (r : ℝ) (a : ℕ) :
    (r^2*(1-r)^2)^(2*a)=r^(4*a)*(1-r)^(4*a) := by
  rw [mul_pow, ← pow_mul, ← pow_mul]
  congr 2 <;> ring

theorem realpart_near (x y u : ℝ)
    (h : x/2 ≤ y) (hu : 0 ≤ u) :
    x ≤ 2*y+3*u := by linarith

theorem realpart_far (x y u : ℝ)
    (h : -x ≤ y) (hu : x ≤ u) :
    x ≤ 2*y+3*u := by linarith

theorem scaled_filter (N : ℕ) (d m : ℝ) (hd : 1 ≤ d) (hm : 0 ≤ m) :
    m ≤ d^N * m := by
  exact le_mul_of_one_le_left hm (one_le_pow₀ hd)

theorem sum_realpart {I : Type} (s : Finset I) (x y u : I → ℝ)
    (h : ∀ i ∈ s, x i ≤ 2*y i + 3*u i) :
    ∑ i ∈ s, x i ≤ 2*(∑ i ∈ s, y i)+3*(∑ i ∈ s, u i) := by
  rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib]
  exact Finset.sum_le_sum h

theorem threefold (r : ℝ) (h : r ≤ 1/2) :
    1+r ≤ 3*(1-r) := by linarith

theorem det_mod (x y l : ℝ) :
    y - l*y/(2*((1+x)^2+y^2)) =
      y * (1 - l/(2*((1+x)^2+y^2))) := by
  simp only [div_eq_mul_inv]
  ring

theorem contour_center (x y u : ℝ) (hu : 0 ≤ u) (hu' : u ≤ 1/2)
    (hx : -u ≤ x) (hx' : x ≤ u) (hy : -u ≤ y) (hy' : y ≤ u) :
    -6*u ≤ 2*((1+x)^2+y^2)-2 ∧ 2*((1+x)^2+y^2)-2 ≤ 6*u := by
  have x2 := mul_nonneg (sub_nonneg.mpr hx') (show 0 ≤ u+x by linarith)
  have y2 := mul_nonneg (sub_nonneg.mpr hy') (show 0 ≤ u+y by linarith)
  have u2 := mul_nonneg hu (sub_nonneg.mpr hu')
  constructor <;> nlinarith [sq_nonneg x, sq_nonneg y]

theorem gap_left (d r u : ℝ) (hd : 0 < d) (hD : d ≤ 4)
    (hg : 2 - 6*u ≤ d) (hr : r ≤ 2 - 16*u) (hu : 0 ≤ u) :
    2*u ≤ 1 - r/d := by
  rw [le_sub_comm, div_le_iff₀ hd]
  nlinarith

theorem gap_right (d r u : ℝ) (hd : 0 < d) (hD : d ≤ 4)
    (hg : d ≤ 2 + 6*u) (hr : 2 + 16*u ≤ r) (hu : 0 ≤ u) :
    2*u ≤ r/d - 1 := by
  rw [le_sub_iff_add_le, le_div_iff₀ hd]
  nlinarith

theorem exp_gain (eps nu : ℝ) (h : nu < eps) :
    let xi := (eps+nu)/2
    let eta := (xi-nu)/3
    xi-eta = nu+2*eta ∧ 0 < eta ∧ xi < eps := by
  dsimp
  exact ⟨by ring, by linarith, by linarith⟩

theorem exponent_gap (alpha : ℝ) (h : alpha < 1/2) :
    0 < 1-2*alpha := by linarith

theorem gain_original (e : ℝ) (he : 0 < e) :
    3*e/4 - e/16 > 5*e/8 ∧ 19/20*e*3/5 > e/2 := by
  constructor <;> linarith

theorem doubled (k l j a b : ℝ)
    (ha : |l-2*k| ≤ a) (hb : |j-2*l| ≤ b) :
    |j-4*k| ≤ 2*a+b := by
  rw [abs_le] at *
  constructor <;> linarith [ha.1,ha.2,hb.1,hb.2]

theorem cost_low (T B w : ℝ) (hb : 0 < B)
    (h : T*w ≤ B^2) : T/B*w ≤ B := by
  rw [div_mul_eq_mul_div, div_le_iff₀ hb]
  nlinarith

theorem count_exceeds (x e c : ℝ) (he : e ≤ x/4)
    (h : x/2 ≤ e+c) : x/4 ≤ c := by linarith

#print axioms push_first
#print axioms push_second
#print axioms seam_length
#print axioms seam_ratio
#print axioms same_pressure
#print axioms same_pressure_back
#print axioms pressure_bounds
#print axioms filter_factor
#print axioms filter_monomial
#print axioms realpart_near
#print axioms realpart_far
#print axioms scaled_filter
#print axioms sum_realpart
#print axioms threefold
#print axioms det_mod
#print axioms contour_center
#print axioms gap_left
#print axioms gap_right
#print axioms exp_gain
#print axioms exponent_gap
#print axioms gain_original
#print axioms doubled
#print axioms cost_low
#print axioms count_exceeds

end Longangle310
