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
namespace Orbit224

open Finset


/- OR1–6a. -/
theorem thin_test (x y u v : ℝ) :
    min x y + min u v ≤ min (x+u) (y+v) :=
  le_min (add_le_add (min_le_left _ _) (min_le_left _ _))
    (add_le_add (min_le_right _ _) (min_le_right _ _))

theorem merge_sum {ι : Type*} (s : Finset ι) (u v : ι → ℝ) :
    ∑ i ∈ s, min (u i) (v i) ≤ min (∑ i ∈ s, u i) (∑ i ∈ s, v i) :=
  le_min (sum_le_sum fun _ _ => min_le_left _ _) (sum_le_sum fun _ _ => min_le_right _ _)

theorem both_ends (x y z : ℝ) (hz : 0 < z) :
    (x*z)*(y/z)=x*y := by field_simp

theorem match_sq (m x y : ℝ) (h : m^2 ≤ x*y) (hu : x ≤ y) (hy : 0 ≤ y) : m ≤ y := by
  nlinarith [mul_le_mul_of_nonneg_right hu hy]

theorem mass_sum_sq {ι : Type*} (s : Finset ι) (x y : ι → ℝ) :
    (∑ i ∈ s, x i*y i)^2 ≤ (∑ i ∈ s, (x i)^2)*(∑ i ∈ s,(y i)^2) :=
  sum_mul_sq_le_sq_mul_sq s x y

theorem column_rank (w d : ℝ) : d*(w-1)=w*d-d := by ring

theorem angle_sum (u v : ℝ) (h : u + v = 1) (x : ℝ) :
    (u-x)^2+(v-x)^2 = u^2+v^2-2*x+2*x^2 := by
  linear_combination -2*x*h

theorem incidence (s m r : ℝ) (h : s ≤ 3*m) (hr : m ≤ 9*r) : s ≤ 27*r := by linarith

theorem greedy_tilt (m n d : ℝ) (hd : 0 ≤ d) (hm : 18*n ≤ m) :
    n-d+m/18 ≤ m/9 := by linarith

theorem logarithmic_cost (n m d : ℝ) (hd : 0 ≤ d) (hm : 18*n ≤ m) :
    3/2*(n-d)+m/12 ≤ 3/2*(m/9) := by linarith

theorem omit_one (w d : ℝ) : 3/2*(w*d) - 3/2*(w*d-d) = 3*d/2 := by ring

theorem thermal_ratio (a b c d : ℝ) (hb : 0 < b) (hd : 0 < d)
    (h : a^2*d ≤ c^2*b) : a^2/b ≤ c^2/d := (div_le_div_iff₀ hb hd).mpr h

theorem face_tree (v a : ℝ) :
    (v-1)+(a-1)+2*(v-a)+(a-1) = 3*v-3 := by ring

theorem two_volume (v : ℝ) : (8*v-(2*v-1))-2*(3*v-3) = 7 := by ring

/- OR7–17. -/
theorem wall_code (p c : ℝ) (hp : 1/2 ≤ p) (hc : 0 < c) :
    1/(4*c) ≤ p^2/c := by
  field_simp
  nlinarith

theorem wall_conjugate {G : Type*} [Group G] (a b x : G) :
    a * (a⁻¹*b*x) = b*x := by simp [mul_assoc]

theorem layer_involution {G : Type*} [Group G] (a b x : G) :
    a⁻¹*b*(b⁻¹*a*x) = x := by simp [mul_assoc]

theorem mixed_cost (a b : ℝ) : (a+b)^2 ≤ 2*a^2+2*b^2 := by nlinarith [sq_nonneg (a-b)]

theorem quarter_tail (p t d : ℝ) (ht : 0 ≤ t) (hd : 0 ≤ d)
    (h : p^2 ≤ d*t) : p ≤ Real.sqrt d * Real.sqrt t := by
  have e : (Real.sqrt d * Real.sqrt t)^2 = d*t := by
    rw [mul_pow, Real.sq_sqrt hd, Real.sq_sqrt ht]
  have h0 : 0 ≤ Real.sqrt d * Real.sqrt t := by positivity
  nlinarith

theorem random_threshold (a b c d : ℝ) :
    (a-b)*(c-d) = a*c-b*c-a*d+b*d := by ring

theorem quantized_bound (a b c d z : ℝ) (h : |a| ≤ 1) (h' : |d| ≤ 1)
    (h1 : |a-b| ≤ z) (h2 : |c-d| ≤ z) : |a*c-b*d| ≤ 2*z := by
  rw [show a*c-b*d = a*(c-d)+(a-b)*d by ring]
  apply le_trans (abs_add_le _ _)
  rw [abs_mul, abs_mul]
  have hz : 0 ≤ z := (abs_nonneg _).trans h1
  nlinarith [mul_le_mul h h2 (abs_nonneg _) (by norm_num : (0:ℝ) ≤ 1),
    mul_le_mul h1 h' (abs_nonneg _) hz]

theorem failed_majority (w s d n : ℝ) (hs : w*d/2 ≤ s) (h : 4*n ≤ w*d/8) :
    s/4 ≤ s/2-4*n := by linarith

theorem bad_vertex (s h v : ℝ) (he : s/2 ≤ h+4*v) :
    s/4 ≤ h ∨ s/16 ≤ v := by by_contra! hn; linarith

theorem sign_interior (x y z : ℝ) :
    (x*(-y))*((-y)*z)=(x*y)*(y*z) := by ring

theorem short_scale (a : ℝ) (h : a < 1/8) : 0 < 3/2 - 3*a := by linarith

/- OR18–26. The following group calculations need no coordinate chart. -/
theorem untouched {G : Type*} [Group G] (a b x : G) :
    a*(a⁻¹*x*b)*b⁻¹=x := by simp [mul_assoc]

theorem pair_exact {G : Type*} [Group G] (a x : G) : a*(a⁻¹*x)=x := by simp

theorem pair_forced {G : Type*} [Group G] (a x : G) :
    a⁻¹*(a⁻¹*x)⁻¹=a⁻¹*x⁻¹*a := by simp [mul_assoc]

theorem solve_three {G : Type*} [Group G] (a x z : G) :
    a*(a⁻¹*(x*z⁻¹))*z=x := by simp [mul_assoc]

theorem solve_three_second {G : Type*} [Group G] (a x y z : G)
    (h : a⁻¹*(x*z⁻¹)⁻¹*a = y*z) :
    a⁻¹*(a⁻¹*(x*z⁻¹))⁻¹*z⁻¹=y := by
  rw [pair_forced,h]
  simp

theorem isolate_second {G : Type*} [Group G] (a b : G) :
    a⁻¹*b⁻¹*((b*a)⁻¹)⁻¹=1 := by simp [mul_assoc]

theorem isolate_first {G : Type*} [Group G] (a b : G) :
    a*b*(b*a)⁻¹=a*b*a⁻¹*b⁻¹ := by simp [mul_assoc]

theorem commutator_real (u v : ℝ) (h : u^2+v^2=1) :
    u^4 + 2*u^2*v^2 - v^4 = 1 - 2*v^4 := by
  linear_combination (u^2+v^2+1)*h

theorem commutator_tilt (x y : ℝ) (h : y^2=x) : 1-2*y^4=1-2*x^2 := by
  rw [← h]
  ring

theorem swap_error (n a : ℝ) :
    n*(n-1)/2*(2*a^2) = n*(n-1)*a^2 := by ring

theorem double_product {G : Type*} [Group G] (a b c : G) :
    a*b*c*(a⁻¹*b⁻¹*c⁻¹)=a*(b*c)*a⁻¹*(c*b)⁻¹ := by simp [mul_assoc]

theorem invariant_product {G : Type*} [Group G] (a b c x y : G) :
    (x*a*y⁻¹)*(y*b*x⁻¹)*(x*c*y⁻¹)=x*(a*b*c)*y⁻¹ := by simp [mul_assoc]

theorem radial_interval (c s : ℝ) (h : c^2+s^2=1) :
    1-(2*c^2-1) = 2*s^2 := by linarith

theorem ratio_floor (t p s : ℝ) (h : t+s ≤ p) (hs : 0 < s) :
    1/2 ≤ (p-t)/(2*s) := by
  field_simp
  linarith

theorem thin_density (f : ℝ) (h : 0 < f) :
    f * (1/(2*f)) = 1/2 := by field_simp

theorem thin_valid (f : ℝ) (h : 1/2 ≤ f) :
    1/(2*f) ≤ 1 := by
  have h0 : 0 < f := by linarith
  field_simp
  linarith

theorem parallel_count : (2:ℕ)*4*3=24 := by norm_num

theorem accepted_on_both (r : ℝ) : r/(1+r)=r*(1/(1+r)) := by ring

theorem half_overlap (r : ℝ) (h : 0 ≤ r) :
    min 1 r / 2 ≤ r/(1+r) ∧ r/(1+r) ≤ min 1 r := by
  have h0 : 0 < 1+r := by linarith
  rw [le_div_iff₀ h0,div_le_iff₀ h0]
  rcases le_total r 1 with h'|h'
  · rw [min_eq_right h']
    constructor <;> nlinarith
  · rw [min_eq_left h']
    constructor <;> nlinarith

theorem abelian_edge {G : Type*} [CommGroup G] (g a b : G) :
    (g*a)*(g⁻¹*b)=a*b := by
  rw [mul_assoc, ← mul_assoc a, mul_comm a g⁻¹, mul_assoc g⁻¹]
  simp

#print axioms thin_test
#print axioms merge_sum
#print axioms both_ends
#print axioms match_sq
#print axioms mass_sum_sq
#print axioms column_rank
#print axioms angle_sum
#print axioms incidence
#print axioms greedy_tilt
#print axioms logarithmic_cost
#print axioms omit_one
#print axioms thermal_ratio
#print axioms face_tree
#print axioms two_volume
#print axioms wall_code
#print axioms wall_conjugate
#print axioms layer_involution
#print axioms mixed_cost
#print axioms quarter_tail
#print axioms random_threshold
#print axioms quantized_bound
#print axioms failed_majority
#print axioms bad_vertex
#print axioms sign_interior
#print axioms short_scale
#print axioms untouched
#print axioms pair_exact
#print axioms pair_forced
#print axioms solve_three
#print axioms solve_three_second
#print axioms isolate_second
#print axioms isolate_first
#print axioms commutator_real
#print axioms commutator_tilt
#print axioms swap_error
#print axioms double_product
#print axioms invariant_product
#print axioms radial_interval
#print axioms ratio_floor
#print axioms thin_density
#print axioms thin_valid
#print axioms parallel_count
#print axioms accepted_on_both
#print axioms half_overlap
#print axioms abelian_edge

end Orbit224
