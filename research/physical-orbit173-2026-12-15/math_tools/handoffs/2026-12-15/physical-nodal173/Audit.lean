import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Algebraic claims only. Projections and analytic estimates remain hypotheses. -/
noncomputable section
namespace Nodal173
open Finset

/-- ND10 and ND39 use the same weighted finite Cauchy inequality. -/
theorem weighted {ι : Type*} (s : Finset ι) (u v w : ι → ℝ)
    (hw : ∀ i ∈ s, 0 < w i) :
    (∑ i ∈ s, u i * v i)^2 ≤
       (∑ i ∈ s, w i * (u i)^2) * ∑ i ∈ s, (v i)^2 / w i := by
  apply sum_sq_le_sum_mul_sum_of_sq_le_mul s
  · exact fun i hi => mul_nonneg (hw i hi).le (sq_nonneg _)
  · exact fun i hi => div_nonneg (sq_nonneg _) (hw i hi).le
  · intro i hi
    have hp := hw i hi
    apply le_of_eq
    field_simp

/-- ND15 with an explicit orthogonal projection pairing. -/
theorem completeSquare {ι : Type*} (s : Finset ι) (d b p h : ι → ℝ)
    (proj : ∑ i ∈ s, d i * p i = ∑ i ∈ s, (d i - h i) * b i) :
    (∑ i ∈ s, ((d i)^2/2 + d i*b i - (d i+p i)^2/2))
      = (∑ i ∈ s, h i*b i) - ∑ i ∈ s, (p i)^2/2 := by
  have term : ∀ i, (d i)^2/2 + d i*b i - (d i+p i)^2/2 =
      d i*b i - d i*p i - (p i)^2/2 := fun _ => by ring
  simp_rw [term, sum_sub_distrib, proj, sub_mul, sum_sub_distrib]
  ring

/-- The nonzero fixed-wall coefficient in the width-two example. -/
theorem obstruction : (1:ℚ) - 2*7/48 = 17/24 ∧ (17:ℚ)/24 ≠ 0 := by norm_num

/-- ND17 with the inverse contraction inequality written explicitly. -/
theorem smallInverse (x y : ℝ) (h : y ≤ 3*x+y/4) : y ≤ 4*x := by linarith

private theorem squareStep (x y : ℝ) (h : x^2 ≤ y) : (x^2)^2 ≤ y^2 :=
  pow_le_pow_left₀ (sq_nonneg x) h 2

/-- ND40. Cardinality and fourth moment control both sums with complementary exponents. -/
theorem knife {ι : Type*} (s : Finset ι) (r : ι → ℝ) :
    (∑ i ∈ s, r i)^4 ≤ (s.card:ℝ)^3 * ∑ i ∈ s, (r i)^4 ∧
    (∑ i ∈ s, (r i)^3)^4 ≤ (s.card:ℝ) * (∑ i ∈ s, (r i)^4)^3 := by
  have h0 : (∑ i ∈ s, r i)^2 ≤ (s.card:ℝ) * ∑ i ∈ s, (r i)^2 := by
    simpa using sum_mul_sq_le_sq_mul_sq s (fun _ => (1:ℝ)) r
  have sq4 : ∀ i, (r i)^4 = ((r i)^2)^2 := fun _ => by ring
  have cu : ∀ i, (r i)^3 = r i * (r i)^2 := fun _ => by ring
  have h1 : (∑ i ∈ s, (r i)^2)^2 ≤ (s.card:ℝ) * ∑ i ∈ s, (r i)^4 := by
    simp_rw [sq4]
    simpa using sum_mul_sq_le_sq_mul_sq s (fun _ => (1:ℝ)) (fun i => r i ^ 2)
  have h2 : (∑ i ∈ s, (r i)^3)^2 ≤
      (∑ i ∈ s, (r i)^2) * ∑ i ∈ s, (r i)^4 := by
    simp_rw [sq4, cu]
    exact sum_mul_sq_le_sq_mul_sq s r (fun i => r i ^ 2)
  constructor
  · have u := squareStep _ _ h0
    have v := mul_le_mul_of_nonneg_left h1 (sq_nonneg (s.card:ℝ))
    linarith only [u, v]
  · have u := squareStep _ _ h2
    have v := mul_le_mul_of_nonneg_right h1 (sq_nonneg (∑ i ∈ s, (r i)^4))
    linarith only [u, v]

/-- ND41. Fourth powers avoid all choices of real roots. -/
theorem scale (L t : ℝ) (ht : 0 < t) :
    (t^2)^4 * ((L^4)/(t^2)^2)^3 = (L^3/t)^4 ∧
    L^8 * (L^4/(t^2)^2) = (L^3/t)^4 := by
  constructor <;> field_simp

/-- The time-dependent rank-one factor in the toy compensation model. -/
theorem compensation (p x a : ℝ) :
    (p-(a*p*(x+a*p)-(a*p)^2/2)) + (x+a*p)^2/2 = p + x^2/2 ∧
    (1-a*x-a^2*p) + a^2*p = 1-(a*(x+a*p)-a^2*p) := by
  constructor <;> ring

/-- Moving the whole anti-symmetric table costs no extra number of columns. -/
theorem mismatch (s p η : ℝ) (hs : s ≤ 1/4) (he : η ≤ 1)
    (h : 2*(1-s-p) ≤ η) : 1/4 ≤ p := by linarith

end Nodal173
