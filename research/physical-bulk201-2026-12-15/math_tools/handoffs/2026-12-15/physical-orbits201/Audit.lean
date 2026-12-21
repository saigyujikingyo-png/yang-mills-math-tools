import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite and scalar parts of the original-bridge argument. -/
noncomputable section
namespace Orbits201
open Finset

variable {ι : Type*}

/-- The small joint cells can all be charged to the *one* B3 sum. -/
theorem smallCells (s : Finset ι) (x : ι → ℝ) (r : ι → ℕ)
    (hx : ∀ i ∈ s, 0 ≤ x i ∧ x i ≤ 7/10) :
    ∑ i ∈ s, x i ≤ 36 * ∑ i ∈ s, (Real.sqrt (x i) - Real.sqrt (r i))^2 := by
  rw [mul_sum]
  refine sum_le_sum fun i hi => ?_
  obtain ⟨hn, hb⟩ := hx i hi
  have he := Real.sq_sqrt hn
  by_cases hr : r i = 0
  · simp only [hr, Nat.cast_zero, Real.sqrt_zero, sub_zero, he]
    linarith
  have h1 : (1 : ℝ) ≤ r i := by exact_mod_cast Nat.one_le_iff_ne_zero.mpr hr
  have h2 : 1 ≤ Real.sqrt (r i) := by
    rw [← Real.sqrt_one]
    exact Real.sqrt_le_sqrt h1
  have h3 : Real.sqrt (x i) ≤ 6/7 :=
    Real.sqrt_le_iff.mpr ⟨by norm_num, by linarith⟩
  have h4 : Real.sqrt (x i) ≤ 6 * (Real.sqrt (r i) - Real.sqrt (x i)) := by
    linarith
  nlinarith [pow_le_pow_left₀ (Real.sqrt_nonneg (x i)) h4 2]

/-- The residual in switching to pointwise squares retains the local weight. -/
theorem localSquares (s : Finset ι) (u v w : ι → ℝ) (hw : ∀ i ∈ s, 0 ≤ w i) :
    ∑ i ∈ s, w i * (u i)^2 ≤
      2 * (∑ i ∈ s, w i * (u i * v i)) + ∑ i ∈ s, w i * (u i-v i)^2 := by
  rw [mul_sum, ← sum_add_distrib]
  refine sum_le_sum fun i hi => ?_
  nlinarith [mul_nonneg (hw i hi) (sq_nonneg (v i))]

/-- Select a maximizing retained representative. A zero maximum needs no witness. -/
theorem paidMaximum (s : Finset ι) (u H : ι → ℝ) (v τ b W : ℝ)
    (hb : 0 ≤ b) (ht : 0 ≤ τ*v) (hH : ∀ i ∈ s, 0 ≤ H i)
    (hw : W = 0 ∨ ∃ i ∈ s, τ*v ≤ u i ∧ W = H i) :
    τ^2 * v^2 * W * b ≤ ∑ i ∈ s, (u i)^2 * H i * b := by
  have hp : ∀ i ∈ s, 0 ≤ (u i)^2 * H i * b :=
    fun i hi => mul_nonneg (mul_nonneg (sq_nonneg _) (hH i hi)) hb
  rcases hw with h | ⟨i, hi, hg, h⟩
  · rw [h, mul_zero, zero_mul]
    exact sum_nonneg hp
  rw [← mul_pow, h]
  exact le_trans (mul_le_mul_of_nonneg_right
    (mul_le_mul_of_nonneg_right (pow_le_pow_left₀ ht hg 2) (hH i hi)) hb)
    (single_le_sum hp hi)

/-- The better price on the high part only uses the missing-positive error of B. -/
theorem highBand (J B z z' t : ℝ) (hJ : J = 0 ∨ J = 1) (hB : B = 0 ∨ B = 1)
    (ht : 0 ≤ t) (ht' : t ≤ 1/2) (hz : 2*t ≤ z) (hz' : z' ≤ t) :
    t ≤ |J-z| + J*(1-B) + B*(1-z') := by
  rcases hJ with h | h <;> rcases hB with k | k <;> rw [h, k] <;>
    linarith [neg_le_abs (0-z), abs_nonneg (1-z)]

/-- A nonnegative lower bound on the weighted lost signal controls the whole
high part, without the amplified false-positive price. -/
theorem lostSignal (s : Finset ι) (w z z' : ι → ℝ) (t : ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i)
    (h : ∀ i ∈ s, 2*t ≤ z i ∧ z' i ≤ t) :
    t * (∑ i ∈ s, w i) ≤ ∑ i ∈ s, w i * max (z i-z' i) 0 := by
  rw [mul_sum]
  refine sum_le_sum fun i hi => ?_
  rw [mul_comm]
  exact mul_le_mul_of_nonneg_left (le_trans (by linarith [(h i hi).1, (h i hi).2])
    (le_max_left (z i-z' i) 0)) (hw i hi)

/-- Finite kernel form of the support estimate after cutting the first or
second remote slice. No change of conditional denominator is made. -/
theorem supportCut (s : Finset ι) (L R A : ι → ℝ) (U H : ι → ι → ℝ)
    (hl : ∀ i ∈ s, 0 ≤ L i) (hr : ∀ j ∈ s, 0 ≤ R j)
    (hu : ∀ i ∈ s, ∀ j ∈ s, 0 ≤ U i j)
    (hh : ∀ i ∈ s, ∀ j ∈ s, H i j ≤ A i + A j) :
    ∑ i ∈ s, ∑ j ∈ s, L i * U i j * H i j * R j ≤
      (∑ i ∈ s, L i * A i * ∑ j ∈ s, U i j * R j) +
      (∑ j ∈ s, (∑ i ∈ s, L i * U i j) * (A j * R j)) := by
  simp only [mul_sum, sum_mul]
  rw [sum_comm (s := s) (t := s) (f := fun j i => L i * U i j * (A j * R j)),
    ← sum_add_distrib]
  refine sum_le_sum fun i hi => ?_
  rw [← sum_add_distrib]
  refine sum_le_sum fun j hj => ?_
  have hp := mul_le_mul_of_nonneg_right
    (mul_le_mul_of_nonneg_left (hh i hi j hj) (mul_nonneg (hl i hi) (hu i hi j hj)))
    (hr j hj)
  linarith

/-- The missed part D is a restriction of N. Its square mass is controlled
by the rank-one pairing plus the weighted residual of the compressed kernel. -/
theorem missedOrbit (s : Finset ι) (D N S E : ι → ℝ) (d : ℝ)
    (hD : ∀ i ∈ s, 0 ≤ D i) (hm : ∀ i ∈ s, D i = 0 ∨ D i = N i)
    (hc : ∀ i ∈ s, N i ≤ d*S i) :
    ∑ i ∈ s, (D i)^2 ≤
      d * ((∑ i ∈ s, D i * E i) + ∑ i ∈ s, D i * (S i-E i)) := by
  rw [← sum_add_distrib, mul_sum]
  refine sum_le_sum fun i hi => ?_
  have he : (D i)^2 = D i * N i := by
    rcases hm i hi with h | h <;> rw [h] <;> ring
  rw [he]
  linarith [mul_le_mul_of_nonneg_left (hc i hi) (hD i hi)]

/-- Uniform power margins for small s, the four long-leg residuals,
deletion of the exceptional set and the lost-signal gain. -/
theorem powerMargins (ρ σ s : ℝ) (hr : 0 ≤ ρ) (hr' : ρ < 1/256)
    (hg : ρ < σ/4) (hs : 1/2 ≤ s) (hs' : s ≤ 4/7) :
    ρ-15/16 < -13/14 ∧ ρ-s/8 < 0 ∧
    ρ*(1-s/2)-3*s/8 < 0 ∧ ρ*(1-s/2)-σ*s < 0 ∧
    ρ*(1-s/2)-s/2 < 0 ∧ ρ-3*s/64 < 0 ∧ 3/7 ≤ 1-s := by
  have hp : 0 ≤ ρ*s := mul_nonneg hr (by linarith)
  have hsigma : 0 < σ := by linarith
  have hσ : σ/2 ≤ σ*s := by nlinarith
  constructor
  · linarith
  exact ⟨by linarith, by linarith, by linarith, by linarith, by linarith, by linarith⟩

#print axioms smallCells
#print axioms localSquares
#print axioms paidMaximum
#print axioms highBand
#print axioms lostSignal
#print axioms supportCut
#print axioms missedOrbit
#print axioms powerMargins
end Orbits201
