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
namespace Relay228

/- No model of the Wilson integrals in this file. -/

theorem rowChange {h a b z : ℝ} (hp : 0 < h) :
    h^2 * (a/h) * (b/h) * z = a*b*z := by
  field_simp

theorem pairCS {a b : ℝ} : a*b ≤ (a^2+b^2)/2 := by
  nlinarith [sq_nonneg (a-b)]

theorem integralCharge {ι : Type*} (s : Finset ι) (p a b z : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (ha : ∀ i ∈ s, 0 ≤ a i)
    (hb : ∀ i ∈ s, 0 ≤ b i) (hz : ∀ i ∈ s, z i ≤ 1)
    (D : ℝ) (A : ∑ i ∈ s, p i * (a i)^2 ≤ D)
    (B : ∑ i ∈ s, p i * (b i)^2 ≤ D) :
    ∑ i ∈ s, p i * (z i * (a i*b i)) ≤ D := by
  have h : ∑ i ∈ s, p i * (z i * (a i*b i)) ≤
      ∑ i ∈ s, (p i * (a i)^2 + p i * (b i)^2)/2 := by
    apply Finset.sum_le_sum
    intro i hi
    have H := mul_le_mul_of_nonneg_right (hz i hi)
        (mul_nonneg (ha i hi) (hb i hi))
    rw [one_mul] at H
    have hh := mul_le_mul_of_nonneg_left (H.trans (pairCS)) (hp i hi)
    linarith
  rw [← Finset.sum_div, Finset.sum_add_distrib] at h
  linarith

theorem markedIdentity {p : ℝ} (hp : 0 < p) :
    p*((1-p)/p) = 1-p := by field_simp

theorem pairCancel {a b c d : ℝ} (ha : 0 < a) (hb : 0 < b) :
    (a*b)*(c*d/(a*b)) = c*d := by field_simp

theorem simultaneous {p q r D B : ℝ} (h : p ≤ r*D) (k : q ≤ r*B) :
    p+q ≤ r*(D+B) := by linarith

theorem reciprocalPairs {p q r D B : ℝ} (h : p ≤ r*D)
    (k : q ≤ r*B*D) : p+q ≤ r*D*(1+B) := by linarith

theorem sharedFactor {x y z a : ℝ} (ha : 0 < a) :
    x/a*(a*y*z) = x*y*z := by field_simp

theorem markCompetition {D e n t : ℝ} (he : 0 < e) (ht : t*e ≤ n*D) :
    t ≤ n*D/e := (le_div_iff₀ he).2 ht

theorem cubeBound {t b r d x : ℝ} (hb : 0 ≤ b)
    (h : t^3 ≤ b*d^2) (k : d^2 ≤ r) (hbr : b*r ≤ x) :
    t^3 ≤ x := by
  exact h.trans ((mul_le_mul_of_nonneg_left k hb).trans hbr)

theorem selectedCycle {t : ℝ} (ht : 0 < t) :
    t*(1/t^2)+t*(1/t^2) = 2/t := by
  field_simp
  ring

theorem fixedDenom {t : ℝ} (ht : 1 ≤ t) :
    1 + 1/t ≤ 2 := by
  have h : 0 < t := by linarith
  have b : 1 / t ≤ (1 : ℝ) := (div_le_iff₀ h).2 (by linarith)
  linarith

#print axioms rowChange
#print axioms pairCS
#print axioms integralCharge
#print axioms markedIdentity
#print axioms pairCancel
#print axioms simultaneous
#print axioms reciprocalPairs
#print axioms sharedFactor
#print axioms markCompetition
#print axioms cubeBound
#print axioms selectedCycle
#print axioms fixedDenom

end Relay228
