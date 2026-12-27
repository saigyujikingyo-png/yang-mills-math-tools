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
namespace Stack237

/- No model of the Wilson integrals in this file. -/

open Finset
variable {ι κ : Type*}





theorem meetMass (p b η : ℝ) (h : b = p - η) : b + η = p := by linarith

theorem residualShare (p b η x y : ℝ) (hp : p > 0)
    (h : b + η = p) :
    (b*x + η*y)/p - x = η*(y-x)/p := by
  field_simp
  rw [← h]
  ring

theorem meetFraction (p b η x y : ℝ) (hp : p > 0)
    (h : b + η = p) (he : 0 ≤ η) (hx : 0 ≤ x) (hy : y ≤ 1) :
    (b*x + η*y)/p - x ≤ η/p := by
  rw [residualShare _ _ _ _ _ hp h]
  exact div_le_div_of_nonneg_right (by nlinarith) hp.le

theorem sqrtDiff (x y : ℝ) (hy : 0 ≤ y) (h : y ≤ x) :
    (x-y)^2 ≤ x^2-y^2 := by nlinarith

theorem halfDensity (A B C : ℝ) :
    A/2 + B/2 + (B/2 + C/2) = (A+C)/2 + B := by ring

theorem pairChain (a b c d e f g : ℝ) :
    (a - b/2 - c/2 - d) + (e - c/2 - f/2 - g)
       = (a + e - c) - (b+f)/2 - (d+g) := by ring

theorem normalizedLog (a b c : ℝ) :
    (a - (b-c)) - c = a - b := by ring

theorem boundaryLog (a b w h : ℝ) :
    (a-w+h)/2+(b-w+h)/2-(a+b)/2+w=h := by ring

theorem stkNine (a pairs d0 dm t c z D b : ℝ) :
    (pairs-(d0+dm)/2-t)+(a-pairs)
      + ((d0+dm)/2-D+c) + (D-z)
      + ((z+t-a)-b)
    = c-b := by ring

theorem coreUpper (p q r s : ℝ) (hp : 0 ≤ p) (hq : 0 ≤ q)
    (h : p+q+r = s) : r ≤ s := by linarith

theorem klSummand (w kl tv r c : ℝ)
    (h : w+kl+r=c) (hr : 0 ≤ r) (htv : 2*tv^2 ≤ kl) :
    w+2*tv^2 ≤ c := by linarith

theorem normalizedVariation (a b t : ℝ) (hb : 0 < b) (h : a ≤ b+t) :
    a/b ≤ 1 + t/b := by
  field_simp
  linarith

theorem spectralTail (n B e t : ℝ) (hn : 0 < n) (he : e < 1)
    (h : n*(1-e)*t ≤ B/2) :
    t ≤ B/(2*n*(1-e)) := by
  apply (le_div_iff₀ (show 0 < 2*n*(1-e) by
    have : 0 < 1-e := by linarith
    positivity)).2
  nlinarith

theorem segmentEnergy (k e v c : ℝ) (hk : 0 ≤ k) (he : 1-e ≤ v)
    (h : 2*k*v ≤ c) : k*(1-e) ≤ c/2 := by nlinarith

theorem fitLength (m l : ℝ) (hm : 2 ≤ m) (hl : 2 ≤ (m+1)*l) :
    4/3 ≤ m*l := by
  have hm' : 0 ≤ m := by linarith
  have h1 := mul_le_mul_of_nonneg_left hl hm'
  by_contra! hh
  have h2 := mul_lt_mul_of_pos_left hh (show 0 < m+1 by linarith)
  nlinarith

theorem repeatCost (m l x c : ℝ) (hl : 0 < l) (h : 4/3 ≤ m*l)
    (hn : 0 ≤ x) (hb : m*x ≤ c) : x/l ≤ 3*c/4 := by
  apply (div_le_iff₀ hl).2
  have := mul_le_mul_of_nonneg_right h hn
  have := mul_le_mul_of_nonneg_right hb hl.le
  nlinarith

theorem projectionMid (a b : ℝ) : 2*a*b ≤ a^2+b^2 := by nlinarith [sq_nonneg (a-b)]

theorem tailTri (p q e : ℝ) (hp : p ≤ e) (hq : q ≤ e) :
    p+q ≤ 2*e := by linarith

theorem truncate (a k n x y c : ℝ) (h : k ≤ c)
    (hx : k*x ≤ a) (hy : c*y ≤ n) (hn : 0 ≤ y) (hr : x+y=1) :
    k ≤ a+n := by
  have h1 := mul_le_mul_of_nonneg_right h hn
  have h2 := congrArg (fun r : ℝ => k*r) hr
  nlinarith [h2]

theorem mixtureMin (w f g a : ℝ) (ha : 0 ≤ a) (hb : a ≤ 1)
    (h : w ≤ f) (j : w ≤ g) : w ≤ a*f+(1-a)*g := by nlinarith

theorem strongMixture (C u b : ℝ) (hc : 0 < C) (h : C*(1-u) ≤ b) :
    1-b/C ≤ u := by
  field_simp
  nlinarith


theorem pairLossSum (s : Finset ι) (a b c : ι → ℝ)
    (h : ∀ i ∈ s, 2*(b i)^2 ≤ c i) :
    (∑ i ∈ s, (a i + 2*(b i)^2)) ≤ ∑ i ∈ s, (a i + c i) :=
  Finset.sum_le_sum (fun i hi => add_le_add_right (h i hi) _)

theorem capMixture (s : Finset ι) (w c e : ι → ℝ) (B : ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hn : ∑ i ∈ s, w i = 1)
    (h : ∀ i ∈ s, c i*e i ≤ 3*B/4) :
    ∑ i ∈ s, w i*(c i*e i) ≤ 3*B/4 := by
  calc
    _ ≤ ∑ i ∈ s, w i*(3*B/4) :=
      Finset.sum_le_sum (fun i hi => mul_le_mul_of_nonneg_left (h i hi) (hw i hi))
    _ = _ := by rw [← Finset.sum_mul, hn, one_mul]

theorem rankCut (s : Finset ι) (m x : ι → ℝ)
    (d : ℝ) (hd : 0 < d) (hm : ∀ i ∈ s, 0 ≤ m i)
    (h : ∀ i ∈ s, d ≤ x i) :
    (∑ i ∈ s, m i) ≤ (∑ i ∈ s, m i*x i) / d := by
  rw [le_div_iff₀ hd, Finset.sum_mul]
  exact Finset.sum_le_sum (fun i hi => mul_le_mul_of_nonneg_left (h i hi) (hm i hi))

theorem rankCount (s : Finset ι) (x : ι → ℝ)
    (d : ℝ) (h : ∀ i ∈ s, d ≤ x i) :
    (s.card : ℝ)*d ≤ ∑ i ∈ s, x i := by
  simpa [nsmul_eq_mul] using (Finset.sum_le_sum h)

theorem causalChange (a b e : ℝ) (n : ℕ)
    (h : b-a ≤ e) (ha : 0 ≤ a) (hb : b ≤ 1) (hab : a ≤ b) :
    b^n - a^n ≤ n*e := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [pow_succ, pow_succ, Nat.cast_succ]
    have h1 := mul_le_mul_of_nonneg_left hb (sub_nonneg.mpr (pow_le_pow_left₀ ha hab n))
    have h2 := mul_le_mul_of_nonneg_right (pow_le_one₀ ha (hab.trans hb) (n := n))
      (sub_nonneg.mpr hab)
    nlinarith

theorem finiteTailPenalty (a d r b x : ℝ) (hd : 0 ≤ d)
    (h : a-x ≤ 2*d*r) (g : r ≤ b) : a ≤ x+2*d*b := by nlinarith

theorem projectedTail (a b c r q : ℝ) (hr : r ≤ q)
    (hb : 0 ≤ b) (h : a ≤ b*r+c) :
    a ≤ c+b*q := by nlinarith

#print axioms meetMass
#print axioms residualShare
#print axioms meetFraction
#print axioms sqrtDiff
#print axioms halfDensity
#print axioms pairChain
#print axioms normalizedLog
#print axioms boundaryLog
#print axioms stkNine
#print axioms coreUpper
#print axioms klSummand
#print axioms normalizedVariation
#print axioms spectralTail
#print axioms segmentEnergy
#print axioms fitLength
#print axioms repeatCost
#print axioms projectionMid
#print axioms tailTri
#print axioms truncate
#print axioms mixtureMin
#print axioms strongMixture
#print axioms pairLossSum
#print axioms capMixture
#print axioms rankCut
#print axioms rankCount
#print axioms causalChange
#print axioms finiteTailPenalty
#print axioms projectedTail

end Stack237
