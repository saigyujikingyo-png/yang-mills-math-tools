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
namespace Ribbon236

/- No model of the Wilson integrals in this file. -/

open Finset
variable {ι κ : Type*}





theorem gluing (p a b c : ℝ) (ha : 0 < a) (hb : 0 < b) :
    (p/a) * (a/b) * (b*c) = p*c := by
  field_simp

theorem maskMarginal (s : Finset ι) (P : ι → ℝ) (S : ℝ)
    (h : ∑ i ∈ s, P i = 1) : ∑ i ∈ s, S * P i = S := by
  rw [← Finset.mul_sum, h, mul_one]

theorem testTail (u q t : ℝ) (hu : 0 ≤ u) (h : t ≤ q) :
    t*u ≤ q*u := by exact mul_le_mul_of_nonneg_right h hu

theorem envelope (w q r z e : ℝ) (hz : 0 < z)
    (h : w ≤ e*q*r) : w/z ≤ (e*r/z)*q := by
  rw [div_mul_eq_mul_div]
  exact div_le_div_of_nonneg_right (by linarith) hz.le

theorem conditionalSqrt (s : Finset ι) (w x : ι → ℝ)
    (hw : ∑ i ∈ s, w i ^ 2 = 1) :
    (∑ i ∈ s, w i * x i) ^ 2 ≤ ∑ i ∈ s, x i ^ 2 := by
  have h := Finset.sum_mul_sq_le_sq_mul_sq s w x
  rw [hw, one_mul] at h
  exact h

theorem markovHalf (p c t : ℝ) (h : t*p ≤ c)
    (ht : 0 < t) : p ≤ c/t := by
  rw [le_div_iff₀ ht]
  nlinarith

theorem refinement (l L s b : ℝ) (h : L - l ≤ s) (hl : l ≤ b) :
    L ≤ b + s := by linarith

theorem chainCut (X Y G r s u v t : ℝ)
    (h : X = Y + G + r - s)
    (k : G = u - v - t) :
    X + (s+v+t) = Y+u+r := by linarith

theorem mirrorLoss (x y v s : ℝ) (h : x ≤ v) (k : y ≤ v) :
    s - 2*v ≤ s - (x+y) := by linarith

theorem threshold (a b t z : ℝ) (ha : a = b - z) (hz : z ≤ t) :
    b ≤ a+t := by linarith

theorem productPair (u v p q : ℝ) (hp : 0 < p) (hq : 0 < q) :
    (u / p) * (v / q) = (u*v) / (p*q) := by
  field_simp

theorem halfError (a : ℝ) :
    a * (1-a) + a^2/2 = a-a^2/2 := by ring

theorem markedVariance (a b : ℝ) (h : a^2 ≤ b) : a-b/2 ≤ a-a^2/2 := by
  linarith

theorem compareIndependent (s : Finset ι) (p : ι → ℝ)
    (f : ι → ι → ℝ) (h : ∀ i ∈ s, ∀ j ∈ s, f i j + f j i ≤ p i * p j) :
    2 * (∑ i ∈ s, ∑ j ∈ s, f i j) ≤ (∑ i ∈ s, p i)^2 := by
  have a : ∑ i ∈ s, ∑ j ∈ s, (f i j + f j i) ≤ ∑ i ∈ s, ∑ j ∈ s, p i * p j :=
    Finset.sum_le_sum (fun i hi => Finset.sum_le_sum (h i hi))
  simp_rw [Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.sum_mul] at a
  have b : ∑ i ∈ s, ∑ j ∈ s, f j i = ∑ i ∈ s, ∑ j ∈ s, f i j :=
    Finset.sum_comm
  rw [b] at a
  nlinarith

theorem binaryAncestor (a b e : ℝ) :
    (e+(1-e)*a)*(e+(1-e)*b) =
      e^2+e*(1-e)*(a+b)+(1-e)^2*a*b := by ring

theorem treeMark (n k : ℝ) (hn : 0 < n) :
    k/n - (k/n)^2/2 = (2*k*n-k^2)/(2*n^2) := by field_simp

theorem nestedEnergy (a b c : ℝ) :
    (a-b)+(b-c) = a-c := by ring

theorem orbitProject (p d r : ℝ) (h : 0 < p) (hd : 0 < d) :
    p * (1 - (1 - r/(p*d))) = r/d := by
  field_simp
  ring

theorem orbitMean (s : Finset ι) (p : ι → ℝ) (d r : ℝ)
    (h : ∑ i ∈ s, 1 / p i = d) (hd : 0 < d) (hr : (s.card:ℝ) = r) :
    ∑ i ∈ s, (1 - r/d * (1/p i)) = 0 := by
  rw [Finset.sum_sub_distrib, ← Finset.mul_sum, h, Finset.sum_const,
    nsmul_eq_mul, hr, mul_one, div_mul_cancel₀ _ hd.ne', sub_self]

theorem unionBound (a b c d : ℝ) (ha : |1-a| ≤ 1) (hb : |1-d| ≤ 1) :
    |(1-(1-a)*(1-b)) - (1-(1-c)*(1-d))| ≤ |a-c| + |b-d| := by
  rw [show 1-(1-a)*(1-b)-(1-(1-c)*(1-d)) = (a-c)*(1-d)+(b-d)*(1-a) by ring]
  apply (abs_add_le _ _).trans
  rw [abs_mul, abs_mul]
  exact add_le_add (mul_le_of_le_one_right (abs_nonneg _) hb)
    (mul_le_of_le_one_right (abs_nonneg _) ha)

theorem triangleSquared (x y : ℝ) : (x+y)^2 ≤ 2*(x^2+y^2) := by
  nlinarith [sq_nonneg (x-y)]

theorem maskStep (a b : ℝ) (hb : b^2 ≤ 1) :
    (a*b)^2 ≤ a^2 := by
  rw [mul_pow]
  exact mul_le_of_le_one_right (sq_nonneg _) hb

theorem scaleEnergy (x k a : ℝ) (hk : 0 < k) (ha : 0 < a) :
    x / (a/k^2) = k^2*x/a := by field_simp

theorem compressed (a q e : ℝ) (h : a-2*e ≤ q) :
    a-q ≤ 2*e := by linarith

theorem truncation (z n : ℝ) (hn : 0 < n) :
    z*(1-min 1 (n*z)) ≤ 1/(4*n) := by
  rw [le_div_iff₀ (by positivity : 0 < 4*n)]
  rcases le_total 1 (n*z) with h | h
  · rw [min_eq_left h]; nlinarith
  · rw [min_eq_right h]; nlinarith [sq_nonneg (2*n*z-1)]

theorem truncationSquare (a : ℝ) (h : 0 ≤ a) : (min 1 a)^2 ≤ a := by
  rcases le_total 1 a with k | k
  · rw [min_eq_left k]; nlinarith
  · rw [min_eq_right k]; nlinarith

theorem deficitRoot (r z : ℝ) (h : z ≤ r) (k : r ≤ 1) :
    (r-z)^2 ≤ (1-z)^2-(1-r)^2 := by
  nlinarith [mul_nonneg (sub_nonneg.mpr h) (sub_nonneg.mpr k)]

theorem deficitPow (u v : ℝ) (r : ℕ) (h : v ≤ u) (hv : 0 ≤ v)
    (hr : 1 ≤ r) : (u-v)^r ≤ u^r-v^r := by
  have hu : 0 ≤ u := hv.trans h
  have a := pow_le_pow_left₀ (sub_nonneg.mpr h) (sub_le_self u hv) (r-1)
  have b := pow_le_pow_left₀ hv h (r-1)
  have c := mul_le_mul_of_nonneg_right a (sub_nonneg.mpr h)
  have d := mul_le_mul_of_nonneg_right b hv
  have hr' : r-1+1=r := Nat.sub_add_cancel hr
  have p (x : ℝ) : x^(r-1)*x=x^r := by rw [← pow_succ, hr']
  rw [p] at c d
  nlinarith [p u]

theorem inverseGap (z : ℝ) (hz : 0 < z) (h : z ≤ 1) :
    4*(1-z)^2 ≤ 1/z-1 := by
  rw [le_sub_iff_add_le, le_div_iff₀ hz]
  nlinarith [mul_nonneg (sub_nonneg.mpr h) (sq_nonneg (1-2*z))]

theorem budgetStep (x y : ℝ) (hx : 1 ≤ x) (hy : 1 ≤ y) :
    (x-1)+(y-1) ≤ x*y-1 := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hx) (sub_nonneg.mpr hy)]

theorem unionMass (s : ℝ) :
    1-(1-s)^2 = 2*s-s^2 := by ring

theorem projectionTrial (f : ℝ) (hf : 0 ≤ f) (k : f ≤ 1) :
    f ≤ 2*f-f^2 := by nlinarith

theorem lowerCost (s : Finset ι) (p q : ι → ℝ) (hc : ∀ i ∈ s, q i ≤ p i)
    (d : ℝ) (h : ∑ i ∈ s, p i ≤ d) :
    ∑ i ∈ s, (p i + q i) ≤ 2*d := by
  rw [Finset.sum_add_distrib]
  linarith [Finset.sum_le_sum hc]

theorem energyOffDiagonal (x y : ℝ) : (x-y)^2 ≤ 2*(x^2+y^2) := by
  nlinarith [sq_nonneg (x+y)]

theorem halfPrice (p q u : ℝ)
    (hu : 0 < u) (ht : u < 1) :
    p^2/u+q^2/(1-u)-(p-q)^2 =
        ((1-u)*p+u*q)^2/(u*(1-u)) := by
  have h : 0 < 1-u := by linarith
  field_simp
  ring

#print axioms gluing
#print axioms maskMarginal
#print axioms testTail
#print axioms envelope
#print axioms conditionalSqrt
#print axioms markovHalf
#print axioms refinement
#print axioms chainCut
#print axioms mirrorLoss
#print axioms threshold
#print axioms productPair
#print axioms halfError
#print axioms markedVariance
#print axioms compareIndependent
#print axioms binaryAncestor
#print axioms treeMark
#print axioms nestedEnergy
#print axioms orbitProject
#print axioms orbitMean
#print axioms unionBound
#print axioms triangleSquared
#print axioms maskStep
#print axioms scaleEnergy
#print axioms compressed
#print axioms truncation
#print axioms truncationSquare
#print axioms deficitRoot
#print axioms deficitPow
#print axioms inverseGap
#print axioms budgetStep
#print axioms unionMass
#print axioms projectionTrial
#print axioms lowerCost
#print axioms energyOffDiagonal
#print axioms halfPrice

end Ribbon236
