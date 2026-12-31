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
namespace Stagger285
open Finset
variable {ι : Type} {a b c d e f g h l m n p q r s t u v w x y z : ℝ}


/- Staggered energy and the independent cap bound -/
theorem squareTwoLoops (hA : a^2 ≤ 4*b) (hC : c^2 ≤ 4*d) :
    a^2+c^2 ≤ 2*(2*(b+d)) := by linarith

theorem shellCount (h : 0 ≤ x) :
    (8*x+4)/(x+1)^2 ≤ 8/(x+1) := by
  have ht : 0 < x+1 := by linarith
  field_simp
  linarith

theorem shellTotal {s : Finset ι} (A B : ι → ℝ) (hl : 0 < l)
    (ha : ∀ i ∈ s, A i ≤ 8*B i) (hb : ∑ i ∈ s, B i = l) :
    (∑ i ∈ s, A i)/l^2 ≤ 8/l := by
  have hh := Finset.sum_le_sum ha
  rw [← Finset.mul_sum, hb] at hh
  field_simp
  linarith

theorem secondDerivativeSplit :
    -(x^2+y^2)*a - 2*x*y*b = -(x-y)^2*a - 2*x*y*(a+b) := by ring

theorem faceWeight (x : ℝ) : x/2+x/2+x=2*x := by ring

theorem rootMean (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c) (hp : c^2 ≤ a*b) :
    c ≤ (a+b)/2 := by
  by_cases h : a = 0
  · subst a
    have : c = 0 := by nlinarith
    subst c
    linarith
  · nlinarith [sq_nonneg (a-b)]

theorem halfOverlap (h : e*z ≤ a) :
    2*z-2*a ≤ 2*z*(1-e) := by nlinarith

theorem capOuter (hr : 1 ≤ r) (ht : 0 ≤ t) :
    t + t/(4*r^2) ≤ 2*t := by
  have h : 1 ≤ r^2 := by nlinarith
  have hr' : 0 < r := by linarith
  have he : t/(4*r^2) ≤ t := by
    rw [div_le_iff₀ (by positivity : 0 < 4*r^2)]
    nlinarith
  linarith

theorem capEnergy (hr : 0 < r) :
    b*r^2*(t/(4*r^2))^2=b*t^2/(16*r^2) := by field_simp; ring

theorem averageTwoBranches (ha : x ≤ t) (hb : y ≤ t) :
    (x+y)/2 ≤ t := by linarith

theorem capSharp (h : c ≤ a*l/2) :
    a*l-c ≥ a*l/2 := by linarith

/- Conditional information and split tests -/
theorem witnessSplit (hr : r ≤ x) (h : x ≤ a+b) :
    r/2 ≤ a ∨ r/2 ≤ b := by
  by_cases hx : r/2 ≤ a
  · exact Or.inl hx
  · exact Or.inr (by linarith)

theorem holderWeight (hu : u ≠ 0) :
    ((c/u-a)+a)*u = c := by field_simp; ring

theorem testExp (h : x ≤ y+z) (ht : 0 ≤ t) :
    Real.exp (t*x/2)^2 ≤ Real.exp (t*y)*Real.exp (t*z) := by
  rw [sq, ← Real.exp_add, ← Real.exp_add, Real.exp_le_exp]
  nlinarith

theorem entropyBudget {s : Finset ι} (Z I : ι → ℝ)
    (hc : ∀ i ∈ s, c*Z i ≤ I i + t) :
    c * (∑ i ∈ s, Z i) ≤ (∑ i ∈ s, I i) + s.card * t := by
  simpa only [Finset.mul_sum, Finset.sum_add_distrib, Finset.sum_const, nsmul_eq_mul]
    using Finset.sum_le_sum hc

theorem splitMarkov (ha : t*a ≤ b) (hb : t*c ≤ d) :
    t*(a+c) ≤ b+d := by linarith

theorem inverseShift :
    (a-b)^2=(b-a)^2 := by ring

/- One-sided rate comparisons -/
theorem decayingRoot (ha : 0 < a) (hs : 0 ≤ s) :
    0 < 2/(a+2+s) ∧ 2/(a+2+s) < 1 := by
  constructor
  · positivity
  · exact (div_lt_one (by positivity)).2 (by linarith)

theorem greenRoot (ha : 0 < a) (hs : 0 ≤ s) (hs2 : s^2=a*(a+4)) :
    (2/(a+2+s))^2-(a+2)*(2/(a+2+s))+1=0 := by
  have h0 : 0 < a+2+s := by linarith
  field_simp
  nlinarith

theorem returnSecond (h : 1 ≤ x) :
    x + x^2 ≤ 2*x^2 := by nlinarith

theorem firstSuccess (ht : 0 ≤ t) (he : t ≤ 1) :
    t^2 ≤ t := by nlinarith

theorem successRatio (ht : 0 < t) (hs : a^2 ≤ r*t)
    (hf : l ≤ a) (hl : 0 ≤ l) (hh : t ≤ u) (hr : 0 ≤ r) :
    l^2/u ≤ r := by
  rw [div_le_iff₀ (show 0 < u by linarith)]
  nlinarith

theorem collisionFactor (hh : 0 < h) (hp : 0 < p) :
    ((1/h)*(1/p))^2/(h*p^2) = 1/(h^3*p^4) := by
  field_simp

theorem localHellinger :
    Real.exp (-4*b*l*d) * Real.exp (-b*l*d/2) =
       Real.exp (-(9/2)*b*l*d) := by rw [← Real.exp_add]; congr 1; ring

theorem plantedRate (hd : 0 ≤ d) (hl : l*a ≤ 2)
    (hb : 20*d < b) : 9/2*l*(d*a) < b := by
  nlinarith [mul_le_mul_of_nonneg_left hl hd]

theorem fitCounts (h : m ≤ k) (hp : 0 ≤ p) :
    m*p ≤ k*p := mul_le_mul_of_nonneg_right h hp

theorem oppositeCovariance (ha : 0 < a) (hb : 0 < b)
    (hr : 0 < r) (hs : 0 < s) : 0 < 3*a*b*r/s := by positivity


/- Shared-slice curvature, raw displacement, and window transfer -/
theorem twoDimShell (hh : 1 ≤ n) :
    (2*n+1)/n^2 ≤ 3/n := by
  have hn : 0 < n := by linarith
  field_simp
  linarith

theorem separateAverage (h : x=y+z) :
    x^2 ≤ 2*y^2+2*z^2 := by
  rw [h]
  nlinarith [sq_nonneg (y-z)]

theorem blockCost {s : Finset ι} (A B : ι → ℝ)
    (ha : ∀ i ∈ s, A i ≤ u) (hb : ∀ i ∈ s, 0 ≤ B i)
    (hc : ∑ i ∈ s, B i ≤ c) (hu : 0 ≤ u) :
    (∑ i ∈ s, A i * B i) ≤ u*c := by
  calc
    _ ≤ ∑ i ∈ s, u * B i :=
      Finset.sum_le_sum fun i hi => mul_le_mul_of_nonneg_right (ha i hi) (hb i hi)
    _ ≤ _ := by rw [← Finset.mul_sum]; exact mul_le_mul_of_nonneg_left hc hu

theorem rotatedNeighbor (hd : 0 ≤ d) (ht : t ≤ 2) :
    d + (d+2*s)*t ≤ 3*d + 2*s*t := by nlinarith

theorem rawSquare (hr : 0 ≤ r) (hh : r ≤ 3*d + 2*s*t) :
    r^2 ≤ 18*d^2+8*s^2*t^2 := by
  have h : r^2 ≤ (3*d + 2*s*t)^2 := by nlinarith
  nlinarith [sq_nonneg (3*d-2*s*t)]

theorem rawComparison (hl : 1 ≤ l) (hn : 0 ≤ n)
    (hd : r ≤ 18*n+8*c*l*n) :
    n+r ≤ (19+8*c)*l*n := by
  have h : n ≤ l*n := by nlinarith
  linarith

theorem rotatedDiff (hh : x*y=1) :
    2*x-1-x^2=x*(y-1)*(x-1) := by
  linear_combination (1-x)*hh

theorem oppositeVariation (hd : 0 ≤ d)
    (he : a ≤ d*r) (hr : r ≤ 3*d+2*s*t) :
    a ≤ 3*d^2+2*d*s*t := by nlinarith

theorem discountedMixed (hs : 0 < s) :
    2*a*b ≤ s*a^2+b^2/s := by
  rw [← sub_le_iff_le_add', le_div_iff₀ hs]
  nlinarith [sq_nonneg (s*a-b)]

theorem pressureGrowth (hs : 1 ≤ s) (hn : 0 ≤ n)
    (h : z ≤ 3*n + (s*n + (c*(s^2)*n)/s)) :
    z ≤ (4+c)*s*n := by
  have hs' : 0 < s := by linarith
  have hh : c*s^2*n/s=c*s*n := by field_simp
  rw [hh] at h
  nlinarith

theorem densityComparison (h : 2*y-x-z ≤ a) :
    Real.exp y ^2 ≤ Real.exp a*Real.exp x*Real.exp z := by
  rw [sq, ← Real.exp_add, ← Real.exp_add, ← Real.exp_add, Real.exp_le_exp]
  linarith

theorem thresholdPrice (hs : 0 < s) (hc : 0 ≤ c)
    (h : b ≤ d*u/s) (hd : c*d*u ≤ l/2) : c*s*b ≤ l/2 := by
  rw [le_div_iff₀ hs] at h
  nlinarith [mul_le_mul_of_nonneg_left h hc]

theorem rawToShared (h : b ≤ c*l*a) (hr : r ≤ b) (hh : 0 < c*l) :
    r/(c*l) ≤ a := by
  rw [div_le_iff₀ hh]
  nlinarith

theorem perDirection (hl : x ≤ c*(1+a)) (hr : x ≤ c*(1+b)) :
    x ≤ c*(1+min a b) := by
  rcases le_total a b with h|h
  · rw [min_eq_left h]; exact hl
  · rw [min_eq_right h]; exact hr

theorem directionalCompensation (h : b ≤ a+d) (ht : 0 ≤ t) :
    t*b ≤ t*a+t*d := by nlinarith

theorem additivePairCost {s : Finset ι} (A B I : ι → ℝ)
    (hi : ∀ i ∈ s, A i ≤ c*(1+I i))
    (hj : ∀ i ∈ s, A i ≤ c*(1+B i)) :
    (∑ i ∈ s, A i) ≤ c * ((s.card:ℝ)+∑ i ∈ s, min (I i) (B i)) := by
  have hh := Finset.sum_le_sum fun i hi' => perDirection (hi i hi') (hj i hi')
  simpa only [← Finset.mul_sum, Finset.sum_add_distrib, Finset.sum_const, nsmul_eq_mul,
    mul_one] using hh

theorem cutTail (hs : 0 < r) (ht : t*r ≤ a) (he : x^2 ≤ t) :
    x^2 ≤ a/r := by
  rw [le_div_iff₀ hs]
  nlinarith

#print axioms squareTwoLoops
#print axioms shellCount
#print axioms shellTotal
#print axioms secondDerivativeSplit
#print axioms faceWeight
#print axioms rootMean
#print axioms halfOverlap
#print axioms capOuter
#print axioms capEnergy
#print axioms averageTwoBranches
#print axioms capSharp
#print axioms witnessSplit
#print axioms holderWeight
#print axioms testExp
#print axioms entropyBudget
#print axioms splitMarkov
#print axioms inverseShift
#print axioms decayingRoot
#print axioms greenRoot
#print axioms returnSecond
#print axioms firstSuccess
#print axioms successRatio
#print axioms collisionFactor
#print axioms localHellinger
#print axioms plantedRate
#print axioms fitCounts
#print axioms oppositeCovariance
#print axioms twoDimShell
#print axioms separateAverage
#print axioms blockCost
#print axioms rotatedNeighbor
#print axioms rawSquare
#print axioms rawComparison
#print axioms rotatedDiff
#print axioms oppositeVariation
#print axioms discountedMixed
#print axioms pressureGrowth
#print axioms densityComparison
#print axioms thresholdPrice
#print axioms rawToShared
#print axioms perDirection
#print axioms directionalCompensation
#print axioms additivePairCost
#print axioms cutTail

end Stagger285
