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
namespace Fourpath286
open Finset
variable {ι : Type} {a b c d e f g h l m n p q r s t u v w x y z : ℝ}

/- GP1–3 -/
theorem ballMap (hr : 0 ≤ r) : 4*r/(1+r)^2 ≤ 1 := by
  rw [div_le_iff₀ (by positivity : 0 < (1+r)^2)]
  nlinarith [sq_nonneg (1-r)]

theorem ballIdentity (hr : 0 ≤ r) :
    1-2*x/(1+r) = (r+1-2*x)/(1+r) := by
  have hd : 0 < 1+r := by positivity
  field_simp
  ring

theorem derivativeUpper (hr : 0 ≤ r) : 2*(1-r)/(1+r)^2 ≤ 2 := by
  rw [div_le_iff₀ (by positivity : 0 < (1+r)^2)]
  nlinarith

theorem derivativeLower (hr : 0 ≤ r) : -2 ≤ 2*(1-r)/(1+r)^2 := by
  rw [le_div_iff₀ (by positivity : 0 < (1+r)^2)]
  nlinarith

theorem tangentUpper (hr : 0 ≤ r) : 2/(1+r) ≤ 2 := by
  rw [div_le_iff₀ (by positivity : 0 < 1+r)]
  linarith

theorem meanCost (hs : 0 ≤ s)
    (ha : 1-x ≤ s/(1+r)) (hr : 0 ≤ r) (ht : s ≤ 4/b) : 1-4/b ≤ x := by
  have hh : s/(1+r) ≤ s := (div_le_iff₀ (by positivity : 0 < 1+r)).2 (by nlinarith)
  linarith

theorem bernoulliStep (hs : 0 ≤ s) (hx' : x ≤ 1)
    (hay : 1-s*x ≤ y) : 1-(s+1)*x ≤ y*(1-x) := by
  have hd := mul_le_mul_of_nonneg_right hay (sub_nonneg.mpr hx')
  nlinarith [mul_nonneg hs (sq_nonneg x)]

theorem lengthCap (hb : 0 < b) (hh : h ≤ b/8) :
    1/2 ≤ 1-h*(4/b) := by
  field_simp
  linarith

theorem inverseFactor (hx : 1/2 ≤ x) : 2/x ≤ 4 := by
  rw [div_le_iff₀ (by linarith : 0 < x)]
  linarith

theorem productLip (ha : a^2 ≤ 16*h)
    (hxy : x^2 ≤ a^2*y^2) : x^2 ≤ 16*h*y^2 :=
  le_trans hxy (mul_le_mul_of_nonneg_right ha (sq_nonneg _))

/- GP4–6 -/
theorem gaussianGram : (x+y)^2/2-x^2-y^2 = -(x-y)^2/2 := by ring
theorem oppositeShift : (x-y-b)/2+(a+x-y)/2=x-y+(a-b)/2 := by ring
theorem equalShift : (x-y-b)/2+(y-x-a)/2= -(b+a)/2 := by ring
theorem fourExponent : 16*x/8=2*x := by ring

theorem gramThreshold (hc : 0 < c) (hd : 0 ≤ d) (hg : g ≤ 1/(8*c)) :
    2*c*(g*d) ≤ d/4 := by
  have h₁ := (le_div_iff₀ (by positivity : 0 < 8*c)).mp hg
  nlinarith [mul_le_mul_of_nonneg_right h₁ hd]

theorem longBound (hb : 0 ≤ b) (hn : 1 ≤ n) (hh : 0 < h) (hh' : b ≤ 8*h)
    (hy : y ≤ 4) : b*y/(n*h) ≤ 32 := by
  have hn' : 0 < n := by linarith
  rw [div_le_iff₀ (by positivity : 0 < n*h)]
  nlinarith

theorem tailCharge (hc : 0 < c) (hx : x ≤ 1/(8*c)) :
    32*x ≤ 4/c := by
  field_simp at hx ⊢
  linarith

theorem thinFactor (t : ℝ) : (1-t)+4*t ≤ Real.exp (3*t) := by
  linarith [Real.add_one_le_exp (3*t)]

theorem sumRatio {I : Finset ι} (A B : ι → ℝ)
    (hA : ∀ i ∈ I, A i ≤ b*B i) :
    ∑ i ∈ I, A i ≤ b * ∑ i ∈ I, B i := by
  rw [Finset.mul_sum]
  exact Finset.sum_le_sum hA

/- GS1–3 -/
theorem incidence (hw : 0 < w) : (b*w+2*w^3)/w^2=b/w+2*w := by
  field_simp

theorem detourCost (hw : 0 < w) (hb : b ≤ w^2) :
    2*w+b/w ≤ 3*w := by
  have hd : b/w ≤ w := (div_le_iff₀ hw).mpr (by linarith)
  linarith

theorem groupedExponent : r^3*(s^2*l+r^5*l)=l*(r^3*s^2+r^8) := by ring

theorem groupUnits (hs : 0 < s) :
    (l*(r^3*s^2+r^8))/s^2=l*(r^3+r^8/s^2) := by
  field_simp

theorem threeAreas :
    (a+b+c)^2 ≤ 3*(a^2+b^2+c^2) := by
  nlinarith [sq_nonneg (a-b),sq_nonneg (b-c),sq_nonneg (c-a)]

theorem dyadicSplit (ha : 0 ≤ a) (hb : 0 ≤ b) (hh : h^2 ≤ a^2+b^2) :
    h ≤ a+b := by nlinarith

theorem sumDyadic (h : 0 ≤ a) (hr : r ≤ 6/7) :
    a ≤ 7*(a-a*r) := by nlinarith

theorem nodeRatio : (1:ℝ)/2 < (6/7)^4 := by norm_num

/- GS4–7 -/
theorem intervalCost (hm : 0 < m) (hu : u ≤ 4*m) (hb : 0 ≤ b) :
    b*u/m ≤ 4*b := by
  rw [div_le_iff₀ hm]
  nlinarith

theorem disjointCost (hl : 0 ≤ l) (hb : b ≤ s)
    (hm : m ≤ 2*s) : l*m + b*l ≤ 3*l*s := by nlinarith

theorem stackCost (hb : 0 ≤ b) (ht : t ≤ 3*l*s) :
    4*b*t ≤ 12*l*b*s := by nlinarith

theorem terminalCost (hs : 0 < s) :
    ((s/64)*s)/(s/64)^2=64 := by
  field_simp

theorem nearComparison : (x-y)^2 ≤ 2*(x^2+y^2) := by
  nlinarith [sq_nonneg (x+y)]

theorem derivativePrice (hc : c ≤ a) (hh : h ≤ b) (hp : 0 ≤ p) :
    p*(c+h) ≤ p*(a+b) := by nlinarith

theorem clipGain (hs : 0 < s) (hr : 0 < r) :
    (s/r)^6/s^2 = (s/r)^4/r^2 := by
  field_simp

theorem shellStack (hn : 0 ≤ n) (hj : 0 ≤ x) (hi : x ≤ n) :
    (1+x)*(1+n-x) ≤ (1+n)^2 := by nlinarith

theorem cubeBudget {I : Finset ι} (A : ι → ℝ)
    (hs : (I.card:ℝ) ≤ l) (ha : ∀ i ∈ I, A i ≤ l^2) :
    ∑ i ∈ I, A i ≤ l^3 := by
  have t := sumRatio A (fun _ => (1:ℝ)) (b:=l^2) (I:=I) (by simpa using ha)
  simp only [Finset.sum_const, nsmul_eq_mul] at t
  nlinarith [mul_le_mul_of_nonneg_right hs (sq_nonneg l)]

/- GS8–10 -/
theorem priceNormalise (hb : 0 < b) (hr : 0 < r) (hl : 0 < l) :
    b/(b/(l^3+b/r^2))=l^3+b/r^2 := by
  field_simp

theorem capEnergy (hb : 0 < b) (hr : 0 < r) (hl : 0 < l) (hc : 0 ≤ c)
    (he : b*e ≤ c*(b/(l^3+b/r^2))) : e ≤ c/l^3 := by
  have h' : e ≤ c/(l^3+b/r^2) := by
    apply le_of_mul_le_mul_left _ hb
    rw [mul_div_assoc']
    rw [mul_comm b c, mul_div_assoc]
    exact he
  exact le_trans h' (div_le_div_of_nonneg_left hc (by positivity) (by
    exact le_add_of_nonneg_right (by positivity)))

theorem secondDifference (ha : x+z-2*y ≤ c) :
    y ≥ (x+z)/2-c/2 := by linarith

theorem clipProbability (ht : 1 ≤ t) (x : ℝ) :
    min 1 (t*x) ≤ t * min 1 x := by
  by_cases h : x ≤ 1
  · rw [min_eq_right h]
    exact min_le_right _ _
  · rw [min_eq_left (by linarith : 1 ≤ x), mul_one]
    exact (min_le_left _ _).trans ht

theorem capRatio (hb : 0 < b) (hl : 0 < l) (hu : u ≤ l^3) (hu' : 0 ≤ u) :
    b/(2*l^3) ≤ b/(l^3+u) := by
  exact div_le_div_of_nonneg_left hb.le (by positivity) (by linarith)

#print axioms ballMap
#print axioms ballIdentity
#print axioms derivativeUpper
#print axioms derivativeLower
#print axioms tangentUpper
#print axioms meanCost
#print axioms bernoulliStep
#print axioms lengthCap
#print axioms inverseFactor
#print axioms productLip
#print axioms gaussianGram
#print axioms oppositeShift
#print axioms equalShift
#print axioms fourExponent
#print axioms gramThreshold
#print axioms longBound
#print axioms tailCharge
#print axioms thinFactor
#print axioms sumRatio
#print axioms incidence
#print axioms detourCost
#print axioms groupedExponent
#print axioms groupUnits
#print axioms threeAreas
#print axioms dyadicSplit
#print axioms sumDyadic
#print axioms nodeRatio
#print axioms intervalCost
#print axioms disjointCost
#print axioms stackCost
#print axioms terminalCost
#print axioms nearComparison
#print axioms derivativePrice
#print axioms clipGain
#print axioms shellStack
#print axioms cubeBudget
#print axioms priceNormalise
#print axioms capEnergy
#print axioms secondDifference
#print axioms clipProbability
#print axioms capRatio

end Fourpath286
