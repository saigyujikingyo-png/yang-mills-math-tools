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
namespace Slits259

/- No model of the Wilson integrals in this file. -/


variable {a b c d e f g h i j k l m n p q r s t u v w x y z : ℝ}




/- Finite algebra of the wall and changing the report law. -/

theorem closeSeam (hF : f = u + v - w) : f + w = u + v := by linarith

theorem seamDefect (hF : f = u + v - w) (hK : 0 ≤ f) (hw : 0 ≤ w) :
    -v ≤ u := by linarith

theorem chainKL (h : f = d + a + b) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    d ≤ f := by linarith

theorem reportSource (h : t = f + a + b - c - d) (hc : 0 ≤ c) (hd : 0 ≤ d) :
    t ≤ f + a + b := by linarith

theorem singleReport (hn : 1 ≤ n) (ha : 0 ≤ a) (hb : b ≤ n * (d-a)) :
    a + b ≤ n*d := by nlinarith

theorem conditionalKL (hu : u = f + m) (hz : z + p + r = u) (hp : 0 ≤ p) (hr : 0 ≤ r) :
    z ≤ f + m := by linarith

theorem exactDisclosure (h : d = s + j + r) (ht : r = x + y + z) :
    d = s + j + x + y + z := by linarith

theorem rawMomentFactor (hu : u = f + w - v) (ht : t = f - x - y - z) :
    t-u = v-w-x-y-z := by linarith

theorem mergedMarginal (hg : 0 < g) (hp : 0 < p) (hq : 0 < q) :
    p * (q / p) * (g / q) = g := by
  field_simp

theorem openPairMass (ha : a ≠ 0) (hb : b ≠ 0) :
    a * (b/a) * (c/b) = c := by
  field_simp

theorem rawMomentTwo (ha : 0 ≤ a) (hb : 0 ≤ b) :
    2 * Real.sqrt (a*b) ≤ a + b := by
  have ha' := Real.sq_sqrt ha
  have hb' := Real.sq_sqrt hb
  rw [Real.sqrt_mul ha]
  nlinarith [sq_nonneg (Real.sqrt a - Real.sqrt b)]

theorem splitPair (hw : w = (a + b) - (c + d))
    (hx : x = a - c) (hy : y = b - d) : w = x + y := by linarith

theorem refineMonotone (h : y-x = a+b) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    x ≤ y := by linarith

theorem telescopeSeam (h0 : f = a + v - w) (h1 : g = b + x - y) :
    g - f = b - a + (x-y) - (v-w) := by linarith

theorem terminalBudget (h : a = f - b) (hB : -v ≤ b) :
    a ≤ f + v := by linarith

theorem fullChain (hu : m = f - a) (he : u = f + b - c) :
    u = a + m + b - c := by linarith

theorem fullChainCost (hu : m = f - a) (he : u = f + b - c)
    (hd : d ≤ u) : d + c ≤ a + m + b := by linarith

theorem negativeMass (hX : x = y-z) (hy : y ≤ n) (hz : -z ≤ p) :
    x ≤ n + p := by linarith

theorem entropyShift (h : e = n * (x-y) - f) :
    e + f + n*y = n*x := by linear_combination h

theorem threeLengths (h : e = 4*(x-y) - f) (hl : d + w ≤ e+v) :
    d + w + f + 4*y ≤ 4*x + v := by linarith

theorem shortIncrement (hj : j ≤ r) :
    (n : ℝ) * min r (max (j-r) 0) - j = -j ∨ r < 0 := by
  by_cases hr : 0 ≤ r
  · left
    rw [max_eq_right (by linarith : j-r ≤ 0), min_eq_right hr]
    ring
  · exact Or.inr (lt_of_not_ge hr)

theorem longIncrement (hr : 0 < r) (hj : 2*r ≤ j) :
    n/r * min r (max (j-r) 0) - j = n-j := by
  rw [max_eq_left (by linarith : 0 ≤ j-r), min_eq_left (by linarith : r ≤ j-r)]
  field_simp

theorem rampIdentity (hr : 0 < r) :
    min r (max (j-r) 0) / r = min 1 (max (j/r-1) 0) := by
  rw [← min_div_div_right hr.le, ← max_div_div_right hr.le, div_self hr.ne', zero_div, sub_div,
    div_self hr.ne']

theorem rampOrder (hr : 0 < r) (ht : r ≤ t) (hj : 0 ≤ j) :
    min r (max (j-r) 0) / r ≥ min t (max (j-t) 0) / t := by
  rw [rampIdentity hr, rampIdentity (hr.trans_le ht)]
  exact min_le_min le_rfl (max_le_max (sub_le_sub_right (div_le_div_of_nonneg_left hj hr ht) _) le_rfl)

theorem defectOrder (hr : 0 < r) (ht : r ≤ t) (hj : 0 ≤ j) (hn : 0 ≤ n) :
    n / r * min r (max (j-r) 0) - j ≥ n / t * min t (max (j-t) 0) - j := by
  have h := mul_le_mul_of_nonneg_left (rampOrder hr ht hj) hn
  rw [div_mul_eq_mul_div, div_mul_eq_mul_div, ← mul_div_assoc, ← mul_div_assoc] at *
  linarith

theorem fourSeam (hf : f = a+b) (hu : f = u + v - w) :
    u = a+b+w-v := by linarith

theorem allPhases (hh : 0 < h) (hs : y ≤ a + b) (hw : h*d ≤ y) :
    d ≤ (a+b)/h := by
  exact (le_div_iff₀ hh).mpr (by linarith)

theorem allPhasesProb (hh : 0 < h) (hs : h*(p-q) ≤ a+b) :
    p-(a+b)/h ≤ q := by
  have t := allPhases (a:=a) (b:=b) hh (le_refl (a+b)) hs
  linarith

theorem cliqueLoss (hv : a+b ≤ 1) (hrest : c ≤ n-2) :
    1 ≤ n-(a+b+c) := by linarith

theorem noEdge (hp : a ≤ z*p) (hn : z*p < 1) (h : 1 ≤ a) :
    False := by linarith

theorem coarseBound (hu : f = u+v-w) (hf : f ≤ a)
    (hw : w ≤ b) (hv : 0 ≤ v) : u ≤ a+b := by linarith

theorem tightScore (hp : x ≤ y+e) (hy : y ≤ u) :
    x ≤ u+e := by linarith

theorem modularMarginal : (x+(1-x)*m)+(m-1)*x = m := by ring

theorem copyStep (hm : 0 < m) (h : m*r = 1+(m-1)*t) :
    m*((1-x+x/m)*r+x/m*(1-r)) = 1+(m-1)*t*(1-x) := by
  field_simp
  linear_combination (1-x)*h

#print axioms closeSeam
#print axioms seamDefect
#print axioms chainKL
#print axioms reportSource
#print axioms singleReport
#print axioms conditionalKL
#print axioms exactDisclosure
#print axioms rawMomentFactor
#print axioms mergedMarginal
#print axioms openPairMass
#print axioms rawMomentTwo
#print axioms splitPair
#print axioms refineMonotone
#print axioms telescopeSeam
#print axioms terminalBudget
#print axioms fullChain
#print axioms fullChainCost
#print axioms negativeMass
#print axioms entropyShift
#print axioms threeLengths
#print axioms shortIncrement
#print axioms longIncrement
#print axioms rampIdentity
#print axioms rampOrder
#print axioms defectOrder
#print axioms fourSeam
#print axioms allPhases
#print axioms allPhasesProb
#print axioms cliqueLoss
#print axioms noEdge
#print axioms coarseBound
#print axioms tightScore
#print axioms modularMarginal
#print axioms copyStep

end Slits259
