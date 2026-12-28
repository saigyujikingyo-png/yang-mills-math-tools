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
namespace Echo261

/- No model of the Wilson integrals in this file. -/


variable {a b c d e f g h i j k l m n p q r s t u v w x y z : ℝ}



theorem armMass (h : x+y=z) (hx : 0 ≤ x) : y ≤ z := by linarith

theorem pairedMask (h1 : x+y=1) (h2 : a+b=1) :
    1-(x*b+y*a+x*a)=y*b := by
  linear_combination -(a+b)*h1 - h2

theorem squareLoss (hf : f = y^2) (hp : p = x^2)
    (h : p ≤ e+x*y) : p ≤ 2*e+f := by nlinarith [sq_nonneg (x-y)]

theorem finiteSlit (hf : f = x^2) (hm : m = y^2)
    (h : m ≤ r*d+x*y) (hs : 0 ≤ r) (hd : d ≤ e) :
    m ≤ f + 2*r*e := by
  nlinarith [mul_le_mul_of_nonneg_left hd hs, sq_nonneg (x-y)]

theorem crossSigns (x y z a b c : ℝ) :
    x+y+z+2*a-2*b-2*c-(x+y-z) = 2*(a-b-c+z) := by ring

theorem onlyOneCharge (hf : p ≤ g+2*r*s) (hu : g-u=2*d)
    (hd : |d| ≤ b) : p ≤ u+2*b+2*r*s := by
  linarith [(le_trans (le_abs_self d) hd)]

theorem bothEmpty (hp : 0 ≤ x) (hq : x ≤ 1) (hh : 0 ≤ y) (hy : y ≤ 1) :
    0 ≤ (1-x)*(1-y) ∧ (1-x)*(1-y) ≤ 1 := by
  constructor
  · exact mul_nonneg (by linarith) (by linarith)
  · nlinarith [mul_nonneg hp (sub_nonneg.mpr hy)]

theorem cauchyTwo (x y : ℝ) : 2*x*y ≤ x^2+y^2 := by
  nlinarith [sq_nonneg (x-y)]

theorem dyadicStep (h : x^2 = 2) (hp : 0 ≤ x) : x*(5+x)<10 := by
  have : x < 8/5 := by nlinarith
  nlinarith

theorem dyadicFactor (h : x^2=2) (hp : 0 ≤ x) : x/(1-x/2)<5 := by
  have hx : x < 10/7 := by nlinarith
  rw [div_lt_iff₀ (show 0<1-x/2 by linarith)]
  linarith

theorem dyadicRank (hv : 0 < v) (hz : v*x ≤ 2*y^2) :
    x ≤ 2*y^2/v := by
  rw [le_div_iff₀ hv]
  nlinarith

theorem prefixEnergy (hs : 0 ≤ s) (hat : a ≤ s)
    (ht : t ≤ c) (hw : 0 ≤ t) (hl : z ≤ a*t) : z ≤ s*c := by
  nlinarith [mul_le_mul_of_nonneg_right hat hw, mul_le_mul_of_nonneg_left ht hs]

theorem finiteBudget (hp : 0 < n) (hm : n*m ≤ a+q) :
    m ≤ a/n+q/n := by
  rw [← add_div,le_div_iff₀ hp]
  nlinarith

theorem mirrorDistance (ha : a*z=x) (hb : b*z=y) (hz : 0<z) :
    2*a-b = 1-(z+y-2*x)/z := by
  field_simp
  nlinarith

theorem mirrorCross (hb : b ≥ a^2) : 2*a-b ≤ 1-(1-a)^2 := by linarith

theorem mirrorLower (ht : t ≤ 2*a-b) (hb : a^2 ≤ b) :
    1 - Real.sqrt (1-t) ≤ a := by
  have e : (1-a)^2 ≤ 1-t := by nlinarith
  have g := Real.sqrt_le_sqrt e
  rw [Real.sqrt_sq_eq_abs] at g
  linarith [le_abs_self (1-a)]

theorem mirrorBoth (ht : t ≤ 2*a-b) (hb : a^2 ≤ b) (hh : 0 ≤ t) :
    (1 - Real.sqrt (1-t))^2 ≤ b := by
  have e := mirrorLower ht hb
  have v : Real.sqrt (1-t) ≤ 1 := by
    simpa using Real.sqrt_le_sqrt (show 1-t ≤ 1 by linarith)
  nlinarith

theorem mirrorUpper (ht : t ≤ 2*a-b) (hb : a^2 ≤ b) :
    a ≤ 1 + Real.sqrt (1-t) := by
  have e := Real.sqrt_le_sqrt (show (a-1)^2 ≤ 1-t by nlinarith)
  rw [Real.sqrt_sq_eq_abs] at e
  linarith [le_abs_self (a-1)]

theorem discreteJensen (hm : m = (a+b)/2) : m^2 ≤ (a^2+b^2)/2 := by
  rw [hm]; nlinarith [sq_nonneg (a-b)]

theorem weightSlack (ha : 0 ≤ a) (hb : a ≤ b) (hc : 0 ≤ c)
    (hd : c ≤ d) : (a*c)^2 ≤ (b*d)^2 := by
  have h := mul_le_mul hb hd hc (by linarith)
  nlinarith [mul_nonneg ha hc]

theorem geoHead {j : ℕ} (hx : 0 ≤ x) (hy : x ≤ 1) :
    0 ≤ (1-x)^j ∧ (1-x)^j ≤ 1 := by
  exact ⟨pow_nonneg (by linarith) _, pow_le_one₀ (by linarith) (by linarith)⟩

theorem geoCut (j : ℕ) (hx : 0 ≤ x) (hy : x ≤ 1) :
    1-(1-x)^j ≤ j*x := by
  induction j with
  | zero => simp
  | succ j ih =>
      have h := (geoHead (j := j) hx hy).2
      rw [pow_succ,Nat.cast_succ]
      nlinarith [mul_le_mul_of_nonneg_right h hx]

theorem headPrice (j : ℕ) (hx : 0 ≤ x) (hy : x ≤ 1) :
    (j+1:ℝ)*x*(1-x)^j ≤ 1-(1-x)^(j+1) := by
  induction j with
  | zero => simp
  | succ j ih =>
      have h := (geoHead (j := j) hx hy).1
      rw [Nat.cast_succ,pow_succ _ (j+1),pow_succ _ j]
      rw [pow_succ] at ih
      nlinarith [mul_nonneg (mul_nonneg (show 0 ≤ (j:ℝ)+1 by positivity)
                  (sq_nonneg x)) h]

theorem tailWeight (h1 : 0 ≤ x) (h3 : s ≤ b) (h4 : 0 ≤ s) :
    x*s^2 ≤ x*b^2 := by
  apply mul_le_mul_of_nonneg_left _ h1
  nlinarith

theorem stripSum (hm : k ≤ m+e) (hn : n ≤ p+f) (hb : e ≤ g) : k+n ≤ m+p+g+f := by linarith

theorem approxTrace (hp : 0 < r)
    (h1 : x^2 ≤ s) (h2 : r*y^2 ≤ 1) : (x*y)^2 ≤ s/r := by
  rw [le_div_iff₀ hp]
  nlinarith [mul_le_mul_of_nonneg_left h2 (sq_nonneg x)]

theorem finiteChoice (h : a*b ≤ e)
    (hc : c ≤ d) (hy : d ≤ a*b) : c ≤ e := by linarith

theorem sumSupport (h : s^2 ≤ a*b) (hh : s=a) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    a ≤ b := by
  by_contra hf
  have p : 0 < a := by linarith
  nlinarith [mul_lt_mul_of_pos_left (show b<a by linarith) p]

theorem epsilonEnvelope (h1 : y ≤ x+e) (h2 : x ≤ y+e) :
    |x-y| ≤ e := by
  apply abs_le.mpr
  constructor <;> linarith

theorem variation (hu : |x-y| ≤ e) (hi : |s| ≤ q)
    (ht : 2*(x-s)-y ≤ t) : y ≤ t+2*e+2*q := by
  linarith [(abs_le.mp hu).1,(abs_le.mp hi).2]

theorem selectorDominance (ha : a ≤ v) (hv : v ≤ t) (ht : t ≤ p)
    (hu : p ≤ a) : a=v ∧ v=t ∧ t=p := by
  constructor
  · linarith
  constructor <;> linarith

theorem overlapProjection (h1 : a ≤ b) (h2 : a^2 ≤ x)
    (h3 : y ≤ 2*a-x) : y ≤ 2*b-a^2 := by linarith

theorem twoClosures (x y : ℝ) : 1-(x+y-x*y) = (1-x)*(1-y) := by ring

theorem weightOfAtoms (h : a+b+c+d=1) (he : x=c+d) (hf : y=b+d) :
    x+y-d=1-a := by linarith

#print axioms armMass
#print axioms pairedMask
#print axioms squareLoss
#print axioms finiteSlit
#print axioms crossSigns
#print axioms onlyOneCharge
#print axioms bothEmpty
#print axioms cauchyTwo
#print axioms dyadicStep
#print axioms dyadicFactor
#print axioms dyadicRank
#print axioms prefixEnergy
#print axioms finiteBudget
#print axioms mirrorDistance
#print axioms mirrorCross
#print axioms mirrorLower
#print axioms mirrorBoth
#print axioms mirrorUpper
#print axioms discreteJensen
#print axioms weightSlack
#print axioms geoHead
#print axioms geoCut
#print axioms headPrice
#print axioms tailWeight
#print axioms stripSum
#print axioms approxTrace
#print axioms finiteChoice
#print axioms sumSupport
#print axioms epsilonEnvelope
#print axioms variation
#print axioms selectorDominance
#print axioms overlapProjection
#print axioms twoClosures
#print axioms weightOfAtoms

end Echo261
