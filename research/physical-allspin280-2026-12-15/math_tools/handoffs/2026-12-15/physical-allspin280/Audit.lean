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
namespace Allspin280
open Finset
variable {ι : Type} {a b c d e f g l m n p q r t u v x y z : ℝ}

theorem splitU5 :
    4 * (1 - a) * a = 1 - (1-2*a)^2 := by ring

theorem crossThird (ht : t ≤ y/4) :
    y - t ≥ 3*y/4 := by linarith

theorem powerSeven : (4:ℝ) * ((2*22/7)/7)^128 < 1/512 := by norm_num

theorem haarSign : (20:ℝ) -5*6 +4*2 + a * (-10+5*3-4) = a-2 := by ring

theorem haarMargin (h : a ≤ 13/8) :
    a-2 + 94*(1/4096+2*(1/4096:ℝ)) ≤ -(2-a)/2 := by linarith

theorem coneLoss (hp : 0 < p) (he : p^3 = 512*r^2) :
    p^2/6 - 16*r^2/p ≥ 32*r^2/p := by
  field_simp
  nlinarith [sq_nonneg r]

theorem lowerYoung (hp : 0 < p) :
    (x+y)^2 ≥ (1-p)*x^2 - y^2/p := by
  rw [ge_iff_le, sub_le_iff_le_add]
  field_simp
  nlinarith [sq_nonneg (p*x+y), mul_nonneg hp.le (sq_nonneg y)]

theorem upperYoung (hp : 0 < p) (hp' : p ≤ 1) :
    (x+y)^2 ≤ (1+p)*x^2 + 2*y^2/p := by
  field_simp
  nlinarith [sq_nonneg (p*x-y),mul_nonneg (sub_nonneg.mpr hp') (sq_nonneg y)]

theorem factorLoss (hle : p ≤ 1) :
    (1-p)^3 ≥ (1+p)*(1-4*p) := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hle) (sq_nonneg p)]

theorem momentTwirl (ht : 0 ≤ t) (hs : t ≤ 2/1000) :
    t-49*t^2/12 ≥ t/2 := by nlinarith

theorem twirlSecond (h : 0 ≤ t) : 6^2*t/4096 + t ≤ 4*t/3 := by linarith

theorem twirlFourth (h : 0 ≤ t) : 6^4*t/4096 + 48*t ≤ 49*t := by linarith

theorem upperSpread (h : 0 ≤ x) (hp : 0 ≤ p) (hx : p ≤ 1)
    (hc : c ≤ x) (he : y ≤ z^2*p) :
    (1-p)*c+y ≤ x+z^2 := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hx) (sub_nonneg.mpr hc),
    mul_nonneg (sub_nonneg.mpr hx) (sq_nonneg z)]

theorem twoBridges : 2*(a^2 - b^2) ≤ 2*(a^2 - 2*b*x + x^2) := by
  nlinarith [sq_nonneg (x-b)]

theorem orderedCover (h1 : a ≤ b) (h2 : b ≤ c)
    (hc : 0 < c) (ha : 0 ≤ a) : a^2/c ≤ b := by
  rw [div_le_iff₀ hc]
  nlinarith

theorem clipSecond (h : 0 < p) (hu : p ≤ 1/8) :
    (1-p)^3/(1+p) ≤ 1 := by
  rw [div_le_iff₀ (by linarith : 0 < 1+p)]
  nlinarith [pow_nonneg h.le 3]

theorem fibStable (h : x^2=x+1) : x*(x-1)=1 := by linarith
theorem fibMix (h : x^2=x+1) : (x-1)+(x-1)^2=1 := by linarith

theorem fibGap (hh : p ≤ x) (he : y ≤ x)
    (hs : s ≥ 0) (ht : t ≥ 0) (hu : s+t=1) :
    s*p+t*y ≤ x := by
  nlinarith [mul_nonneg hs (sub_nonneg.mpr hh),
    mul_nonneg ht (sub_nonneg.mpr he),congrArg (fun z => x*z) hu]

theorem matrixSurplus : (2172926:ℝ)-56774=2116152 := by norm_num

theorem matrixLower (h : (133:ℝ)*x-40*y ≥ 2116152*d) :
    2116152*d/133 + 40*y/133 ≤ x := by linarith

theorem sumSos {I : Finset ι} (f g : ι → ℝ) (h : ∀ i ∈ I, 0 ≤ f i) :
    0 ≤ ∑ i ∈ I, f i * (g i)^2 := Finset.sum_nonneg
    (fun i hi => mul_nonneg (h i hi) (sq_nonneg _))

theorem wordTriple (hu : 9/10 ≤ u) (hv : 9/10 ≤ v)
    (hw : 9/10 ≤ p) (hu' : u ≤ 1) (hv' : v ≤ 1) (hw' : p ≤ 1) :
    9/20 ≤ p / (2*u*v) ∧ p / (2*u*v) ≤ 1 := by
  have h : 0 < 2*u*v := by
    have hu0 : 0 < u := by linarith
    have hv0 : 0 < v := by linarith
    positivity
  rw [le_div_iff₀ h,div_le_iff₀ h]
  constructor <;> nlinarith

theorem wordLower :
    (1/4:ℝ)*(11/10)^3 ≤ 9/20 := by norm_num

theorem seedOne (hs : 0 ≤ s) (hs' : s ≤ 1/100)
    (hc : 9/10 ≤ c) (ht : 0 ≤ t) :
    t ≤ 4*c*t*(1-4*s^2) := by
  have : 4*c*(1-4*s^2) ≥ 1 := by
    nlinarith [mul_nonneg (show 0 ≤ c-9/10 by linarith)
      (show 0 ≤ 1-4*s^2 by nlinarith)]
  nlinarith [mul_nonneg (sub_nonneg.mpr this) ht]

theorem seedReal : a^2-(x^2+y^2+z^2)/4 + (x^2+z^2)/2 =
    a^2+(x^2+y^2+z^2)/4 - y^2/2 := by ring

theorem propagation (hb : 0 ≤ b) (hs : 9/10 ≤ s)
    (hu : s ≤ 1) (he : b ≤ a/10) (h : a ≤ 1/10) :
    2*s*b ≤ a/5 ∧ b*a ≤ (2*s*b)/10 := by constructor <;> nlinarith


theorem tripleMix (he : x^3=x^2+x+1) (hx : 0 < x) :
    1/x+1/x^2+1/x^3=1 := by field_simp; linarith

theorem stable (he : x^3=x^2+x+1) (hx : 0 < x) :
    (a+b+c+d)-x*a=(1-x)*(a-x*b)-1/x*(b-x*c)+d := by
  field_simp
  linear_combination -b*he

theorem stableRoots (hx : 1 < x) (hy : x < 2) :
    (1-x)^2-4/x < 0 := by
  rw [sub_neg, lt_div_iff₀ (by linarith : 0 < x)]
  nlinarith [mul_nonneg (sub_nonneg.mpr hy.le) (sq_nonneg (1-x))]

theorem countMerge :
    (3*(a+b+c)-1)/2=1+(3*a-1)/2+(3*b-1)/2+(3*c-1)/2 := by ring

theorem countUpper (ha : a ≤ b) (hb : b ≤ c) : a+b+c ≤ 3*c := by linarith

theorem ratio9 (hb : b ≤ c)
    (hd : x ≤ 3*c) (he : y ≤ x+c+b) (hf : z ≤ y+x+c) :
    z ≤ 9*c := by linarith

theorem freshLower (h : e ≤ x) (he : e ≤ y) (hf : e ≤ z)
    (hc : 0 ≤ a) (hd : 0 ≤ b) (hh : 0 ≤ c) (hi : a+b+c=1) :
    e ≤ a*x+b*y+c*z := by
  nlinarith [mul_nonneg hc (sub_nonneg.mpr h), mul_nonneg hd (sub_nonneg.mpr he),
    mul_nonneg hh (sub_nonneg.mpr hf), congrArg (fun t => t*e) hi]

theorem dataFallback (hx : 0 ≤ x) (hg : y ≥ 135*z) (hk : v ≥ x/27)
    (hz : 0 ≤ z) : v*y/5 ≥ x*z := by
  nlinarith [mul_nonneg (show 0 ≤ v-x/27 by linarith) (show 0 ≤ y by linarith)]

theorem threeLength (ha : a ≤ c*t/2) (hb : b ≤ c*t/4)
    (ht : d ≤ l*t/8) (hu : r ≤ c*t) (hv : 28*c ≤ l) (hw : 0 ≤ t) :
    2*a+4*b+4*d+12*r ≤ l*t := by nlinarith

theorem orbitFirst (ha : 0 ≤ a) (h : a ≤ c) :
    c^2-a^2 ≤ 2*c*(c-a) ∧ 2*c*(c-a) ≤ 2*(c^2-a^2) := by
  constructor <;> nlinarith [sq_nonneg (c-a)]

theorem driftOrbit (hv : 0 < v) (ha : 0 ≤ a) (h : 0 < x) (hx : x ≤ v) :
    a/v ≤ a/x := (div_le_div_iff₀ hv h).mpr (by nlinarith)

theorem heatFisher (hl : 0 ≤ l) (he : x ≤ 1) : (3*l*x/4)/4 ≤ 3*l/16 := by nlinarith

theorem sinLoss (ha : a ≤ 1) (hb : 0 ≤ b) : b*(1-a) ≥ 0 :=
  mul_nonneg hb (sub_nonneg.mpr ha)

theorem powerTime (hp : 0 ≤ t) (hd : d ≤ 2)
    (he : x ≤ t*d) : x ≤ 2*t := by nlinarith

theorem densityCost (h1 : 0 ≤ a) (h2 : 0 ≤ b) (h3 : 0 < a+b) :
    (a-b)^2/(a+b) ≤ a+b := by
  rw [div_le_iff₀ h3]
  nlinarith

#print axioms splitU5
#print axioms crossThird
#print axioms powerSeven
#print axioms haarSign
#print axioms haarMargin
#print axioms coneLoss
#print axioms lowerYoung
#print axioms upperYoung
#print axioms factorLoss
#print axioms momentTwirl
#print axioms twirlSecond
#print axioms twirlFourth
#print axioms upperSpread
#print axioms twoBridges
#print axioms orderedCover
#print axioms clipSecond
#print axioms fibStable
#print axioms fibMix
#print axioms fibGap
#print axioms matrixSurplus
#print axioms matrixLower
#print axioms sumSos
#print axioms wordTriple
#print axioms wordLower
#print axioms seedOne
#print axioms seedReal
#print axioms propagation
#print axioms tripleMix
#print axioms stable
#print axioms stableRoots
#print axioms countMerge
#print axioms countUpper
#print axioms ratio9
#print axioms freshLower
#print axioms dataFallback
#print axioms threeLength
#print axioms orbitFirst
#print axioms driftOrbit
#print axioms heatFisher
#print axioms sinLoss
#print axioms powerTime
#print axioms densityCost

end Allspin280
