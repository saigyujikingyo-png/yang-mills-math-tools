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
namespace Perimeter287
open Finset
variable {ι : Type} {a b c d e f g h l m n p q r s t u v w x y z : ℝ}

/- Collision cost and overlap of path families -/
theorem edgeCauchy (h1 : a^2 ≤ b * c) (h2 : b ≤ d) (h3 : 0 ≤ c) :
    a^2 ≤ d*c := h1.trans (mul_le_mul_of_nonneg_right h2 h3)

theorem connectorPrice (ha : 0 ≤ a) (hb : a ≤ b)
    (hr : 0 < r) (hp : a ≤ 4*r^2) :
    a*(1+b/r^2) ≤ 5*b := by
  have hbn : 0 ≤ b := ha.trans hb
  have ht : a*(b/r^2) ≤ 4*b := by
    rw [← mul_div_assoc, div_le_iff₀ (by positivity : 0 < r^2)]
    nlinarith
  linarith

theorem stackPrice (hr : 0 < r) :
    r*(r+b/r^2)=r^2+b/r := by
  field_simp

theorem rootTriangle (hx : 0 ≤ x) (hy : 0 ≤ y) (hz : z^2 ≤ x^2+y^2) :
    z ≤ x+y := by nlinarith

theorem atomPow (hd : 0 < d) (ha : a ≤ 4/d) (hb : b ≤ 4/d)
    (hb' : 0 ≤ b) : a*b ≤ 16/d^2 := by
  have hh := mul_le_mul ha hb hb' (by positivity : 0 ≤ 4/d)
  have he : (4/d)*(4/d)=(16:ℝ)/d^2 := by ring
  rwa [he] at hh

theorem edgeMass (hd : 0 < d) (ha : a ≤ 16/d^2) (hb : b ≤ d)
    (hb' : 0 ≤ b) : a*b ≤ 16/d := by
  have h₁ : a*b ≤ (16/d^2)*d :=
    mul_le_mul ha hb hb' (by positivity)
  field_simp at h₁ ⊢
  linarith

theorem geometricRatio : (1:ℝ)/2 ≤ (3/4)^2 := by norm_num

theorem geometricCharge (hb : b ≤ 3*a/4) :
    a ≤ 4*(a-b) := by linarith

theorem quarterArc (hn : 0 < n) (hx : x ≤ n/4) (hy : y ≤ n/32) :
    x+y < n/2 := by linarith

theorem fanLength (hr : r ≤ b) (hb : b ≤ a/40) :
    b+4*r ≤ a/8 := by linarith

theorem fanCap (hb : 0 < b) (ha : a ≤ 40*b) (ha' : 0 ≤ a)
    (hx : x ≤ 4) : a*x/b ≤ 160 := by
  rw [div_le_iff₀ hb]
  nlinarith

theorem tiltScale (hc : 0 < c) (hs : 0 < s) :
    s^2*((2*c)/s^2)=2*c := by field_simp

theorem pathWeight (hx : 0 < x) (hy : 0 < y) :
    (x/y)*(y/x)*z=z := by field_simp

theorem pack (hu : u ≤ b) (ha : a ≤ w) (hb : 0 ≤ b)
    (hw : 0 ≤ w) (ha' : 0 ≤ a) :
    b*u*a^2 ≤ (w*b)^2 := by
  have h₀ : b*u ≤ b*b := mul_le_mul_of_nonneg_left hu hb
  have h₁ : a^2 ≤ w^2 := by nlinarith
  nlinarith [mul_le_mul h₀ h₁ (sq_nonneg _) (mul_nonneg hb hb)]

theorem heightUnit (hs : 0 < s) :
    (d*s^2*l+d^4*l)/s^2=l*(d+d^4/s^2) := by
  field_simp

theorem denseLoss (ht : 1 ≤ t) (hv : 1 ≤ v) :
    (2*t+1)*(2*v+1) ≤ 9*t*v := by nlinarith

/- O2–4, LD2–3 -/
theorem intersectionWeight (hb : a ≤ b/2) (hc : c ≤ b/2) :
    a+c ≤ b := by linarith

theorem convolutionLoss (h1 : x-y ≥ c*z) (h2 : a ≤ z) (hc : 0 ≤ c) :
    y ≤ x-c*a := by nlinarith

theorem dispatch (hn : 0 < n) :
    d/n+(n-d)/n=1 := by field_simp; ring

theorem chargeClip (hb : b ≤ a) (hc : a ≤ c) :
    b ≤ c := hb.trans hc

theorem scaleCancellation (hb : 0 < b) :
    6*c*b*((x/b)^2/2)=3*c*x^2/b := by
  field_simp
  ring

theorem shiftBound (hb : 0 < b) (hc : 0 ≤ c) (hh : 1-y ≤ (x/b)^2/2) :
    6*c*b*(1-y) ≤ 3*c*x^2/b := by
  rw [← scaleCancellation (c:=c) (x:=x) hb]
  exact mul_le_mul_of_nonneg_left hh (by positivity)

theorem halveMidpoint (ha : 0 ≤ a) (hh : b^2 ≤ a*c) (hc : c ≤ a) :
    b^2 ≤ a^2 := by nlinarith

theorem densityLift (hc : 0 < c) (he : 0 ≤ e)
    (ht : d^2 ≤ e*t) (hu : t ≤ c) :
    d^2/c ≤ e := by
  rw [div_le_iff₀ hc]
  nlinarith

theorem powerScale :
    b^3*(b^3*d^2)=(b^3*d)^2 := by ring

theorem ballGrowth (hx : x ≤ y+z) (hx' : 0 ≤ x) :
    x^2 ≤ 2*(y^2+z^2) := by
  have hy : x^2 ≤ (y+z)^2 := by nlinarith
  nlinarith [sq_nonneg (y-z)]

theorem secondaryTail (hx : x ≤ y+1) (hx' : 0 ≤ x) :
    x^2/2-1 ≤ y^2 := by
  linarith [ballGrowth hx hx']

theorem dyadicLog (hx : 0 ≤ x) :
    Real.log (1+x) ≤ x := by
  linarith [Real.log_le_sub_one_of_pos (by linarith : 0 < 1+x)]

/- Batch B1–8 -/
theorem quad (a b c d : ℝ) :
    (a+b+c+d)^2 ≤ 4*(a^2+b^2+c^2+d^2) := by
  nlinarith [sq_nonneg (a-b),sq_nonneg (a-c),sq_nonneg (a-d),
    sq_nonneg (b-c),sq_nonneg (b-d),sq_nonneg (c-d)]

theorem secondFace (ha : a ≤ 4*x) (hb : x ≤ 6*y) :
    a/2 ≤ 12*y := by linarith

theorem normedShift (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hx : x^2 ≤ a*b) (hy : y^2 ≤ b*c) :
    (x*y)^2 ≤ b^2*(a*c) := by
  have hh := mul_le_mul hx hy (sq_nonneg y) (mul_nonneg ha hb)
  nlinarith

theorem weightLift (hh : x^2 ≤ a*b) (ha : a ≤ c)
    (hb : 0 ≤ b) :
    (v*x)^2 ≤ v^2*c*b := by
  have h₁ : x^2 ≤ c*b := hh.trans (mul_le_mul_of_nonneg_right ha hb)
  nlinarith [mul_le_mul_of_nonneg_left h₁ (sq_nonneg v)]

theorem additionSquare (a b : ℝ) : (a+b)^2 ≤ 2*a^2+2*b^2 := by
  nlinarith [sq_nonneg (a-b)]

theorem manyDistance {I : Finset ι} (A B : ι → ℝ) :
    ∑ i ∈ I, (A i+B i)^2 ≤ 2*∑ i ∈ I, (A i)^2 + 2*∑ i ∈ I, (B i)^2 := by
  rw [Finset.mul_sum,Finset.mul_sum,← Finset.sum_add_distrib]
  exact Finset.sum_le_sum (fun i _ => additionSquare (A i) (B i))

theorem conditionalArea {I : Finset ι} (f : ι → ℝ)
    (hf : ∀ i ∈ I, f i ≤ x) :
    ∑ i ∈ I, f i ≤ I.card*x := by
  have h := Finset.sum_le_sum hf
  simpa using h

theorem volumeCharge (ha : 0 < a) (hb : 0 < b) :
    Real.log (a/b) = Real.log a - Real.log b :=
  Real.log_div ha.ne' hb.ne'

theorem angularFloor
    (ht : x^2/2-1 ≤ y) (hc : 0 ≤ c) :
    -c*y ≤ c-c*x^2/2 := by nlinarith

theorem inverseCube (hs : 0 < s) : s^3*(c/s^3)=c := by field_simp

theorem reportCost (ha : x ≤ y) (hj : y-z ≤ c) :
    x-z ≤ c := by linarith

theorem reportSplit :
    (x-y)+(y-z)=x-z := by ring

theorem tailPacking (hb : b ≤ 4*(1+v)) (hv : 0 ≤ v) :
    b/(1+v) ≤ 4 := by
  exact (div_le_iff₀ (by positivity : 0 < 1+v)).mpr hb

theorem integralMargin (hx : 4*(v+1) ≤ x) :
    x/2 ≤ x-2*(v+1) := by linarith

theorem shortMoment :
    min 1 r ≤ 1 := min_le_left _ _

theorem disjointBound (ha : a ≤ b*c) (hb : b ≤ d) (hc : 0 ≤ c) :
    a ≤ d*c := le_trans ha (mul_le_mul_of_nonneg_right hb hc)

#print axioms edgeCauchy
#print axioms connectorPrice
#print axioms stackPrice
#print axioms rootTriangle
#print axioms atomPow
#print axioms edgeMass
#print axioms geometricRatio
#print axioms geometricCharge
#print axioms quarterArc
#print axioms fanLength
#print axioms fanCap
#print axioms tiltScale
#print axioms pathWeight
#print axioms pack
#print axioms heightUnit
#print axioms denseLoss
#print axioms intersectionWeight
#print axioms convolutionLoss
#print axioms dispatch
#print axioms chargeClip
#print axioms scaleCancellation
#print axioms shiftBound
#print axioms halveMidpoint
#print axioms densityLift
#print axioms powerScale
#print axioms ballGrowth
#print axioms secondaryTail
#print axioms dyadicLog
#print axioms quad
#print axioms secondFace
#print axioms normedShift
#print axioms weightLift
#print axioms additionSquare
#print axioms manyDistance
#print axioms conditionalArea
#print axioms volumeCharge
#print axioms angularFloor
#print axioms inverseCube
#print axioms reportCost
#print axioms reportSplit
#print axioms tailPacking
#print axioms integralMargin
#print axioms shortMoment
#print axioms disjointBound

end Perimeter287
