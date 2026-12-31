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
namespace Groupword303
open Real

/- G3--G7. Pin multipliers after projection. -/
theorem qRange (a : ℝ) (ha : 0 ≤ a) (hu : a ≤ 1/4) :
    1/4 ≤ 1-12*a^2 ∧ 1-12*a^2 ≤ 1 := by
  constructor <;> nlinarith

theorem oneTrivial (a : ℝ) (ha : 0 ≤ a) (hu : a ≤ 1/4) :
    1-3*a ≤ 1-12*a^2 := by nlinarith

theorem equalBranch (a y : ℝ) (hy : y ≤ 1/4) :
    1-16*a^2*(1-y) ≤ 1-12*a^2 := by
  nlinarith [mul_nonneg (sq_nonneg a) (sub_nonneg.mpr hy)]

theorem neighborOne (a y : ℝ) (hy : y ≤ 1/3) :
    1-4*a+5*a/2*(1-4*a*(1-y)) ≤ 1-3*a/2-20*a^2/3 := by
  nlinarith [mul_nonneg (sq_nonneg a) (sub_nonneg.mpr hy)]

theorem neighborBound (a : ℝ) (ha : 0 ≤ a) (hu : a ≤ 1/4) :
    1-3*a/2-20*a^2/3 ≤ 1-12*a^2 := by nlinarith

theorem pinSquare (a : ℝ) (ha : 0 ≤ a) : 1-3*a ≤ (1-3*a/2)^2 := by
  nlinarith

theorem finger (x : ℝ) (hx : 4 ≤ x) :
    8*(1+x/32) ≤ x^2 := by nlinarith

theorem middleTail (x : ℝ) (hx : 0 ≤ x) (hu : x ≤ 4) :
    x/32 ≤ 3*x/(64+6*x) := by
  apply (le_div_iff₀ (by positivity : 0 < 64+6*x)).mpr
  nlinarith

theorem nonTrivTail (a x : ℝ) (h : x ≤ 1/9) :
    1-16*a^2*(1-x) ≤ 1-128*a^2/9 := by
  nlinarith [mul_nonneg (sq_nonneg a) (sub_nonneg.mpr h)]

theorem exponent (a : ℝ) : 128*a^2/9=32/27*(12*a^2) := by ring

/- F3--F7, P2--P7. Output losses and truncation. -/
theorem lossRearrange (r x y : ℝ) (he : (1+r)^2*y ≤ x) :
    (2*r+r^2)*y ≤ x-y := by linarith

theorem lossSlope (a L y : ℝ) (h : 0 ≤ y) :
    a^2*L/16*y ≤ (2*(a^2*L/32)+(a^2*L/32)^2)*y := by
  nlinarith [mul_nonneg (sq_nonneg (a^2*L/32)) h]

theorem twoPoints (x y : ℝ) : (x+y)^2 ≤ 2*(x^2+y^2) := by
  nlinarith [sq_nonneg (x-y)]

theorem outputLarge (x z D : ℝ) (hx : 3/4 ≤ x) (hz : z ≤ 1/2)
    (hzx : (x-z)^2 ≤ 128*D) : 1/2048 ≤ D := by nlinarith

theorem contraction (x : ℝ) (h : 1/2048 ≤ 1-x^2) :
    x ≤ 1-1/4096 := by nlinarith [sq_nonneg (1-x)]

theorem highSplit (x y : ℝ) (h : x ≤ 4*y) (hy : 0 ≤ y)
    (he : 0 ≤ x) (z : ℝ) (hz : 0 ≤ z) (hz' : z^2 ≤ 256*y^2) :
    x+z ≤ 20*y := by nlinarith

theorem ranks (u v : ℝ) (h : 0 ≤ u) (k : 0 ≤ v) (a : ℝ)
    (m : u ≤ a) (n : v ≤ a) : u*v ≤ a^2 := by
  rw [sq]
  exact mul_le_mul m n k (h.trans m)

theorem threeLegs (M a b : ℝ) (ha : M/2 ≤ a) (hb : b ≤ M/4) :
    M/4 ≤ a-b := by linarith

theorem twoLegs (M a b : ℝ) (ha : a ≤ M/2) (hb : b ≤ M/4) :
    M/4 ≤ M-a-b := by linarith

theorem fourShell : (12:ℝ)<61/5 := by norm_num

theorem gramAverage (m x : ℝ) (hm : 0 < m) (h : x ≤ m) :
    x/m^2 ≤ 1/m := by
  rw [sq]
  field_simp
  linarith

theorem psiDefect (p z x D : ℝ) (hz : z ≤ 1)
    (h : (x-z)^2 ≤ 16*p^2*D) (hx : (1+z)/2 ≤ x) :
    (1-z)^2 ≤ 64*p^2*D := by nlinarith

/- N1--N4. Extrapolation uses signed absolute costs. -/
theorem twoHarmonic (L : ℝ) :
    (4*(1-2*L)^2-1)/3=1-16*L/3+16*L^2/3 := by ring

theorem threshold (a h : ℝ) (ha : a^2 ≤ 1/48) (hlo : 1-32*a^2 ≤ h) :
    1/3 ≤ h := by linarith


theorem projectionCost (x y : ℝ) (h : 3*y ≤ x) :
    x+y ≤ 2*(x-y) := by linarith

theorem projectionCancel (p d x y : ℝ) :
    x*(p+y*d)-y*(p+x*d)=(x-y)*p := by ring

theorem identityCancel (p d x y : ℝ) :
    (1-y)*(p+x*d)-(1-x)*(p+y*d)=(x-y)*(p+d) := by ring

theorem interpolantPrice (a h : ℝ) (hx : 1/3 ≤ h) (hl : 1-32*a^2 ≤ h) :
    (1-1/9)+(1-h) ≤ (1+288*a^2)*(h-1/9) := by
  nlinarith [mul_nonneg (sq_nonneg a) (sub_nonneg.mpr hx)]

theorem completePrice (a T : ℝ) (h : a^2*T ≤ 1+1/48) :
    288*a^2*T ≤ 294 := by linarith

theorem gapUnderReplacement (x y : ℝ) (h : 9*y ≤ x) :
    8*x/9 ≤ x-y := by linarith

theorem runsBound (m b s : ℝ) (h : s ≤ (b+1)*48) (e : m ≤ 2*s+b+1) :
    m ≤ 97*(b+1) := by linarith

theorem crossingMid (q t a : ℝ) (ha : 0 ≤ a) (h : a ≤ 1/4)
    (e : q=1-12*a^2) (f : t=1-4*a) : t ≤ q := by
  nlinarith

theorem haarGram : (1:ℝ)/2*(1/3)^3 = 1/54 := by norm_num

/- T2, R1--R6. -/
theorem twoProj (z x : ℝ) (hz : z ≤ 1/2) (h : z*x ≤ 1/2)
    (hx : 0 ≤ x) :
    (1+z*x)*(1+x/4) ≤ 1+x := by
  nlinarith [mul_le_mul_of_nonneg_right h hx]

theorem averaging (x y a : ℝ) :
    1-(1-x)*(1-y) + a = x+y-x*y+a := by ring

theorem fourthMoment (x y : ℝ) :
    (1+x)*(1+y)-1-x-y=x*y := by ring

theorem trimWeight (x a w : ℝ) (h : x ≤ a) (k : 0 ≤ w) :
    (x+1)*w ≤ (a+1)*w := by nlinarith

theorem relativeTV (r : ℝ) :
    (2*r)^2=4*r^2 := by ring

theorem variance (r : ℝ) :
    (4*r)^2*(1/4)=4*r^2 := by ring

theorem scale (x y : ℝ) (h : 0 ≤ x) (g : 0 ≤ y) :
    1-(1-x)*(1-y) ≤ (1+x)*(1+y)-1 := by nlinarith

theorem sqrtGap (r a : ℝ) (h : r^2 ≤ 4*(1-a^2)) :
    a ≤ 1-r^2/8 := by nlinarith [sq_nonneg (1-a)]

theorem scaleTv : (12:ℝ)*2/(6^2)*(3/2)=1 := by norm_num

theorem scaleSup : (12:ℝ)/(6^2)*3=1 := by norm_num


/- Pair and Split. Convex support of the fundamental block. -/
theorem rotatedPair (a : ℝ) :
    4*a^2+(1-4*a)^2=1-8*a+20*a^2 := by ring

theorem fourGap (a : ℝ) : (1-12*a^2)-(1-8*a+20*a^2)=8*a*(1-4*a) := by
  ring

theorem supportSum (x y : ℝ) :
    (1-3/4*(1-x)*(1-y))+3*((1-x)*(1-y)/4+x*y)=1+3*x*y := by ring

theorem traceSquare (r s t : ℝ) :
    (r+3*s)^2*t^2+(r-s)^2*(1-t^2)=(r-s)^2+8*s*(r+s)*t^2 := by
  ring

theorem weakOuter (a : ℝ) (h : 1/6 ≤ a) (k : a ≤ 1/4) :
    3/2*(1-4*a) ≤ 1-128*a^2/9 := by nlinarith

theorem weakInner (a : ℝ) (h : 1/6 ≤ a) (k : a ≤ 1/4) :
    7/4-8*a+16*a^2/3 ≤ 1-128*a^2/9 := by nlinarith

theorem strongOuter (a : ℝ) (h : 0 ≤ a) (k : a ≤ 1/6) :
    1-3*a ≤ 1-128*a^2/9 := by nlinarith

theorem strongInner (a : ℝ) (h : 0 ≤ a) (k : a ≤ 1/6) :
    1-3*a/2-20*a^2/3 ≤ 1-128*a^2/9 := by nlinarith

theorem splitSlope (s : ℝ) : (1+s/2)^2-1-s=s^2/4 := by ring

#print axioms qRange
#print axioms oneTrivial
#print axioms equalBranch
#print axioms neighborOne
#print axioms neighborBound
#print axioms pinSquare
#print axioms finger
#print axioms middleTail
#print axioms nonTrivTail
#print axioms exponent
#print axioms lossRearrange
#print axioms lossSlope
#print axioms twoPoints
#print axioms outputLarge
#print axioms contraction
#print axioms highSplit
#print axioms ranks
#print axioms threeLegs
#print axioms twoLegs
#print axioms fourShell
#print axioms gramAverage
#print axioms psiDefect
#print axioms twoHarmonic
#print axioms threshold
#print axioms projectionCost
#print axioms projectionCancel
#print axioms identityCancel
#print axioms interpolantPrice
#print axioms completePrice
#print axioms gapUnderReplacement
#print axioms runsBound
#print axioms crossingMid
#print axioms haarGram
#print axioms twoProj
#print axioms averaging
#print axioms fourthMoment
#print axioms trimWeight
#print axioms relativeTV
#print axioms variance
#print axioms scale
#print axioms sqrtGap
#print axioms scaleTv
#print axioms scaleSup
#print axioms rotatedPair
#print axioms fourGap
#print axioms supportSum
#print axioms traceSquare
#print axioms weakOuter
#print axioms weakInner
#print axioms strongOuter
#print axioms strongInner
#print axioms splitSlope

end Groupword303
