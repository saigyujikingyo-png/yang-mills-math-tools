import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-! Finite identities for XF1–84 and the anchor audit. Field and path estimates
are in the accompanying notes, not postulated as Lean axioms. -/

namespace Fold173

theorem absorb (a b t : ℝ) (ha : 0 ≤ a) (ht : t ≤ 1/2)
    (h : a ≤ b+t*a) : a ≤ 2*b := by
  linarith only [h, mul_le_mul_of_nonneg_right ht ha]

theorem chartUnique (a t : ℝ) (ht : t ≤ 1/2) (h : a^2 ≤ t*a^2) :
    a = 0 := by
  have hz := absorb (a^2) 0 t (sq_nonneg a) ht (by linarith)
  nlinarith

theorem sphereProjection (u c d : ℝ) (hd : d^2=1-u+c^2) :
    u+2*c*(d-c)+(d-c)^2=1 := by linarith

theorem shellExponent (k : ℝ) :
    k-1-4+(5-k)=0 := by ring

theorem hodgePower (k p : ℝ) (hp : p = 4-k) :
    k + p = 4 := by linarith

theorem normalizedFailure (a b : ℝ) (ha : 0 ≤ a) (hb : a ≤ 1)
    (h : b=1-a) : 0 ≤ b ∧ b ≤ 1 ∧ a+b=1 := by
  refine ⟨?_,?_,?_⟩ <;> linarith

theorem reciprocalWall (r d R : ℝ) (h : r ≤ R) (hd : 0 ≤ d) :
    r/(1+d) ≤ R/(1+d) :=
  div_le_div_of_nonneg_right h (by linarith)

theorem terminalVolume (n : ℝ) (hn : n ≤ 1/4) :
    4*n-2 ≤ -1 := by linarith

theorem rootSkeleton (y : ℝ) :
    -2*(1/2-y) = -1+2*y := by ring

theorem innerSkeleton (x n : ℝ) :
    4*(1/2-(x-n))-2-2*(1/2-x) = -1+4*n-2*x := by ring

theorem innerLimit (x n : ℝ) (hx : 2*n ≤ x) :
    4*(1/2-(x-n))-2-2*(1/2-x) ≤ -1 := by linarith

theorem faceChild (x y : ℝ) :
    4*(1/2-x)-(1/2-y)-2-(1/2-2*x) = -1+y-2*x := by ring

theorem faceLimit (x y : ℝ) (hy : y ≤ x) (hx : 0 ≤ x) :
    4*(1/2-x)-(1/2-y)-2-(1/2-2*x) ≤ -1 := by linarith

theorem faceEnd (x y : ℝ) (hy : y ≤ x) (hx : 1/4 ≤ x) :
    4*(1/2-x)-(1/2-y)-2 ≤ -1 := by linarith

theorem records (x y : ℝ) :
    4*(1/2-x)-(1/2-y)-2-2*(1/2-2*x) = -3/2+y := by ring

theorem recordLimit (x y : ℝ) (hy : y ≤ 1/2) :
    4*(1/2-x)-(1/2-y)-2-2*(1/2-2*x) ≤ -1 := by linarith

theorem residualRatio (x n : ℝ) :
    (4*(1/2-(x-n))-2)/4-1/2-(1/2-x) = -1+n := by ring

theorem residualTop (n : ℝ) :
    -1/2-(1/2-n) = -1+n := by ring

theorem energyRatio (x y : ℝ) :
    x/4 + 3*y/4 + (y-x)/4 = y := by ring

theorem corePrice (x y : ℝ) :
    (x+y)^2 ≤ 2*(x^2+y^2) := by linarith only [sq_nonneg (x-y)]

theorem quaternionCurvature (c v : ℝ) (h : c^2+v=1)
    (hc : 0 < 1+c) : (2/(1+c))*v=2*(1-c) := by
  rw [div_mul_eq_mul_div, div_eq_iff (ne_of_gt hc)]
  linarith

theorem skewTrace (a b d : ℝ) : a*b + d*0 + b*(-a)=0 := by ring

theorem projection (p q : ℝ) (h : p^2=p) (hq : q=1-p) :
    q^2=q ∧ p*q=0 := by
  rw [hq]
  constructor <;> linarith

theorem forwardIdentity (y z w r h c : ℝ) (hy : y = z-w)
    (hh : h = c-r) : y+c=z+r+(h-w) := by linarith

theorem inverseIdentity (w z y k h : ℝ)
    (hx : y=w*z-k*h) (hw : w^2=1) :
    z=w*(y+k*h) := by
  rw [hx]
  linear_combination -z * hw

theorem splitPrice (a b c e r t : ℝ)
    (h : (a-e+r)^2=t) (hp : b*r=c) :
    ((a+r+b)^2-t)/2-(a^2-(a-e)^2)/2 =
      e*r + a*b + c + b^2/2 := by linarith

theorem quadraticPrice (a b e : ℝ) :
    ((a+b+e)^2-a^2)/2-a*b = a*e+(b+e)^2/2 := by ring

theorem resolvent (a t : ℝ) (h : t ≠ 1) :
    a/(1-t)=a+t*(a/(1-t)) := by
  have h0 : 1-t ≠ 0 := sub_ne_zero.mpr (Ne.symm h)
  linear_combination (div_mul_cancel₀ a h0)

theorem contraction (a b c t : ℝ) (ha : 0 ≤ a-b) (ht : t ≤ 1/2)
    (h : a-b ≤ c+t*(a-b)) : a ≤ b+2*c := by
  linarith only [absorb (a-b) c t ha ht h]

theorem dualBound (h f m q n : ℝ) (hh : h ≤ q+n*h)
    (hm : 0 ≤ m) (he : m=f+n*m) : h*f ≤ q*m := by
  linarith only [mul_le_mul_of_nonneg_right hh hm, congrArg (fun x : ℝ => h*x) he]

theorem shellWeight (s x y : ℝ) :
    s*(x^2+y^2)-(s/2)*(x+y)^2 = s/2*(x-y)^2 := by ring

theorem shellReturn :
    (1/2:ℝ)-1/4-1/4=0 := by norm_num

theorem wallPower :
    (3/4:ℝ)-1/4-1/2=0 := by norm_num

theorem splitMix (f a b : ℝ) (hf : 0 ≤ f) (hl : f ≤ 1)
    (ha : 0 ≤ a) (ha' : a ≤ 1) (hb : 0 ≤ b) (hb' : b ≤ 1) :
    0 ≤ f*a ∧ f*a ≤ f ∧ f ≤ f+(1-f)*b ∧ f+(1-f)*b ≤ 1 := by
  refine ⟨mul_nonneg hf ha, ?_, ?_, ?_⟩
  · nlinarith
  · nlinarith
  · nlinarith

theorem joinEndpoint (f : ℝ) : f*1 = f+(1-f)*0 := by ring

theorem joinRight (f : ℝ) : f+(1-f)*1 = 1 := by ring

theorem cutProduct (a b f g : ℝ) :
    (f+(1-f)*a)-(g+(1-g)*b) = (f-g)*(1-b)+(1-f)*(a-b) := by ring

theorem narrowPrice (r l b : ℝ) :
    l^2*r*b = (l^3)*(r/l*b) ∨ l=0 := by
  by_cases h : l=0
  · exact Or.inr h
  · left
    rw [div_mul_eq_mul_div, ← mul_div_assoc, eq_div_iff h]
    ring

theorem widthFloor (r h : ℝ) (hh : 1 ≤ h) (hr : r < h+1) :
    r < 2*h := by linarith

theorem gateBalance (l r h t : ℝ)
    (hr : 0 < r) (hh : 0 < h) (he : h*l=t*r) :
    l^2*r/h * t = l^3 := by
  rw [div_mul_eq_mul_div, div_eq_iff (ne_of_gt hh)]
  have hr' : r ≠ 0 := ne_of_gt hr
  apply mul_right_cancel₀ hr'
  linear_combination -l^2*r * he

theorem rootToLeaf (n : ℝ) (hn : n ≤ -1) :
    1+1/2+3*n ≤ -1/2 := by linarith

theorem signedAngle (a b c s : ℝ) (h : c^2+s^2=1) :
    (c*a-s*b)^2+(s*a+c*b)^2=a^2+b^2 := by
  linear_combination (a^2+b^2)*h

theorem signedError (p q x y s : ℝ) (h : s^2=1) :
    ((p-s*y)^2+(q+s*x)^2-p^2-q^2)/2 =
      s*(q*x-p*y)+(x^2+y^2)/2 := by
  linear_combination (x^2+y^2)/2*h

theorem fourNorm (a b c d : ℝ) :
    a^4+b^4+c^4+d^4 ≤ (a^2+b^2+c^2+d^2)^2 ∧
    (a^2+b^2+c^2+d^2)^2 ≤ 4*(a^4+b^4+c^4+d^4) := by
  constructor
  · linarith only [sq_nonneg (a*b),sq_nonneg (a*c),sq_nonneg (a*d),
     sq_nonneg (b*c),sq_nonneg (b*d),sq_nonneg (c*d)]
  · linarith only [sq_nonneg (a^2-b^2),sq_nonneg (a^2-c^2),sq_nonneg (a^2-d^2),
     sq_nonneg (b^2-c^2),sq_nonneg (b^2-d^2),sq_nonneg (c^2-d^2)]

theorem reverseSubtree (x a b : ℝ) (ha : a+b=1) :
    x+(1-x)*(a+b)=1 := by rw [ha]; ring

theorem movingGibbs (x y : ℝ) (h : x^2 ≠ y^2) :
    (x^2+y^2)^2 < 2*(x^4+y^4) := by
  linarith only [sq_pos_of_ne_zero (sub_ne_zero.mpr h)]

theorem shellJacobian (x y a b : ℝ) :
    (1-x*a)*(1-y*b)-x*b*y*a=1-(a*x+b*y) := by ring

theorem energyTime (r : ℝ) (h : r ≤ 1/2) : 1/2 ≤ 1-r := by linarith

theorem resolventPrice (x a b : ℝ) (h : 2*x^2 ≤ a*x+b) :
    x^2 ≤ b+a^2/4 := by linarith only [h, sq_nonneg (x-a/2)]

theorem labelReadout (p r j : ℝ) (h : r=2*(1-p-j))
    (hr : r ≤ 1/2) (hj : j ≤ 1/2) : 1/4 ≤ p := by linarith

theorem thermalGap (x y : ℝ) :
    (1+x)*(1+y^2*x)-(1+y*x)^2 = x*(1-y)^2 := by ring

theorem fluxLimit : ((4:ℝ)/3)^3 = 64/27 := by norm_num

theorem twoMode (x y p q : ℝ) :
    (p+q)*(p*x^2+q*y^2)-(p*x+q*y)^2 = p*q*(x-y)^2 := by ring

theorem inheritedPower (x n : ℝ) (hx : 0 ≤ x) :
    -4*(x-n) + 8*x/3 ≤ 4*n := by linarith

theorem faceSupport (x y : ℝ) (hy : y ≤ x) :
    -4*x+4/3*(y+2*x) ≤ 0 := by linarith

theorem faceTerminal (x y : ℝ) (hy : y ≤ x) (hx : 1/4 ≤ x) :
    -4*x+4/3*(y+1/2) ≤ 0 := by linarith

theorem terminalSupport (n : ℝ) (hn : n ≤ 1/6) :
    -2+4*n+4/3 ≤ 0 := by linarith

theorem starPower (x n : ℝ) :
    2/3-4/3*(1/2-x)-4/3*(x-n)=4*n/3 := by ring

theorem wallVelocity (b : ℝ) (hb : 1/4 ≤ b) :
    -b-1/2 ≤ b-1 := by linarith

theorem optimalWidth (d r : ℝ) (hd : 0 < d) (hr : 0 < r) :
    2/r ≤ 1/d+d/r^2 := by
  rw [div_add_div _ _ (ne_of_gt hd) (ne_of_gt (sq_pos_of_pos hr))]
  rw [div_le_div_iff₀ hr (mul_pos hd (sq_pos_of_pos hr))]
  nlinarith only [mul_nonneg hr.le (sq_nonneg (d-r))]

theorem residualWall : (1:ℝ)-2*(7/48)=17/24 := by norm_num

theorem residualRotation :
    (17/24:ℝ)*(3*((1/2)^3-(1/2)^2)+((-1/2)^3-(-1/2)^2)) = -17/32 := by
  norm_num

theorem anchorLead (x : ℝ) (hx : 0 ≤ x) (hu : x ≤ 1) :
    (1+x/8)^3 ≤ 1+x := by
  linarith only [hx, mul_le_mul_of_nonneg_left hu hx,
    mul_le_mul_of_nonneg_left hu (sq_nonneg x)]

theorem anchorGrid (b u v g : ℝ) (hb : 0 ≤ b) (hb6 : 1 ≤ b^6)
    (hu : 0 ≤ u) (hg : g ≤ b*u+b^7*v) :
    g ≤ b^7*(u+v) := by
  linarith only [hg, mul_le_mul_of_nonneg_right hb6 (mul_nonneg hb hu)]

theorem anchorPatch (b x : ℝ) (hb : 1 ≤ b) (hx : b^6*x ≤ 1) :
    b^7*x+1 ≤ 2*b := by
  linarith only [hb, mul_le_mul_of_nonneg_right hx (show 0 ≤ b by linarith)]

theorem anchorWeight (u v c : ℝ) (hu : 0 ≤ u) (hv : 0 ≤ v)
    (h : u+v ≤ c) : u ≤ c ∧ v ≤ c := by
  constructor <;> linarith

theorem anchorCharge : (48:ℝ)+8+2+1+4 = 63 ∧ (4:ℝ)+18+1 = 23 := by
  norm_num

theorem anchorKnives : (8:ℝ)+1/4+3*63/4 < 56 ∧ (3:ℝ)/4+63/4 < 56 := by
  norm_num

theorem anchorPower : (3:ℝ)*160001/4+56+5 ≤ 120062 := by
  norm_num

end Fold173

#print axioms Fold173.absorb
#print axioms Fold173.chartUnique
#print axioms Fold173.sphereProjection
#print axioms Fold173.shellExponent
#print axioms Fold173.hodgePower
#print axioms Fold173.normalizedFailure
#print axioms Fold173.reciprocalWall
#print axioms Fold173.terminalVolume
#print axioms Fold173.rootSkeleton
#print axioms Fold173.innerSkeleton
#print axioms Fold173.innerLimit
#print axioms Fold173.faceChild
#print axioms Fold173.faceLimit
#print axioms Fold173.faceEnd
#print axioms Fold173.records
#print axioms Fold173.recordLimit
#print axioms Fold173.residualRatio
#print axioms Fold173.residualTop
#print axioms Fold173.energyRatio
#print axioms Fold173.corePrice
#print axioms Fold173.quaternionCurvature
#print axioms Fold173.skewTrace
#print axioms Fold173.projection
#print axioms Fold173.forwardIdentity
#print axioms Fold173.inverseIdentity
#print axioms Fold173.splitPrice
#print axioms Fold173.quadraticPrice
#print axioms Fold173.resolvent
#print axioms Fold173.contraction
#print axioms Fold173.dualBound
#print axioms Fold173.shellWeight
#print axioms Fold173.shellReturn
#print axioms Fold173.wallPower
#print axioms Fold173.splitMix
#print axioms Fold173.joinEndpoint
#print axioms Fold173.joinRight
#print axioms Fold173.cutProduct
#print axioms Fold173.narrowPrice
#print axioms Fold173.widthFloor
#print axioms Fold173.gateBalance
#print axioms Fold173.rootToLeaf
#print axioms Fold173.signedAngle
#print axioms Fold173.signedError
#print axioms Fold173.fourNorm
#print axioms Fold173.reverseSubtree
#print axioms Fold173.movingGibbs
#print axioms Fold173.shellJacobian
#print axioms Fold173.energyTime
#print axioms Fold173.resolventPrice
#print axioms Fold173.labelReadout
#print axioms Fold173.thermalGap
#print axioms Fold173.fluxLimit
#print axioms Fold173.twoMode
#print axioms Fold173.inheritedPower
#print axioms Fold173.faceSupport
#print axioms Fold173.faceTerminal
#print axioms Fold173.terminalSupport
#print axioms Fold173.starPower
#print axioms Fold173.wallVelocity
#print axioms Fold173.optimalWidth
#print axioms Fold173.residualWall
#print axioms Fold173.residualRotation
#print axioms Fold173.anchorLead
#print axioms Fold173.anchorGrid
#print axioms Fold173.anchorPatch
#print axioms Fold173.anchorWeight
#print axioms Fold173.anchorCharge
#print axioms Fold173.anchorKnives
#print axioms Fold173.anchorPower
