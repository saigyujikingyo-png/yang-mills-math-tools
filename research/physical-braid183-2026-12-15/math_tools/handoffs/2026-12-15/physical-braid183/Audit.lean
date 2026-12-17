import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic

/- Scalar checks only. The exchange and conditioning arguments are in the text. -/
noncomputable section
namespace Braid183

theorem intervalPartition (a b c d : ℝ) :
    (b-a) + (c-b) + (d-c) = d-a := by ring

theorem rawFactor (a b c h x y : ℝ) :
    (a*b*x)*(a*c*y)*h = a^2*b*c*(x*y*h) := by ring

theorem compareRows (w w' z z' p q : ℝ)
    (h : w' * z * p ≤ w * z' * q) : p * (w'*z) ≤ q * (w*z') := by
  linarith only [h]

theorem twoCosts (α β γ δ : ℝ) :
    (α - β) + (γ - δ) = (α+γ)-(β+δ) := by ring

theorem movedRows (a a' t t' h g : ℝ) (eq : a*t=h) (eq' : a'*t'=g) :
    (a*a')*(t*t') = h*g := by rw [← eq, ← eq']; ring

theorem squareGap (x y z : ℝ) : (x-y)^2 + 2*(x-z)*(y-z) = (x-z)^2+(y-z)^2 := by ring

theorem contractionDual (a b f g : ℝ) :
    2*(a*b)*(f*g) ≤ (a*f)^2+(b*g)^2 := by
  linarith [sq_nonneg (a*f-b*g)]

theorem fourFactors (a b c d : ℝ) :
    2*(a*b*c*d) ≤ (a*b)^2+(c*d)^2 := by
  linarith [sq_nonneg (a*b-c*d)]

theorem subKernel (mass x y : ℝ) (h' : mass ≤ 1)
    (eq : x^2 ≤ mass*y) (hy : 0 ≤ y) : x^2 ≤ y := by
  nlinarith [mul_nonneg (sub_nonneg.mpr h') hy]

theorem crossedError (a b : ℝ) : a*b ≤ (a^2+b^2)/2 := by
  linarith [sq_nonneg (a-b)]

theorem upperErrors (a b c d : ℝ) (ha : a ≤ c) (hb : b ≤ d) :
    a+b ≤ c+d := by linarith

theorem badEither (p x y a b : ℝ)
    (h : p ≤ x+y) (hx : x ≤ a) (hy : y ≤ b) : p ≤ a+b := by linarith

theorem bothSides (p x y a b : ℝ)
    (h : p ≤ x+y) (hx : x ≤ a+b) (hy : y ≤ a+b) : p ≤ 2*a+2*b := by linarith

theorem markovFactor (a b c k : ℝ) (h : 0 < k) (u : a*k ≤ b) (v : b ≤ c*k) :
    a ≤ c := by nlinarith

theorem powerCancellation (m b c w : ℝ) :
    (b-1)*m+(c-1)*m+((4-b-c)*m-w)=2*m-w := by ring

theorem cutoffDistance (u v w : ℝ) (h : v ≤ w/3) (hz : 0 ≤ w)
    (h' : u ≤ v + w/2) : u ≤ w := by linarith

theorem fixedStrong (x y s v : ℝ) (hv : v ≤ s/2)
    (h : s-v < x+y) : s/4 < max x y := by
  linarith [le_max_left x y,le_max_right x y]

theorem strongThreshold (x y s v w : ℝ) (hv : v ≤ w/3) (hp : 0 ≤ w)
    (h : s-v < x+y) : 2+s-w ≤ 2+x+y-w/2 := by linarith

theorem weakThreshold (x y s v w : ℝ) (hv : 0 ≤ v)
    (h : x+y ≤ s-v) : 4-s-w ≤ 4-x-y-w := by linarith

theorem smallBoth (x y s v : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) (hs : s ≤ 1)
    (h : x+y ≤ s-v) : max x y ≤ 1-v := by apply max_le <;> linarith

theorem dualPowers (s : ℝ) : (2+s)+(4-s)=6 := by ring

theorem critical : (2:ℝ)+1=3 ∧ (4:ℝ)-1=3 := by norm_num

theorem sumDeficit (x y e : ℝ) (h : 1-e ≤ max x y) (h0 : 0 ≤ x) (h1 : 0 ≤ y) :
    1-e ≤ x+y := by
  exact h.trans (max_le (by linarith) (by linarith))

theorem commonMass (x y z : ℝ) (h : z ≤ x) (h' : z ≤ y) :
    z ≤ min x y := le_min h h'

theorem sharedExcess (x y z : ℝ) (h : x+y-z ≤ 1) : x+y-1 ≤ z := by linarith

theorem minSurvival (x y : ℝ) :
    1 - max (max 0 (1-x)) (max 0 (1-y)) = min 1 (min x y) := by
  rcases le_total x y with h|h
  · rw [min_eq_left h,max_eq_left (max_le_max (le_refl _) (by linarith : 1-y ≤ 1-x))]
    rcases le_total 1 x with hx|hx
    · rw [max_eq_left (by linarith : 1-x ≤ 0), min_eq_left hx]; ring
    · rw [max_eq_right (by linarith : 0 ≤ 1-x), min_eq_right hx]; ring
  · rw [min_eq_right h,max_eq_right (max_le_max (le_refl _) (by linarith : 1-x ≤ 1-y))]
    rcases le_total 1 y with hy|hy
    · rw [max_eq_left (by linarith : 1-y ≤ 0), min_eq_left hy]; ring
    · rw [max_eq_right (by linarith : 0 ≤ 1-y), min_eq_right hy]; ring


theorem renormTV (d w y z : ℝ) (hx : w ≤ 2*d) (hy : y ≤ 2*d)
    (hz : z ≤ w+y) : z ≤ 4*d := by linarith

theorem deltaTail (d x y w e : ℝ) (hx : x ≤ e) (hy : y ≤ w)
    (hz : d ≤ x+y) : d ≤ e+w := by linarith

theorem relativeError (r s e m : ℝ) (he : 0 ≤ e) (hr : e*m ≤ r)
    (h : s-r ≤ e^2*m) (h' : r-s ≤ e^2*m) :
    (1-e)*r ≤ s ∧ s ≤ (1+e)*r := by
  have a := mul_le_mul_of_nonneg_left hr he
  constructor <;> nlinarith

theorem mutualPosterior (x y z w : ℝ) :
    x*z - y*w = z*(x-y)+y*(z-w) := by ring

theorem positiveLipschitz (x y d : ℝ) (h : 0 ≤ d) (h' : x-y ≤ d) :
    max 0 x - max 0 y ≤ d := by
  have e : 0 ≤ max 0 y := le_max_left _ _
  have f : y ≤ max 0 y := le_max_right _ _
  have k : max 0 x ≤ d + max 0 y := max_le (by linarith) (by linarith)
  linarith

theorem estimateCoarse (d p q e x y : ℝ) (hd : x-y ≤ p+d*q)
    (hp : p ≤ 2*e) (hq : q ≤ 2*e) (h : 0 ≤ d) :
    x-y ≤ 2*(1+d)*e := by nlinarith [mul_le_mul_of_nonneg_left hq h]

theorem productTV (x y x' y' : ℝ) :
    x*y-x'*y'=(x-x')*y+x'*(y-y') := by ring

theorem splitCodes (a b : ℕ) (ha : 1 ≤ a) :
    1+a*b ≤ a*(b+1) := by rw [mul_add,mul_one]; omega

theorem roundingTail (a k m : ℝ) (ha : 0 ≤ a)
    (hk : k ≤ m) : 2*(1+k)*a ≤ 2*(1+m)*a := by nlinarith

theorem ratioWithOne (m x w : ℝ) :
    (x-1)*m+(2-x)*m-w=m-w := by ring

theorem strongOne (m x w : ℝ) :
    x*m-((1+x)*m-w) = w-m := by ring

theorem singleGap (l s w x : ℝ) (h : s*l ≤ x) :
    (1+s)*l-w ≤ l+x-w := by linarith

theorem secondGap (l s w x : ℝ) (h : x ≤ s*l) :
    (2-s)*l-w ≤ 2*l-x-w := by linarith

theorem halfPower : (1:ℝ)+1/2=3/2 ∧ (2:ℝ)-1/2=3/2 := by norm_num

theorem costMean (u v : ℝ) : u+u-v-v=2*(u-v) := by ring

theorem costBoth (u v : ℝ) : (u-v)+(u-v)=2*(u+(-v)) := by ring

theorem absDecomposition (x : ℝ) : max 0 x - x = max 0 (-x) := by
  by_cases h : 0 ≤ x
  · rw [max_eq_right h,max_eq_left (by linarith : -x ≤ 0)]; ring
  · rw [max_eq_left (by linarith : x ≤ 0),max_eq_right (by linarith : 0 ≤ -x)]; ring

theorem cyclicNoise (m : ℝ) :
    m^2-m+1+(m-1)=m^2 := by ring

theorem goodCrossing (p : ℝ) (hq : p ≤ 1) :
    1-3*p ≤ (1-p+p^2)^2*(1-p) := by
  have h := mul_le_mul_of_nonneg_right
    (show (1-p)^2 ≤ (1-p+p^2)^2 by nlinarith [sq_nonneg p])
    (sub_nonneg.mpr hq)
  have i := mul_nonneg (sq_nonneg p) (show 0 ≤ 3-p by linarith)
  linarith

theorem rawSeam (p : ℝ) :
    (1-p)*(1-p)-p*p=1-2*p := by ring

theorem equalBlock (x y : ℝ) :
    (x+y)^2-(x-y)^2=4*x*y := by ring

theorem cancelHidden (x y a b p q : ℝ) (hx : a*x = p) (hy : b*y = q) :
    (a*b)*(x*y)=p*q := by rw [←hx, ←hy]; ring

theorem leakLimit (x y z p : ℝ) (hx : 0 ≤ x) (hy : y ≤ p)
    (hz : z^2 ≤ x*y) : z^2 ≤ x*p := by nlinarith

theorem twoEndpoints (a b q : ℝ) (h : 1+q ≤ a) (k : 1+q ≤ b) :
    4 + 2*q ≤ 2+a+b := by
  linarith

theorem mixedGap (l d : ℝ) (hl : 0 < l) (h : 4*d < l) :
    4*l < (3*l-d)+(2*l-2*d) := by linarith

theorem interiorGap (a b l : ℝ) :
    (2*l+a+b)+(4*l-a-b)=6*l := by ring

theorem complementWeight (q x : ℝ) (h : 0 ≤ q) (hx' : x ≤ 1) :
    q*x ≤ q := by nlinarith

theorem positiveTrunc (x z : ℝ) (h : x ≤ z) :
    min z (max 0 x) ≥ x := le_min h (le_max_right _ _)

theorem productWindow (x y z : ℝ) (hz : 0 ≤ z) (h : z ≤ x+y) :
    z ≤ min z (max 0 x) + min z (max 0 y) := by
  have a := le_max_left (0:ℝ) x
  have b := le_max_left (0:ℝ) y
  have c := le_max_right (0:ℝ) x
  have d := le_max_right (0:ℝ) y
  rcases le_total z (max 0 x) with ha|ha
  · rw [min_eq_left ha]
    exact le_add_of_nonneg_right (le_min hz b)
  · rw [min_eq_right ha]
    rcases le_total z (max 0 y) with hb|hb
    · rw [min_eq_left hb]
      linarith
    · rw [min_eq_right hb]
      linarith

#print axioms intervalPartition
#print axioms rawFactor
#print axioms compareRows
#print axioms twoCosts
#print axioms movedRows
#print axioms squareGap
#print axioms contractionDual
#print axioms fourFactors
#print axioms subKernel
#print axioms crossedError
#print axioms upperErrors
#print axioms badEither
#print axioms bothSides
#print axioms markovFactor
#print axioms powerCancellation
#print axioms cutoffDistance
#print axioms fixedStrong
#print axioms strongThreshold
#print axioms weakThreshold
#print axioms smallBoth
#print axioms dualPowers
#print axioms critical
#print axioms sumDeficit
#print axioms commonMass
#print axioms sharedExcess
#print axioms minSurvival
#print axioms renormTV
#print axioms deltaTail
#print axioms relativeError
#print axioms mutualPosterior
#print axioms positiveLipschitz
#print axioms estimateCoarse
#print axioms productTV
#print axioms splitCodes
#print axioms roundingTail
#print axioms ratioWithOne
#print axioms strongOne
#print axioms singleGap
#print axioms secondGap
#print axioms halfPower
#print axioms costMean
#print axioms costBoth
#print axioms absDecomposition
#print axioms cyclicNoise
#print axioms goodCrossing
#print axioms rawSeam
#print axioms equalBlock
#print axioms cancelHidden
#print axioms leakLimit
#print axioms twoEndpoints
#print axioms mixedGap
#print axioms interiorGap
#print axioms complementWeight
#print axioms positiveTrunc
#print axioms productWindow

end Braid183
