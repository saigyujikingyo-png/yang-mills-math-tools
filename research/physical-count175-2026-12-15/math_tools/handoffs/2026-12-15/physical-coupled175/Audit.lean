import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/- Coupled 175. Only finite scalar and finite-sum statements.
   Analytic arguments and probabilities are in the accompanying text. -/
namespace Coupled175
open Finset

theorem bridgeDivergence (f g df dg ddf ddg y : ℝ) :
    y*(f*dg-g*df) - (df*dg+f*ddg-dg*df-g*ddf) =
     f*(y*dg-ddg)-g*(y*df-ddf) := by ring

theorem sourceSign (f g Hf Hg : ℝ) :
    f*Hg-g*Hf = -(Hf*g+f*(-Hg)) := by ring

theorem sourceEndpoints (p q m n : ℝ) :
    p*m-n*q = m*p-q*n := by ring

theorem signSwap (u v h k : ℝ) :
    (u*v*(k-h))*(k-h)/2 =
    u*v*(h^2+k^2-2*h*k)/2 := by ring

theorem fixedLabelVector {ι : Type*} (s : Finset ι)
    (a h : ι → ℝ) (x y : ℝ) :
    ∑ j ∈ s, a j*(x-h j*y) =
      (∑ j ∈ s, a j)*x - (∑ j ∈ s, a j*h j)*y := by
  rw [Finset.sum_mul, Finset.sum_mul, ← Finset.sum_sub_distrib]
  apply Finset.sum_congr rfl
  intro j _
  ring

theorem varianceTwoBranches (a b c : ℝ) :
    ((a-b)^2+(b-a)^2)/4 =
      ((a-c)^2+(b-c)^2)-2*((a+b)/2-c)^2 := by ring

theorem varianceDifference (x y : ℝ) :
    (x-y)^2 ≤ 2*x^2 + 2*y^2 := by
  nlinarith only [sq_nonneg (x+y)]

theorem reportVariance (m q y : ℝ) :
    (q-2*m*y+y^2)-(m-y)^2 = q-m^2 := by ring

theorem pressureJumps (a b c d : ℝ) :
    (a-b)+(b-c)+(c-d) = a-d := by ring

theorem oneStepLoss (q p k : ℝ) :
    (1-k^2)*p^2 + (q-p^2) = q-(k*p)^2 := by ring

theorem cauchyTwo (a b x y : ℝ) :
    (a*x+b*y)^2 ≤ (a^2+b^2)*(x^2+y^2) := by
  nlinarith only [sq_nonneg (a*y-b*x)]

theorem heatWeight (a b : ℝ) :
    -2*a^2+2*a*b ≤ -a^2+b^2 := by
  nlinarith only [sq_nonneg (a-b)]

theorem conditionalDerivative (f g df dg ddf ddg y : ℝ) :
    -(y*(df*g+f*dg)-(ddf*g+2*df*dg+f*ddg))
       + (y*df-ddf)*g + f*(y*dg-ddg) = 2*df*dg := by ring

theorem mixedBochner (df dg ddf ddg dddf dddg y hy : ℝ) :
    -(y*(ddf*dg+df*ddg)-(dddf*dg+2*ddf*ddg+df*dddg))
       + (hy*df+y*ddf-dddf)*dg + df*(hy*dg+y*ddg-dddg)
      = 2*(ddf*ddg+hy*df*dg) := by ring

theorem directionalCharge (f w b α z : ℝ) :
    f*(w-b*α*z) = f*w-α*(f*b)*z := by ring

theorem correctedTotal {ι : Type*} (s : Finset ι) (d a : ι → ℝ)
    (M α z : ℝ) (hd : ∑ i ∈ s, d i = M) :
    ∑ i ∈ s, (a i-α*d i*z) = (∑ i ∈ s, a i)-α*M*z := by
  rw [Finset.sum_sub_distrib, ← Finset.sum_mul, ← Finset.mul_sum, hd]

theorem correctionEnergy (a b x z : ℝ) :
    (a-b+x-z)^2 ≤ 4*(a^2+b^2+x^2+z^2) := by
  nlinarith only [sq_nonneg (a+b), sq_nonneg (x+z), sq_nonneg (a-b-x+z)]

theorem rankOneJacobian (a b c d : ℝ) :
    (1-a*c)*(1-b*d)-a*d*b*c = 1-(a*c+b*d) := by ring

theorem logChange (c c' v α t : ℝ) (h : c'*(1-t) = c-α*v) :
    c'*t = c'-c+α*v := by linarith

theorem inputCharge (r z l η : ℝ) :
    (r+η*z-l)^2 ≤ 2*(r-l)^2+2*η^2*z^2 := by
  nlinarith only [sq_nonneg (r-l-η*z)]

theorem transformedCharge (c g h α dz : ℝ) (he : c*g=α*dz+h) :
    c*g-h=α*dz := by linarith

theorem chargeCorrection (f b u w α z : ℝ) :
    f*(w-b*(α*z+u))-(f*w-α*(f*b)*z) = -f*b*u := by ring

theorem shiftDivergence (a b q d e x : ℝ) :
    a*(b*q-x*d)-x*b*e = a*b*q-x*(a*d+b*e) := by ring

theorem originalTotal (a b f r : ℝ) (hk : b*r=1) :
    a*f-a*f*b*r = 0 := by
  rw [mul_assoc (a*f) b r, hk, mul_one, sub_self]

theorem outputSplit (x y z q : ℝ) :
    x-(y+z+q)=(x-y)-z-q := by ring

theorem maskContinuity (a b μ : ℝ) :
    (a*μ)*b = a*(μ*b) := by ring

theorem gateTelescoping (p q r a b : ℝ) :
    ((1-a^2)*p^2 + (q-p^2)) + ((1-b^2)*r^2+((a*p)^2-r^2))
      = q-(b*r)^2 := by ring

theorem twoSidedCharge (u v a b du dv da db : ℝ) :
    (u*db-b*du-v*da+a*dv)/2 =
    ((u*db-v*da)-(b*du-a*dv))/2 := by ring

theorem reversibleShort (u v a b du dv da db c : ℝ) :
    (u*(db-c*b)-v*(da-c*a))-((du-c*u)*b-(dv-c*v)*a)
      = u*db-b*du-v*da+a*dv := by ring

theorem gateMass (p hit : ℝ) (hh : hit ≤ p) (hp : p ≤ 1/2) :
    1/2 ≤ 1-hit := by linarith

theorem spectrumPair (a b q : ℝ) :
    9*a*b*q = 9/2*((a+b)^2-a^2-b^2)*q := by ring

theorem gaussianWidth (s : ℝ) :
    (9:ℝ)/2*s + 9/2*s = 9*s := by ring

theorem oneBinCost (s a q : ℝ) :
    a*s + (q-a)*s = q*s := by ring

theorem equalReserve (p t N : ℝ) (h : N*t=p) :
    N*(N*t^2)=p^2 := by
  rw [← h]
  ring

theorem commonCalibrator (p z b : ℝ) :
    p*z+(1-p)*z+b = z+b := by ring

theorem twoPartnerContrast (s t a b : ℝ) :
    (s-t)*(a-b)/2 = s*(a-(a+b)/2)+t*(b-(a+b)/2) := by ring

theorem allPartnerContrast {ι : Type*} (s : Finset ι) (a b : ι → ℝ)
    (p q : ℝ) (ha : ∑ i ∈ s, a i = p) (hb : ∑ i ∈ s, b i = q) :
    ∑ i ∈ s, ∑ j ∈ s, a i*b j = p*q := by
  simp_rw [← Finset.mul_sum]
  rw [hb, ← Finset.sum_mul, ha]

theorem restoredMovement (A a d g b h r : ℝ) :
    (A-a*b)+(a-d-g)*b+g*(b-r)-(h-d*b)=A-g*r-h := by ring

theorem reassignmentBound (n : ℝ) (hn : 2 ≤ n) : n ≤ 2*(n-1) := by linarith

theorem localizedPair (a b h : ℝ) (he : h=a+b) :
    h^2 ≤ 2*a^2+2*b^2 := by
  rw [he]
  nlinarith only [sq_nonneg (a-b)]

theorem faceCancellation (x : ℝ) :
    (x-x)^2=0 ∧ x^2+(-x)^2=2*x^2 := by
  constructor <;> ring

theorem momentLoss (a b h : ℝ) :
    (a+b)*(a+b*h^2)-(a+b*h)^2=a*b*(1-h)^2 := by ring

theorem layerPairing (x g q : ℝ) :
    (x-g)*q + g*q = x*q := by ring

theorem layerRemainder (x g t : ℝ) :
    (1+t)*((x-g)^2+t*g^2)-t*x^2 = ((1+t)*g-x)^2 := by ring

theorem heatRemainder (t r : ℝ) (ht : 0 ≤ t) (hr : r ≤ 1) :
    t*r ≤ t := by
  nlinarith only [mul_nonneg ht (sub_nonneg.mpr hr)]

theorem commonStep (p x y : ℝ) :
    p*x^2+(1-p)*y^2-(p*x+(1-p)*y)^2 = p*(1-p)*(x-y)^2 := by ring

theorem freshScore (p x y g h : ℝ) :
    p*x*g+(1-p)*y*h-(p*x+(1-p)*y)*(p*g+(1-p)*h)
      = p*(1-p)*(x-y)*(g-h) := by ring

theorem empiricalFraction (δ a p e : ℝ) (ha : p-a ≤ δ/3)
    (hp : δ-e ≤ p) (he : e ≤ δ/3) : δ/3 ≤ a := by linarith

theorem intervalSum (m n p : ℝ) :
    (n-m)+(p-n) = p-m := by ring

theorem orthogonalBlocks (a b : ℝ) :
    (a+b)^2-(a^2+b^2) = 2*a*b := by ring

theorem predictableCross (a b x y : ℝ) :
    (a*x+b*y)^2-(a*x)^2-(b*y)^2 = 2*a*b*x*y := by ring

theorem forecastSign (a b c d : ℝ) :
    ((a-b)-(c-d)) = (a+d)-(b+c) := by ring

theorem positiveReturn (z w p : ℝ) (hz : 0 < z) (hw : z/2 ≤ w)
    (hc : w^2 ≤ 2*z*p) : z ≤ 8*p := by
  by_contra h
  have h' : 8*p < z := lt_of_not_ge h
  nlinarith only [hc, mul_pos hz (sub_pos.mpr h'),
    mul_nonneg (sub_nonneg.mpr hw) (show 0 ≤ w+z/2 by linarith)]

theorem twoTimeWeight (q s x y : ℝ) :
    (q^2+s^2)*(x^2+y^2)-(q*x+s*y)^2 = (q*y-s*x)^2 := by ring

theorem horizonBudget (a b c : ℝ) (h : a ≤ 1+b) (hc : b ≤ c) :
    a-1 ≤ c := by linarith

theorem trialSecondMoment (x : ℝ) (h : 0 ≤ x) (hu : x ≤ 2) :
    (x-1)^2 ≤ 1 := by
  nlinarith only [mul_nonneg h (sub_nonneg.mpr hu)]

theorem trialScale (k d q : ℝ) (h : 32*d ≤ k*q^3) :
    8*d ≤ (k*q^2)*(q/4) := by linarith

theorem trialDetection (r t q : ℝ) (hq : 0 ≤ q)
    (hr : 2*q < r) (he : r-t ≤ q/2) : q < t := by linarith

theorem trialError (r t q : ℝ) (ht : q < t) (he : t-r ≤ q/2) :
    q/2 < r := by linarith

theorem trialCost (a q n p e u : ℝ) (hs : a ≤ 2*q*n+u)
    (hy : u ≤ a/2+n*(p+e)) : a ≤ 4*q*n+2*n*p+2*n*e := by linarith

theorem shrinkingBand (p x q y : ℝ) (h : x ≤ q+y+p)
    (hy : y=x/4) (hq : q ≤ y) : x/2 ≤ p := by linarith

theorem repeatedSamples (u v : ℝ) :
    ((u+v)/2)^2+((u-v)/2)^2=(u^2+v^2)/2 := by ring

theorem dyadicTail (z b : ℝ) (hl : b ≤ z) (hr : z ≤ 2*b) :
    z ≤ 1+(2*b-1) ∧ (2*b-1) ≤ 2*z := by constructor <;> linarith

theorem sampleError (x y r : ℝ) (hx : r ≤ x) (hy : y < r/2) :
    r/2 < x-y := by linarith

end Coupled175

#print axioms Coupled175.bridgeDivergence
#print axioms Coupled175.sourceSign
#print axioms Coupled175.sourceEndpoints
#print axioms Coupled175.signSwap
#print axioms Coupled175.fixedLabelVector
#print axioms Coupled175.varianceTwoBranches
#print axioms Coupled175.varianceDifference
#print axioms Coupled175.reportVariance
#print axioms Coupled175.pressureJumps
#print axioms Coupled175.oneStepLoss
#print axioms Coupled175.cauchyTwo
#print axioms Coupled175.heatWeight
#print axioms Coupled175.conditionalDerivative
#print axioms Coupled175.mixedBochner
#print axioms Coupled175.directionalCharge
#print axioms Coupled175.correctedTotal
#print axioms Coupled175.correctionEnergy
#print axioms Coupled175.rankOneJacobian
#print axioms Coupled175.logChange
#print axioms Coupled175.inputCharge
#print axioms Coupled175.transformedCharge
#print axioms Coupled175.chargeCorrection
#print axioms Coupled175.shiftDivergence
#print axioms Coupled175.originalTotal
#print axioms Coupled175.outputSplit
#print axioms Coupled175.maskContinuity
#print axioms Coupled175.gateTelescoping
#print axioms Coupled175.twoSidedCharge
#print axioms Coupled175.reversibleShort
#print axioms Coupled175.gateMass
#print axioms Coupled175.spectrumPair
#print axioms Coupled175.gaussianWidth
#print axioms Coupled175.oneBinCost
#print axioms Coupled175.equalReserve
#print axioms Coupled175.commonCalibrator
#print axioms Coupled175.twoPartnerContrast
#print axioms Coupled175.allPartnerContrast
#print axioms Coupled175.restoredMovement
#print axioms Coupled175.reassignmentBound
#print axioms Coupled175.localizedPair
#print axioms Coupled175.faceCancellation
#print axioms Coupled175.momentLoss
#print axioms Coupled175.layerPairing
#print axioms Coupled175.layerRemainder
#print axioms Coupled175.heatRemainder
#print axioms Coupled175.commonStep
#print axioms Coupled175.freshScore
#print axioms Coupled175.empiricalFraction
#print axioms Coupled175.intervalSum
#print axioms Coupled175.orthogonalBlocks
#print axioms Coupled175.predictableCross
#print axioms Coupled175.forecastSign
#print axioms Coupled175.positiveReturn
#print axioms Coupled175.twoTimeWeight
#print axioms Coupled175.horizonBudget
#print axioms Coupled175.trialSecondMoment
#print axioms Coupled175.trialScale
#print axioms Coupled175.trialDetection
#print axioms Coupled175.trialError
#print axioms Coupled175.trialCost
#print axioms Coupled175.shrinkingBand
#print axioms Coupled175.repeatedSamples
#print axioms Coupled175.dyadicTail
#print axioms Coupled175.sampleError
