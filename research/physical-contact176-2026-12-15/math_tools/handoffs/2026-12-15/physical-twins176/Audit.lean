import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp

/- Twins 176. Scalar and finite-sum lemmas only.
   The analytic estimates and the Wilson history are external. -/
namespace Twins176
open Finset

section Local
theorem mixedPlaneTrace (c : ℝ) :
    3 - (1-c^2) = 2+c^2 := by ring

theorem mixedPlaneLower (c : ℝ) :
    2 ≤ 3 - (1-c^2) := by nlinarith [sq_nonneg c]

theorem inverseProducts (u v : ℝ) :
    2*u*v ≤ u^2+v^2 := by nlinarith [sq_nonneg (u-v)]

theorem hardyCut (b r a : ℝ) (hr : 0 ≤ r) (h : 2*r ≤ b)
    (ha : a ≤ 1) : b ≤ 2*b - 2*r*a := by
  nlinarith [mul_le_mul_of_nonneg_left ha hr]

theorem hardyYoung (u v w : ℝ) :
    2*u*(v+2*w) ≤ u^2+2*v^2+8*w^2 := by
  nlinarith only [sq_nonneg (u-v-2*w), sq_nonneg (v-2*w)]

theorem liftCell (u v a b r s : ℝ) :
    (u-a*s)+(v-b*r)+b*(r-s)+(a+b)*s = u+v := by ring

theorem localEnergySplit (x y s t : ℝ) :
    (x*s+y*t)^2 ≤ (x^2+y^2)*(s^2+t^2) := by
  nlinarith only [sq_nonneg (x*t-y*s)]

theorem incidencePair (x y f : ℝ) :
    f*(x-y)=x*f+y*(-f) := by ring

theorem exactPairTangent (c d b : ℝ) :
    b*c*d+b*(-d)*c=0 := by ring

theorem tensorSpatial (x y a b : ℝ) :
    (x*a-y*b)^2 = x^2*a^2+y^2*b^2-2*x*y*a*b := by ring
end Local

section Energy
theorem relativeSource (x m : ℝ) (hx : 0 ≤ x) :
    x^2*m ≤ x*(1+m*x) := by
  nlinarith

theorem resolventBound (s : ℝ) (hs : 0 ≤ s) :
    s/(1+s) ≤ 1 := by
  have hp : 0 < 1+s := by linarith
  exact (div_le_iff₀ hp).mpr (by linarith)

theorem heatLossBridge (q p t : ℝ) (h : p ≤ 2*q+2*t) :
    p-t-t ≤ 2*q := by linarith

theorem fourthDerivativeCost (x y : ℝ) :
    (x*y)^2 ≤ (x^2+y^2)^2/4 := by
  nlinarith only [sq_nonneg (x^2-y^2)]

theorem oneLabelPrice {ι : Type*} (s : Finset ι)
    (p z : ι → ℝ) (M : ℝ) (h : ∀ i ∈ s, p i ≤ M)
    (hz : ∑ i ∈ s, (z i)^2 = 1) :
    ∑ i ∈ s, p i*(z i)^2 ≤ M := by
  calc
    _ ≤ ∑ i ∈ s, M*(z i)^2 := by
      apply Finset.sum_le_sum
      intro i hi
      exact mul_le_mul_of_nonneg_right (h i hi) (sq_nonneg _)
    _ = M := by rw [← Finset.mul_sum, hz, mul_one]

theorem removedDirection (q p c : ℝ) (h : c+p ≤ q) :
    c ≤ q-p := by linarith

theorem signalCancellation (x y a b p r : ℝ) (ha : a = 0) (hb : b = 0) :
    x*y-p*a-r*b = x*y := by rw [ha, hb]; ring

theorem productSquareControl (u v : ℝ) :
    (u-v)^2 ≤ 2*(u^2+v^2) := by
  nlinarith only [sq_nonneg (u+v)]

theorem responseNormalize (p q b c g h z : ℝ) :
    (b*q)*p+(c*p)*q+(b*q)*(g*p)+(c*p)*(h*q)+z*p*q =
    p*q*(z+b*(1+g)+c*(1+h)) := by ring

theorem positiveLossPayment (x y r t : ℝ)
    (hy : 0 ≤ y) (h : x ≤ y*r) (hr : r ≤ t) :
    x ≤ y*t := le_trans h (mul_le_mul_of_nonneg_left hr hy)

theorem lowFrequencyRemainder (g low high c : ℝ)
    (h : 2*c ≤ g) (h1 : g ≤ low+high) (h2 : high ≤ c) :
    c ≤ low := by linarith

theorem markovCut (p s x : ℝ) (h : p*s^2 ≤ x) (hs : 0 < s^2) :
    p ≤ x/s^2 := (le_div_iff₀ hs).mpr h
end Energy

section Contact
theorem reverseDifference (x y p : ℝ) :
    (y-p)-(x-p)=y-x := by ring

theorem martingalePairSum {ι : Type*} (s : Finset ι)
    (x y p : ι → ℝ) :
    (∑ i ∈ s, (y i-p i))-(∑ i ∈ s, (x i-p i)) =
      ∑ i ∈ s, (y i-x i) := by
  rw [← Finset.sum_sub_distrib]
  apply Finset.sum_congr rfl
  intro i _
  ring

theorem maximalSplit (x f r : ℝ) :
    (x+f-2*r)^2 ≤ 3*(x^2+f^2+4*r^2) := by
  nlinarith only [sq_nonneg (x-f), sq_nonneg (x+2*r), sq_nonneg (f+2*r)]

theorem fullColorProduct (x p y q : ℝ) :
    x*y-p*q=(x-p)*y+p*(y-q) := by ring

theorem projectedSquares (x p y q : ℝ) :
    (x*y-p*q)^2 ≤ 2*((x-p)^2*y^2 + p^2*(y-q)^2) := by
  nlinarith only [sq_nonneg ((x-p)*y-p*(y-q))]

theorem oneWallLeft (t u : ℝ) (ht : 3/2 < t) (hu : u ≤ 1) :
    1/2 < t-u := by linarith

theorem meetingAtBatch (x y : ℝ) (hx : 1/2 < x) (hy : 1/2 < y) :
    1/4 < x*y := by
  nlinarith [mul_pos (sub_pos.mpr hx) (sub_pos.mpr hy)]

theorem simultaneousMeet (x y : ℝ) (hx : 1/4 < x) (hy : 1/4 < y) :
    1/256 < (x*y)^2 := by
  have h : 1/16 < x*y := by
    nlinarith [mul_pos (sub_pos.mpr hx) (sub_pos.mpr hy)]
  nlinarith only [h, sq_nonneg (x*y-1/16)]

theorem rareFactor (a b x t : ℝ) :
    (a*x)*(b*x)+t*(a*(b*x)+(a*x)*b)=a*b*x*(x+2*t) := by ring

theorem edgeThreshold (q u v : ℝ) (hq : 0 ≤ q)
    (hu : q ≤ u) (hv : q ≤ v) : q^2 ≤ u*v := by
  exact (by simpa only [pow_two] using
    mul_le_mul hu hv hq (le_trans hq hu))

theorem thresholdCost (x y : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) :
    (min x y)^2 ≤ x*y := by
  exact edgeThreshold _ _ _ (le_min hx hy) (min_le_left _ _) (min_le_right _ _)
end Contact

section Barrier
theorem overlapMask (a b c x : ℝ) (ha : x ≤ a) (hb : x ≤ b) (hc : x ≤ c) :
    x ≤ min a (min b c) := le_min ha (le_min hb hc)

theorem splitOverlap (a b c : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c) :
    min a (b+c) ≤ min a b+min a c := by
  rcases le_total a b with ab | ba
  · rw [min_eq_left ab]
    exact le_trans (min_le_left _ _) (le_add_of_nonneg_right (le_min ha hc))
  · rw [min_eq_right ba]
    rcases le_total a c with ac | ca
    · rw [min_eq_left ac]
      exact le_trans (min_le_left _ _) (le_add_of_nonneg_left hb)
    · rw [min_eq_right ca]
      exact min_le_right _ _

theorem layerOrigin (a b w : ℝ) (ha : -w ≤ a ∧ a ≤ w) (hb : -w ≤ b ∧ b ≤ w) :
    -2*w ≤ a+b ∧ a+b ≤ 2*w := by constructor <;> linarith [ha.1,ha.2,hb.1,hb.2]

theorem layerCharge (a b w : ℝ) (hs : -2*w ≤ a+b ∧ a+b ≤ 2*w)
    (hb : -w ≤ b ∧ b ≤ w) :
    -3*w ≤ a ∧ a ≤ 3*w := by constructor <;> linarith [hs.1,hs.2,hb.1,hb.2]

theorem layerResonance (a b c d t w : ℝ)
    (h : -2*w ≤ t-a-b ∧ t-a-b ≤ 2*w)
    (g : -2*w ≤ t-c-d ∧ t-c-d ≤ 2*w) :
    -4*w ≤ (c-a)+(d-b) ∧ (c-a)+(d-b) ≤ 4*w := by
  constructor <;> linarith [h.1,h.2,g.1,g.2]

theorem chargeAccounting {ι κ : Type*} (s : Finset ι) (t : Finset κ)
    (x : ι → ℝ) (y : κ → ℝ) :
    (∑ i ∈ s, ∑ j ∈ t, x i*y j) = (∑ i ∈ s, x i)*(∑ j ∈ t, y j) := by
  rw [Finset.sum_mul]
  apply Finset.sum_congr rfl
  intro i _
  rw [Finset.mul_sum]

theorem subfamilyMass (x n b c m : ℝ)
    (h : x ≤ n*b+c) (h2 : m+c ≤ x) :
    m ≤ n*b := by linarith
end Barrier

section Calibration
theorem mixedCompensator (f y s ds a : ℝ) :
    f*(y*s-ds)=a*s+(y*(s*f)-(ds*f+s*a)) := by ring

theorem uniformCancellation {ι : Type*} (s : Finset ι)
    (k x : ι → ℝ) (h : ∑ i ∈ s, k i=0) :
    ∑ i ∈ s, k i*(1+x i) = ∑ i ∈ s, k i*x i := by
  simp only [mul_add, mul_one, Finset.sum_add_distrib, h, zero_add]

theorem mixPositiveDenom (a b : ℝ) :
    0 < 2+a^2+b^2 := by nlinarith [sq_nonneg a, sq_nonneg b]

theorem mixSum (a b : ℝ) :
    (1+b^2)/(2+a^2+b^2)+(1+a^2)/(2+a^2+b^2)=1 := by
  have h := mixPositiveDenom a b
  field_simp
  ring

theorem mixSmaller (a b : ℝ) :
    (a*(1+b^2))^2 ≤ (1+b^2)*(2+a^2+b^2)^2 := by
  have hs : 0 ≤ 1+b^2 := by nlinarith [sq_nonneg b]
  have h : a^2*(1+b^2) ≤ (2+a^2+b^2)^2 := by
    nlinarith only [sq_nonneg (a^2-b^2), sq_nonneg a, sq_nonneg b, sq_nonneg (a*b)]
  nlinarith only [mul_le_mul_of_nonneg_left h hs]

theorem variableDensity (s u v ds a b : ℝ) :
    (s*u-ds*a)+((1-s)*v+ds*b)=s*u+(1-s)*v-ds*(a-b) := by ring

theorem mixUnitDirection (x y s : ℝ) (hx : x=1) (hy : y=1) :
    s*x+(1-s)*y=1 := by rw [hx,hy]; ring

theorem coordinatePhase (a b c d : ℝ) :
    (a+b)*(c+d)-a*c=b*(c+d)+a*d := by ring

theorem inverseHeatJacobian (j p : ℝ) :
    (j*p)^2=j*(j*p^2) := by ring

theorem densityTail (s u e : ℝ) (he : 0 < e) :
    s*u ≤ e*u^2+s^2/(4*e) := by
  have h : 0 < 4*e := by linarith
  have h' : s*u-e*u^2 ≤ s^2/(4*e) := by
    apply (le_div_iff₀ h).mpr
    nlinarith only [sq_nonneg (2*e*u-s)]
  linarith

theorem variationalCorrection (x y u v : ℝ) (h : u+v=1) :
    (x-u*(x+y))+(y-v*(x+y))=0 := by
  nlinarith only [congrArg (fun z : ℝ => z*(x+y)) h]

theorem scalarTransportTarget (Y l r : ℝ) :
    Y-(Y-l-r)=l+r := by ring

theorem timeWeightAbs (s u : ℝ) (h : -1 ≤ u ∧ u ≤ 1) :
    (s-u)^2 ≤ 2*s^2+2 := by
  have h1 : u^2 ≤ 1 := by
    nlinarith [mul_nonneg (sub_nonneg.mpr h.2) (sub_nonneg.mpr h.1)]
  nlinarith only [h1,sq_nonneg (s+u)]

theorem minTiltBound (u v a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    min u v*(a+b) ≤ u*a+v*b := by
  rw [mul_add]
  exact add_le_add (mul_le_mul_of_nonneg_right (min_le_left _ _) ha)
    (mul_le_mul_of_nonneg_right (min_le_right _ _) hb)
end Calibration

section Lines
theorem cutoffDivergence (q a m d : ℝ) :
    a*(m*q)-m*d=m*(a*q-d) := by ring

theorem swappedLayerDerivative (p q u v x : ℝ) :
    p*q*(u*(x*v)-v*(x*u))=0 := by ring

theorem jointSource (p q dp dq u v : ℝ) :
    -(dp*q*v-p*dq*u)=(-dp*q*v+p*dq*u) := by ring

theorem localClockFactors (a b x y : ℝ) :
    (a*b)*(a*x-b*y)=a^2*b*x-a*b^2*y := by ring

theorem intervalVariance (m q : ℝ) :
    q-m^2 = (2*q-2*m*m)/2 := by ring

theorem centeredWeightedSquare {ι : Type*} (s : Finset ι) (f w : ι → ℝ)
    (m : ℝ) (h : ∑ i ∈ s, w i=1) (hm : ∑ i ∈ s, w i*f i=m) :
    ∑ i ∈ s, w i*(f i-m)^2 = (∑ i ∈ s, w i*(f i)^2)-m^2 := by
  calc
    _ = ∑ i ∈ s, (w i*(f i)^2-2*m*(w i*f i)+m^2*w i) := by
      apply Finset.sum_congr rfl
      intro i _
      ring
    _ = _ := by
      rw [Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum,
          ← Finset.mul_sum, h, hm]
      ring

theorem centerSignal {ι : Type*} (s : Finset ι) (r f : ι → ℝ)
    (m : ℝ) (h : ∑ i ∈ s, r i=0) :
    ∑ i ∈ s, r i*(f i-m) = ∑ i ∈ s, r i*f i := by
  simp only [mul_sub, Finset.sum_sub_distrib, ← Finset.sum_mul, h, zero_mul, sub_zero]

theorem sourceZeroIntegral {ι : Type*} (s : Finset ι) (r : ι → ℝ)
    (m : ℝ) (h : ∑ i ∈ s, r i=0) :
    ∑ i ∈ s, m*r i=0 := by rw [← Finset.mul_sum, h, mul_zero]

theorem reverseOrderedMarks (x y : ℝ) (hx : 0 ≤ x) (hy : y ≤ 1) :
    x*y ≤ x := by nlinarith [mul_le_mul_of_nonneg_left hy hx]

theorem orderUnderTies (w a b : ℝ) (hw : 0 ≤ w) (h : 1 ≤ a+b) :
    w ≤ w*a+w*b := by nlinarith [mul_le_mul_of_nonneg_left h hw]

theorem amplificationSquare (b x g : ℝ)
    (h1 : b^2 ≤ x) (h2 : x^2 ≤ g) : b^4 ≤ g := by
  nlinarith [mul_self_le_mul_self (sq_nonneg b) h1]

theorem varianceSign (p : ℝ) :
    1-(2*p-1)^2=4*p*(1-p) := by ring

theorem mismatchSign (p : ℝ) :
    4*p*(1-p) ≤ 4*p := by nlinarith [sq_nonneg p]

theorem signHardSwitch (x y : ℝ) (h : x^2=1) (g : y^2=1) :
    (x-y)^2=2*(1-x*y) := by nlinarith

theorem localClockSum {ι : Type*} (s : Finset ι) (u z : ι → ℝ)
    (bound : ℝ) (h : ∀ i ∈ s, 0 ≤ u i)
    (h' : ∀ i ∈ s, u i*z i ≤ bound) :
    ∑ i ∈ s, (u i)^2*z i ≤ (∑ i ∈ s, u i)*bound := by
  rw [Finset.sum_mul]
  apply Finset.sum_le_sum
  intro i hi
  nlinarith only [mul_le_mul_of_nonneg_left (h' i hi) (h i hi)]

theorem bandCut (r x y : ℝ) (hx : 0 ≤ x) (hy : r ≤ y) :
    r*x ≤ y*x := mul_le_mul_of_nonneg_right hy hx

theorem radialFilter (w x : ℝ) (hw : 0 < w) :
    w*(x^2/w)=x^2 := by field_simp

theorem centeredDoubleMode (a b c : ℝ) (h : a^2+b^2=c) :
    (a^2-c/2)+(b^2-c/2)=0 := by linarith

theorem adjointTwoLoop (z : ℝ) (h : 20*z=1) :
    2-40*z=0 := by linarith
end Lines
end Twins176


#print axioms Twins176.mixedPlaneTrace
#print axioms Twins176.mixedPlaneLower
#print axioms Twins176.inverseProducts
#print axioms Twins176.hardyCut
#print axioms Twins176.hardyYoung
#print axioms Twins176.liftCell
#print axioms Twins176.localEnergySplit
#print axioms Twins176.incidencePair
#print axioms Twins176.exactPairTangent
#print axioms Twins176.tensorSpatial
#print axioms Twins176.relativeSource
#print axioms Twins176.resolventBound
#print axioms Twins176.heatLossBridge
#print axioms Twins176.fourthDerivativeCost
#print axioms Twins176.oneLabelPrice
#print axioms Twins176.removedDirection
#print axioms Twins176.signalCancellation
#print axioms Twins176.productSquareControl
#print axioms Twins176.responseNormalize
#print axioms Twins176.positiveLossPayment
#print axioms Twins176.lowFrequencyRemainder
#print axioms Twins176.markovCut
#print axioms Twins176.reverseDifference
#print axioms Twins176.martingalePairSum
#print axioms Twins176.maximalSplit
#print axioms Twins176.fullColorProduct
#print axioms Twins176.projectedSquares
#print axioms Twins176.oneWallLeft
#print axioms Twins176.meetingAtBatch
#print axioms Twins176.simultaneousMeet
#print axioms Twins176.rareFactor
#print axioms Twins176.edgeThreshold
#print axioms Twins176.thresholdCost
#print axioms Twins176.overlapMask
#print axioms Twins176.splitOverlap
#print axioms Twins176.layerOrigin
#print axioms Twins176.layerCharge
#print axioms Twins176.layerResonance
#print axioms Twins176.chargeAccounting
#print axioms Twins176.subfamilyMass
#print axioms Twins176.mixedCompensator
#print axioms Twins176.uniformCancellation
#print axioms Twins176.mixPositiveDenom
#print axioms Twins176.mixSum
#print axioms Twins176.mixSmaller
#print axioms Twins176.variableDensity
#print axioms Twins176.mixUnitDirection
#print axioms Twins176.coordinatePhase
#print axioms Twins176.inverseHeatJacobian
#print axioms Twins176.densityTail
#print axioms Twins176.variationalCorrection
#print axioms Twins176.scalarTransportTarget
#print axioms Twins176.timeWeightAbs
#print axioms Twins176.minTiltBound
#print axioms Twins176.cutoffDivergence
#print axioms Twins176.swappedLayerDerivative
#print axioms Twins176.jointSource
#print axioms Twins176.localClockFactors
#print axioms Twins176.intervalVariance
#print axioms Twins176.centeredWeightedSquare
#print axioms Twins176.centerSignal
#print axioms Twins176.sourceZeroIntegral
#print axioms Twins176.reverseOrderedMarks
#print axioms Twins176.orderUnderTies
#print axioms Twins176.amplificationSquare
#print axioms Twins176.varianceSign
#print axioms Twins176.mismatchSign
#print axioms Twins176.signHardSwitch
#print axioms Twins176.localClockSum
#print axioms Twins176.bandCut
#print axioms Twins176.radialFilter
#print axioms Twins176.centeredDoubleMode
#print axioms Twins176.adjointTwoLoop

namespace Twins176
section Matching

theorem localizationDifference (a b x y : ℝ) :
    (a*x)*(b*y) - (a^2*x*y+b^2*x*y)/2 = -((a-b)^2*x*y)/2 := by ring

theorem twoNegativeGain (a h e m : ℝ)
    (ha : m/2 ≤ a) (hh : a ≤ h+e) (he : e ≤ m/4) :
    m/4 ≤ h := by linarith

theorem lowWindowContraction (x y C tau r : ℝ) (hy : 0 ≤ y)
    (h : x ≤ (C*tau+r)*y) (ht : C*tau+r ≤ 1/2) :
    x ≤ y/2 := by nlinarith [mul_le_mul_of_nonneg_right ht hy]

theorem localColorThreshold (r b : ℝ) (hr : 6/5 ≤ r) (hb : 0 ≤ b) :
    b ≤ (5/3)*(2+b*r/2) := by
  nlinarith [mul_le_mul_of_nonneg_left hr hb]

theorem exteriorOne (total removed : ℝ) (ht : 3/2 < total)
    (hu : removed ≤ 1) : 1 ≤ 2*(total-removed) := by linarith

theorem cutoffSquareSplit (p d a : ℝ) :
    2*p*d*a ≤ (p*d)^2/2+2*a^2 := by
  nlinarith only [sq_nonneg (p*d-2*a)]

theorem caccioppoliScalar (p d a t s : ℝ)
    (h : s = t+2*p*d*a-(p*d)^2) :
    s+(p*d)^2/2 ≤ t+2*a^2 := by
  linarith [cutoffSquareSplit p d a]

theorem inverseMass (u v x : ℝ) (h : u ≤ v) (hx : 0 ≤ x) :
    u*x ≤ v*x := by
  exact mul_le_mul_of_nonneg_right h hx

theorem gatedDifference (a x y p : ℝ) :
    a*(y-p) - a*(x-p) = a*(y-x) := by ring

theorem changingWallSum {ι : Type*} (s : Finset ι)
    (x y p w : ι → ℝ) (hw : ∀ i ∈ s, w i=1) :
    (∑ i ∈ s, w i*(y i-p i))-(∑ i ∈ s, w i*(x i-p i)) =
      ∑ i ∈ s, (y i-x i) := by
  rw [← Finset.sum_sub_distrib]
  apply Finset.sum_congr rfl
  intro i hi
  rw [hw i hi]
  ring

theorem logarithmicJump (x y r : ℝ) (hx : -r/2 ≤ x)
    (hy : y < -r) : r/2 < x-y := by linarith

theorem randomClockCost (t : ℝ) (ht : 0 < t) :
    1/(t*(1/(2*t))^2)=4*t := by
  field_simp
  ring

theorem multipleClockCost (t q : ℝ) (ht : 0 < t) (hq : 0 < q) :
    1/(t*(1/(4*q*t))^2)=16*q^2*t := by
  field_simp
  ring

theorem tailExponent (t q : ℝ) (ht : 0 < t) (hq : 0 < q) :
    2*q*(1/(4*q*t))-1/t= -1/(2*t) := by
  field_simp
  ring

theorem positiveOverlap (a b : ℝ) : min a b * max a b = a*b := by
  rcases le_total a b with h | h
  · rw [min_eq_left h, max_eq_right h]
  · rw [min_eq_right h, max_eq_left h, mul_comm]

theorem commonL2 (k u n c : ℝ) (hk : 0 ≤ k)
    (h : k ≤ u) (hc : u^2 ≤ n*c) : k^2 ≤ n*c := by
  exact le_trans (by simpa only [pow_two] using mul_self_le_mul_self hk h) hc

theorem semigroupPositive (a b h k : ℝ)
    (hp : 0 ≤ h) (hq : 0 ≤ k) (hf : h ≤ a) (hg : k ≤ b) :
    h*k ≤ a*b := mul_le_mul hf hg hq (le_trans hp hf)

theorem delayedClockRatio (t v a : ℝ) (ht : 0 ≤ t)
    (ha : 0 < a) (hv : a*t ≤ v) :
    a*(t-v) ≤ v := by
  have h := le_trans (mul_nonneg ha.le ht) hv
  nlinarith [mul_nonneg ha.le h]

theorem cumulativeThreshold (i R x y : ℝ)
    (hx : -2*(i-1)*R ≤ x) (hy : y < -(2*i-1)*R) :
    R < x-y := by linarith

theorem routeAbsorption (a b c : ℝ) (h : c*b < a)
    (hu : a ≤ 1) : c*b < 1 := by linarith

theorem matchingColorGap (p c s x y d : ℝ)
    (hp : c+2 ≤ p) (hs : 0 < s) (hx : x < d+s)
    (hy : d+p*s ≤ y) : c*s < y-x := by
  nlinarith [mul_le_mul_of_nonneg_right hp hs.le]

theorem positiveDriftBand (x y d e w : ℝ) (h : 4*w < d+e)
    (hx : -w ≤ x-d ∧ x-d ≤ w) (hy : -w ≤ y-e ∧ y-e ≤ w) :
    (d+e)/2 < x+y ∧ x+y < 3*(d+e)/2 := by
  constructor <;> linarith [hx.1,hx.2,hy.1,hy.2]

theorem inverseDirectionBand (x y d e w : ℝ) (h : d+e < -4*w)
    (hx : -w ≤ x-d ∧ x-d ≤ w) (hy : -w ≤ y-e ∧ y-e ≤ w) :
    -(d+e)/2 < -(x+y) ∧ -(x+y) < -3*(d+e)/2 := by
  constructor <;> linarith [hx.1,hx.2,hy.1,hy.2]

end Matching
end Twins176

#print axioms Twins176.localizationDifference
#print axioms Twins176.twoNegativeGain
#print axioms Twins176.lowWindowContraction
#print axioms Twins176.localColorThreshold
#print axioms Twins176.exteriorOne
#print axioms Twins176.cutoffSquareSplit
#print axioms Twins176.caccioppoliScalar
#print axioms Twins176.inverseMass
#print axioms Twins176.gatedDifference
#print axioms Twins176.changingWallSum
#print axioms Twins176.logarithmicJump
#print axioms Twins176.randomClockCost
#print axioms Twins176.multipleClockCost
#print axioms Twins176.tailExponent
#print axioms Twins176.positiveOverlap
#print axioms Twins176.commonL2
#print axioms Twins176.semigroupPositive
#print axioms Twins176.delayedClockRatio
#print axioms Twins176.cumulativeThreshold
#print axioms Twins176.routeAbsorption
#print axioms Twins176.matchingColorGap
#print axioms Twins176.positiveDriftBand
#print axioms Twins176.inverseDirectionBand

namespace Twins176
theorem resolventMinimizerScalar (a t u : ℝ) (ht : 0 < 1+t) :
    (a-u)^2+t*u^2 = a^2*t/(1+t)+(1+t)*(u-a/(1+t))^2 := by
  field_simp
  ring

theorem pathEnergyInterpolation (x y s : ℝ)
    (h : 0 ≤ s) (h1 : s ≤ 2*x*y) : s^2 ≤ 4*x^2*y^2 := by
  have k := mul_self_le_mul_self h h1
  nlinarith only [k]

theorem preservedRange (x y a b : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (he : x+y=a+b) :
    -(x+y) ≤ x-a ∧ x-a ≤ x+y := by constructor <;> linarith

theorem maximizeTail (t a b : ℝ) (ha : 0 < a) :
    b*t-a*t^2 ≤ b^2/(4*a) := by
  have h : 0 < 4*a := by linarith
  apply (le_div_iff₀ h).mpr
  nlinarith only [sq_nonneg (2*a*t-b)]
end Twins176

#print axioms Twins176.resolventMinimizerScalar
#print axioms Twins176.pathEnergyInterpolation
#print axioms Twins176.preservedRange
#print axioms Twins176.maximizeTail
