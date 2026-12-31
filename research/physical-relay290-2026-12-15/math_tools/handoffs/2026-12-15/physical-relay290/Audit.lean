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
namespace Relay290
open Finset


variable {ι : Type} {a b c d e f g h j k l m n p q r s t u v w x y z : ℝ}

/- RCY1–8, real denominators, costs, and truncations. -/
theorem minimumCap (hw : w ≤ l)
    (hx : w ≤ x + a) (hy : x ≤ y + b) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    w ≤ min (max 0 (min x y)) l + a + b := by
  rw [add_assoc, ← sub_le_iff_le_add]
  apply le_min
  · apply le_max_of_le_right
    exact le_min (by linarith) (by linarith)
  · linarith

theorem oddsBridge (p q s t r : ℝ) (hq : q ≠ 0) (ht : t ≠ 0) (hr : r ≠ 0) :
    p / q / (s / t) = (p / s) * (r / q) * (t / r) := by
  by_cases hs : s = 0
  · simp [hs]
  · field_simp

theorem posteriorId (ha : a ≠ 0)
    (hb : b ≠ 0) (hc : c ≠ 0) (hd : d ≠ 0) (hf : f ≠ 0)
    (hg : g ≠ 0) :
    (a * d / (b * c)) * (h / d) * (e / a) =
    (e * h / (f * g)) * (f / b) * (g / c) := by
  field_simp

theorem registeredUnion : (2*x - x^2) = 1-(1-x)^2 := by ring
theorem doubleMiss (hx : x ≤ 1) (hy : y ≤ 1) :
    x+y-x*y ≤ 1 := by nlinarith [mul_nonneg (sub_nonneg.mpr hx) (sub_nonneg.mpr hy)]
theorem gainOneArm (hx : 0 ≤ x) (hy : y ≤ 1) :
    y ≤ x+y-x*y := by nlinarith
theorem gainIfPastExcluded (hx : 0 ≤ x) (hy : y ≤ x) (hl : x ≤ 1) :
    0 ≤ 2*x-x^2-y := by nlinarith
theorem registeredHalf : (2:ℝ)*(1/2)-(1/2)^2=3/4 := by norm_num
theorem registeredWidths : (x+y-x*y-z) + x*y + z = x+y := by ring
theorem cutDisjoint (hs : 2*r+8 < b) :
    t-b+r+4 < t-r-4 := by linarith
theorem originBin (h1 : t-b-4 < x) (h2 : y ≤ t-b-4) : y < x := by linarith
theorem originCode (hj : a ≤ b+c) (hr : c ≤ d+e-f+g) :
    f ≤ b + (d-a)+e+g := by linarith
theorem emptyProbability (h : x ≤ 1/2 + t) (he : 0 ≤ y)
    (hf : z ≥ (1-x)*y) : z ≥ y/2 - t*y := by nlinarith
theorem lowLossFraction (h : 0 < 1-t) (hg : g ≤ t+(1-t)*p)
    (hq : z-e ≤ g) : (z-e-t)/(1-t) ≤ p := by
  rw [div_le_iff₀ h]; nlinarith
theorem emptyGap (h : 2*a = l+b+u) (he : |u| ≤ e)
    (hb : s ≥ w*b/2 - d) (hw : 0 ≤ w) :
    s ≥ w*(a-l/2)-d-w*e/2 := by
  nlinarith [mul_le_mul_of_nonneg_left (abs_le.mp he).2 hw]

/- TR3, TR6 and the Dirichlet inverse on an interval. -/
theorem headSquare (p q : ℝ) : 2*p*q ≤ p^2+q^2 := by nlinarith [sq_nonneg (p-q)]
theorem headCounts : 2*x = 1+x^2-(1-x)^2 := by ring
theorem entryProduct (x y z : ℝ) :
    (x+y+z)^2 - x^2-y^2 = 2*x*y+z*(2*(x+y)+z) := by ring
theorem productError : |(x+y+z)^2-x^2-y^2| ≤
    2*|x*y| + |z| *|2*(x+y)+z| := by
  rw [entryProduct, mul_assoc 2 x y]
  simpa only [abs_mul, abs_of_pos (show (0:ℝ)<2 by norm_num)] using
    abs_add_le (2*(x*y)) (z*(2*(x+y)+z))
theorem headEnvelope (hf : y^2 ≤ x*z) (hg : a^2 ≤ r*b) :
    a^2*y^2 ≤ r*b*(x*z) := by
  have hb : 0 ≤ r*b := le_trans (sq_nonneg _) hg
  exact mul_le_mul hg hf (sq_nonneg _) hb
theorem cyclicDifference :
    (a+b-c-d) - ((x+y-z-w)) =
    (a-x)+(b-y)-(c-z)-(d-w) := by ring
theorem slopeStep (h : 2*x ≤ y+z+a) : x-y ≤ z-x+a := by linarith
theorem curveOne (h : 2*y ≤ x+z+a) (h' : 2*z ≤ y+t+b) :
    3*y ≤ 2*x+t+2*a+b := by linarith
theorem endChord (hb : 1 < b) :
    (1-j/(b-1))*(w/b)+ (j/(b-1))*w = ((j+1)/b)*w := by
  have hh : b-1 ≠ 0 := by linarith
  have h0 : b ≠ 0 := by linarith
  field_simp
  ring


theorem greenLeft (hn : n ≠ 0) :
    2*(j*(n-k)/n) - ((j-1)*(n-k)/n) - ((j+1)*(n-k)/n) = 0 := by
  field_simp
  ring
theorem greenKnot (hn : n ≠ 0) :
    2*(k*(n-k)/n) - ((k-1)*(n-k)/n) - (k*(n-k-1)/n) = 1 := by
  field_simp
  ring
theorem greenPositive (hj : 0 ≤ j) (hk : k ≤ n) (hn : 0 < n) :
    0 ≤ j*(n-k)/n := by
  exact div_nonneg (mul_nonneg hj (sub_nonneg.mpr hk)) hn.le
theorem sumDefects (S : Finset ι) (F G : ι → ℝ) :
    max (∑ i ∈ S, F i - ∑ i ∈ S, G i) 0 ≤ ∑ i ∈ S, max (F i-G i) 0 := by
  rw [← Finset.sum_sub_distrib]
  exact max_le (sum_le_sum fun _ _ => le_max_left _ _)
    (sum_nonneg fun _ _ => le_max_right _ _)
theorem fullAverageBudget (S : Finset ι) (F G : ι → ℝ) (e : ℝ)
    (hw : ∀ i ∈ S, max (F i-G i) 0 ≤ e) :
    max (∑ i ∈ S, F i - ∑ i ∈ S, G i) 0 ≤ S.card * e := by
  refine le_trans (sumDefects S F G) ?_
  simpa only [sum_const, nsmul_eq_mul] using sum_le_sum hw

theorem centeredMark (x y z a b : ℝ) :
    2*x-y-z-(2*a-a^2-b) = 2*(x-a)-(y-a^2)-(z-b) := by ring
theorem segmentAverage (h : a = 2*x-y-z) (hx : x=b*t) (hy : y=b^2*t) (hz : z=c*t) :
    a = (2*b-b^2-c)*t := by rw [h,hx,hy,hz]; ring
theorem shortLoss (h : x ≤ b) (hy : y ≤ 1)
    (hx : 0 ≤ x) : x*y ≤ b := by nlinarith
theorem eventWeighted (h : 0 ≤ t) (ht : t ≤ 1) :
    t*(a-b) ≤ max (a-b) 0 := by
  by_cases hc : 0 ≤ a-b
  · exact le_trans (by nlinarith : t*(a-b) ≤ a-b) (le_max_left _ _)
  · exact le_trans (mul_nonpos_of_nonneg_of_nonpos h (le_of_not_ge hc)) (le_max_right _ _)

/- Two cuts, leakage and half-weight. -/
theorem differenceClock (h' : ℝ) (h : x+z = l) (hg : 2*r = l-h') (ha : 2*a = l+h') :
    r + a = x+z := by linarith
theorem chargeRows (h : x ≤ a+b+e) (hg : y ≤ c+d+f) :
    x+y ≤ a+c+b+d+e+f := by linarith
theorem pruningTwo (ha : x ≤ a+t) (hb : x ≤ b+e) :
    x ≤ min a b + max t e := by
  rcases le_total a b with h|h
  · rw [min_eq_left h]; linarith [le_max_left t e]
  · rw [min_eq_right h]; linarith [le_max_right t e]
theorem lowerFraction (h : a ≤ 1) (hp : 0 ≤ x) (hc : a ≥ 1-e) :
    0 ≤ x-a*x ∧ x-a*x ≤ e*x := by constructor <;> nlinarith
theorem doublingLoss (h : a*(2*x-y) ≤ (1-b)*a*x+t) :
    (1+b)*a*x ≤ a*y+t := by linarith
theorem stackedWalls (h : 4*q ≤ a+3*b+t) (hb : b ≤ a-d) :
    q ≤ a - 3*d/4 + t/4 := by linarith
theorem areaConstants (d : ℝ) (h1 : 1 ≤ d) (h2 : d ≤ 3) :
    1/4 ≤ 1-d/4 ∧ 1-d/4 ≤ 3/4 := by constructor <;> linarith
theorem twoBandGain : ((3:ℝ)/4)^2 > 1-3/4 := by norm_num


/- CC1–15. The two decays, clipping, and what the signed difference reads. -/
theorem halfClockPeak (x : ℝ) : x-x^2 ≤ 1/4 := by nlinarith [sq_nonneg (x-1/2)]
theorem doubleCount : (2*x-x^2)-x^2 = 2*(x-x^2) := by ring
theorem halfClockDifference : ((1:ℝ)/2)-((1:ℝ)/2)^2=1/4 := by norm_num
theorem disjointScore : |x-y| = max x y - min x y := by
  rcases le_total x y with h|h
  · rw [max_eq_right h, min_eq_left h, abs_of_nonpos (by linarith)]; ring
  · rw [max_eq_left h, min_eq_right h, abs_of_nonneg (by linarith)]
theorem maxJoin : max x y + min x y = x+y := by
  rcases le_total x y with h|h
  · rw [max_eq_right h, min_eq_left h, add_comm]
  · rw [max_eq_left h, min_eq_right h]
theorem longRemainder (ha : x ≤ a+p) (hb : y ≤ b+q) :
    max x y ≤ max a b + max p q := by
  exact max_le (ha.trans (add_le_add (le_max_left _ _) (le_max_left _ _)))
    (hb.trans (add_le_add (le_max_right _ _) (le_max_right _ _)))
theorem tripleArch (ha : x ≤ t+a) (hb : y ≤ t+b)
    (hc : 0 ≤ a) (hd : 0 ≤ b) : max x y ≤ t + a + b :=
  max_le (by linarith) (by linarith)
theorem residueLower (hs : y ≥ p*x-d) (h : x ≥ g-v) (hp : 0 ≤ p) :
    y ≥ p*g - p*v-d := by nlinarith
theorem omissionCharge (h : 4*x ≤ v+e) : v-x ≥ 3*v/4-e/4 := by linarith
theorem chargeTwice (h : b ≥ 3*a/4-u) (k : c ≥ 3*b/4-v) :
    c ≥ (3/4)^2*a-3*u/4-v := by linarith
theorem pairDefect (h : 2*x = (2*t-t^2)*a + b)
    (k : 2*y = t^2*a+b) : x-y=(t-t^2)*a := by linarith
theorem positiveGain (k : 0 < t) (h : t < 1) : 0 < t-t^2 := by nlinarith

#print axioms minimumCap
#print axioms oddsBridge
#print axioms posteriorId
#print axioms registeredUnion
#print axioms doubleMiss
#print axioms gainOneArm
#print axioms gainIfPastExcluded
#print axioms registeredHalf
#print axioms registeredWidths
#print axioms cutDisjoint
#print axioms originBin
#print axioms originCode
#print axioms emptyProbability
#print axioms lowLossFraction
#print axioms emptyGap
#print axioms headSquare
#print axioms headCounts
#print axioms entryProduct
#print axioms productError
#print axioms headEnvelope
#print axioms cyclicDifference
#print axioms slopeStep
#print axioms curveOne
#print axioms endChord
#print axioms greenLeft
#print axioms greenKnot
#print axioms greenPositive
#print axioms sumDefects
#print axioms fullAverageBudget
#print axioms centeredMark
#print axioms segmentAverage
#print axioms shortLoss
#print axioms eventWeighted
#print axioms differenceClock
#print axioms chargeRows
#print axioms pruningTwo
#print axioms lowerFraction
#print axioms doublingLoss
#print axioms stackedWalls
#print axioms areaConstants
#print axioms twoBandGain
#print axioms halfClockPeak
#print axioms doubleCount
#print axioms halfClockDifference
#print axioms disjointScore
#print axioms maxJoin
#print axioms longRemainder
#print axioms tripleArch
#print axioms residueLower
#print axioms omissionCharge
#print axioms chargeTwice
#print axioms pairDefect
#print axioms positiveGain

end Relay290
