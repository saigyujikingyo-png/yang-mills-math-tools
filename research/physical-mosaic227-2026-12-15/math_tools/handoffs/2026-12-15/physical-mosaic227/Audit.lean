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
namespace Mosaic227

/- No model of the Wilson integrals in this file. -/

theorem crossingCharge {x y c u : ℝ} (hu : 0 < u)
    (h : x*u ≤ c*y) : x ≤ c*y/u :=
  (le_div_iff₀ hu).2 h

theorem twoBudgets {r a b c : ℝ} (ha : a ≤ r)
    (hb : b ≤ c*r) : a+b ≤ (1+c)*r := by linarith

theorem sameDirection {a b : ℝ} (ha : a < b) (hb : b < a) : False := by linarith

theorem inverseCross {p q : ℝ} (hp : 0 < p) (hq : 0 < q)
    (h : p/q < 1) : 1 < q/p := by
  rw [div_lt_one hq] at h
  exact (one_lt_div hp).2 h

theorem directVsCrossed {a b c d t : ℝ} (ha : a ≠ 0) (hb : b ≠ 0) :
    (a*b*t) * (c*d/(a*b)) = c*d*t := by
  field_simp

theorem unionOfEvents {a b c d : ℝ} (ha : a ≤ b) (hc : c ≤ d) :
    a+c ≤ b+d := add_le_add ha hc

theorem chainPacking {s t u : ℝ} (ht : s ≤ 1) (hu : u ≤ 1-s)
    (h : t ≤ u) : s+t ≤ 1 ∧ s ≤ 1 := ⟨by linarith,ht⟩

theorem chainClosure {x y p : ℝ} (hx : x ≤ p) (hy : y ≤ 1-p) :
    x+y ≤ 1 := by linarith

theorem disjointIntervals {x y a b : ℝ} (h : x+a ≤ y) (hb : y+b ≤ 1) :
    x+a+b ≤ 1 := by linarith

theorem packingTime {p r : ℝ} (hq : p ≤ 1) (hr : 0 ≤ r) :
    0 ≤ min r (1-p) ∧ p+min r (1-p) ≤ 1 := by
  constructor
  · exact le_min hr (sub_nonneg.mpr hq)
  · linarith [min_le_right r (1-p)]

theorem costLinear {a b r : ℝ}
    (h : a ≤ b*r) : a ≤ max 0 (b*r) :=
  le_trans h (le_max_right _ _)

theorem extremalKernel {r w u : ℝ} (hr : 0 < r) (hw : 0 < w)
    (hu : w*u < 1) : 1/(1/r) = r ∧ 1/w > u := by
  constructor
  · field_simp
  · apply (lt_div_iff₀ hw).2
    linarith

theorem weightedExample {r w : ℝ} (hr : 0 < r) :
    min w (1/r)*r = min (w*r) 1 := by
  rcases le_total w (1/r) with h|h
  · rw [min_eq_left h, min_eq_left ((le_div_iff₀ hr).1 h)]
  · rw [min_eq_right h,min_eq_right ((div_le_iff₀ hr).1 h)]
    field_simp

theorem crossingCoeff {u b r : ℝ} (hu : u ≠ 0) :
    (1+b/u)*r = r+b*r/u := by field_simp

theorem selectorLoss {p q r k : ℝ} (h : p ≤ q+k*r) :
    p-q ≤ k*r ∧ p ≤ q+k*r := ⟨by linarith, h⟩

theorem failBudget {x y a : ℝ} (h : x ≤ a) (g : y ≤ a) :
    x+y ≤ 2*a := by linarith

theorem rootBudget {b x a y z : ℝ} (f : x ≤ a) (g : y ≤ a)
    (h : z ≤ b*a^2) : x+y+z ≤ 2*a+b*a^2 := by linarith

theorem posteriorOdds {v : ℝ} (hv : v ≠ 0) : v*((1-v)/v) = 1-v := by field_simp

theorem posteriorReciprocal {p q : ℝ} (hp : p ≠ 0) (hq : p+q ≠ 0) :
    1/(1+q/p) = p/(p+q) := by field_simp

theorem majorityMarker {a b : ℝ} (h : a+b ≤ 1)
    (ha : 1-a < a) : b ≤ 1-b := by linarith

theorem ratioThreshold {p u : ℝ} (hp : 0 < p) (hu : 0 ≤ u)
    (h : (1-p)/p < u) : 1/(1+u) < p := by
  apply (div_lt_iff₀ (by linarith : 0 < 1+u)).2
  have q := (div_lt_iff₀ hp).1 h
  linarith

theorem truePosteriorSum {n : ℕ} (p : Fin n → ℝ) (hp : ∀ j, 0 < p j)
    (h : ∑ j, p j = 1) :
    ∑ j, p j*((1-p j)/p j) = (n : ℝ)-1 := by
  simp_rw [fun j => posteriorOdds (hp j).ne']
  rw [Finset.sum_sub_distrib,h]
  simp

theorem markingMoment {n : ℕ} (p f : Fin n → ℝ) (hp : ∀ j, 0 < p j) :
    ∑ j, p j*((1-p j)/p j)*f j = ∑ j, (1-p j)*f j := by
  simp_rw [fun j => posteriorOdds (hp j).ne']

theorem orderedCounterexample :
    (11747:ℝ)/12771 > 284889/401491 ∧
    (773483:ℝ)/3613419 < 284889/401491 := by norm_num

theorem markedThreeCycle :
    (2:ℝ)*(1/8) < 1 ∧ (2:ℝ)^3 > 1 := by norm_num

theorem missPosterior {b t u : ℝ} (hu : 0 ≤ u) (h : b/(1+u) ≤ t) :
    b ≤ t*(1+u) := (div_le_iff₀ (by linarith : 0 < 1+u)).1 h

theorem reverseGuess {h q s d u : ℝ} (hr : h ≤ q+d)
    (h0 : 0 ≤ u) (hd : d/(1+u) ≤ s) : h ≤ q+(1+u)*s := by
  linarith [missPosterior h0 hd]

theorem factorialOptimize {a n c : ℝ} (hn : 0 < n) (ha : 0 < a)
    (hc : 0 ≤ c) (h1 : a-1 ≤ n*c) (h2 : n*c ≤ a) :
    (a-1)/n + n*c^2/a ≤ 2*c := by
  have t : n*c^2/a ≤ c := by
    apply (div_le_iff₀ ha).2
    nlinarith [mul_le_mul_of_nonneg_right h2 hc]
  linarith [(div_le_iff₀ hn).2 (by linarith : a-1 ≤ c*n)]

theorem integerTruncate {x y z : ℝ} (hx : x ≤ y) (hz : 0 < z) :
    x/z ≤ y/z := div_le_div_of_nonneg_right hx hz.le

theorem priceCancel {p a b c : ℝ} (hp : p ≠ 0) (ha : a ≠ 0) (hb : b ≠ 0) :
    p*a/(p*b)*(c/a) = c/b := by field_simp

theorem productPrice {x y m : ℝ} (hx : x ≠ 0) (hy : y ≠ 0) :
    x*y*(m/x/y) = m := by field_simp

theorem firstExposure {p q v : ℝ} (h : p+q ≤ v) (hp : 0 ≤ p) :
    q ≤ v := by linarith

theorem pivotOpt {x y z : ℝ} (hx : 0 < x) (hy : x^2 = y)
    (hz : x*z = y) : x+z = 2*x := by
  have q : x *(z-x) = 0 := by linarith
  rcases mul_eq_zero.mp q with a|a
  · linarith
  · linarith

theorem shortPrice {a b c h : ℝ} (ha : a ≤ h*c) (hb : b ≤ h*c) :
    a+b ≤ 2*h*c := by linarith

theorem cycleSave {k j : ℝ} (hk : 2 ≤ k) :
    j ≤ 4*max 0 ((k-1)/(2*k)*j) := by
  by_cases hj : j ≤ 0
  · linarith [le_max_left (0:ℝ) ((k-1)/(2*k)*j)]
  have key : (1:ℝ)/4 ≤ (k-1)/(2*k) := by
    apply (le_div_iff₀ (by linarith : 0 < 2*k)).2
    linarith
  linarith [mul_le_mul_of_nonneg_right key (by linarith : 0 ≤ j),
            le_max_right (0:ℝ) ((k-1)/(2*k)*j)]

theorem cycleCost {k b : ℝ} (hk : k ≠ 0) :
    (k-1)/(2*k)*(2*k*b) = (k-1)*b := by field_simp

theorem appendOne {u v n : ℝ} (hn : n ≠ 0) (h : v = u/n) :
    u+(n-1)*v = u*(1+(n-1)/n) := by rw [h]; field_simp

theorem discardCycles {a b x c : ℝ} (h : x ≤ a*b) (h0 : 0 ≤ b)
    (ha : a ≤ c) : x ≤ c*b := le_trans h (mul_le_mul_of_nonneg_right ha h0)

theorem commonInterval {a b d : ℝ} (hd : 0 < d) (hd1 : d ≤ 1) :
    (1+a/d)*b*d = (d+a)*b ∧ d+a ≤ 1+a := by
  constructor
  · field_simp
  · linarith

theorem rowError {v u p q : ℝ} (hu : 0 < u) (hv : 0 ≤ v)
    (h1 : v ≤ p) (h2 : u ≤ q) : v ≤ p*(q/(1+q))*(1+1/u) := by
  apply le_trans h1
  have hq : 0 < 1+q := by linarith
  have k : 1 ≤ q/(1+q)*(1+1/u) := by
    field_simp
    linarith
  rw [mul_assoc]
  simpa using mul_le_mul_of_nonneg_left k (by linarith : 0 ≤ p)

theorem divideJoint {u a b c : ℝ} (hu : 0 < u) (h : a*u ≤ b+c) :
    a ≤ (b+c)/u := (le_div_iff₀ hu).2 h

theorem uniformPairCollision {D : ℝ} (hd : 1 < D) :
    0 < 1-1/D ∧ 1-1/D < 1 := by
  have : 0 < D := by linarith
  have p : 1/D < 1 := (div_lt_one this).2 hd
  constructor
  · linarith
  · linarith [one_div_pos.mpr this]


theorem coefficientLimit {y b m : ℝ} (h : y ≤ b+m) (hb : b ≤ 2*m) :
    y ≤ 3*m := by linarith

theorem sparseWeight {n i s : ℝ} (hi : i ≤ n)
    (hs : 1 ≤ s) : (s-1)*i ≤ (s-1)*n := by
  exact mul_le_mul_of_nonneg_left hi (by linarith)

theorem conditionalMark {p a : ℝ} (hp : 0 ≤ p) (h1 : p ≤ 1) (h : p ≤ a) :
    p^2 ≤ a := by nlinarith

theorem partialAlternative {a b c : ℝ} (ha : 0 ≤ a)
    (h : a < b) : a+c < b+c ∧ 0 < b := by constructor <;> linarith

theorem twoTailBudget {p q t : ℝ} (hp : p ≤ t) (hq : q ≤ p) : q ≤ t :=
  hq.trans hp

theorem cycleRatio {x w : ℝ} (hw : 0 ≤ w) (hx : x ≠ 0) :
    w*x/x = w ∧ 0 ≤ w := ⟨by field_simp,hw⟩

theorem sparseQ {a b s : ℝ} (ha : 0 < a) (hb : 0 ≤ b) (hs : s ≤ a) :
    b*s/a ≤ b := (div_le_iff₀ ha).2 (mul_le_mul_of_nonneg_left hs hb)

theorem calibrationBound {a b x : ℝ}
    (ha : 0 ≤ a) (hx : x^2 ≤ a*b) :
    |x| ≤ Real.sqrt a * Real.sqrt b := by
  rw [← Real.sqrt_mul ha, ← Real.sqrt_sq_eq_abs]
  exact Real.sqrt_le_sqrt hx

theorem binaryPressure {n x y z : ℝ}
    (h : x ≤ y + z) (hy : y ≤ n) : x ≤ n + z := by linarith

theorem entropySlack {L r a h : ℝ}
    (he : L ≤ r+a) (hh : h ≤ L) : h-r ≤ a := by linarith

theorem cycleAverage {l n : ℝ} (hl : 2 ≤ l) (hn : 0 ≤ n) :
    n/4 ≤ (l-1)/(2*l)*n := by
  have key : (1:ℝ)/4 ≤ (l-1)/(2*l) :=
    (le_div_iff₀ (by linarith : 0 < 2*l)).2 (by linarith)
  linarith [mul_le_mul_of_nonneg_right key hn]

theorem crossingMenu {w b i k : ℝ} (hb : b ≥ i) (h : 0 ≤ w) (hk : 0 < k) :
    (1+i/k)*w ≤ (1+b/k)*w :=
  mul_le_mul_of_nonneg_right (add_le_add_right (div_le_div_of_nonneg_right hb hk.le) _) h

#print axioms crossingCharge
#print axioms twoBudgets
#print axioms sameDirection
#print axioms inverseCross
#print axioms directVsCrossed
#print axioms unionOfEvents
#print axioms chainPacking
#print axioms chainClosure
#print axioms disjointIntervals
#print axioms packingTime
#print axioms costLinear
#print axioms extremalKernel
#print axioms weightedExample
#print axioms crossingCoeff
#print axioms selectorLoss
#print axioms failBudget
#print axioms rootBudget
#print axioms posteriorOdds
#print axioms posteriorReciprocal
#print axioms majorityMarker
#print axioms ratioThreshold
#print axioms truePosteriorSum
#print axioms markingMoment
#print axioms orderedCounterexample
#print axioms markedThreeCycle
#print axioms missPosterior
#print axioms reverseGuess
#print axioms factorialOptimize
#print axioms integerTruncate
#print axioms priceCancel
#print axioms productPrice
#print axioms firstExposure
#print axioms pivotOpt
#print axioms shortPrice
#print axioms cycleSave
#print axioms cycleCost
#print axioms appendOne
#print axioms discardCycles
#print axioms commonInterval
#print axioms rowError
#print axioms divideJoint
#print axioms uniformPairCollision
#print axioms coefficientLimit
#print axioms sparseWeight
#print axioms conditionalMark
#print axioms partialAlternative
#print axioms twoTailBudget
#print axioms cycleRatio
#print axioms sparseQ
#print axioms calibrationBound
#print axioms binaryPressure
#print axioms entropySlack
#print axioms cycleAverage
#print axioms crossingMenu

end Mosaic227
