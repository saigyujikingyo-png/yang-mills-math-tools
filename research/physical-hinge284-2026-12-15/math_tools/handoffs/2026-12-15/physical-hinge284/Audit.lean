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
namespace Hinge284
open Finset
variable {ι : Type} {a b c d e f g h l m n p q r s t u v w x y z : ℝ}

/- FA4 and FJ3. The finite geometry is checked separately. -/
theorem scoreSquare (h : a^2 + b^2 = 1) :
    b^2 ≤ 2 * (1-a) := by nlinarith [sq_nonneg (1-a)]

theorem sumSix (hs : 0 ≤ s) (hl : 2*(x-h) ≤ s)
    (hm : s^2 ≤ 6*m) (_hh : 0 ≤ h) (hx : 0 ≤ x) :
    (x^2-2*x*h)/3 ≤ m/2 := by
  by_cases hc : x ≤ h
  · nlinarith [mul_le_mul_of_nonneg_left hc hx, sq_nonneg s]
  · nlinarith [sq_nonneg h]

theorem firstHop (h₁ : 2*(x-h) ≤ s) (h₂ : s-6*h ≤ y) :
    2*(x-4*h) ≤ y := by linarith

theorem repeatCount : (2:ℝ)*2^2+14 = 22 := by norm_num

theorem sumTwentytwo (hs : 0 ≤ s) (hl : 2*(x-4*h) ≤ s)
    (hm : s^2 ≤ 22*m) (_hh : 0 ≤ h) (hx : 0 ≤ x) :
    (x^2-8*x*h)/11 ≤ m/2 := by
  by_cases hc : x ≤ 4*h
  · nlinarith [mul_le_mul_of_nonneg_left hc hx, sq_nonneg s]
  · nlinarith [sq_nonneg h]

theorem sumFive (hs : 0 ≤ s) (hl : x-h ≤ s) (hm : s^2 ≤ 5*m)
    (_hh : 0 ≤ h) (hx : 0 ≤ x) : (x^2-2*x*h)/10 ≤ m/2 := by
  by_cases hc : x ≤ h
  · nlinarith [mul_le_mul_of_nonneg_left hc hx, sq_nonneg s]
  · nlinarith [sq_nonneg h]

theorem starCombine (hp : w^2+r^2=1) (hr : w ≤ 1) (hh : 0 ≤ h) :
    1-r+173/330*(1-r^2)-h*(2/3+8/11+1/5)
      ≤ 1-r+(w^2-2*w*h)/3+(w^2-8*w*h)/11+(w^2-2*w*h)/10 := by
  nlinarith [mul_le_mul_of_nonneg_right hr hh]

theorem starMinimum (ha : -1 ≤ x) (hb : x ≤ 1/200) :
    20032787/13200000 ≤
    1-x+173/330*(1-x^2)-1/1000*(2/3+8/11+1/5) := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hb) (sub_nonneg.mpr ha)]

theorem gateCost (h : 20032787/13200000 ≤ x) : 6 < 4*x := by linarith

theorem starCount : (4:ℕ) * (1+6+16+5) = 112 := by norm_num

theorem tracePrice : (3:ℝ)/2*112=168 := by norm_num

theorem slopeCost (h : 1/3 < x) : 0 < 6*x-2 := by linarith

theorem slopeLimit (h : 165/503 < x) : 2 < 4*(503/330)*x := by linarith

theorem localTilt :
    -2*((1:ℝ)/8)^2+1/8/2=1/32 := by norm_num

theorem faceField (h : r ≤ 6) (hm : r^2-s^2=x^2)
    (hl : 0 ≤ r-s) : x^2 ≤ 12*(r-s) := by
  nlinarith [mul_nonneg (sub_nonneg.mpr (show r+s ≤ 12 by linarith)) hl]

/- FA6–8. -/
theorem midpointDot (h : a=b) : (a-b)/2=0 := by linarith

theorem reverseSlope (ha : d/2 ≤ x) (hb : d/2 ≤ y) (hc : 0 ≤ c) :
    c*d/4 ≤ c*(x+y)/4 := by
  nlinarith [mul_le_mul_of_nonneg_left (show d ≤ x+y by linarith) hc]

theorem reverseSlopeOpen (ha : d/3 ≤ x) (hb : d/3 ≤ y) (hc : 0 ≤ c) :
    c*d/6 ≤ c*(x+y)/4 := by
  nlinarith [mul_le_mul_of_nonneg_left (show 2*d/3 ≤ x+y by linarith) hc]

theorem curvatureFour (p q r s : ℝ) :
    (p+q+r+s)^2 ≤ 4*(p^2+q^2+r^2+s^2) := by
  nlinarith [sq_nonneg (p-q), sq_nonneg (p-r), sq_nonneg (p-s),
    sq_nonneg (q-r), sq_nonneg (q-s), sq_nonneg (r-s)]

theorem pairedStep (b d : ℝ) :
    b*d/4*(d/96) - 12*b*(d/96)^2 = b*d^2/768 := by ring

theorem pairedStepOpen (b d : ℝ) :
    b*d/6*(d/144) - 12*b*(d/144)^2 = b*d^2/1728 := by ring

theorem afterTwoCuts (b d : ℝ) :
    (b*d^2/1728)/4 = 2*b*d^2/13824 := by ring

theorem weightedBad (h : a < d/2) (hp : (1-x)*d-x ≤ a) :
    d < 2*x*(1+d) := by linarith

theorem thinPick (h : n * 16*m*b < p*r) (hr : r ≤ 2*b*x) (hp : 0 ≤ p)
    (hb : 0 < b) : n*(4*m) < p*x/2 := by
  apply lt_of_mul_lt_mul_left _ hb.le
  nlinarith only [h, mul_le_mul_of_nonneg_left hr hp]

theorem survived (hx : x ≤ p/2) (ha : p ≤ a) :
    p/2 ≤ a-x := by linarith

theorem tailBoth (hb : b ≤ x) (hr : r ≤ t*x) (_ht : 0 ≤ t) :
    b+r ≤ (1+t)*x := by nlinarith

theorem pairBudget (h : a ≤ x+y) (ht : 0 ≤ t) :
    Real.exp (t*a) ≤ Real.exp (t*x) * Real.exp (t*y) := by
  rw [← Real.exp_add]
  exact Real.exp_le_exp.mpr (by nlinarith [mul_le_mul_of_nonneg_left h ht])

theorem recordFactor (x y : ℝ) (hy : y ≠ 0) :
    (x/y)^2 * y * y = x^2 := by field_simp

theorem postSelect (s : Finset ι) (p z : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hu : ∀ i ∈ s, z i ≤ x)
    (hn : ∑ i ∈ s, p i ≤ 1) (hx : 0 ≤ x) :
    ∑ i ∈ s, p i * z i ≤ x := by
  calc
    _ ≤ ∑ i ∈ s, p i * x := Finset.sum_le_sum fun i hi =>
      mul_le_mul_of_nonneg_left (hu i hi) (hp i hi)
    _ = (∑ i ∈ s, p i)*x := (Finset.sum_mul _ _ _).symm
    _ ≤ x := by nlinarith


/- HC1–8. -/
theorem tiltMargin (d : ℝ) (hd : 0 < d) :
    0 < d^2/6912-d^2/50000/2 := by nlinarith [sq_pos_of_pos hd]

theorem energyCompare (h : r ≤ a+b) (hr : 0 ≤ r) :
    r^2 ≤ 2*a^2+2*b^2 := by nlinarith [sq_nonneg (a-b)]

theorem triangleSelect (hs : x+y ≤ p+q) (hp : p < t) (hq : q < t) :
    x < t ∨ y < t := by
  by_cases h : x < t
  · exact Or.inl h
  · exact Or.inr (by linarith)

theorem actionSum (h : -(p+q) ≤ x+y) (hp : p < t) (hq : q < t) :
    -t < x ∨ -t < y := by
  by_cases h₁ : -t < x
  · exact Or.inl h₁
  · exact Or.inr (by linarith)

theorem rootBudget (hn : 0 < n) (hq : q < t^2*n) (ht : 0 < t)
    (hp : p^2 ≤ q*n) : p < t*n := by
  have ha : 0 < t*n := mul_pos ht hn
  have h := mul_lt_mul_of_pos_right hq hn
  by_contra! h₁
  nlinarith [mul_self_le_mul_self ha.le h₁]

theorem priceOvershoot (h : 0 < d) (hu : d ≤ 1) :
    2*(d^2/50000)+4*(d^2/50000) < d/6 := by nlinarith

theorem continuedMass (hl : d/2 ≤ a) (he : a-b < d/6) :
    d/3 < b := by linarith

theorem paidError (ht : 0 < t) (hq : t^2*n ≤ q) (hs : s ≤ 2*n+2*q) :
    2*s ≤ 4*(1+1/t^2)*q := by
  have h : n ≤ 1/t^2*q := by
    rw [div_mul_eq_mul_div, le_div_iff₀ (sq_pos_of_pos ht)]
    linarith
  linarith

theorem paidEvent (hs : s ≤ 4*n) (hz : 2*n ≤ p+q) :
    2*s ≤ 4*(p+q) := by linarith

theorem sharedFinite (s : Finset ι) (u v x : ι → ℝ)
    (hx : ∀ i ∈ s, 0 ≤ x i) :
    ∑ i ∈ s, u i*v i*x i ≤ ∑ i ∈ s, ((u i)^2+(v i)^2)/2*x i := by
  apply Finset.sum_le_sum
  intro i hi
  exact mul_le_mul_of_nonneg_right (by nlinarith [sq_nonneg (u i-v i)]) (hx i hi)

theorem logPenalty (ha : a ≤ b) : Real.exp a ≤ Real.exp b :=
  Real.exp_le_exp.mpr ha

theorem tailDensity (ha : a ≤ Real.exp u) (hp : 0 ≤ u)
    (he : 0 < e) (hs : t < b-2*u/e) :
    a ≤ Real.exp (e*b)*Real.exp (-e*t) := by
  rw [← Real.exp_add]
  have hr := (div_lt_iff₀ he).mp (show 2*u/e < b-t by linarith)
  exact ha.trans (Real.exp_le_exp.mpr (by linarith))

theorem tailCash (h₁ : a ≤ x+y) (h₂ : b ≤ z+y) :
    a+b ≤ x+z+2*y := by linarith

theorem paidOnSource (h : r ≤ 4*(d+e+4*u)+t) (hd : d ≤ x)
    (he : e ≤ x) (hu : u ≤ x) (ht : t ≤ x) : r ≤ 25*x := by linarith

theorem deleteMass (r x : ℝ) (hr : 0 < r) (hp : r*x ≤ b) :
    x ≤ b/r := by rw [le_div_iff₀ hr]; linarith

theorem finiteTape (s : Finset ι) (p q : ι → ℝ) (_hn : 0 ≤ n)
    (h : ∀ i ∈ s, p i ≤ n*q i) :
    ∑ i ∈ s, p i ≤ n * (∑ i ∈ s, q i) := by
  rw [Finset.mul_sum]
  exact Finset.sum_le_sum h


theorem expenditure (hz : x ≤ 4*(a+b)+4*(1+c)*q)
    (ht : 0 ≤ t) (he : 8*t ≤ e) (hc : 4*(1+c)*t ≤ 1)
    (hs : 0 ≤ a+b) (hq : 0 ≤ q) :
    t*x-q ≤ e*(a+b)/2 := by
  linarith only [mul_le_mul_of_nonneg_left hz ht,
    mul_le_mul_of_nonneg_right he hs, mul_le_mul_of_nonneg_right hc hq]

theorem compensated (h : p*d ≤ s) :
    p*d + q*s ≤ (1+q)*s := by linarith

theorem tails (he : t ≤ x) (hl : y ≤ r*t/2) (hr : 0 ≤ r) :
    r*t/2 ≤ r*x-y := by nlinarith [mul_le_mul_of_nonneg_left he hr]

theorem partitionWeight (h : 0 < p) (hk : p ≤ y) (hq : x ≤ z) :
    p * Real.exp (-z) ≤ y * Real.exp (-x) := by
  exact mul_le_mul hk (Real.exp_le_exp.mpr (by linarith))
    (Real.exp_pos _).le (h.le.trans hk)

theorem gibbsRelative (h : 0 < p) (x : ℝ) :
    p * (Real.exp x / p) = Real.exp x := by
  field_simp

theorem logMoment (x : ℝ) : x ≤ Real.exp x := by linarith [Real.add_one_le_exp x]

#print axioms scoreSquare
#print axioms sumSix
#print axioms firstHop
#print axioms repeatCount
#print axioms sumTwentytwo
#print axioms sumFive
#print axioms starCombine
#print axioms starMinimum
#print axioms gateCost
#print axioms starCount
#print axioms tracePrice
#print axioms slopeCost
#print axioms slopeLimit
#print axioms localTilt
#print axioms faceField
#print axioms midpointDot
#print axioms reverseSlope
#print axioms reverseSlopeOpen
#print axioms curvatureFour
#print axioms pairedStep
#print axioms pairedStepOpen
#print axioms afterTwoCuts
#print axioms weightedBad
#print axioms thinPick
#print axioms survived
#print axioms tailBoth
#print axioms pairBudget
#print axioms recordFactor
#print axioms postSelect
#print axioms tiltMargin
#print axioms energyCompare
#print axioms triangleSelect
#print axioms actionSum
#print axioms rootBudget
#print axioms priceOvershoot
#print axioms continuedMass
#print axioms paidError
#print axioms paidEvent
#print axioms sharedFinite
#print axioms logPenalty
#print axioms tailDensity
#print axioms tailCash
#print axioms paidOnSource
#print axioms deleteMass
#print axioms finiteTape
#print axioms expenditure
#print axioms compensated
#print axioms tails
#print axioms partitionWeight
#print axioms gibbsRelative
#print axioms logMoment

end Hinge284
