import Mathlib.Data.Real.Basic
import Mathlib.Analysis.MeanInequalities
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite algebra for FP1–48. Measure and transfer arguments are in README.md. -/
noncomputable section
namespace Polar189
open Finset

-- Two offset choices and the side-conditioned square in FP2–5.
theorem offsetFour (w : ℝ) (hw : w < 1/4) :
    0 < 1/4-w ∧ 0 < 1/3-w := by constructor <;> linarith

theorem roomForSide (c : ℝ) (hc : c ≤ 1/2) :
    7/16 < 1-c := by linarith

theorem timeSlots (v : ℝ) (hv : v < 1/2) :
    0 < (1-2*v)/5 ∧ v+v+4*((1-2*v)/5)<1 := by constructor <;> linarith

theorem twoPlacements (n m p q : ℝ) :
    (n-m)*(p-q)=(n*p-n*q)+(n*p-m*p)-(n*p-m*q) := by ring

theorem twoPlacementsWeighted {ι : Type} (s : Finset ι)
    (w n m p q : ι → ℝ) :
    (∑ i ∈ s, w i*((n i-m i)*(p i-q i))) =
      (∑ i ∈ s, w i*(n i*p i-n i*q i))+
      (∑ i ∈ s, w i*(n i*p i-m i*p i))-
      (∑ i ∈ s, w i*(n i*p i-m i*q i)) := by
  rw [← sum_add_distrib, ← sum_sub_distrib]
  exact sum_congr rfl (fun i _ => by ring)

theorem threeErrors (u v w t : ℝ) (hu : |u| ≤ t) (hv : |v| ≤ t)
    (hw : |w| ≤ t) : |u+v-w| ≤ 3*t := by
  linarith [abs_add_le u v, abs_sub (u+v) w]

theorem roomsSquare {ι : Type} (s : Finset ι) (a : ι → ℝ) :
    (∑ i ∈ s, a i)^2 ≤ s.card*(∑ i ∈ s, (a i)^2) := by
  simpa using Finset.sum_mul_sq_le_sq_mul_sq s (fun _ => (1:ℝ)) a

theorem rectangle {ι κ : Type} (s : Finset ι) (t : Finset κ)
    (f : ι → ℝ) (g : κ → ℝ) :
    (∑ i ∈ s, ∑ j ∈ t, f i*g j) = (∑ i ∈ s, f i)*(∑ j ∈ t, g j) := by
  simp only [Finset.mul_sum, Finset.sum_mul]
  exact Finset.sum_comm

theorem signedSquare {ι : Type} (s : Finset ι) (d f : ι → ℝ) :
    (∑ i ∈ s, ∑ j ∈ s, d i*d j*(f i*f j)) = (∑ i ∈ s, d i*f i)^2 := by
  rw [pow_two, ← rectangle s s (fun i => d i*f i) (fun i => d i*f i)]
  exact sum_congr rfl fun _ _ => sum_congr rfl fun _ _ => by ring

-- Gap changes, labelled products and the centre action in FP7–12.
theorem gapTelescope (a b c d : ℝ) : a*b-c*d=(a-c)*b+c*(b-d) := by ring

theorem projectedDifference (p k a : ℝ) :
    p*a*p-k*a*k=(p-k)*a*p+k*a*(p-k) := by ring

theorem diagonalReplacement (x y u v : ℝ) :
    x*y-u*v=(x-u)*y+u*(y-v) := by ring

theorem weightedError {ι : Type} (s : Finset ι) (l d : ι → ℝ) :
    (∑ i ∈ s, |l i| * |d i|)^2 ≤ (∑ i ∈ s, (l i)^2)*(∑ i ∈ s, (d i)^2) := by
  simpa using Finset.sum_mul_sq_le_sq_mul_sq s (fun i => |l i|) (fun i => |d i|)

theorem fixedCancel (a b c : ℝ) : a*b*c-a*b*c=0 := by ring

theorem orbitPair (x y r s a : ℝ) :
    a*(x*(s-r)+y*(r-s))= -a*(x-y)*(r-s) := by ring

theorem antiLast (x r s : ℝ) :
    (x*(s-r)-x*(r-s))/2=x*(s-r) := by ring

theorem antiFirst (t x y p q : ℝ) :
    t*x*(p-q)-t*y*(p-q)=t*((x-y)*(p-q)) := by ring

theorem firstOrderSign (j k n : ℝ) : (n-j-k)-(n-j) = -k := by ring

theorem densityLarge (x : ℝ) (hx : 2 < x) : 1 ≤ (x-1)^2 := by nlinarith

theorem squareProduct (x y : ℝ) : (x*y)^2=x^2*y^2 := by ring

theorem binarySlope (h a x y : ℝ) :
    h*a*(y-x)-h*a*(x-y)=2*h*a*(y-x) := by ring

-- Adaptive choices and weighted packing in FP13–21.
theorem rowCharge (w d : ℝ) (hw : 0 ≤ w) : 0 ≤ w*d^2 := by positivity

theorem selector {ι : Type} (s : Finset ι) (w d : ι → ℝ) (k : ι)
    (hk : k ∈ s) (hw : ∀ i ∈ s, 0 ≤ w i) :
    w k*(d k)^2 ≤ ∑ i ∈ s, w i*(d i)^2 := by
  exact Finset.single_le_sum (f := fun i => w i*(d i)^2)
    (fun i hi => mul_nonneg (hw i hi) (sq_nonneg (d i))) hk

theorem sumDominated {ι : Type} (s : Finset ι) (v f : ι → ℝ)
    (h : ∀ i ∈ s, v i ≤ f i) : (∑ i ∈ s, v i) ≤ ∑ i ∈ s, f i :=
  Finset.sum_le_sum h

theorem commonMaximum (a b x y : ℝ) (h : a ≤ x) (g : b ≤ y) :
    a+b ≤ x+y := add_le_add h g

theorem dropPrior (p c d : ℝ) (hp : c ≤ p) : c*d^2 ≤ p*d^2 :=
  mul_le_mul_of_nonneg_right hp (sq_nonneg _)

theorem posteriorDensity (p d u a : ℝ) (hu : 0 < u) :
    u*((p*a/u)*d^2)=p*d^2*a := by field_simp

theorem listCharge {ι : Type} (s : Finset ι) (r d : ι → ℝ) (e m : ℝ)
    (hr : ∀ i ∈ s, 0 ≤ r i) (he : ∀ i ∈ s, e^2 ≤ (d i)^2)
    (hm : ∀ i ∈ s, r i*(d i)^2 ≤ m) :
    (∑ i ∈ s, r i)*e^2 ≤ s.card*m := by
  rw [Finset.sum_mul]
  calc
    _ ≤ ∑ _i ∈ s, m := Finset.sum_le_sum fun i hi =>
      le_trans (mul_le_mul_of_nonneg_left (he i hi) (hr i hi)) (hm i hi)
    _ = _ := by simp

theorem separatedCentres (x y d r : ℝ) (hd : d ≤ x+y)
    (hx : x ≤ r) (hy : y ≤ r) : d ≤ 2*r := by linarith

theorem packing {ι : Type} (s : Finset ι) (w e : ι → ℝ) (m : ℝ)
    (he : ∀ i ∈ s, 0 ≤ e i) (hm : ∀ i ∈ s, w i ≤ m) :
    (∑ i ∈ s, w i) ≤ (∑ i ∈ s, w i*(1-e i)) + m*(∑ i ∈ s, e i) := by
  rw [Finset.mul_sum, ← sum_add_distrib]
  apply Finset.sum_le_sum
  intro i hi
  linarith [mul_le_mul_of_nonneg_right (hm i hi) (he i hi)]

theorem chamberThreshold (p d t : ℝ) (hp : 0 ≤ p) (hd : t ≤ d^2) :
    p*t ≤ p*d^2 := mul_le_mul_of_nonneg_left hd hp

theorem wallStep (x y h : ℝ) (hx : x ≤ h) (hy : y ≤ h) : x+y ≤ 2*h := by
  linarith

theorem wallChain (m h a b : ℝ) (ha : a ≤ 2*m*h) (hb : b ≤ 4*m*h) :
    a+b ≤ 6*m*h := by linarith

theorem wallChoice (u v w : ℝ) (hu : u ≤ v) (hv : v ≤ w) : u ≤ w := hu.trans hv

theorem wallBootstrap (r c : ℝ) (h : r^2 ≤ c*(1+r)) :
    r ≤ 1 ∨ r ≤ 2*c := by
  by_cases hr : r ≤ 1
  · exact Or.inl hr
  right
  by_contra hn
  have hc : 0 ≤ c := nonneg_of_mul_nonneg_left
    ((sq_nonneg r).trans h) (by linarith : 0 < 1+r)
  nlinarith [mul_nonneg hc (show 0 ≤ r-1 by linarith),
             mul_pos (show 0 < r by linarith) (show 0 < r-2*c by linarith)]

-- A transported near guess, compensation for the outer sign and two real fields.
theorem transportedList {ι : Type} (s : Finset ι) (q w : ι → ℝ) (b : ℝ)
    (hq : ∀ i ∈ s, 0 ≤ q i) (hs : ∑ i ∈ s, q i=1)
    (hb : ∀ i ∈ s, w i ≤ b) : (∑ i ∈ s, q i*w i) ≤ b := by
  calc
    _ ≤ ∑ i ∈ s, q i*b := sum_le_sum fun i hi =>
      mul_le_mul_of_nonneg_left (hb i hi) (hq i hi)
    _ = b := by rw [← Finset.sum_mul, hs, one_mul]

theorem missBudget (a z m : ℝ) (hb : a ≤ 1)
    (hz : 0 ≤ z) (hm : z ≤ m) : a*z ≤ m := by nlinarith

theorem scaledBound (x p c d a b : ℝ)
    (hc : 0 ≤ c) (ha : 0 ≤ a) (hu : 1 ≤ x*p) :
    x*p*c*d^2+c*a*b^2 ≤ x*p*c*(x*p*d^2+a*b^2) := by
  have h := mul_le_mul_of_nonneg_right hu
    (show 0 ≤ c*(x*p*d^2+a*b^2) by positivity)
  linarith

theorem ticketRate (x y : ℝ) (hx : 0 < x) :
    x*min 1 (y/x) = min x y := by
  rw [mul_min_of_nonneg _ _ hx.le, mul_one]
  field_simp

theorem ticketBalance (x y : ℝ) (hx : 0 < x) (hy : 0 < y) :
    x*min 1 (y/x)=y*min 1 (x/y) := by
  rw [ticketRate x y hx, ticketRate y x hy, min_comm]

theorem ticketHeat (x y : ℝ) : x*(y/(x+y))=y*(x/(x+y)) := by
  rw [← mul_div_assoc, ← mul_div_assoc, mul_comm x y]

theorem signCompensation (p q x y : ℝ) (hp : 0 ≤ p) (hq : 0 ≤ q)
    (hx : x ≤ 1) (hy : y ≤ 1) : p*x + q*y ≤ p+q := by
  nlinarith

theorem signMoment (p : ℝ) (hp : 0 < p) (hq : p < 1) :
    p*(1/p)+(1-p)*(1/(1-p))=2 := by
  have ht : 0 < 1-p := by linarith
  field_simp
  ring

theorem signCauchy {ι : Type} (s : Finset ι) (u v : ι → ℝ)
    (h : ∑ i ∈ s, (v i)^2 ≤ 2) :
    (∑ i ∈ s, u i*v i)^2 ≤ (∑ i ∈ s, (u i)^2)*2 := by
  exact le_trans (sum_mul_sq_le_sq_mul_sq s u v)
    (mul_le_mul_of_nonneg_left h (sum_nonneg fun _ _ => sq_nonneg _))

-- The measured signed experiments and their normalisation.
theorem fourReads (a b c d : ℝ) :
    a*c-a*d-b*c+b*d=(a-b)*(c-d) := by ring

theorem commonFibre {ι : Type} (s : Finset ι) (d : ι → ℝ) :
    (∑ i ∈ s, ∑ j ∈ s, |d i*d j|)=(∑ i ∈ s, |d i|)^2 := by
  simp only [abs_mul, pow_two]
  exact rectangle s s (fun i => |d i|) (fun i => |d i|)

theorem tvProduct (d : ℝ) : (2*d)^2=4*d^2 := by ring

theorem shiftedWindow (t u h : ℝ) (hu : u = t+h) : u-t=h := by linarith

theorem activeSlot : (17:ℝ)/32-15/32=1/16 := by norm_num

theorem residualGap (w : ℝ) (hw : w < 1/32) :
    3/8 < 13/32-w/2 ∧ 13/32+w/2 < 15/32-w/2 ∧
    17/32+w/2 < 19/32 ∧ (19:ℝ)/32 < 5/8 := by
  constructor
  · linarith
  constructor
  · linarith
  constructor <;> linarith

theorem marginDifference (a b c : ℝ) : (a+c)-(b+c)=a-b := by ring

theorem decisionRisk (m d : ℝ) (hm : 0 < m) :
    1/2-(m-d/2)/(2*m)=d/(4*m) := by
  field_simp
  ring

theorem strictWitness (x u c : ℝ) (hx : 0 < x) (hu : c < u) :
    c/x < u/x := div_lt_div_of_pos_right hu hx

theorem binaryTrace (p q u v : ℝ) :
    (p*u+q*v)*(p*u^3+q*v^3)-(p*u^2+q*v^2)^2=p*q*u*v*(u-v)^2 := by ring

theorem fixedCoupling : (2:ℝ)-40*(1/20)=0 := by norm_num

theorem fluxRatio : (2:ℝ)^6/3^3=64/27 := by norm_num


-- Conditional paired tickets and the actual posterior in FP33–42.
theorem rateDenominator (x y u v : ℝ) (hx : 0 < x) (hy : 0 < y)
    (hu : 0 < u) (hv : 0 < v) :
    (y/v)/(x/u+y/v)=y*u/(x*v+y*u) := by
  field_simp

theorem threeBridges (a b c d e f k : ℝ) (hk : 0 < k) :
    k*(a*b*c)/(k*(a*b*c)+k*(d*e*f)) = a*b*c/(a*b*c+d*e*f) := by
  rw [← mul_add, mul_div_mul_left _ _ hk.ne']

theorem totalTime : (1:ℝ)/8+1/8+3/4 = 1 := by norm_num

theorem commonPart (x y : ℝ) (hx : 0 < x) (hy : 0 < y) :
    x*y/(x+y) ≤ min x y := by
  apply le_min
  · rw [div_le_iff₀ (by positivity : 0 < x+y)]
    nlinarith [sq_nonneg x]
  rw [div_le_iff₀ (by positivity : 0 < x+y)]
  nlinarith [sq_nonneg y]

theorem pairedFloor (x y m : ℝ) (hm : 0 ≤ m) (hx : m ≤ x)
    (hy : m ≤ y) (h : 0 < x+y) : m/2 ≤ x*y/(x+y) := by
  rw [le_div_iff₀ h]
  nlinarith [mul_le_mul_of_nonneg_right hx (hm.trans hy),
             mul_le_mul_of_nonneg_right hy (hm.trans hx)]

theorem harmonicIncrement (x y u : ℝ) (hx : 0 < x) (hy : 0 < y)
    (hu : 0 < u) :
    x*y/(x+y)-u*y/(u+y) = (x-u)*y^2/((x+y)*(u+y)) := by
  field_simp
  ring

theorem harmonicLipschitz (x y u : ℝ) (hx : 0 < x) (hy : 0 < y)
    (hu : 0 < u) (hxu : u ≤ x) :
    x*y/(x+y)-u*y/(u+y) ≤ x-u := by
  rw [harmonicIncrement x y u hx hy hu, div_le_iff₀ (by positivity : 0 < (x+y)*(u+y))]
  exact mul_le_mul_of_nonneg_left (by nlinarith) (sub_nonneg.mpr hxu)

theorem commonSubtract (x y c : ℝ) (hc : 0 < c) (hx : c ≤ x)
    (hy : c ≤ y) : x*y/(x+y)-c/2 ≤ (x-c)+(y-c) := by
  have h := harmonicLipschitz x y c (hc.trans_le hx) (hc.trans_le hy) hc hx
  have i := harmonicLipschitz y c c (hc.trans_le hy) hc hc hy
  have e : c*c/(c+c)=c/2 := by
    field_simp
    ring
  rw [e, mul_comm y c, add_comm y c] at i
  linarith

theorem posteriorCharge {ι : Type} (s : Finset ι) (r v : ι → ℝ)
    (hr : ∀ i ∈ s, r i ≤ 1) (hv : ∀ i ∈ s, 0 ≤ v i) :
    (∑ i ∈ s, r i*v i) ≤ ∑ i ∈ s, v i := by
  exact sum_le_sum fun i hi => mul_le_of_le_one_left (hv i hi) (hr i hi)

theorem selectedInside (x y c : ℝ) (hx : x ≤ c) (hy : y ≤ c) :
    x+y ≤ 2*c := by linarith

theorem pairedAbsolute (m r : ℝ) (h : r/2 ≤ m) :
    |2*m-r|=2*(m-r/2) := by
  rw [abs_of_nonneg (by linarith : 0 ≤ 2*m-r)]
  ring

theorem pairedCut (x y d : ℝ) (h : |x-y| ≤ d) : |2*x-2*y| ≤ 2*d := by
  rw [← mul_sub, abs_mul, abs_of_nonneg (by norm_num : (0:ℝ) ≤ 2)]
  exact mul_le_mul_of_nonneg_left h (by norm_num)

theorem anyTicket (x : ℝ) (n : ℕ) (hx : 0 ≤ x) (hx' : x ≤ 1) :
    1-(1-x)^n ≤ n*x := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [pow_succ, Nat.cast_succ]
    have h := pow_le_one₀ (by linarith : 0 ≤ 1-x) (by linarith : 1-x ≤ 1) (n := n)
    nlinarith

theorem thresholdCount (x h n : ℝ) (hx : 0 < x) (hh : 0 < h)
    (hl : h ≤ x) (hn : n ≤ x/h+1) : n/x ≤ 2/h := by
  rw [div_le_div_iff₀ hx hh]
  have ht : (x/h+1)*h=x+h := by field_simp
  linarith [mul_le_mul_of_nonneg_right hn hh.le]

theorem clippedCharge (r m n : ℝ) (hr : 0 < r) (hm : m ≤ r*n) : m/r ≤ n := by
  rw [div_le_iff₀ hr]
  linarith

theorem adaptiveRank {ι : Type} (s : Finset ι) (w d : ι → ℝ)
    (m r : ℝ) (hm : 0 ≤ m) (hr : 0 < r) (h : ∑ i ∈ s, w i ≤ r)
    (hd : ∀ i ∈ s, d i ≤ w i*m) :
    (∑ i ∈ s, d i)/r ≤ m := by
  apply clippedCharge _ _ _ hr
  calc
    _ ≤ ∑ i ∈ s, w i*m := sum_le_sum hd
    _ ≤ r*m := by rw [← sum_mul]; exact mul_le_mul_of_nonneg_right h hm


-- Unmarked moving mass and the stability of conditional extension.
theorem positiveRetention (x y : ℝ) :
    max (x-y) 0=x-min x y := by
  rcases le_total x y with h | h
  · rw [max_eq_right (by linarith : x-y ≤ 0), min_eq_left h]
    ring
  · rw [max_eq_left (by linarith : 0 ≤ x-y), min_eq_right h]

theorem positiveMass (x : ℝ) :
    2*max x 0=|x|+x := by
  rcases le_total 0 x with h | h
  · rw [max_eq_left h, abs_of_nonneg h]
    ring
  · rw [max_eq_right h, abs_of_nonpos h]
    ring

theorem positiveNorm {ι : Type} (s : Finset ι) (f : ι → ℝ) (hz : ∑ i ∈ s, f i=0) :
    2*(∑ i ∈ s, max (f i) 0)=∑ i ∈ s, |f i| := by
  rw [Finset.mul_sum]
  simp only [positiveMass, Finset.sum_add_distrib, hz, add_zero]

theorem overlapOnEvents (x y : ℝ) (e : Prop) [Decidable e] :
    min x y ≤ if e then y else x := by
  split
  · exact min_le_right _ _
  · exact min_le_left _ _

theorem positiveKernel (c x y : ℝ) (hc : 0 ≤ c) :
    max (c*x-c*y) 0 = c*max (x-y) 0 := by
  rw [mul_max_of_nonneg _ _ hc, mul_zero, mul_sub]

theorem extensionError (a b c e : ℝ) (ha : a ≤ e) (hb : b ≤ e) (hc : c ≤ e) :
    a+b+c ≤ 3*e := by linarith

theorem augmentedFlow (a b e : ℝ) (ha : a ≤ 3*e) (hb : b ≤ 3*e) :
    a+b ≤ 6*e := by linarith

theorem unmarkedScale (d m c : ℝ) (h : |d-m| ≤ c) : d ≤ m+c := by
  linarith [(abs_le.mp h).2]
#print axioms offsetFour
#print axioms roomForSide
#print axioms timeSlots
#print axioms twoPlacements
#print axioms twoPlacementsWeighted
#print axioms threeErrors
#print axioms roomsSquare
#print axioms rectangle
#print axioms signedSquare
#print axioms gapTelescope
#print axioms projectedDifference
#print axioms diagonalReplacement
#print axioms weightedError
#print axioms fixedCancel
#print axioms orbitPair
#print axioms antiLast
#print axioms antiFirst
#print axioms firstOrderSign
#print axioms densityLarge
#print axioms squareProduct
#print axioms binarySlope
#print axioms rowCharge
#print axioms selector
#print axioms sumDominated
#print axioms commonMaximum
#print axioms dropPrior
#print axioms posteriorDensity
#print axioms listCharge
#print axioms separatedCentres
#print axioms packing
#print axioms chamberThreshold
#print axioms wallStep
#print axioms wallChain
#print axioms wallChoice
#print axioms wallBootstrap
#print axioms transportedList
#print axioms missBudget
#print axioms scaledBound
#print axioms ticketRate
#print axioms ticketBalance
#print axioms ticketHeat
#print axioms signCompensation
#print axioms signMoment
#print axioms signCauchy
#print axioms fourReads
#print axioms commonFibre
#print axioms tvProduct
#print axioms shiftedWindow
#print axioms activeSlot
#print axioms residualGap
#print axioms marginDifference
#print axioms decisionRisk
#print axioms strictWitness
#print axioms binaryTrace
#print axioms fixedCoupling
#print axioms fluxRatio
#print axioms rateDenominator
#print axioms threeBridges
#print axioms totalTime
#print axioms commonPart
#print axioms pairedFloor
#print axioms harmonicIncrement
#print axioms harmonicLipschitz
#print axioms commonSubtract
#print axioms posteriorCharge
#print axioms selectedInside
#print axioms pairedAbsolute
#print axioms pairedCut
#print axioms anyTicket
#print axioms thresholdCount
#print axioms clippedCharge
#print axioms adaptiveRank
#print axioms positiveRetention
#print axioms positiveMass
#print axioms positiveNorm
#print axioms overlapOnEvents
#print axioms positiveKernel
#print axioms extensionError
#print axioms augmentedFlow
#print axioms unmarkedScale

end Polar189
