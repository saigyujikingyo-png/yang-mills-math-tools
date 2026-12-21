import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/- Finite sums and scalar identities in QA. The operator, group and limit
   arguments are in the accompanying mathematical text. -/
noncomputable section
namespace Quiet202
open Finset
variable {ι : Type*}

theorem truncateSquare (b z m : ℝ) :
    4*m*(m*z^2 - b*z)+b^2 = (2*m*z-b)^2 := by ring

theorem truncateBound (b z m : ℝ) (hm : 0 < m) :
    b*z ≤ m*z^2+b^2/(4*m) := by
  rw [← sub_le_iff_le_add', le_div_iff₀ (by positivity)]
  nlinarith [sq_nonneg (2*m*z-b)]

theorem truncateOpt (b e : ℝ) (hb : 0 < b) (he : 0 < e) :
    b^2/(4*(b/(2*e)))+(b/(2*e))*e^2 = b*e := by
  field_simp
  ring

theorem keepMass (p q m : ℝ) :
    p - min p (m*q) = max (p-m*q) 0 := by
  rcases le_total p (m*q) with h|h
  · rw [min_eq_left h, max_eq_right (by linarith)]
    ring
  · rw [min_eq_right h, max_eq_left (by linarith)]

theorem averageCost (s : Finset ι) (a : ι → ℝ) (m : ℝ)
    (h : ∀ i ∈ s, m ≤ a i) : (s.card : ℝ)*m ≤ ∑ i ∈ s, a i := by
  calc
    _ = ∑ _i ∈ s, m := by simp
    _ ≤ _ := sum_le_sum h

theorem conditionalChain (u a v q : ℝ) :
    (u-v-q) - (a-v-q) = u-a := by ring

theorem tailCut (l i j s : ℝ) (h : l-s ≤ i) (ha : j ≤ s) :
    l-2*s ≤ i-j := by linarith

theorem residualCost (a b l j : ℝ) (h : a + b = 1) :
    a*l + b*l - j = l-j := by rw [← add_mul, h, one_mul]

theorem dualChain (s : Finset ι) (l : ℝ) (a : ι → ℝ) :
    (∑ i ∈ s, (l-a i))-l = ((s.card : ℝ)-1)*l-∑ i ∈ s, a i := by
  rw [sum_sub_distrib, sum_const, nsmul_eq_mul]
  ring

theorem hilbertTail (x y z : ℝ) (h : x ≤ y+z) (hx : 0 ≤ x) :
    x^2 ≤ (y+z)^2 := by nlinarith

theorem asSquare (x y : ℝ) : (x+y)^2 ≤ 2*(x^2+y^2) := by
  nlinarith [sq_nonneg (x-y)]

theorem traceEscape (s : Finset ι) (p e : ι → ℝ) (θ : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (he : ∀ i ∈ s, θ ≤ e i) :
    θ*(∑ i ∈ s, p i) ≤ ∑ i ∈ s, e i*p i := by
  rw [mul_sum]
  exact sum_le_sum (fun i hi => mul_le_mul_of_nonneg_right (he i hi) (hp i hi))

theorem projectionLoss (e t s : ℝ) (ht : 0 ≤ t) (hs : s ≤ 1/2)
    (h : t*(1-s) ≤ e) : t ≤ 2*e := by nlinarith

theorem rankTail (x p y q : ℝ) (h : p ≤ 2*x+q)
    (hy : 2*x ≤ y) : p ≤ y+q := by linarith

theorem timeCost (m h a t c : ℝ) (hm : m*h ≤ a) (ht : 0 ≤ t) (hc : 0 ≤ c) :
    2*m*(c*h*t) ≤ 2*c*a*t := by
  have hx := mul_le_mul_of_nonneg_right hm (show 0 ≤ 2*c*t by positivity)
  nlinarith

theorem rateCost (s c a t g l : ℝ) (hs : 0 ≤ s) (ht : 0 ≤ t)
    (hg : g*t ≤ l) (ha : 2*c*a ≤ s*g) :
    (1-3*s)*l ≤ (1-2*s)*l-2*c*a*t := by
  nlinarith [mul_le_mul_of_nonneg_right ha ht, mul_le_mul_of_nonneg_left hg hs]

theorem halfPressure (a b q : ℝ) (h : b-8*q ≤ a-4*q) :
    (a-4*q)/2 ≤ a-b/2 := by linarith

theorem maskShift (a b c d : ℝ) :
    (a-c) + (b-d) = (a+b)-(c+d) := by ring

theorem spectralNumerator (a b h x y d : ℝ)
    (hh : (a-b)*h = x-y) :
    h*((a-b)^2+2*a*b*d)-((a*x+b*y)*(1-d)-(a*y+b*x))
      = d*(a*x+b*y+2*a*b*h) := by
  linear_combination (a-b)*hh

theorem spectralFactor (a b h x y : ℝ) (hh : (a-b)*h=x-y) :
    a*x+b*y+2*a*b*h = (a+b)*(x+b*h) := by
  linear_combination b*hh

theorem boundBelow (a b d p : ℝ) (ha : 0 ≤ a) (hd : d ≤ p) :
    d*(a+b*p) ≤ p*(a+b*d) := by
  nlinarith [mul_le_mul_of_nonneg_left hd ha]

theorem boundAbove (a b d p : ℝ) (hb : 0 ≤ b) (hp : p ≤ d) :
    a+b*p ≤ a+b*d := by nlinarith

theorem maskPrice (p q k : ℝ) (hp : 0 < p) (hq : q ≤ 2*p+2*k) :
    1+q/p ≤ 3+2*k/p := by
  field_simp
  linarith

theorem maskTotal (u v : ℝ) (hu : u ≤ 1) (hv : v ≤ 1) : 3*u+2*v ≤ 5 := by linarith

theorem maskProjection (v p : ℝ) (hv : 0 < v) (h : (v/4)^2 ≤ 5*v*p) :
    v ≤ 80*p := by
  apply le_of_mul_le_mul_left _ hv
  nlinarith

theorem gaussianProduct (s : Finset ι) (a : ι → ℝ)
    (h : ∀ i ∈ s, 0 ≤ a i) (h' : ∀ i ∈ s, a i ≤ 1) :
    1 - ∏ i ∈ s, (1-a i) ≤ ∑ i ∈ s, a i := by
  classical
  induction s using Finset.induction_on with
  | empty => simp
  | @insert i s hi ih =>
    have ha := h i (mem_insert_self _ _)
    have hb := h' i (mem_insert_self _ _)
    have hk := ih (fun j hj => h j (mem_insert_of_mem hj))
                  (fun j hj => h' j (mem_insert_of_mem hj))
    have hn : 0 ≤ ∑ j ∈ s, a j := sum_nonneg (fun j hj => h j (mem_insert_of_mem hj))
    rw [prod_insert hi, sum_insert hi]
    nlinarith [mul_le_mul_of_nonneg_left hk (sub_nonneg.mpr hb), mul_nonneg ha hn]

theorem heatDouble (s : Finset ι) (c : ι → ℝ) (hc : ∀ i ∈ s, 0 ≤ c i) :
    (∑ i ∈ s, c i^2) ≤ (∑ i ∈ s, c i)^2 := by
  rw [sq, sum_mul]
  apply sum_le_sum
  intro i hi
  rw [sq]
  exact mul_le_mul_of_nonneg_left (single_le_sum hc hi) (hc i hi)

theorem weightPair (x y a b : ℝ) (h : y ≤ x) (h' : b ≤ a) :
    (x+y)*(a+b) ≤ 2*(x*a+y*b) := by nlinarith

theorem blockScore (c b z : ℝ) (hb : 0 < b) (hc : 0 ≤ c)
    (h : c*z ≤ 2*b*(1-z)) : z ≤ 1/(1+c/(2*b)) := by
  have h0 : 0 < 1+c/(2*b) := by positivity
  rw [le_div_iff₀ h0]
  field_simp
  linarith

theorem blockFloor (s d r m k : ℝ) (hr : 0 < r)
    (hd : 0 ≤ d) (hm : d/(2*r) ≤ m) (hk : s^2/(2*r) ≤ k) :
    d*s^2/(4*r^2) ≤ m*k := by
  have hz := mul_le_mul hm hk (by positivity) (by linarith [show 0 ≤ d/(2*r) by positivity])
  calc
    _ = d/(2*r)*(s^2/(2*r)) := by field_simp; ring
    _ ≤ _ := hz

theorem blockRate (c d r t s : ℝ) (hd : 0 < d) (hr : 0 < r) (ht : 0 < t)
    (h : d*s^2/(4*r^2) ≤ c) (h' : r*t ≤ 2*s) :
    1/32 ≤ c/(2*d*t^2) := by
  rw [le_div_iff₀ (by positivity)]
  apply le_trans _ h
  rw [le_div_iff₀ (by positivity)]
  have hx : (r*t)^2 ≤ (2*s)^2 := by nlinarith [show 0 ≤ r*t by positivity]
  nlinarith [mul_le_mul_of_nonneg_left hx hd.le]

theorem pairCost (x y : ℝ) : (x+y)^2 ≤ 2*x^2+2*y^2 := by
  nlinarith [sq_nonneg (x-y)]

theorem signCost (d : ℝ) (hd : 2 ≤ d) :
    d^2/(d-1)+2*d ≤ 4*d := by
  rw [← le_sub_iff_add_le, div_le_iff₀ (by linarith : 0 < d-1)]
  nlinarith

theorem productStep (x y z v e : ℝ) (hy : |y| ≤ 1)
    (hx : |x-z| ≤ v) (he : |e| ≤ 1) :
    |(x*y+e)-(z*y)| ≤ v+1 := by
  rw [show x*y+e-z*y = (x-z)*y+e by ring]
  apply (abs_add_le _ _).trans
  rw [abs_mul]
  exact add_le_add ((mul_le_mul_of_nonneg_left hy (abs_nonneg _)).trans (by simpa using hx)) he

theorem mixtureTail (d m : ℝ) :
    d*m^2/4 - d*m^2/2 = -(d*m^2/4) := by ring

end Quiet202

#print axioms Quiet202.truncateSquare
#print axioms Quiet202.truncateBound
#print axioms Quiet202.truncateOpt
#print axioms Quiet202.keepMass
#print axioms Quiet202.averageCost
#print axioms Quiet202.conditionalChain
#print axioms Quiet202.tailCut
#print axioms Quiet202.residualCost
#print axioms Quiet202.dualChain
#print axioms Quiet202.hilbertTail
#print axioms Quiet202.asSquare
#print axioms Quiet202.traceEscape
#print axioms Quiet202.projectionLoss
#print axioms Quiet202.rankTail
#print axioms Quiet202.timeCost
#print axioms Quiet202.rateCost
#print axioms Quiet202.halfPressure
#print axioms Quiet202.maskShift
#print axioms Quiet202.spectralNumerator
#print axioms Quiet202.spectralFactor
#print axioms Quiet202.boundBelow
#print axioms Quiet202.boundAbove
#print axioms Quiet202.maskPrice
#print axioms Quiet202.maskTotal
#print axioms Quiet202.maskProjection
#print axioms Quiet202.gaussianProduct
#print axioms Quiet202.heatDouble
#print axioms Quiet202.weightPair
#print axioms Quiet202.blockScore
#print axioms Quiet202.blockFloor
#print axioms Quiet202.blockRate
#print axioms Quiet202.pairCost
#print axioms Quiet202.signCost
#print axioms Quiet202.productStep
#print axioms Quiet202.mixtureTail

namespace Quiet202
open Finset
variable {ι : Type*}

theorem commonSpan (s : Finset ι) (x y : ι → ℝ) (p : ℝ)
    (h : ∀ i ∈ s, x i ≤ y i) (hp : ∑ i ∈ s, y i ≤ p) :
    ∑ i ∈ s, x i ≤ p := (sum_le_sum h).trans hp

theorem positiveMass (s : Finset ι) (x y : ι → ℝ)
    (h : ∀ i ∈ s, x i ≤ y i) : ∑ i ∈ s, (y i-x i) = ∑ i ∈ s, y i-∑ i ∈ s, x i ∧
    0 ≤ ∑ i ∈ s, (y i-x i) := by
  exact ⟨sum_sub_distrib y x, sum_nonneg fun i hi => sub_nonneg.mpr (h i hi)⟩

theorem rankChoice (r n x t : ℝ) (hr : 0 < r) (hx : 0 < x)
    (hn : n ≤ t^2*x/(64*r)) : r*n/x ≤ (t/8)^2 := by
  rw [le_div_iff₀ (by positivity)] at hn
  rw [div_le_iff₀ hx]
  nlinarith

theorem secantDrop (a b c t : ℝ) (ht : 8 < t)
    (h : (t-4)*b ≤ (t-8)*a+4*c) :
    4*(a-c)/(t-4) ≤ a-b := by
  rw [div_le_iff₀ (by linarith : 0 < t-4)]
  linarith

theorem heatRank (u v : ℝ) : 2*u-v-u = u-v := by ring

theorem doubledRoot (a b : ℝ) : (a-b)^2/4 = (a^2+b^2-2*a*b)/4 := by ring

theorem alternatingSquare (p a : ℝ) :
    p*(p*a+1-a)^2+p*(p-1)*(1-a)^2=p^2*(1+(p-1)*a^2) := by ring

theorem alternatingOverlap (p a : ℝ) :
    (p*a+1-a)^2+2*(p-1)*(p*a+1-a)*(1-a)+(p-1)^2*(1-a)^2=p^2 := by ring

end Quiet202
#print axioms Quiet202.commonSpan
#print axioms Quiet202.positiveMass
#print axioms Quiet202.rankChoice
#print axioms Quiet202.secantDrop
#print axioms Quiet202.heatRank
#print axioms Quiet202.doubledRoot
#print axioms Quiet202.alternatingSquare
#print axioms Quiet202.alternatingOverlap

namespace Quiet202
open Finset
variable {ι : Type*}

theorem dimensionSmall : (2*0+1:ℝ)^3 ≤ (0+1)^5 ∧ (2*1+1:ℝ)^3 ≤ (1+1)^5 := by
  norm_num

theorem dimensionLarge (l : ℝ) (hl : 2 ≤ l) : (2*l+1)^3 ≤ (l+1)^5 := by
  have hsq : (8:ℝ) ≤ (l+1)^2 := by nlinarith
  calc
    _ ≤ (2*(l+1))^3 := pow_le_pow_left₀ (by linarith) (by linarith) 3
    _ = 8*(l+1)^3 := by ring
    _ ≤ (l+1)^2*(l+1)^3 := mul_le_mul_of_nonneg_right hsq (by positivity)
    _ = _ := by ring

theorem fusionPower (u c a : ℝ) (hu : 0 ≤ u) (h : u*c^2 ≤ a) :
    u^6*c^12 ≤ a^6 := by
  rw [show u^6*c^12 = (u*c^2)^6 by ring]
  exact pow_le_pow_left₀ (by positivity) h 6

theorem fusionRemainder (s : Finset ι) (d c : ι → ℝ) (a : ℝ)
    (hc : ∀ i ∈ s, 0 ≤ c i)
    (h : ∀ i ∈ s, d i^2*c i^12 ≤ a^6) :
    (∑ i ∈ s, d i^2*c i^13) ≤ a^6*(∑ i ∈ s, c i) := by
  rw [mul_sum]
  apply sum_le_sum
  intro i hi
  rw [show d i^2*c i^13 = d i^2*c i^12*c i by ring]
  exact mul_le_mul_of_nonneg_right (h i hi) (hc i hi)

theorem genuineWalls (x y z u : ℝ) (hx : 0 ≤ x) (hy : y ≤ u) (hz : 0 < z)
    (h : x ≤ u) : x*y/z ≤ u^2/z := by
  apply div_le_div_of_nonneg_right _ hz.le
  rw [sq]
  exact (mul_le_mul_of_nonneg_left hy hx).trans
    (mul_le_mul_of_nonneg_right h (by linarith))

end Quiet202
#print axioms Quiet202.dimensionSmall
#print axioms Quiet202.dimensionLarge
#print axioms Quiet202.fusionPower
#print axioms Quiet202.fusionRemainder
#print axioms Quiet202.genuineWalls
