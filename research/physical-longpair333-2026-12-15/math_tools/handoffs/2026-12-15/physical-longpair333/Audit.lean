import Mathlib.Order.Interval.Finset.Nat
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
namespace Longpair333
open Real

theorem floorFork (r a s d : ℝ) (ra : 0 < r) (ha : 0 ≤ a) (hs : 0 ≤ s)
    (hd : d ≤ s) (hp : 32*r^2 ≤ 2*(a+s)*(a+d)) (small : a < r) :
    3*r < s := by
  by_contra! hn
  nlinarith [mul_nonneg (show 0 ≤ a+s by linarith) (sub_nonneg.mpr hd),
    mul_pos (show 0 < 4*r-(a+s) by linarith) (show 0 < 4*r+(a+s) by linarith)]

theorem rankWindow (V r : ℝ) (h : |r - V| ≤ V/2) : V/2 ≤ r ∧ r ≤ 2*V := by
  rw [abs_le] at h
  constructor <;> linarith

theorem rankEdge (x v b : ℝ) (hx : v/2 ≤ x) :
    v*b^2/2 ≤ x*b^2 := by nlinarith [mul_le_mul_of_nonneg_right hx (sq_nonneg b)]

theorem pInterior (p r : ℝ) (hp : 0 ≤ p) (hr : 1 ≤ r) (hr' : r ≤ 2) :
    r^2*p ≤ 4*p := by
  exact mul_le_mul_of_nonneg_right (by nlinarith) hp

theorem bInterior (b p r : ℝ) (hp : 0 ≤ p) (hr : 1 ≤ r) (hr' : r ≤ 2) :
    b+2*(r^2-1)*p ≤ b+6*p := by linarith [pInterior p r hp hr hr']

theorem aBarrier (a b r A : ℝ) (ha : a ≤ A) (hb : 3*b ≤ A) (h : 0 ≤ r)
    (h' : r ≤ 1) : r*a + 3*(1-r)*b ≤ A := by
  nlinarith [mul_le_mul_of_nonneg_left hb (show 0 ≤ 1-r by linarith)]

theorem reach (u v p w : ℝ) (hi : v-u ≤ 4*p*w) (h : 400*p*w < u) :
    v < 101*u/100 := by linarith

theorem descent (b : ℝ) (hb : 0 < b) : 99/100*b < b := by linarith

theorem riseExit (l u p v : ℝ) (hi : v-u ≤ 4*p)
    (hu : u ≤ 99/100*l) (hv : 101/100*l ≤ v) : l ≤ 200*p := by linarith

theorem slopeCompare (b p : ℝ) (hb : p ≤ b) :
    b ≤ 3*b - 2*p := by linarith

theorem pairDerivative (a b p r : ℝ) :
    a + r*(-2*a+6*b) + r^2*(a-3*b+3*p)
      = (1-r)^2*a+3*(1-(1-r)^2)*b+3*r^2*p := by ring

theorem shearRemainder (x y : ℝ) :
    (x+y)^2 + (x-y)^2 - 2*x^2 = 2*y^2 := by ring

theorem errorGain (a b p : ℝ) (h : 3*a/2 - p ≤ b) (h' : 20*p ≤ a) :
    29*a/20 ≤ b := by linarith

theorem profit (x y z : ℝ) (h : 3*x/2 ≤ y) (h' : 3*y/2 ≤ z) :
    9*x/4 ≤ z := by linarith

theorem evenWeight (x : ℝ) : 1 + (2*x^2 - 1) = 2*x^2 := by ring

theorem negativeMark (a w t : ℝ) (h : 0 ≤ t) (h' : a ≤ -w) :
    Real.exp (a*t) ≤ Real.exp (-w*t) :=
  Real.exp_le_exp.mpr (mul_le_mul_of_nonneg_right h' h)

theorem peakSurplus (M : ℝ) (hm : 0 < M) :
    102/100*M - 99/100*M < M/20 := by linarith

theorem prismSlope (a b t : ℝ) :
    a*t - b*t = (a-b)*t := by ring

theorem traceCenter (x p q : ℝ) : (x-p)^2+(x-q)^2 =
    2*(x-(p+q)/2)^2 + (p-q)^2/2 := by ring

theorem twoAxes (x y p t : ℝ) :
    p*(t*x)*(t*y) = t^2*(p*x*y) := by ring

theorem shearPeriod (r x : ℝ) (hr : r ≠ 0) :
    r*(x*(1-(1/r)^2)) = r*x-x/r := by field_simp

theorem angularCost (a t : ℝ) (ha : 0 ≤ a) (ht : 0 ≤ t) (ht' : t ≤ 1) :
    t^2*a ≤ t*a := by
  exact mul_le_mul_of_nonneg_right (by nlinarith) ha

theorem shortStep (x y z p : ℝ) (hx : x ≤ y+p) (hy : y ≤ z+p) :
    x ≤ z+2*p := by linarith

theorem halfSlope (x y z : ℝ) (hx : x ≤ 2*y-z) (hz : 0 ≤ z) : x ≤ 2*y := by linarith

theorem lowLevel (p v : ℝ) (hp : 0 < p) (hv : p ≤ v) : 0 < v := by linarith

theorem tailPositive (p b k : ℝ) (h : k ≤ b^2*p) (hk : 0 < k) : 0 < p := by
  by_contra! he
  linarith [mul_nonpos_of_nonneg_of_nonpos (sq_nonneg b) he]

theorem squareRate (p t c : ℝ) (h : c ≤ t*p) (hc : 0 ≤ c) :
    c^2 ≤ t^2*p^2 := by nlinarith [mul_nonneg (sub_nonneg.mpr h) (show 0 ≤ t*p+c by linarith)]

theorem prismWindow (V w x y : ℝ) (h : |x-V| ≤ w) (h' : |y-x| ≤ w) :
    |y-V| ≤ 2*w := by
  rw [abs_le] at h h' ⊢
  constructor <;> linarith

#print axioms floorFork
#print axioms rankWindow
#print axioms rankEdge
#print axioms pInterior
#print axioms bInterior
#print axioms aBarrier
#print axioms reach
#print axioms descent
#print axioms riseExit
#print axioms slopeCompare
#print axioms pairDerivative
#print axioms shearRemainder
#print axioms errorGain
#print axioms profit
#print axioms evenWeight
#print axioms negativeMark
#print axioms peakSurplus
#print axioms prismSlope
#print axioms traceCenter
#print axioms twoAxes
#print axioms shearPeriod
#print axioms angularCost
#print axioms shortStep
#print axioms halfSlope
#print axioms lowLevel
#print axioms tailPositive
#print axioms squareRate
#print axioms prismWindow

end Longpair333
