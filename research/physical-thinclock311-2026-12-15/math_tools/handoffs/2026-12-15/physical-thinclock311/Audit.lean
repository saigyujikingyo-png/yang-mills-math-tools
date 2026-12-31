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
namespace Thinclock311
open Real

/- Algebra of the two spectator axes. Coordinates in the real scale model. -/
theorem minDilation (x z g : ℝ) (hz : 0 ≤ z) (hg : 1 ≤ g) :
    min (g*x) z ≤ g*min x z := by
  rcases le_total x z with h|h
  · rw [min_eq_left h]
    exact min_le_left _ _
  · rw [min_eq_right h]
    exact le_trans (min_le_right _ _) (by nlinarith)

theorem minPair (x z w g : ℝ) (hx : 0 ≤ x) (hz : 0 ≤ z)
    (hw : 0 ≤ w) (hg : 1 ≤ g) :
    min (g*x) z * min (g*x) w ≤ g^2 * (min x z * min x w) := by
  calc
    _ ≤ (g*min x z)*(g*min x w) := by
      have g0 : 0 ≤ g := by linarith
      exact mul_le_mul (minDilation _ _ _ hz hg) (minDilation _ _ _ hw hg)
        (le_min (by positivity) hw) (mul_nonneg g0 (le_min hx hz))
    _ = _ := by ring

theorem lowWidth (x z g : ℝ) (hx : 0 ≤ x) (hg : 1 ≤ g) :
    min x z ≤ min (g*x) z :=
  le_min (le_trans (min_le_left _ _) (by nlinarith)) (min_le_right _ _)

theorem largeRadius (b m e g t : ℝ) (h : e*b^3*m = 1)
    (hg : 0 ≤ g) (he : 0 ≤ e) (hb : 0 ≤ b) (hmt : m ≤ t) :
    g^3 ≤ e*(g*b)^3*t := by
  calc
    g^3 = g^3 * (e*b^3*m) := by rw [h,mul_one]
    _ = e*(g*b)^3*m := by ring
    _ ≤ _ := mul_le_mul_of_nonneg_left hmt (by positivity)

theorem balanceTwo (b m e g t : ℝ) (h : e*b^3*m = 1)
    (hm : 0 ≤ m) (hmt : t ≤ g^2*m) :
    (e*(g*b)^3)^2*t*m ≤ g^8 := by
  calc
    _ ≤ (e*(g*b)^3)^2*(g^2*m)*m :=
      mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left hmt (sq_nonneg _)) hm
    _ = g^8*(e*b^3*m)^2 := by ring
    _ = _ := by rw [h,one_pow,mul_one]

theorem splitMargin (g m : ℝ) (h : g^12 ≤ m) : g^8*g^4 ≤ m := by
  rwa [← pow_add]

theorem secondWeight (b m : ℝ) (hb : 0 < b) (hm : 0 < m) :
    (1/(b*Real.sqrt m))^2/b = 1/(b^3*m) := by
  rw [div_pow, mul_pow, Real.sq_sqrt hm.le]
  field_simp

theorem repeatsCost (b m : ℝ) (hb : 0 < b) (hm : 0 < m) :
    1/b^6*(b^2/m)*b = 1/(b^3*m) := by
  field_simp

theorem liftVariance (b m : ℝ) (hb : 0 < b) (hm : 0 < m) :
    b*(1/b^5*(b^2/m)) = 1/(b^2*m) := by
  field_simp

theorem shellNear (r a : ℝ) (hr : 0 < r) :
    1/r^3 * (r^2*a) = a/r := by field_simp

theorem shellFar (r : ℝ) (hr : 0 < r) : r^4*(1/r^2) = r^2 := by field_simp

theorem partialTail (n : ℕ) :
    ((n:ℝ)+2)/2^n - ((n:ℝ)+3)/2^(n+1) = ((n:ℝ)+1)/2^(n+1) := by
  rw [pow_succ]; field_simp; ring

theorem oddSwap (a b c d : ℝ) :
    (a-b) + (c-d) = (a-d) + (c-b) := by ring

theorem skewTrace (a b c d : ℝ) :
    a*c + b*d + b*c + a*d = (a+b)*(c+d) := by ring

theorem skewOnly (x y i j : ℝ) (hs : i+j = 0) :
    x*i+y*j = (x-y)*i := by linear_combination y*hs

theorem weightedSwap (a b c d u t : ℝ)
    (h : |(a-d)+(c-b)| ≤ t) : |u*((a-b)+(c-d))| ≤ |u| * t := by
  rw [oddSwap, abs_mul]
  exact mul_le_mul_of_nonneg_left h (abs_nonneg _)

theorem diagonalCancel (a b c u : ℝ) :
    u*(a+c) - u*(b+c) = u*(a-b) := by ring

theorem positiveInterval (u v x y : ℝ) (hv : 0 ≤ v)
    (hx : x ≤ u) (hy : y ≤ v) (hx0 : 0 ≤ x) : x*y ≤ u*v := by
  exact le_trans (mul_le_mul_of_nonneg_left hy hx0) (mul_le_mul_of_nonneg_right hx hv)

theorem alphaL (x : ℝ) (h : 1/18 ≤ x) : (1-x)/17 ≤ 1/18 := by linarith
theorem alphaU (x : ℝ) (h : x ≤ 11/62) : 3/62 ≤ (1-x)/17 := by linarith
theorem betaL (x : ℝ) (h : 11/62 ≤ x) : (2-5*x)/23 ≤ 3/62 := by linarith
theorem betaU (x : ℝ) (h : x ≤ 9/34) : 1/34 ≤ (2-5*x)/23 := by linarith
theorem firstBalance (x : ℝ) : 17*((1-x)/17)+x = 1 := by ring
theorem secondBalance (x : ℝ) : 23*((2-5*x)/23)+5*x = 2 := by ring
theorem secondThird (x : ℝ) (h : 11/62 ≤ x) : 3 ≤ 29*((2-5*x)/23)+9*x := by linarith
theorem logEndpoint : (23:ℝ)*(5/17)-5*(6/17)=5 := by norm_num
theorem logThreshold : (34:ℝ)*(5/17) = 10 := by norm_num
theorem logMeeting : (29:ℝ)*(7/29) = 7 := by norm_num
theorem logSymmetric : (18:ℝ)*(7/18) = 7 := by norm_num

theorem volumeUniform : (1:ℝ)/17 + 57/62 - 1 < 0 := by norm_num
theorem shiftedPower : (1:ℝ)/50 - 1/34 < 0 := by norm_num
theorem radialPower : -(1:ℝ)/2 + 21/50 + 1/34 < 0 := by norm_num

#print axioms minDilation
#print axioms minPair
#print axioms lowWidth
#print axioms largeRadius
#print axioms balanceTwo
#print axioms splitMargin
#print axioms secondWeight
#print axioms repeatsCost
#print axioms liftVariance
#print axioms shellNear
#print axioms shellFar
#print axioms partialTail
#print axioms oddSwap
#print axioms skewTrace
#print axioms skewOnly
#print axioms weightedSwap
#print axioms diagonalCancel
#print axioms positiveInterval
#print axioms alphaL
#print axioms alphaU
#print axioms betaL
#print axioms betaU
#print axioms firstBalance
#print axioms secondBalance
#print axioms secondThird
#print axioms logEndpoint
#print axioms logThreshold
#print axioms logMeeting
#print axioms logSymmetric
#print axioms volumeUniform
#print axioms shiftedPower
#print axioms radialPower

end Thinclock311
