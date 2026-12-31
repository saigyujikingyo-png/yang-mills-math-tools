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
namespace Nearband331
open Real

theorem areaInvariant (Y t l : ℝ) (h : l ≠ 0) : Y / l * (l * t)= Y * t := by
  field_simp

theorem removeTransverse (a l t p : ℝ) : l * (a * (t+p)) - a*(l*t) = l*a*p := by
  ring

theorem coefficientShift (x y t l c : ℝ) (h : l*c=1) :
    (l*t)*(x*c) + l*c*y=t*x+y := by
  linear_combination (t*x+y)*h

theorem fourierTwo (x y : ℝ) :
    ((x+y)/2+(x-y)/2=x) ∧ ((x+y)/2-(x-y)/2=y) := by
  constructor <;> ring

theorem phaseAverage (x y z : ℝ) :
    (x+y+z)/3+2*((2*x-y-z)/6)=x := by ring

theorem lengthPower (S x : ℝ) (k : ℕ) :
    (S*x)^k=S^k*x^k := mul_pow _ _ _

theorem collisionCount (l n m : ℤ) (h : 0 < n) (a : l*n=l*m) (e : l ≠ 0) :
    0 < m := by
  have b := mul_left_cancel₀ e a
  exact b ▸ h

theorem emptyTest (x y C w : ℝ) (h : 0 ≤ x) (a : y=x+w) :
    C*(y-x)=C*w ∧ w ≤ y := by
  constructor
  · rw [a]; ring
  · nlinarith

theorem angleRationalize (x y : ℝ) (a : 0 ≤ x) (b : 0 ≤ y) :
    (√x-√y)*(√x+√y)=x-y := by
  nlinarith [sq_sqrt a, sq_sqrt b]

theorem angleWidth (x y : ℝ) (a : 0 ≤ x) (b : x ≤ y) :
    (y-x)^2 ≤ y^2-x^2 := by
  nlinarith [mul_nonneg a (sub_nonneg.mpr b)]

theorem localGap (x y z : ℝ) (a : 0 ≤ y) (b : x ≤ z) :
    x*y ≤ z*y := mul_le_mul_of_nonneg_right b a

theorem kernelOnset (u K q w : ℝ) (a : 0 < q) (b : K*q ≤ u*w) :
    K ≤ (u/q)*w := by
  rw [div_mul_eq_mul_div]
  exact (le_div_iff₀ a).2 b

theorem linearExtrapolate (A B N s : ℝ) :
    (A*s+B*s^2-N)*2-(A*(2*s)+B*(2*s)^2-N) = -2*B*s^2-N := by ring

theorem integerLock (a b : ℤ) (g : -1 < a-b) (h : a-b < 1) : a=b := by
  omega

theorem pairedProduct (x a b : ℝ) :
    ((x-a)^2*(x-b)^2) = (x^2-(a+b)*x+a*b)^2 := by ring

theorem squaredCluster (x y : ℝ) (a : 0 ≤ x) (b : 0 ≤ y) :
    x^2+y^2 ≤ (x+y)^2 := by nlinarith [mul_nonneg a b]

theorem collapsedRemainder (L B D T : ℝ) (h : B=T+(L+1)*D+3) :
    B*L+T+(L+1)*(D-B) = -3 := by rw [h]; ring

theorem extrapolationBudget (L B A : ℝ) (e : 0 ≤ B) (h : A=B*L+B+4) :
    B*L-A ≤ -4 := by linarith

theorem contourLoss (g d : ℝ) (a : 0 < g) (h : 0 < d) :
    1 + 3 / d * g^2 > 0 := by positivity

theorem prodKernel (x a b : ℝ) : (x-a)*(b-x)= -x^2+(a+b)*x-a*b := by ring

theorem signedWindow (x a b : ℝ) (n : ℕ) (h : 0 ≤ x) (w : a ≤ b)
    (e : x ≤ a ∨ b ≤ x) : (x-a)*(b-x)*x^n ≤ 0 := by
  apply mul_nonpos_of_nonpos_of_nonneg _ (pow_nonneg h n)
  rcases e with le|ge
  · exact mul_nonpos_of_nonpos_of_nonneg (sub_nonpos.mpr le) (sub_nonneg.mpr (le.trans w))
  · exact mul_nonpos_of_nonneg_of_nonpos (sub_nonneg.mpr (w.trans ge)) (sub_nonpos.mpr ge)

theorem positiveWindow (x a b : ℝ) (n : ℕ) (h : 0 < x) (e : a < x) (f : x < b) :
    0 < (x-a)*(b-x)*x^n :=
  mul_pos (mul_pos (sub_pos.mpr e) (sub_pos.mpr f)) (pow_pos h n)

theorem splitTrial (z x y : ℝ) : (x-y)*z^2=x*z^2-y*z^2 := by ring

theorem shiftChebyshev (a b : ℝ) (x : ℝ) :
    2*(2*x-1)*a-b=4*x*a-2*a-b := by ring

theorem eigenMargin (x e t : ℝ) (a : |x-t| ≤ e) (b : e < x) :
    0 < t := by linarith [le_trans (le_abs_self (x-t)) a]

theorem countLoss (D J c n : ℝ) (a : 2*J ≤ D) (b : c*n ≤ D) :
    c*n/2 ≤ D-J := by linarith

theorem quarterSeparation (i j k : ℤ) (h : 4*i+1 + (4*j+1) = 4*k) :
    False := by omega

theorem firstAlias (x y u : ℝ) (a : 0 < u) (b : x-y=2*u) : y < x := by linarith

theorem adjacentCounts (p n : ℝ) (h : 4 ≤ n) (a : p=n/2+1) :
    p ≤ 3*n/4 := by linarith

theorem powerWindow (p d r a : ℝ) (h : 0 ≤ d) (g : r ≤ a) :
    p-d*a ≤ p-d*r := by nlinarith [mul_nonneg h (sub_nonneg.mpr g)]

theorem tripleClaim (x y : ℝ) :
    (x+y)^3 - x^3 - y^3 = 3*x*y*(x+y) := by ring

theorem parityOverhead (J d H u : ℤ) (e : u ≤ 1) (hh : 0 ≤ H)
    (h : 2*(d+1+H)-u ≤ J) : 2*d ≤ J-1 := by omega

#print axioms areaInvariant
#print axioms removeTransverse
#print axioms coefficientShift
#print axioms fourierTwo
#print axioms phaseAverage
#print axioms lengthPower
#print axioms collisionCount
#print axioms emptyTest
#print axioms angleRationalize
#print axioms angleWidth
#print axioms localGap
#print axioms kernelOnset
#print axioms linearExtrapolate
#print axioms integerLock
#print axioms pairedProduct
#print axioms squaredCluster
#print axioms collapsedRemainder
#print axioms extrapolationBudget
#print axioms contourLoss
#print axioms prodKernel
#print axioms signedWindow
#print axioms positiveWindow
#print axioms splitTrial
#print axioms shiftChebyshev
#print axioms eigenMargin
#print axioms countLoss
#print axioms quarterSeparation
#print axioms firstAlias
#print axioms adjacentCounts
#print axioms powerWindow
#print axioms tripleClaim
#print axioms parityOverhead

end Nearband331
