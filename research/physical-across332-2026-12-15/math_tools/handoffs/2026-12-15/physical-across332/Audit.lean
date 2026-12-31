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
namespace Across332
open Real

theorem shrinkArea (t y d : ℝ) (hd : d ≠ 0) : (d*t)*(y/d)=t*y := by
  field_simp

theorem removeCommon (F G U V : ℝ)
    (a : F=U+V) (b : G=V) : F-G=U := by linarith

theorem modulusLift (x y a b q l : ℝ) (h : q ≠ 0)
    (r : q*x=a+b) (s : q*l*y=a) : x-l*y=b/q := by
  apply (eq_div_iff h).2
  linear_combination r-s

theorem combineAngles (x p k q : ℝ) :
    x*(p*k + q)-x*q=x*p*k := by ring

theorem incidence (x y z : ℝ) :
    (x+y+z)^2 + (x-y)^2 + (x-z)^2 + (y-z)^2=3*(x^2+y^2+z^2) := by ring

theorem cosineCharge (x y z : ℝ) (h : x ≤ 1) (h' : 0 ≤ y) (j : z=y*(1-x)) :
    0 ≤ z := by rw [j]; exact mul_nonneg h' (by linarith)

theorem correctionBound (a d C H y : ℝ) (h : 0 < y) (r : a*y^2 ≤ d*y^2+C*H) :
    a ≤ d+C*H/y^2 := by
  rw [← sub_le_iff_le_add']
  apply (le_div_iff₀ (by positivity : 0 < y^2)).2
  nlinarith

theorem rigidTranslate (x y z d : ℝ) :
    (x-d) - (y-d) = x-y ∧ (y-d)-(z-d)=y-z := by
  constructor <;> ring

theorem strictThreshold (s t e : ℝ) (he : e>0)
    (h : s ≤ t+e) (r : 2*t ≤ s+e/2) : t ≤ 2*e := by linarith

theorem stepPower (n m : ℕ) (h : 10*n ≤ m) :
    3*m + 2*n + 2*n ≤ 4*m := by omega

theorem liftPower (m n a : ℕ) (h : 10*n ≤ m) (e : a ≤ n) :
    3*m+2*n+2*a ≤ 4*m := by omega

theorem firstMoment (x : ℝ) (hx : 0 ≤ x) (g : x ≤ 1) :
    1-x^2 ≤ 2*(1-x) ∧ x^2 ≤ x := by
  constructor
  · nlinarith [sq_nonneg (1-x)]
  · nlinarith

theorem reciprocalDiff (a l h : ℝ) (hl : 0 < l) (hh : 0 ≤ h) :
    a/l-2*a/(l+h)+a/(l+2*h) = 2*a*h^2/(l*(l+h)*(l+2*h)) := by
  have x : 0 < l+h := by linarith
  have y : 0 < l+2*h := by linarith
  field_simp
  ring

theorem diffRound (a b c x y z e : ℝ) (h : a-x ≤ e) (j : y-b ≤ e) (k : c-z ≤ e) :
    a-2*b+c - (x-2*y+z) ≤ 4*e := by linarith

theorem localSum (x y d t : ℝ)
    (a : x ≤ d) (b : y ≤ d) (c : t ≤ 2*x+2*y) :
    t ≤ 4*d := by linarith

theorem subwindow (x w H : ℝ) (h : 0 < H) (k : w ≤ x*H) : w/H ≤ x :=
  (div_le_iff₀ h).2 k

theorem energyWidth (x y : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) :
    x-y=(√x-√y)*(√x+√y) := by nlinarith [sq_sqrt hx,sq_sqrt hy]

theorem lowerMass (a b t : ℝ) (r : b ≤ a) (h : a ≤ t) : b ≤ t :=
  r.trans h

theorem transverseAlias (x y d : ℝ) (h : 0 < d) (a : |x| < d)
    (b : |y| < d) : |x-y| < 4*d := by
  apply lt_of_le_of_lt (abs_sub x y)
  linarith

theorem upperFrequency (u v q : ℤ) (h : 0 < q) (d : q ∣ (u-v))
    (c : -(q:ℤ) < u-v) (a : u-v < q) : u=v := by
  obtain ⟨k,hk⟩ := d
  rcases lt_trichotomy k 0 with l|l|l
  · have he : k ≤ -1 := by omega
    nlinarith
  · rw [l, mul_zero] at hk
    omega
  · have he : 1 ≤ k := by omega
    nlinarith

theorem localDivide (a b k : ℕ) (h : k ∣ a) (g : k ∣ b)
    (l : a < b) (u : b-a < k) : False := by
  have w : k ∣ b-a := Nat.dvd_sub g h
  exact (Nat.not_le_of_lt u) (Nat.le_of_dvd (Nat.sub_pos_of_lt l) w)

theorem integerResidue (u v : ℤ) (h : |u-v| < 1) : u=v := by
  have ⟨a,b⟩ := abs_lt.mp h
  omega

theorem bothSidesPass (e f k : ℕ)
    (s : e < k → k ≤ f) : k ≤ e ∨ k ≤ f := by omega

theorem affineSlope (u v w d : ℝ) (h : 0 < d) :
    (u-w)/d-(v-w)/d=(u-v)/d := by
  field_simp
  ring

theorem kernelApprox (c p g I : ℝ) :
    c*p+(1-c)*g-I=c*(p-I)+(1-c)*(g-I) := by ring

theorem windowSign (x a b z : ℝ) (r : x ≤ a ∧ a ≤ b ∨ b ≤ x ∧ a ≤ b) :
    (x-a)*(b-x)*z^2 ≤ 0 := by
  apply mul_nonpos_of_nonpos_of_nonneg _ (sq_nonneg _)
  rcases r with ⟨h,k⟩ | ⟨h,k⟩
  · exact mul_nonpos_of_nonpos_of_nonneg (by linarith) (by linarith)
  · exact mul_nonpos_of_nonneg_of_nonpos (by linarith) (by linarith)

theorem interiorSign (x a b z : ℝ) (l : a < x) (r : x < b) (h : z ≠ 0) :
    0 < (x-a)*(b-x)*z^2 :=
  mul_pos (mul_pos (sub_pos.mpr l) (sub_pos.mpr r)) (sq_pos_of_ne_zero h)

theorem dyadicMass (x y C : ℝ) (k : y ≤ 2*x) (b : 0 ≤ C) :
    y*C ≤ 2*(x*C) := by nlinarith

theorem splitShift (x p n : ℝ) (e : x ≥ p-n) (h : n ≤ p/2) : x ≥ p/2 := by linarith

theorem momentError (n e t x : ℝ) (a : x ≤ n*e) (b : t>n*e) : x<t := lt_of_le_of_lt a b

theorem twoTest (s₁ s₂ v t l a : ℝ) (h : 0 ≤ l) (p : |s₁-v| ≤ a)
    (q : |s₂-t| ≤ a) (r : |s₁-l*s₂| ≤ a) :
    |v-l*t| ≤ (2+l)*a := by
  obtain ⟨p₁,p₂⟩ := abs_le.mp p
  obtain ⟨q₁,q₂⟩ := abs_le.mp q
  obtain ⟨r₁,r₂⟩ := abs_le.mp r
  apply abs_le.mpr
  constructor <;> nlinarith

#print axioms shrinkArea
#print axioms removeCommon
#print axioms modulusLift
#print axioms combineAngles
#print axioms incidence
#print axioms cosineCharge
#print axioms correctionBound
#print axioms rigidTranslate
#print axioms strictThreshold
#print axioms stepPower
#print axioms liftPower
#print axioms firstMoment
#print axioms reciprocalDiff
#print axioms diffRound
#print axioms localSum
#print axioms subwindow
#print axioms energyWidth
#print axioms lowerMass
#print axioms transverseAlias
#print axioms upperFrequency
#print axioms localDivide
#print axioms integerResidue
#print axioms bothSidesPass
#print axioms affineSlope
#print axioms kernelApprox
#print axioms windowSign
#print axioms interiorSign
#print axioms dyadicMass
#print axioms splitShift
#print axioms momentError
#print axioms twoTest

end Across332
