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
namespace Plateau313
open Real

-- Scalar identities for the odd cycle, two lengths and Schur estimates.
theorem oddDefect (a r s : ℝ) : r*(-a) + a*s = a*(s-r) := by ring

theorem oddSquare (x : ℝ) (h : 0 ≤ x) :
    min 1 x ≤ 2*x/(1+x) := by
  rw [le_div_iff₀ (by positivity)]
  rcases le_total 1 x with h₁ | h₁
  · rw [min_eq_left h₁]
    linarith
  · rw [min_eq_right h₁]
    nlinarith [mul_nonneg h (sub_nonneg.mpr h₁)]

theorem oddComp (x y : ℝ) : (x-y)^2 = x^2 - 2*x*y + y^2 := by ring

theorem oddOpt (x y z : ℝ) (hz : 0 < z) :
    x - 2 * (y/z)*y + (y/z)^2*z = x - y^2/z := by
  field_simp
  ring

theorem oddJensen (x y : ℝ) : 4*x*y ≤ (x+y)^2 := by nlinarith [sq_nonneg (x-y)]

theorem lengthDiag (S h c : ℝ) (hc : c ≠ 0) :
    (S/c)*(1-h)*c = S*(1-h) := by field_simp

theorem evenChord (a b c : ℝ) (h : b ≤ (a+c)/2) : 2*b - c ≤ a := by linarith

theorem rightScale (a q : ℝ) (h : q < a/2) : 0 < a-2*q := by linarith

theorem rightDrop (a q u : ℝ) (hu : 0 ≤ u) :
    q*(1+u)+(a-q)/(1+u)=a-(a-2*q-q*u)*u/(1+u) := by
  have : 0 < 1+u := by linarith
  field_simp
  ring

theorem squaredChord (x y : ℝ) : 2*(x^2+y^2)-(x-y)^2=(x+y)^2 := by ring

theorem graphEnergy (low high cross : ℝ) :
    (low + 2*cross + high) - (low + cross) = cross + high := by ring

theorem graphCut (g l t : ℝ) (h : g = l+t) : t = g-l := by linarith

theorem schurGate (b y a : ℝ) (hb : 0 < b)
    (h : b*y^2 ≤ b/2*a^2 + b/2*a^2) : y^2 ≤ a^2 := by
  apply le_of_mul_le_mul_left _ hb
  linarith

theorem geometric (u : ℝ) (h : 0 ≤ u) (hh : u ≤ 1/2) :
    u/(1-u) ≤ 2*u := by
  rw [div_le_iff₀ (by linarith : 0 < 1-u)]
  nlinarith [mul_nonneg h (show 0 ≤ 1/2-u by linarith)]

theorem geometricPrice (d c a : ℝ) (hd : 0 < d) (ha : 0 < a) :
    (2*(c*d/a))^2/d = 4*c^2*d/a^2 := by field_simp; ring

theorem dimPrice (h j k : ℝ) (hk : k ≥ h-j) : k-2*j ≥ h-3*j := by linarith

theorem planeRotation (t : ℝ) :
    ((1-t^2)/(1+t^2))^2 + ((2*t)/(1+t^2))^2 = 1 := by
  field_simp
  ring

theorem planeInner (a b c d : ℝ) :
    (a*c+b*d)^2+(a*d-b*c)^2=(a^2+b^2)*(c^2+d^2) := by ring

theorem rotateGap (u v : ℝ) :
    (1-u^2)*(2*v)-(1-v^2)*(2*u) = 2*(v-u)*(1+u*v) := by ring

theorem rotateBound (u v : ℝ) :
    (1+u*v)^2 ≤ (1+u^2)*(1+v^2) := by nlinarith [sq_nonneg (u-v)]

theorem sharedAngle (x y : ℝ) : (x+y)^2 ≤ 2*(x^2+y^2) := by
  nlinarith [sq_nonneg (x-y)]

theorem traceLoss (x y : ℝ) (h : y ≤ 2*x) (hp : 0 ≤ x) :
    y+x ≤ 3*x ∧ y ≤ 3*x := by constructor <;> linarith

theorem tangentPrice (a s t h : ℝ) (hs : s=t+h) :
    a*s-a*t = a*h := by rw [hs]; ring

theorem secantWeight (h r : ℝ) (hh : 0 < h) (hr : 0 < r) :
    1-r/(r+h)=h/(r+h) := by field_simp; ring

theorem secantRecip (h r : ℝ) (hh : 0 < h) (hr : 0 < r) :
    (r/(r+h))⁻¹=1+h/r := by field_simp

theorem secantCancel (h r : ℝ) (hh : 0 < h) (hr : 0 < r) :
    -(r/(r+h))*h+(1-r/(r+h))*r=0 := by
  rw [secantWeight h r hh hr]
  field_simp
  ring

theorem secantSquare (h r : ℝ) (hh : 0 < h) (hr : 0 < r) :
    r/(r+h)*h^2+(1-r/(r+h))*r^2=h*r := by
  rw [secantWeight h r hh hr]
  field_simp
  ring

theorem secantCenter (t h r : ℝ) (hh : 0 < h) (hr : 0 < r) :
    r/(r+h)*t+(1-r/(r+h))*(t+h+r) = t+h := by
  rw [secantWeight h r hh hr]
  field_simp
  ring

theorem secantError (c y z r h : ℝ) (hc : 0 < c) (hr : 0 < r) (hh : 0 < h)
    (hy : -(h*r)*c ≤ y) (hz : -(h*h)*c ≤ z) :
    -(h*r+h^2)*c ≤ y+r/(r+h)*z := by
  have hp : 0 ≤ r/(r+h) := by positivity
  have he : r/(r+h) ≤ 1 := by rw [div_le_iff₀ (by positivity)]; linarith
  linarith [mul_le_mul_of_nonneg_left hz hp,
    mul_le_of_le_one_left (show 0 ≤ h*h*c by positivity) he]

theorem logHolderReverse (x y z e t : ℝ) (ht : 0 < t)
    (hu : x ≤ e + t*y + (1-t)*z) : (x-e-(1-t)*z)/t ≤ y := by
  rw [div_le_iff₀ ht]
  linarith

theorem powerSaving (t : ℝ) (ht : 0 < t) :
    t^4 * (t^12)⁻¹ = (t^8)⁻¹ := by field_simp

theorem offCount (h w r : ℝ) (hp : 0 ≤ r) (hf : h + w ≤ 2*r)
    (hs : h ≤ r) : h+w ≤ 3*r ∧ h ≤ 2*r := by constructor <;> linarith

theorem offPlateau (x h e y z : ℝ) (hx : h-e ≤ x) (hy : y ≤ z-x) :
    h+y-e ≤ z := by linarith

theorem deepWeight (x h e y z : ℝ) (hx : x ≤ h + e) (hy : h+y ≤ z) :
    y-e ≤ z-x := by linarith

theorem coreLeft (x y z : ℝ) (hz : 0 < z) (hx : z ≤ x) (hy : 0 ≤ y) :
    y/x ≤ y/z := by exact div_le_div_of_nonneg_left hy hz hx

theorem quarterTail (T : ℝ) (hT : 1 ≤ T) : T^2 ≤ T^3 := by
  nlinarith [mul_nonneg (sq_nonneg T) (show 0 ≤ T-1 by linarith)]

#print axioms oddDefect
#print axioms oddSquare
#print axioms oddComp
#print axioms oddOpt
#print axioms oddJensen
#print axioms lengthDiag
#print axioms evenChord
#print axioms rightScale
#print axioms rightDrop
#print axioms squaredChord
#print axioms graphEnergy
#print axioms graphCut
#print axioms schurGate
#print axioms geometric
#print axioms geometricPrice
#print axioms dimPrice
#print axioms planeRotation
#print axioms planeInner
#print axioms rotateGap
#print axioms rotateBound
#print axioms sharedAngle
#print axioms traceLoss
#print axioms tangentPrice
#print axioms secantWeight
#print axioms secantRecip
#print axioms secantCancel
#print axioms secantSquare
#print axioms secantCenter
#print axioms secantError
#print axioms logHolderReverse
#print axioms powerSaving
#print axioms offCount
#print axioms offPlateau
#print axioms deepWeight
#print axioms coreLeft
#print axioms quarterTail

end Plateau313
