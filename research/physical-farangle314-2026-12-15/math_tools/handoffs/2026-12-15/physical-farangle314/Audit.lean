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
namespace FarAngle314
open Real

-- Finite scalar checks.  The Hilbert space operator and interpolation
-- estimates, and the same-history limiting statements, are in the text.
theorem squareCount (a b c d : ℝ) :
    (a+c)*(b+d) - (a-c)*(b-d) = 2*(a*d+b*c) := by ring

theorem volumeAverage (x T u v : ℝ) :
    ((T-v)*(x+u)+(T+v)*(x-u))/2 = x*T-u*v := by ring

theorem areaSplit (x T u v : ℝ) :
    (T-v)*(x+u)-(x*T-u*v) = T*u-x*v := by ring

theorem folded (a b c d : ℝ) :
    (a-c)*((b+d)/2)-(a+c)*((b-d)/2)=a*d-b*c := by ring

theorem partialTraceWarning : (516:ℝ)<576 ∧ (576:ℝ)<656 := by norm_num

theorem midpoint (p q x : ℝ) (hp : 0≤p) (hq : 0≤q)
    (hx : |x|≤Real.sqrt (p*q)) : x^2≤p*q := by
  have h := pow_le_pow_left₀ (abs_nonneg _) hx 2
  simpa only [sq_abs,Real.sq_sqrt (mul_nonneg hp hq)] using h

theorem cutNegative (z r v : ℝ) (h : |z-2*v|≤r) :
    -(r-z)/2 ≤ v ∧ v≤(r+z)/2 := by
  rcases abs_le.mp h with ⟨h₁,h₂⟩
  constructor <;> linarith

theorem negativeMass (p n r z : ℝ) (h : p+n≤r) (e : p-n=z) :
    n≤(r-z)/2 := by linarith

theorem tangent (left mid right t b e : ℝ)
    (h : left≥mid-b*t-e) (k : right≥mid+b*t-e) :
    left+right≥2*mid-2*e := by linarith

theorem cuspBound (left mid right c a b : ℝ)
    (h : left+right≥2*mid-2*c) (k : left≤a) (l : mid≥-b) :
    -right≤2*c+a+2*b := by linarith

theorem thetaNode (q w : ℝ) (h : q-w≠0) (hh : q+w≠0) :
    w / (q^2-w^2) = ((q-w)⁻¹-(q+w)⁻¹)/2 := by
  rw [show q^2-w^2=(q-w)*(q+w) by ring]
  field_simp
  ring

theorem target (j s h : ℝ) (hh : s-h≠0) :
    j+j*h/(s-h)=j*s/(s-h) := by field_simp; ring

theorem matrixCycle (s h t R : ℝ) (hs : s≠0) :
    s*(R+t*h/s) - t*h=s*R := by field_simp; ring

theorem oneSpectrum (q w T : ℝ) (h : q-w≠0) (hh : q+w≠0) :
    let s := T*q/(q^2-w^2)
    let v := T*w/(q^2-w^2)
    (-T/(1+w/q) + (q-w)*s)*q = 0 ∧
    T*q/(q+w)+(q-w)*v=T := by
  dsimp
  rw [show q^2-w^2=(q-w)*(q+w) by ring]
  by_cases hz : q=0
  · subst q
    constructor <;> field_simp; ring
  · rw [show 1+w/q=(q+w)/q by field_simp]
    constructor <;> field_simp; ring

theorem sameTime (q w T : ℝ) (h : q-w≠0) (hh : q+w≠0) :
    (T/(q-w)+T/(q+w))/2=T*q/(q^2-w^2) := by
  rw [show q^2-w^2=(q-w)*(q+w) by ring]
  field_simp; ring

theorem phaseStep (q w d : ℝ) (h : q-w≠0)
    (hh : q+w≠0) (hu : q+w+2*d≠0) :
    (w+d)/((q+d)^2-(w+d)^2)-w/(q^2-w^2)
        = d/((q+w)*(q+w+2*d)) := by
  rw [show q^2-w^2=(q-w)*(q+w) by ring,
      show (q+d)^2-(w+d)^2=(q-w)*(q+w+2*d) by ring]
  apply (div_sub_div _ _ (mul_ne_zero h hu) (mul_ne_zero h hh)).trans
  apply (div_eq_div_iff (mul_ne_zero (mul_ne_zero h hu) (mul_ne_zero h hh)) (mul_ne_zero hh hu)).mpr
  ring

theorem timeStep (q w T d : ℝ) (h : q-w≠0)
    (hh : q+w≠0) (hu : q+w+2*d≠0) :
    T*(q+d)/((q+d)^2-(w+d)^2)-T*q/(q^2-w^2)
        = -T*d/((q+w)*(q+w+2*d)) := by
  rw [show q^2-w^2=(q-w)*(q+w) by ring,
      show (q+d)^2-(w+d)^2=(q-w)*(q+w+2*d) by ring]
  apply (div_sub_div _ _ (mul_ne_zero h hu) (mul_ne_zero h hh)).trans
  apply (div_eq_div_iff (mul_ne_zero (mul_ne_zero h hu) (mul_ne_zero h hh)) (mul_ne_zero hh hu)).mpr
  ring

theorem phaseSplit (q w k : ℝ) (hq : q≠0) (h : q^2-w^2≠0) :
    k*w/(q^2-w^2) = k/q^2*w+(k/q^2)*w^3/(q^2-w^2) := by
  field_simp; ring

theorem aliasFloor (r v : ℝ) (hr : 0≤r) (hs : r≤1) (hv : v≤1) :
    0≤1-r*v := by nlinarith

theorem positiveTransform (positive negative : ℝ) (h : positive-negative=1) :
    positive+negative=1+2*negative := by linarith

theorem massDeficit (tail b c e : ℝ) (h : 0<c)
    (h₁ : c*tail-e≤b) (h₂ : b≤e) : tail≤2*e/c :=
  (le_div_iff₀ h).mpr (by linarith)

theorem secondCut (x A t : ℝ) (h : |x|≤A) (ht : 0≤t) :
    x^2*t≤A^2*t := by
  have h' := pow_le_pow_left₀ (abs_nonneg _) h 2
  rw [sq_abs] at h'
  exact mul_le_mul_of_nonneg_right h' ht

theorem logWeight (T a v : ℝ) (hT : 0<T) (ha : 0<a) (hv : a*T/2≤v) :
    T^6≤8/a^3*T^3*(1+v^3) := by
  have hh := pow_le_pow_left₀ (by positivity : 0≤a*T/2) hv 3
  field_simp
  nlinarith


theorem gridKernel (x a b : ℝ) :
    (x/(a*b))^2 = x^2/(a^2*b^2) := by
  rw [div_pow, mul_pow]

theorem gridSmall (q j b k : ℝ) (hq : 0<q)
    (hj : q≤j+1) (hb : 0≤b) (hk : 4*b*(j+1)^2 ≤ k) :
    4*b≤k/q^2 := by
  rw [le_div_iff₀ (by positivity : 0<q^2)]
  exact (mul_le_mul_of_nonneg_left (pow_le_pow_left₀ hq.le hj 2)
    (by positivity : 0≤4*b)).trans hk

theorem fourierDebit (p r d c : ℝ) (h : |r|≤1) (hh : |p|≤1)
    (hd : c≤d) : c*(1-p*r) ≤ d*(1-p*r) := by
  have hpr : p*r≤1 := by
    calc
      _ ≤ |p*r| := le_abs_self _
      _ = |p| * |r| := abs_mul _ _
      _ ≤ 1*1 := mul_le_mul hh h (abs_nonneg _) (by norm_num)
      _ = _ := by norm_num
  exact mul_le_mul_of_nonneg_right hd (sub_nonneg.mpr hpr)

theorem tailDebit (W D c e t : ℝ) (h : c*W-e≤D)
    (g : D≤t) (hc : 0<c) : W≤(t+e)/c := by
  rw [le_div_iff₀ hc]; nlinarith

theorem centredWidth (a b : ℝ) :
    a - (a-b)/2=(a+b)/2 ∧ b+(a-b)/2=(a+b)/2 := by
  constructor <;> ring

theorem affineCost (l m r x y z e c : ℝ)
    (h : x+z=2*y) (hl : l≤x+e) (hm : y-e≤m) (hr : r≤z+e)
    (hc : 2*c≤l+r-2*m) : c≤2*e := by linarith

theorem sidesVariance (r d y : ℝ) (hd : 0<d)
    (hy : y≤r*d) : y/d≤r := (div_le_iff₀ hd).mpr hy

theorem fourthShift (u h : ℝ) :
    u^4+(u+h)^4=2*(u+h/2)^4+3*h^2*(u+h/2)^2+h^4/8 := by ring

theorem fourthStationary (u y : ℝ) :
    2*(u^4-6*u^2*(y/2)^2+(y/2)^4)
       =2*(u^2-3*y^2/4)^2-y^4 := by ring

theorem fourthConvex (v d : ℝ) :
    ((v+d)^4+(v-d)^4)/2-v^4=6*v^2*d^2+d^4 := by ring

theorem excessQuadratic (r h : ℝ) :
    h^2 - 2*r*h + r^2 = (h-r)^2 := by ring

#print axioms squareCount
#print axioms volumeAverage
#print axioms areaSplit
#print axioms folded
#print axioms partialTraceWarning
#print axioms midpoint
#print axioms cutNegative
#print axioms negativeMass
#print axioms tangent
#print axioms cuspBound
#print axioms thetaNode
#print axioms target
#print axioms matrixCycle
#print axioms oneSpectrum
#print axioms sameTime
#print axioms phaseStep
#print axioms timeStep
#print axioms phaseSplit
#print axioms aliasFloor
#print axioms positiveTransform
#print axioms massDeficit
#print axioms secondCut
#print axioms logWeight
#print axioms gridKernel
#print axioms gridSmall
#print axioms fourierDebit
#print axioms tailDebit
#print axioms centredWidth
#print axioms affineCost
#print axioms sidesVariance
#print axioms fourthShift
#print axioms fourthStationary
#print axioms fourthConvex
#print axioms excessQuadratic

end FarAngle314
