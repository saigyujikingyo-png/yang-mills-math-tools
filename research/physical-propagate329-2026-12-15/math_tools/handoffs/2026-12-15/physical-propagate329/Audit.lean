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
namespace Propagate329
open Real

theorem seedNormalize (A b S u v : ℝ) (hu : 0 < u) :
    u*(A/u*S-v)=u*(b*S-v)+S*(A-b*u) := by field_simp; ring

theorem doubleWeight (b s t : ℝ) :
    b*(2*t)*(s/2)=b*t*s := by ring

theorem gapFromCold (d c L u : ℝ) (hu : 0 < u) (h : L*u+c ≤ d*u+c) :
    L ≤ d := by nlinarith

theorem factoredWeight (p r s : ℝ) :
    exp (-r*p)*exp (-s*p)=exp (-(r+s)*p) := by
  rw [← exp_add]; congr 1; ring

theorem normalizedCenter (s t d : ℝ) :
    exp (-s*(t*d)) = exp (-t*(s*d)) := by congr 1; ring

theorem triangleBase (q g x : ℝ) (h : x ≤ q-g) :
    x + 2*g ≤ q+g := by linarith

theorem highGap (n z q e : ℝ) (hn : 0 ≤ n) (hz : 1-e ≤ z) (hq : q ≤ 1-2*e) :
    n*e ≤ n*z-n*q := by nlinarith [mul_le_mul_of_nonneg_left hz hn, mul_le_mul_of_nonneg_left hq hn]

theorem smallTail (q g : ℝ) (hq : 0 < q+g) :
    1 - (q-g)/(q+g) = 2*g/(q+g) := by field_simp; ring

theorem squareTest (x p : ℝ) : 0 ≤ (x-p)^2 := sq_nonneg _

theorem degBridge (k j : ℕ) (h : j ≤ 2*k) : j+j ≤ 4*k := by omega

theorem integerCount (n k : ℕ) (h : (n:ℝ) ≤ k+1/2) : n ≤ k := by
  by_contra! q
  have p : (k:ℝ)+1 ≤ n := by exact_mod_cast (show k+1 ≤ n by omega)
  linarith

theorem avoidCross (a b x e : ℝ) (h : a ≤ b+e) (h' : b ≤ x-2*e)
    (e' : 0 < e) : a < x := by linarith

theorem dyadicError (m x : ℝ) : 2*(m/2+x)=m+2*x := by ring

theorem firstPressure (d u c : ℝ) (h : d ≤ u/2) (h' : 2*u-d ≤ c) :
    u ≤ 2*c/3 := by linarith

theorem lossOne (m u v : ℝ) (hv : 0 ≤ v) (h : 0 ≤ m) (hu : 0 ≤ u) :
    m*(1-u-v) ≤ m*(1-u)*(1-v) := by
  nlinarith [mul_nonneg (mul_nonneg h hu) hv]

theorem inverseInterpolation (x y : ℝ) :
    (x-y)^2=x^2+y^2-2*x*y := by ring

theorem headTwo (a b x : ℝ) :
    (x-a)*(x-b)=x^2-(a+b)*x+a*b := by ring

theorem headsRemoval (a b c x : ℝ) :
    x^3-(x+a+b+c)*x^2+(x*a+x*b+x*c+a*b+b*c+c*a)*x-
    (x*a*b+x*b*c+x*c*a+a*b*c) = -a*b*c := by ring

theorem quadraticSum (p q t : ℝ) :
    (1-t*p+t^2*p^2/2)+(1-t*q+t^2*q^2/2)-2=
    t*(-p-q)+t^2*((p^2+q^2)/2) := by ring

theorem sampleUpper (x y b : ℝ) (h : x ≤ b) (g : y ≤ b) :
    x+y ≤ 2*b := by linarith

theorem positiveForward (a b t : ℝ) :
    2*t*a+(2*t)^2*b = t*a+t^2*b+(3*t*a+(3*t)^2*b)/3 := by ring

theorem positiveBackward (a b t : ℝ) :
    t*a+t^2*b=(2*t*a+(2*t)^2*b)/6+4*((t/2)*a+(t/2)^2*b)/3 := by ring

theorem coeffBound (u v c : ℝ) (hu : u ≤ c) (hv : v ≤ c) :
    6*u+v ≤ 7*c := by linarith

theorem expMoment (k D : ℝ) (hp : 0 < D) :
    D*(2*k/D)^2/4-k*(2*k/D) = -k^2/D := by field_simp; ring

theorem supportEndpoint (m k g v : ℝ) (hk : 0 < k)
    (h : m*k ≤ g*k+v) : m-g ≤ v/k := by
  apply (le_div_iff₀ hk).2
  linarith

theorem ratioFloor (x t : ℝ) (h : 0 < x) (ht : t ≤ x/2) :
    (x-t)/x ≥ 1/2 := by apply (le_div_iff₀ h).2; linarith

theorem lowerMain (a b t : ℝ)
    (h : 0 ≤ (t/2)*a+(t/2)^2*b) : t^2*b/2 ≤ t*a+t^2*b := by
  linarith

theorem mixedVariance (x y : ℝ) :
    x^2+y^2=(x+y)^2/2+(x-y)^2/2 := by ring

theorem equalHeads (x y : ℝ) (h : x+y = 0) :
    (x^2+y^2)/2 = x^2 := by rw [show y = -x by linarith];ring

theorem characterLower (z q v : ℝ) (hq : 0 < q)
    (hv : 1 ≤ v) (h : z ≥ v/q-1/(2*q)) : 1/(2*q) ≤ z := by
  have p : 1/q ≤ v/q := div_le_div_of_nonneg_right hv hq.le
  have e : 1/q=2*(1/(2*q)) := by field_simp
  linarith

#print axioms seedNormalize
#print axioms doubleWeight
#print axioms gapFromCold
#print axioms factoredWeight
#print axioms normalizedCenter
#print axioms triangleBase
#print axioms highGap
#print axioms smallTail
#print axioms squareTest
#print axioms degBridge
#print axioms integerCount
#print axioms avoidCross
#print axioms dyadicError
#print axioms firstPressure
#print axioms lossOne
#print axioms inverseInterpolation
#print axioms headTwo
#print axioms headsRemoval
#print axioms quadraticSum
#print axioms sampleUpper
#print axioms positiveForward
#print axioms positiveBackward
#print axioms coeffBound
#print axioms expMoment
#print axioms supportEndpoint
#print axioms ratioFloor
#print axioms lowerMain
#print axioms mixedVariance
#print axioms equalHeads
#print axioms characterLower

end Propagate329
