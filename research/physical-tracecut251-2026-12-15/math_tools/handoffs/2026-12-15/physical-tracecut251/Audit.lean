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

/- Scalar checks only. The positive-operator and conditioning arguments are in the text. -/
noncomputable section
namespace Tracecut251

/- No model of the Wilson integrals in this file. -/


variable {a b c d e f g h i j k l m n p q r s t u v w x y z : ℝ}


/- Trace cuts, displacement, entropy and the two-sided exchange. -/




theorem varianceGap (h : (x-u)^2 + (y-u)^2 ≤ v) :
    (x-y)^2 ≤ 2*v := by
  nlinarith [sq_nonneg (x+y-2*u)]

theorem squareError (hx : -1 ≤ x ∧ x ≤ 1)
    (hy : -1 ≤ y ∧ y ≤ 1) (hd : -e ≤ x-y ∧ x-y ≤ e) :
    -2*e ≤ x^2-y^2 ∧ x^2-y^2 ≤ 2*e := by
  have h₁ : -2 ≤ x+y := by linarith
  have h₂ : x+y ≤ 2 := by linarith
  constructor
  · nlinarith [mul_nonneg (sub_nonneg.mpr hd.2) (sub_nonneg.mpr h₂),
      mul_nonneg (sub_nonneg.mpr hd.1) (sub_nonneg.mpr h₁)]
  · nlinarith [mul_nonneg (sub_nonneg.mpr hd.2) (sub_nonneg.mpr h₁),
      mul_nonneg (sub_nonneg.mpr hd.1) (sub_nonneg.mpr h₂)]

theorem zeroGap
    (h : (a-b)^2 ≤ 2*r*v) (hr : 0 < r) (hv : v ≤ 0) : a = b := by
  have : (a-b)^2 = 0 := by nlinarith [mul_nonpos_of_nonneg_of_nonpos hr.le hv]
  exact sub_eq_zero.mp (sq_eq_zero_iff.mp this)

theorem splitTolerance (h : v ≤ m * w + u)
    (hw : w ≤ 2 * t) (hm : 0 ≤ m) : v ≤ 2 * m * t + u := by
  nlinarith

theorem spectralTail (h : p^2 ≤ a^2) (hr : r ≥ 0)
    
    (hd : b ≤ w^2*p^2*r + 4*x)
    (hz : x ≤ e*r) :
    b ≤ (w^2*a^2 + 4*e)*r := by
  nlinarith [mul_le_mul_of_nonneg_right h (mul_nonneg (sq_nonneg w) hr)]

theorem unionShift (h : u < 1/2) (ha : 0 < a) :
    u*a < a/2 ∧ a/2 + u*a < a := by constructor <;> nlinarith

theorem twoGaps (h : u+v < 1) (ha : 0 < a) :
    u*a < (1+u-v)*a/2 ∧ (1+u-v)*a/2 + v*a < a := by
  constructor <;> nlinarith

theorem roomRate (hn : n > 0) (hl : l > 0) (h : u/2 ≤ 2*n*b)
    (hw : n*l = (1-a)*d) :
    u/(4*(1-a)*d) ≤ b/l := by
  rw [show 4*(1-a)*d = 4*((1-a)*d) by ring, ← hw]
  exact (div_le_div_iff₀ (by positivity) hl).mpr (by
    nlinarith [mul_le_mul_of_nonneg_right h hl.le])

theorem jointBudget (hb : z ≥ h)
    (h1 : z ≤ m + a) (h2 : m ≤ t+b)
    (h3 : t ≤ c) : h ≤ c + a + b := by linarith

theorem codeError (h : a ≤ b+c+d) (h1 : b ≤ e) (h2 : c ≤ e)
    (h3 : d ≤ e) : a ≤ 3*e := by linarith

theorem chainMix :
    (1+a*x)*(1+b*x) + (1-a*x)*(1-b*x) = 2*(1+a*b*x^2) := by ring

theorem jointSign :
    (1+a)*(1+b) - (1-a)*(1-b) = 2*(a+b) := by ring

theorem chainSeries :
    (1+a*x)*(1+b*y)+(1-a*x)*(1-b*y) = 2*(1+a*b*x*y) := by ring

theorem signStrict (h : a > 0) (h' : b > 0) :
    -1 < (a-b)/(a+b) ∧ (a-b)/(a+b) < 1 := by
  constructor
  · rw [lt_div_iff₀ (by positivity)]
    linarith
  · rw [div_lt_iff₀ (by positivity)]
    linarith

theorem loopKernel (h : 0 < 1+a*b) :
    ((1+a)*(1+b) - (1-a)*(1-b)) / ((1+a)*(1+b)+(1-a)*(1-b))
      = (a+b)/(1+a*b) := by
  rw [jointSign,show (1+a)*(1+b)+(1-a)*(1-b) = 2*(1+a*b) by ring]
  field_simp

theorem parallelPos (ha : 0 ≤ a) (hb : 0 ≤ b) :
    (a+b)/(1+a*b) ≤ a+b := by
  have h : 0 ≤ a*b := mul_nonneg ha hb
  rw [div_le_iff₀ (by linarith)]
  nlinarith [mul_nonneg (add_nonneg ha hb) h]

theorem parallelDiff (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : a < 1)
    (hd : b < 1) :
    (a-b)/(1-a*b) ≤ a := by
  have hab : 0 < 1-a*b := by nlinarith
  rw [div_le_iff₀ hab]
  nlinarith [mul_nonneg hb (show 0 ≤ 1-a^2 by nlinarith)]

theorem probabilityFloor (ha : c*l/2 ≤ a+b) (hz : a ≤ p+c*l/8)
    (ht : b ≤ q+c*l/8) : c*l/8 ≤ p ∨ c*l/8 ≤ q := by
  by_contra! h
  linarith

theorem oneSideFloor (h : c*l/2 ≤ a) (hb : a ≤ p + c*l/4) :
    c*l/4 ≤ p := by linarith

theorem twicePay (h : x ≤ a+b) (h' : u ≤ x) :
    u/2 ≤ a ∨ u/2 ≤ b := by
  by_contra! h1
  linarith

theorem thinLag (ha : a ≥ 0) (h : a*b ≤ c)
    (h' : u ≤ b) : a*u ≤ c := by nlinarith

theorem stopJump (h : x ≥ 2) : x ≤ 2*(x-1)^2 := by
  nlinarith [show 0 ≤ (x-2)*(2*x-1) by
    exact mul_nonneg (by linarith) (by linarith)]

theorem stopChain (h : z ≤ 4*a) (hw : w ≤ 2*z) (hp : p ≤ z + 2*w) :
    p ≤ 20*a := by linarith

theorem hypSplit (h : q^2 + s^2 = 1) (hs : 0 ≤ s) (hs' : s ≤ 1) :
    1-s ≤ q^2 := by nlinarith [mul_nonneg hs (sub_nonneg.mpr hs')]

theorem twoChain (hz : z ≥ 0) (h : z ≤ x + y) :
    z^2 ≤ 2*(x^2+y^2) := by nlinarith [sq_nonneg (x-y)]

theorem totalLower (hn : n > 0) (h : (t/2)^2 ≤ 40*(4*n)*x) :
    t^2/(640*n) ≤ x := by rw [div_le_iff₀ (by positivity)]; nlinarith

theorem tailMass (h : a ≥ d*l) (hb : a ≤ p+d*l/2) :
    p ≥ d*l/2 := by linarith

theorem signProjected (h : (a-b)^2 = 1-c) (hc : 0 ≤ c)
    (h' : a ≥ b) :
    1-(a-b) ≤ c := by
  have hx : a-b ≤ 1 := by nlinarith
  nlinarith [mul_nonneg (sub_nonneg.mpr h') (sub_nonneg.mpr hx)]

#print axioms varianceGap
#print axioms squareError
#print axioms zeroGap
#print axioms splitTolerance
#print axioms spectralTail
#print axioms unionShift
#print axioms twoGaps
#print axioms roomRate
#print axioms jointBudget
#print axioms codeError
#print axioms chainMix
#print axioms jointSign
#print axioms chainSeries
#print axioms signStrict
#print axioms loopKernel
#print axioms parallelPos
#print axioms parallelDiff
#print axioms probabilityFloor
#print axioms oneSideFloor
#print axioms twicePay
#print axioms thinLag
#print axioms stopJump
#print axioms stopChain
#print axioms hypSplit
#print axioms twoChain
#print axioms totalLower
#print axioms tailMass
#print axioms signProjected

end Tracecut251
