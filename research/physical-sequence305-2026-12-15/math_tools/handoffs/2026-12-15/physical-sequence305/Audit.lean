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
namespace Sequence305
open Real

theorem orthogonalCharge {x y : ℝ} (h : x^2+y^2=1) :
    (1-x)^2 + y^2=2*(1-x) := by linarith

theorem ratioTrace (l t : ℝ) (hp : l ≠ 0) (a b : ℕ) :
    l^(a+b) * (t/l)^b = l^a * t^b := by
  rw [pow_add,div_pow]
  field_simp

theorem oneStepQ {q r c : ℝ} (hq : q^2 ≤ r^2+(1-r^2)*c)
    (hr : r^2 ≤ 1) (hc : c ≤ 1/2) :
    q^2 ≤ (1+r^2)/2 := by
  linarith [mul_le_mul_of_nonneg_left hc (sub_nonneg.mpr hr)]

theorem absorbReset {a b e : ℝ} (h : a ≤ b+e) (hb : 0 ≤ b) (he : 0 ≤ e) :
    max a b ≤ b+e ∧ 0 ≤ b := by
  exact ⟨max_le h (by linarith),hb⟩

theorem geometricStep (x y t r c : ℝ) (h : x ≤ c*t+r*y)
    (hr : 0 ≤ r) (h' : y ≤ 1) : x ≤ c*t + r := by
  nlinarith

theorem adjointCauchy {a b c : ℝ} (h : a^2 ≤ b*c) (hb : 0 ≤ b) (hc : 0 ≤ c) :
    2*|a| ≤ b + c := by
  nlinarith [abs_nonneg a, sq_abs a, sq_nonneg (b-c)]

theorem exteriorRows {x s : ℝ} (hx : 0 ≤ x) (hs : s ≤ 1) :
    x*s ≤ x := by simpa using mul_le_mul_of_nonneg_left hs hx

theorem shiftMass {b d r : ℝ} (hb : 0 < b) (hr : r < 1) :
    (2*b*d)/(b*(1-r)) = 2*d/(1-r) := by
  have h : 0 < 1-r := by linarith
  field_simp

theorem groupDefect {m t A b : ℝ} (hm : m ≤ A*b) (ht : 0 ≤ t) (h : t ≤ m) :
    t^2 ≤ A*b*t := by nlinarith [mul_le_mul_of_nonneg_right (h.trans hm) ht]

theorem coeffTail {x a b : ℝ} (ha : a ≤ x) (hb : b ≤ x) (hx : 0 ≤ x) :
    a*b ≤ x^2 ∨ a < 0 := by
  by_cases h : a < 0
  · exact Or.inr h
  · left
    nlinarith [mul_le_mul_of_nonneg_left hb (le_of_not_gt h)]

theorem expense {x y : ℝ} (hx : 0 ≤ x) (hy : 0 ≤ y) :
   x^2+y^2 ≤ (x+y)^2 ∧ (x+y)^2 ≤ 2*(x^2+y^2) := by
  constructor <;> nlinarith [sq_nonneg (x-y),mul_nonneg hx hy]

theorem smallPeriod : 1 + 10*(1/12:ℝ)=11/6 := by norm_num
theorem xiLoss : 1/2 - 5*(1/10:ℝ)=0 := by norm_num
theorem highOrder : 2*(11/12:ℝ)-1=5/6 := by norm_num
theorem cutLoss : 7/12-(1:ℝ)-1/8 = -13/24 := by norm_num
theorem flagCharge : (1:ℝ)/12 - 1/8 = -1/24 := by norm_num


theorem codeMean (M a b : ℝ) :
    (2*M-2*a)/4 = b ↔ M-a=2*b := by constructor <;> intro h <;> linarith

theorem lagLower {k h a : ℝ} (hh : 1 ≤ h) (hk : 1 ≤ k) :
    (min h k*a)^2 ≤ h*k*a^2 := by
  have hm : min h k * min h k ≤ h*k := by
    apply mul_le_mul (min_le_left _ _) (min_le_right _ _) _ (by linarith)
    exact le_min (by linarith) (by linarith)
  rw [mul_pow,sq (min h k)]
  exact mul_le_mul_of_nonneg_right hm (by positivity)

theorem lagOne {a h : ℝ} (ha : 137/2000 < a) (h1 : a ≤ h) (h2 : h < 1/8) :
    389/100000 < a^2-(h-a)^2/4 := by
  nlinarith [sq_nonneg (a-137/2000),mul_nonneg (sub_nonneg.mpr h1)
    (sub_nonneg.mpr h2.le)]

theorem lagSeveral {h : ℝ} (h1 : 123/1000 < h) (h2 : h < 1/8) :
    2*(1/6-h)^2 < 382/100000 := by
  nlinarith [mul_nonneg (sub_nonneg.mpr h1.le) (sub_nonneg.mpr h2.le)]

theorem dropStrict {a b d : ℝ} (h1 : a < d) (h2 : b ≤ a) :
   d+b < 2*d := by linarith


theorem cluster {d b p q s : ℝ} (h : 2*(q-s) ≤ p-s)
    (hd : 0 ≤ d) (hb : b ≤ 2*d) (hs : 0 ≤ q-s) :
    q*b ≤ s*b+(p-s)*d := by
  linarith [mul_le_mul_of_nonneg_right h hd, mul_le_mul_of_nonneg_left hb hs]

theorem strongerCluster {d b p q s : ℝ} (h : 2*(q-s) ≤ p-s)
    (hb : 0 ≤ b) :
    q*b+(p-s)*(d-b/2) ≤ s*b+(p-s)*d := by
  linarith [mul_le_mul_of_nonneg_right h hb]

theorem marginalMean {x a b : ℝ} (ha : 0 ≤ a) (hb : a ≤ b)
    (hx : x^2 ≤ a) : x^2 ≤ b ∧ 0 ≤ b := ⟨hx.trans hb,ha.trans hb⟩

theorem cauchySlack (x y t : ℝ) :
   (x-t*y)^2 = x^2 - 2*t*x*y + t^2*y^2 := by ring

theorem chainTerm (A B x : ℝ) :
    2*x*(A+2*x*B)=2*A*x+4*B*x^2 := by ring

theorem kineticTilt {A : ℝ} (h : A ≠ 0) (B x : ℝ) :
    2*A*(x-B/A*x^2)+4*B*x^2=2*A*x+2*B*x^2 := by
  field_simp
  ring

#print axioms orthogonalCharge
#print axioms ratioTrace
#print axioms oneStepQ
#print axioms absorbReset
#print axioms geometricStep
#print axioms adjointCauchy
#print axioms exteriorRows
#print axioms shiftMass
#print axioms groupDefect
#print axioms coeffTail
#print axioms expense
#print axioms smallPeriod
#print axioms xiLoss
#print axioms highOrder
#print axioms cutLoss
#print axioms flagCharge
#print axioms codeMean
#print axioms lagLower
#print axioms lagOne
#print axioms lagSeveral
#print axioms dropStrict
#print axioms cluster
#print axioms strongerCluster
#print axioms marginalMean
#print axioms cauchySlack
#print axioms chainTerm
#print axioms kineticTilt

end Sequence305
