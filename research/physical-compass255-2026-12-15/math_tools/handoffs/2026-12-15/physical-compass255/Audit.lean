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
namespace Compass255

/- No model of the Wilson integrals in this file. -/


variable {a b c d e f g h i j k l m n p q r s t u v w x y z : ℝ}


/- Menu estimates, disjointness tests and signed densities. -/






/- The common denominator, support and two reflected copies. -/

/- Weights, Markov powers and orbit comparisons. -/
theorem nonzero_row (h : a*b ≤ 0) (ha : 0 ≤ a) (hb : 0 < b) : a = 0 :=
  le_antisymm (nonpos_of_mul_nonpos_left h hb) ha

theorem sector_add (hy : y*t ≤ a-x) (hv : v*t ≤ b-u) :
    (y+v)*t ≤ (a+b)-(x+u) := by linarith

theorem sector_weight (hy : y*t ≤ a-x) (hp : 0 ≤ p) :
    (p*y)*t ≤ (p*a)-(p*x) := by nlinarith [mul_le_mul_of_nonneg_left hy hp]

theorem imaginary_zero (ha : 0 < a) (hx : a*x ≤ 0) (hy : a*(-x) ≤ 0) :
    x = 0 := by nlinarith

theorem no_charge (h : x^2 ≤ 0*y) : x = 0 := by nlinarith [sq_nonneg x]

theorem deficit_exact (ha : a = 1) (hb : b = u) :
    a+b-2*u = 1-u := by linarith

theorem unit_phase (ha : a = 1) (hb : b = 1) : a+b-2*u = 2*(1-u) := by linarith

theorem forbidden_edges (h : p*d^2 ≤ 2*(1-x)) (hd : 0 < d) :
    p ≤ 2*(1-x)/d^2 := (le_div_iff₀ (by positivity)).mpr h

theorem deficit_support (h₁ : x ≤ p) (h₂ : p ≤ 0) : x ≤ 0 := by
  linarith

theorem compose_loss (hx : 0 ≤ x) (hy : y ≤ 1-z) (h : w ≤ x*y) :
    w ≤ x*(1-z) := h.trans (mul_le_mul_of_nonneg_left hy hx)

theorem common_eigen (h : x*y = z*y) (hp : y ≠ 0) : x = z := mul_right_cancel₀ hp h

theorem first_order (hc : c*e = 0) (he : 0 < e) : c = 0 :=
  (mul_eq_zero.mp hc).resolve_right he.ne'

theorem paired_types (h : a=b+c) (he : b=c) : a = 2*b := by linarith

theorem graph_six (ha : 1 ≤ a) (hb : 1 ≤ b)
    (hc : 1 ≤ c) (h : 2*(a+b+c) ≤ d) : 6 ≤ d := by linarith

theorem exact_six (ha : 1 ≤ a) (hb : 1 ≤ b)
    (hc : 1 ≤ c) (h : 2*(a+b+c) ≤ 6) : a = 1 ∧ b = 1 ∧ c = 1 := by
  exact ⟨by linarith, by linarith, by linarith⟩

theorem pairs_traces (h : a = x+y) (hb : b = x-y) :
    y=(a-b)/2 := by linarith

theorem same_prediction (hp : 0 ≤ p) (hq : q ≤ 1)
    (hc : 0 ≤ c) (h : (x+y-1) ≤ c) (ht : p = q) :
    p*(2*x-1)+q*(2*y-1) ≤ 2*c := by
  rw [←ht]
  nlinarith [mul_le_mul_of_nonneg_left h hp]

theorem common_overlap (hx : 0 ≤ x) (hy : 0 ≤ y) (h : x ≤ 1) (k : y ≤ 1) :
    x+y-1 ≤ Real.sqrt (x*y) := by
  have h₁ : x + y - 1 ≤ x*y := by nlinarith
  have hp : 0 ≤ x*y := by positivity
  have ht : x*y ≤ 1 := by nlinarith
  exact h₁.trans (by nlinarith [Real.sq_sqrt hp, Real.sqrt_nonneg (x*y)])

theorem separate_prediction (hx : 0 ≤ x) (hy : 0 ≤ y) (h : x ≤ 1) (k : y ≤ 1)
    (hp : 0 ≤ p) (hp' : p ≤ 1) (hq : 0 ≤ q) (hq' : q ≤ 1) :
    p*(2*x-1)+q*(2*y-1) ≤ 1+2*Real.sqrt (x*y) := by
  have hc := common_overlap hx hy h k
  have hs := Real.sqrt_nonneg (x*y)
  by_cases ha : 0 ≤ 2*x-1 <;> by_cases hb : 0 ≤ 2*y-1 <;> nlinarith

theorem vanish_pair (hxy : x*y = 0) :
    x+y ≤ |a-x|+|a-y| := by
  rcases mul_eq_zero.mp hxy with h|h
  · rw [h]; linarith [le_abs_self (a-0), neg_le_abs (a-y)]
  · rw [h]; linarith [neg_le_abs (a-x), le_abs_self (a-0)]

theorem strict_tally (h : 6 ≤ n) (hb : n ≤ 4) : False := by linarith

#print axioms nonzero_row
#print axioms sector_add
#print axioms sector_weight
#print axioms imaginary_zero
#print axioms no_charge
#print axioms deficit_exact
#print axioms unit_phase
#print axioms forbidden_edges
#print axioms deficit_support
#print axioms compose_loss
#print axioms common_eigen
#print axioms first_order
#print axioms paired_types
#print axioms graph_six
#print axioms exact_six
#print axioms pairs_traces
#print axioms same_prediction
#print axioms common_overlap
#print axioms separate_prediction
#print axioms vanish_pair
#print axioms strict_tally

end Compass255
