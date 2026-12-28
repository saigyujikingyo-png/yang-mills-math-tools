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
namespace Grating262

/- No model of the Wilson integrals in this file. -/


variable {a b c d e f g h i j k l m n p q r s t u v w x y z : ℝ}



/- Norm and rank error estimates, with all integral/operator inputs explicit. -/
theorem productContract (hb : 0 ≤ b) (hu : u ≤ a) (hv : v ≤ b)
    (hu' : 0 ≤ u) : u*v ≤ a*b := by
  exact (mul_le_mul_of_nonneg_left hv hu').trans (mul_le_mul_of_nonneg_right hu hb)

theorem headTail (ha : 0 ≤ a) (hb : 0 ≤ b) (h : a+b=1) : a≤1 ∧ b≤1 := by
  constructor <;> linarith

theorem costExtract (hp : p ≤ a+b+e) (h : a+b ≤ x) : p ≤ x+e := by
  linarith

theorem mixed (h1 : x ≤ a*b) : 2*x ≤ a^2+b^2 := by
  nlinarith [sq_nonneg (a-b)]

theorem compactPrefix (hn : 0 < n+1) (h : (n+1)*x^2 ≤ 1) :
    x^2 ≤ 1/(n+1) := (le_div_iff₀ hn).mpr (by nlinarith)

theorem dualSub (h1 : u ≤ a + b) (h2 : a ≤ n) : u-b ≤ n := by linarith

theorem testFit (hx : x ≤ y+z) (hz : z ≤ w) :
    2*x-y ≤ y+2*w := by linarith

theorem dualResidual (h : z ≤ x*y + e) :
    2*z-y^2 ≤ x^2+2*e := by nlinarith [sq_nonneg (x-y)]

theorem clipMass (h0 : d+2*t ≤ x) (h1 : -e ≤ t) (h2 : w-d ≤ e) :
    w-3*e ≤ x := by linarith

theorem upperMass (h : x ≤ d+2*c) (h2 : d-w ≤ e) (hc : c ≤ a) :
    x ≤ w+e+2*a := by linarith

theorem jointSandwich (h1 : a-3*e ≤ p) (h2 : p ≤ b+f+2*x)
    (h3 : |a-c| ≤ u) (h4 : |b-c| ≤ u) (h5 : 3*e ≤ v)
    (h6 : f+2*x ≤ v) : |p-c| ≤ u+v := by
  rw [abs_le] at h3 h4 ⊢
  constructor <;> linarith

theorem twoSidedVariation (h : |x-p| ≤ e) (h' : |y-q| ≤ f)
    (ht : |p-q| ≤ a) : |x-y| ≤ e+f+a := by
  rw [abs_le] at h h' ht ⊢
  constructor <;> linarith

theorem oddMoment (m : ℕ) :
    x*(x*x)^m = x^(2*m+1) := by
  rw [pow_succ, pow_mul, sq]
  ring

theorem lowAtom (h : y ≤ 1) (ht : 0 ≤ t) (h1 : t ≤ 1) :
    0 ≤ (1-y)*(1-t) ∧ (1-y)*(1-t) ≤ 1-y := by
  constructor
  · exact mul_nonneg (by linarith) (by linarith)
  · nlinarith

theorem traceError (h : |a-b| ≤ e) (h2 : |b-c| ≤ f) :
    |a-c| ≤ e+f := by
  rw [abs_le] at h h2 ⊢
  constructor <;> linarith

theorem hallCut (hp : p ≤ e + x*y) (hx : x^2=p) (hy : y^2 ≤ v+b) :
    p ≤ b+v+2*e := by nlinarith [sq_nonneg (x-y)]

theorem hallDeficit (hp : p ≤ b+v+2*e) (hc : b ≤ m+v) :
    p-m ≤ 2*v + 2*e := by linarith

theorem hallLimit (hp : p ≤ x*y) (hx : x^2=p) (hy : y^2 ≤ v) :
    p ≤ v := by nlinarith [sq_nonneg (x-y)]

theorem mismatch (x y : ℝ) : 2*x*y ≤ x^2+y^2 := by
  nlinarith [sq_nonneg (x-y)]

theorem conditionalCap (hp : p ≤ x+b-a) :
    p-x ≤ b-a := by linarith

theorem fixedRemainder (h1 : p ≤ q+e) (h2 : -p ≤ e-q) :
    |p-q| ≤ e := by rw [abs_le]; constructor <;> linarith

theorem bessel (ha : 0 ≤ a) (hb : a ≤ b) (hc : 0 ≤ c)
    (h : b^2-a^2 ≤ c^2) : b-a ≤ c := by
  by_contra! h'
  nlinarith [mul_nonneg ha (sub_nonneg.mpr hb)]

theorem besselBoth (h : |p-q| ≤ e) (hp : |x-p| ≤ a) (hq : |y-q| ≤ b) :
    |x-y| ≤ a+b+e := twoSidedVariation hp hq h

theorem besselSquare (h1 : 0 ≤ x) (h2 : 0 ≤ y) (h3 : |x-y| ≤ a) :
    |x^2-y^2| ≤ a*(x+y) := by
  rw [sq_sub_sq, abs_mul, abs_of_nonneg (add_nonneg h1 h2), mul_comm]
  exact mul_le_mul_of_nonneg_right h3 (add_nonneg h1 h2)

theorem nesting (h1 : a ≤ b) (h2 : x^2 = b-a) :
    b = x^2+a ∧ 0 ≤ b-a := by constructor <;> linarith

theorem meet (hx : x*x=x) (hy : y*y=y) : (x*y)*(x*y)=x*y := by
  calc
    _ = (x*x)*(y*y) := by ring
    _ = _ := by rw [hx,hy]

theorem tensorSplit (x y a b : ℝ) : x*y-a*b=(x-a)*y+a*(y-b) := by ring

theorem nestedSquares (h : 0 ≤ z) (h2 : x^2-y^2 = z+2*t) (h3 : 0 ≤ t)
    (h4 : y^2=x^2) : z=0 := by linarith

theorem posRoot (hx : 0 < x) (hy : 0 < y) (h : x*y*z^2 ≤ 0) : z=0 := by
  have hz := nonpos_of_mul_nonpos_right h (mul_pos hx hy)
  nlinarith

theorem kernelTrace (hx : 0 ≤ x) (hy : 0 ≤ y) :
    (x+y)^2-x^2 ≥ y^2 := by nlinarith

theorem csSector (hx : 0 ≤ x) (hy : 0 ≤ y) (hz : z^2 ≤ x*y) :
    2*z ≤ x+y := by
  by_contra! h
  nlinarith [sq_nonneg (x-y)]

theorem rateSquare (ha : 0 ≤ a) (hb : 0 ≤ b) :
    0 ≤ a*b*(x-y)^2 := mul_nonneg (mul_nonneg ha hb) (sq_nonneg _)

theorem monotonicGram (ha : 0 ≤ a) (h : b ≤ 1) :
    a*b*x^2 ≤ a*x^2 := by
  exact mul_le_mul_of_nonneg_right (by nlinarith) (sq_nonneg _)

theorem monotonicDiff (ha : 0 ≤ a) (h : b ≤ 1) :
    a*b*x^2-a*x^2 = -(a*(1-b)*x^2) ∧ 0 ≤ a*(1-b)*x^2 := by
  constructor
  · ring
  · exact mul_nonneg (mul_nonneg ha (by linarith)) (sq_nonneg _)

theorem cliqueEscape (h : x ≤ y-t) (hy : y-p=x) :
    t ≤ p := by linarith

theorem poleTest (h1 : a*p < 1) (h2 : t ≤ a*p)
    (h3 : t=0 ∨ 1 ≤ t) : t=0 := by rcases h3 with h|h <;> linarith

theorem diagPrice (hu : 0 ≤ u) (ht : 0 ≤ t) (hv : a^2+b^2 ≤ v) :
    u*t*(2*a*b) ≤ u*t*v := by
  apply mul_le_mul_of_nonneg_left _ (mul_nonneg hu ht)
  nlinarith [sq_nonneg (a-b)]

theorem mergeCharge (hz : u+v=1) :
    a*t*u+a*t*v+b = a*t+b := by rw [← mul_add, hz, mul_one]

open Finset

theorem scorePartition {ι : Type} (D : Finset ι) (f g : ι → ℝ)
    (h : ∀ i ∈ D, f i ≤ g i) : (∑ i ∈ D, f i) ≤ ∑ i ∈ D, g i :=
  Finset.sum_le_sum h

theorem escapeUnion {ι : Type} (D : Finset ι) (f g : ι → ℝ)
    (h : ∀ i ∈ D, |f i| ≤ g i) : |∑ i ∈ D, f i| ≤ ∑ i ∈ D, g i :=
  (Finset.abs_sum_le_sum_abs f D).trans (Finset.sum_le_sum h)

theorem massJoint {ι : Type} (D : Finset ι) (f g : ι → ℝ)
    (h : ∀ i ∈ D, f i ≤ g i) (h' : (∑ i ∈ D, g i) ≤ v) :
    (∑ i ∈ D, f i) ≤ v := (scorePartition D f g h).trans h'

theorem sectorPos {ι : Type} (D : Finset ι) (p y : ι → ℝ)
    (h : ∀ i ∈ D, 0 ≤ p i) : 0 ≤ ∑ i ∈ D, p i * y i ^ 2 :=
  sum_nonneg fun i hi => mul_nonneg (h i hi) (sq_nonneg _)

theorem comparisonSum {ι : Type} (D : Finset ι) (p y z : ι → ℝ)
    (h : ∀ i ∈ D, 0 ≤ p i) (h' : ∀ i ∈ D, y i ≤ z i) :
    (∑ i ∈ D, p i*y i) ≤ ∑ i ∈ D,p i*z i :=
  Finset.sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (h' i hi) (h i hi)

#print axioms productContract
#print axioms headTail
#print axioms costExtract
#print axioms mixed
#print axioms compactPrefix
#print axioms dualSub
#print axioms testFit
#print axioms dualResidual
#print axioms clipMass
#print axioms upperMass
#print axioms jointSandwich
#print axioms twoSidedVariation
#print axioms oddMoment
#print axioms lowAtom
#print axioms traceError
#print axioms hallCut
#print axioms hallDeficit
#print axioms hallLimit
#print axioms mismatch
#print axioms conditionalCap
#print axioms fixedRemainder
#print axioms bessel
#print axioms besselBoth
#print axioms besselSquare
#print axioms nesting
#print axioms meet
#print axioms tensorSplit
#print axioms nestedSquares
#print axioms posRoot
#print axioms kernelTrace
#print axioms csSector
#print axioms rateSquare
#print axioms monotonicGram
#print axioms monotonicDiff
#print axioms cliqueEscape
#print axioms poleTest
#print axioms diagPrice
#print axioms mergeCharge
#print axioms scorePartition
#print axioms escapeUnion
#print axioms massJoint
#print axioms sectorPos
#print axioms comparisonSum

end Grating262
