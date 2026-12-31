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
namespace Second327
open Real

/- Scalar audit only. Measure, compactness, spectral reconstruction and
   the Wilson inputs are treated in the accompanying proofs. -/

theorem cutChange (z a b : ℝ) :
    z - b = (z - a) + (a - b) := by ring

theorem splitThreshold (a b : ℝ) (hb : 0 < b) (hab : b ≤ a) :
    (b-1/2)*(a-b)/(a*b)+(a-b)/a ≤ 2*(a-b)/a := by
  have ha := lt_of_lt_of_le hb hab
  field_simp
  nlinarith

theorem unitSlope (x a : ℝ) (ha : 1/2 ≤ a) (hx : 0 ≤ x) :
    x/a ≤ 2*x := by
  rw [div_le_iff₀ (by linarith : 0 < a)]
  nlinarith

theorem kernelCoeff (m : ℝ) :
    (2*m^3+m)/3 - (2*m^3-2*m)/3 = m := by ring

theorem kernelMoment (m : ℝ) (hm : 0 < m) :
    m / ((2*m^3+m)/3) = 3/(2*m^2+1) := by
  field_simp

theorem kernelWidth (m : ℝ) (hm : 0 < m) :
    (1/2)*(3/(2*m^2+1)) ≤ 3/(2*m)^2 := by
  field_simp
  nlinarith

theorem normStep (a b c : ℝ) (h : 0 ≤ c) (ha : a ≤ 3*c) (hb : b ≤ c) :
    2*a+b ≤ 9*c := by linarith

theorem rescaleWeight (z u : ℝ) (hu : 0 < u) :
    z / u * u = z := by field_simp

theorem halfArea : 2*((1/4 : ℝ)^2/2) = 1/16 := by norm_num

theorem integerGain (s l : ℝ) (hs : 1/2 ≤ s) (hl : 1 ≤ l) :
    1/2 ≤ s*l := by nlinarith

theorem forceUpper (U t c : ℝ) (hu : 0 < U) (ht : 0 < t)
    (h : 1/64 ≤ c/(U*t)) : U ≤ 64*c/t := by
  rw [div_le_div_iff₀ (by norm_num) (mul_pos hu ht)] at h
  rw [le_div_iff₀ ht]
  linarith

theorem removeBase (s b u a μ : ℝ) :
    u*(a*s-μ) - u*(b*s-μ) = u*s*(a-b) := by ring

theorem weightGap (u d W C : ℝ) (hw : 0 < W)
    (h : W * exp (-u*d) ≤ exp C) : log W-C ≤ u*d := by
  have ht : exp (log W + (-u*d)) ≤ exp C := by
    rw [exp_add, exp_log hw]; exact h
  have := exp_le_exp.mp ht
  linarith

theorem doubleLog (s : ℝ) (hs : 1 < s) :
    log (s*sqrt (log s)) = log s + log (log s) / 2 := by
  rw [log_mul (by linarith : s ≠ 0) (ne_of_gt (sqrt_pos.2 (log_pos hs))), log_sqrt (le_of_lt (log_pos hs))]

theorem twoDiff (x h : ℝ) :
    exp x - 2*exp (x+h)+exp (x+2*h) = exp x*(exp h-1)^2 := by
  rw [exp_add, exp_add, two_mul h, exp_add h h]
  ring

theorem cancelPlateau (a b c H : ℝ) :
    a-H - 2*(b-H)+(c-H) = a-2*b+c := by ring

theorem areaCompensation (s a u n j d : ℝ) :
    -n*u*a*s + s*a*(n*u+j*d) = a*j*d*s := by ring

theorem gapInPowers (s u n : ℝ) (hu : 0 < u) (h : 2*n*u ≤ s) :
    n-s/u ≤ -s/(2*u) := by
  field_simp
  linarith

theorem rootExclude (x y a : ℝ) (ha : 0 ≤ a) (h : 2*a ≤ x) (h' : y ≤ a) :
    a^2 ≤ (x-y)^2 := by nlinarith [sq_nonneg (x-y-a),mul_nonneg ha (show 0 ≤ x-y-a by linarith)]

theorem characterReal (a b c : ℝ) (ha : a ≤ 1) (hb : b ≤ 1) (hc : c ≤ 1)
    (h : a+b+c=3) : a=1 ∧ b=1 ∧ c=1 := by constructor <;> [linarith; constructor <;> linarith]

theorem insertedShift (p q d n y v : ℝ) (h : d*p+n*q=1) :
    d*(p*y+v)+n*q*y = y+d*v := by
  linear_combination y*h

theorem stepRow (a m c e q t : ℝ) :
    q*(a-t*e)-(m-t) = (q*a-m-(q*e-1)*c)+(q*e-1)*(c-t) := by ring

theorem rowError (a m c e q t D B : ℝ)
    (h : |q*a-m-(q*e-1)*c| ≤ D) (ht : |c-t| ≤ B) :
    |q*(a-t*e)-(m-t)| ≤ D+|q*e-1| * B := by
  rw [stepRow a m c e q t]
  refine le_trans (abs_add_le _ _) (add_le_add h ?_)
  rw [abs_mul]; exact mul_le_mul_of_nonneg_left ht (abs_nonneg _)

theorem peakBias (s D u L C : ℝ) (h : L-C ≤ (1+D)*u)
    (h' : D*u ≤ s) : L-C-s ≤ u := by linarith

theorem pressureFactor (c d : ℝ) :
    1-(1-exp (-c))*(1-exp (-d)) =
      exp (-c)+exp (-d)-exp (-(c+d)) := by
  rw [neg_add, exp_add]
  ring

theorem equalProbe (a j : ℝ) (hj : 0 < j) (ha : a=1/(2*j)^2) :
    j*(2*a-a^2) ≤ 1/(2*j) := by
  have h : j*(2*a)=1/(2*j) := by rw [ha]; field_simp
  nlinarith [mul_nonneg (le_of_lt hj) (sq_nonneg a)]

theorem fixedExponent (y x : ℝ) (hx : 0 < x) (h : x^2 ≤ y) :
    x ≤ sqrt y := by exact (le_sqrt (le_of_lt hx) (le_trans (sq_nonneg _) h)).2 h

theorem doubleTime (x y : ℝ) :
    x^2+y^2-2*x*y=(x-y)^2 := by ring

#print axioms cutChange
#print axioms splitThreshold
#print axioms unitSlope
#print axioms kernelCoeff
#print axioms kernelMoment
#print axioms kernelWidth
#print axioms normStep
#print axioms rescaleWeight
#print axioms halfArea
#print axioms integerGain
#print axioms forceUpper
#print axioms removeBase
#print axioms weightGap
#print axioms doubleLog
#print axioms twoDiff
#print axioms cancelPlateau
#print axioms areaCompensation
#print axioms gapInPowers
#print axioms rootExclude
#print axioms characterReal
#print axioms insertedShift
#print axioms stepRow
#print axioms rowError
#print axioms peakBias
#print axioms pressureFactor
#print axioms equalProbe
#print axioms fixedExponent
#print axioms doubleTime

end Second327
