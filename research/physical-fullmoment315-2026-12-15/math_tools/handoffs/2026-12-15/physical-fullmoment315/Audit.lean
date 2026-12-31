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
namespace FullMoment315
open Real

-- Finite algebra of the interpolation and the signed moment kernels.
theorem interpolation (R θ ℓ : ℝ) (hden : R - θ ≠ 0)
    (hℓ : ℓ = (1 - θ) / (R - θ)) :
    (1 - ℓ) * θ + ℓ * R = 1 := by
  rw [hℓ]
  field_simp [hden]
  ring

theorem heatCost (R p θ z r : ℝ) (hden : 1 - θ ≠ 0) :
    (R - 1) * (p - θ * z) / (1 - θ) - (R * z - r) =
      (r - z) + (R - 1) / (1 - θ) * (p - z) := by
  field_simp [hden]
  ring

theorem meshDiff (j δ : ℝ) :
    (j + δ)^2 - δ^2 = j * (j + 2 * δ) := by
  ring

theorem polarized (a b c d : ℝ) :
    ((a + b) * (c - d) + (a - b) * (c + d)) / 2 = a * c - b * d := by
  ring


-- P3 and G2.  The negative node uses the opposite long increment in L_{xY}.
theorem tiltSquare (x j u v w : ℝ) :
    ((2*x)^2*u + 2*(2*x)*(-x/j)*v + (-x/j)^2*w)/2 =
    2*x^2*u - 2*x^2/j*v + x^2/(2*j^2)*w := by
  by_cases hj : j = 0
  · simp [hj]
    ring
  field_simp
  ring

theorem nodeScale (j x : ℝ) (h : j ≠ 0) :
    (j*x)/j^2 = x/j := by field_simp

theorem slopeVar (h r b c : ℝ) :
    h * (c - 2*r*b + r^2*h) = h*c - b^2 + (r*h-b)^2 := by ring

theorem slopeMin (h r b c : ℝ) (hh : 0 < h) :
    c - b^2 / h ≤ c - 2*r*b + r^2*h := by
  field_simp
  nlinarith [sq_nonneg (r*h-b)]

theorem slopeTwo (a b u v : ℝ) :
    (a+b)*(a*u^2+b*v^2) - (a*u+b*v)^2 = a*b*(u-v)^2 := by ring

theorem slopeShift (a b c t : ℝ) :
    a*(c + 2*t*b + t^2*a) - (b+t*a)^2 = a*c-b^2 := by ring

theorem totalVariance (p a b u v : ℝ) :
    p*(a+u^2)+(1-p)*(b+v^2) - (p*u+(1-p)*v)^2 =
    p*a+(1-p)*b+p*(1-p)*(u-v)^2 := by ring

theorem coldRemainder (p y L : ℝ) (hp : 0 ≤ p) (hy : |y| ≤ L)
    (hc : p * L^3 ≤ 1) :
    p*(1-p)*y^2*L ≤ 1 := by
  have hL := (abs_nonneg y).trans hy
  calc
    _ ≤ p * y^2 * L := by nlinarith [mul_nonneg (sq_nonneg (p*y)) hL]
    _ ≤ p * L^3 := by
      have ht : 0 ≤ L^2-y^2 := by nlinarith [sq_abs y, abs_nonneg y]
      nlinarith [mul_nonneg (mul_nonneg hp hL) ht]
    _ ≤ 1 := hc

-- Inverse-temperature domination after subtracting the top root.
theorem coldUnit (d t v : ℝ) (hd : 0 ≤ d) (ht : t ≤ v) :
    exp (-v*d) ≤ exp (-t*d) := by
  apply Real.exp_le_exp.mpr
  nlinarith

theorem coldWeight (a b D E d : ℝ) (hb : 0 ≤ b)
    (h : a ≤ b) (hE : 1 ≤ E) (hD : 0 < D) (hDd : D ≤ d) :
    a / E ≤ d*(b/D) := by
  have hEp : 0 < E := by linarith
  calc
    _ ≤ b := (div_le_iff₀ hEp).2 (by nlinarith)
    _ ≤ _ := by rw [← mul_div_assoc]; apply (le_div_iff₀ hD).2; nlinarith

theorem absCurvature (g b : ℝ) (h : -b ≤ g) (hb : 0 ≤ b) :
    |g| ≤ g + 2*b := by
  apply abs_le.mpr
  constructor <;> linarith

theorem secantBudget (u v b : ℝ) (hu : -b ≤ u) (hv : v ≤ b) :
    v-u ≤ 2*b := by linarith

theorem momentCross (u v Y : ℝ) (h : u+v ≠ 0) :
    v/(u+v)*(Y-u)+u/(u+v)*(Y+v)=Y := by field_simp; ring

theorem costCross (u v : ℝ) (h : u+v ≠ 0) :
    v/(u+v)*u^2 + u/(u+v)*v^2 = u*v := by field_simp

theorem weightCross (u v : ℝ) (h : u+v ≠ 0) :
    v/(u+v)+u/(u+v)=1 := by field_simp; ring

theorem logCross (p A B t : ℝ) :
    p*(A+t)+(1-p)*(B+t)=p*A+(1-p)*B+t := by ring

theorem earlyShift (Y A L z : ℝ) (h : Y*A ≤ L-8*z) :
    6*z + Y*A-L ≤ -2*z := by linarith

theorem lateShift (Y A L z s : ℝ) (h : L-8*z ≤ Y*A)
    (h' : 12*z ≤ s*A) : L+4*z ≤ (Y+s)*A := by nlinarith

-- S1. Central slope, Loewner bounds and the divided exponential.
theorem central (a b c r : ℝ) :
    (a-b)/r - (b-c)/r = (a+c-2*b)/r := by ring

theorem upperChord (a b c r K : ℝ) (hr : r ≠ 0) :
    K*r+(a+c-2*b)/(2*r)+(a-c)/(2*r)=(a-b+K*r^2)/r := by
  field_simp; ring

theorem lowerChord (a b c r K : ℝ) (hr : r ≠ 0) :
    K*r+(a+c-2*b)/(2*r)-(a-c)/(2*r)=(c-b+K*r^2)/r := by
  field_simp; ring

theorem logarithmicMin (v z : ℝ) (h0 : 0 ≤ v) (h1 : z ≤ 1)
    (h2 : z*v ≤ 1) : z ≤ 2/(1+v) := by
  apply (le_div_iff₀ (by linarith : 0 < 1+v)).2
  linarith

theorem exprel (v : ℝ) (hv : 0 < v) :
    (1-exp (-v))/v ≤ 2/(1+v) := by
  apply logarithmicMin _ _ hv.le
  · apply (div_le_iff₀ hv).2
    linarith [Real.add_one_le_exp (-v)]
  · rw [div_mul_cancel₀ _ hv.ne']
    linarith [Real.exp_pos (-v)]

theorem nearWeight (b u t : ℝ) (hb : 0 ≤ b) (hu : 0 ≤ u) (ht : 0 ≤ t) :
    b+t*u ≤ (b+t)*(1+u) := by nlinarith

theorem farWeight (u v : ℝ) (hu : 0 ≤ u) (hv : 0 ≤ v) :
    1+u+v ≤ (1+u)*(1+v) := by nlinarith

theorem expMoment (u : ℝ) (hu : 0 ≤ u) :
    exp (-u)*(1+u)^2 ≤ 4 := by
  have h := Real.add_one_le_exp (u/2)
  have hl : 1+u ≤ 2*exp (u/2) := by linarith
  have ht : (1+u)^2 ≤ (2*exp (u/2))^2 := by nlinarith
  rw [Real.exp_neg]
  rw [inv_mul_le_iff₀ (Real.exp_pos u)]
  rw [mul_pow, sq (exp (u/2)), ← Real.exp_add, show u/2+u/2=u by ring] at ht
  linarith

theorem packing (n c u b : ℝ) (hc : 0 < c*u) (h : n*(c*u) ≤ b) :
    n ≤ b/(c*u) := (le_div_iff₀ hc).2 h

#print axioms interpolation
#print axioms heatCost
#print axioms meshDiff
#print axioms polarized
#print axioms tiltSquare
#print axioms nodeScale
#print axioms slopeVar
#print axioms slopeMin
#print axioms slopeTwo
#print axioms slopeShift
#print axioms totalVariance
#print axioms coldRemainder
#print axioms coldUnit
#print axioms coldWeight
#print axioms absCurvature
#print axioms secantBudget
#print axioms momentCross
#print axioms costCross
#print axioms weightCross
#print axioms logCross
#print axioms earlyShift
#print axioms lateShift
#print axioms central
#print axioms upperChord
#print axioms lowerChord
#print axioms logarithmicMin
#print axioms exprel
#print axioms nearWeight
#print axioms farWeight
#print axioms expMoment
#print axioms packing

end FullMoment315
