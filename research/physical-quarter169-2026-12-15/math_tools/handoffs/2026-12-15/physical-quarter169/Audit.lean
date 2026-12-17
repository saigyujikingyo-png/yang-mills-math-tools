import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination

/- The finite scalar steps only. The Wilson transfer, heat identities, selection
   of coefficients, and infinite-volume limits are in the accompanying papers. -/
namespace Quarter169

theorem tiltedStep (s r f F y cost : ℝ) (hy : 0 ≤ y)
    (hr : s * f ≤ r) (h : r * y ≤ F - cost) :
    s * (f * y) + cost ≤ F := by
  rw [← mul_assoc]
  linarith [mul_le_mul_of_nonneg_right hr hy]

theorem spendOnce (y d freed eps : ℝ)
    (h : freed ≤ (1-eps)*d) :
    y - d ≤ y - freed - eps*d := by linarith

theorem improvedRatio (a x y : ℝ)
    (hh : a ≤ 1) (hxy : x ≤ y) :
    x * (1-a+a*y) ≤ y*(1-a+a*x) := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hh) (sub_nonneg.mpr hxy)]

theorem creditPrefix (a b u v x y : ℝ) (hu : 0 ≤ u) (hx : 0 ≤ x)
    (h : a*v ≤ u*b) (h2 : x*b + y ≤ 0) :
    x*a*v + u*y ≤ 0 := by
  nlinarith only [mul_le_mul_of_nonneg_left h hx,
    mul_nonpos_of_nonneg_of_nonpos hu h2]

theorem dualSquare (r t : ℝ) :
    (1+t^2) - (1-r^2) - 2*t*r = (t-r)^2 := by ring

theorem dualTangent (p q t : ℝ) :
    (p+q)^2*(1+t^2) - 4*p*q - ((p-q)*t)^2 =
        (p-q)^2 + 4*p*q*t^2 := by ring

theorem dualSupport (u v c s : ℝ) (h : c^2-s^2 = 1) :
    ((u^2+v^2)*c - (u^2-v^2)*s)^2 - (2*u*v)^2 =
    ((u^2-v^2)*c - (u^2+v^2)*s)^2 := by
  linear_combination 4 * u^2 * v^2 * h

theorem twoVotes (x y : ℝ) :
    (x+y)^2 + (x-y)^2 = 2*(x^2+y^2) := by ring

theorem bridgeVariance (x y t z : ℝ) :
    (1-t)*(z-x)^2 + t*(z-y)^2 =
    t*(1-t)*(x-y)^2 + (z-((1-t)*x+t*y))^2 := by ring

theorem spectralTail (a b fixed : ℝ) :
    1 - fixed - 2*a^2 - 2*b^2 ≤ 1 - fixed - (a+b)^2 := by
  nlinarith [sq_nonneg (a-b)]

theorem signedSurvival (total picked n α coeff : ℝ)
    (hc : 0 ≤ coeff) (h : picked ≥ α * n)
    (b : total ≥ picked * coeff) :
    total ≥ α * n * coeff := by
  exact le_trans (mul_le_mul_of_nonneg_right h hc) b

theorem productLoss (p q : ℝ) (hp : p ≤ 1) (hq : q ≤ 1) :
    1-p*q ≤ 2-p-q := by nlinarith [mul_nonneg (sub_nonneg.mpr hp) (sub_nonneg.mpr hq)]

theorem heatBudget (b t : ℝ) (hb : 0 ≤ b) (ht : 0 ≤ t) (h : (1+b)*t ≤ 1) :
    b*t^2 ≤ 1 := by
  have a : t ≤ 1 := by nlinarith
  have c : b*t ≤ 1 := by linarith
  nlinarith only [mul_le_mul_of_nonneg_right c ht, a]

theorem regularized (f g : ℝ) :
    2*f*g - g^2 ≤ f^2 := by nlinarith [sq_nonneg (f-g)]

#print axioms tiltedStep
#print axioms spendOnce
#print axioms improvedRatio
#print axioms creditPrefix
#print axioms dualSquare
#print axioms dualTangent
#print axioms dualSupport
#print axioms twoVotes
#print axioms bridgeVariance
#print axioms spectralTail
#print axioms signedSurvival
#print axioms productLoss
#print axioms heatBudget
#print axioms regularized
end Quarter169
