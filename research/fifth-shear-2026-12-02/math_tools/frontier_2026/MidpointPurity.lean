import Std

namespace MidpointPurity
open Std Lean.Grind

/-- Numerator of the derivative of the folded midpoint kernel, up to its
    positive denominator.  The derivative has a fixed sign on [0,1]. -/
theorem midpoint_derivative (x : Rat) :
    10*x^4*(1+x^10)-2*x^5*(10*x^9)=10*x^4*(1-x^10) := by grind

/-- The sharp cooling envelope increases with z when 0 ≤ z ≤ A ≤ 1. -/
theorem cooling_derivative (A z : Rat) (hz : z ≤ A) (ha : A ≤ 1) :
    0 ≤ (2-A+z)*(1+z)-4*z-(A-z)^2 := by
  have h := Rat.mul_nonneg (show 0 ≤ 1-A by grind) (show 0 ≤ 2+A-z by grind)
  grind

/-- Clearing the denominators of 1-P(r^3)=(1-P(r))^3/(3P(r)-1)^2. -/
theorem cubic_identity (r : Rat) :
    (2*r)^3*(1+r^3)^2 =
      (2*r^3)*(3*(1+r^2)-(1+r)^2)^2*(1+r)^2 := by grind

theorem rational_seed :
    (13/18 : Rat) ≤ 1-(1-65/121)^3/(3*(65/121)-1)^2 := by grind

/-- Signed observable f with certified approximation v and weight ratio a. -/
theorem conditional_weight_error (f v a M e R : Rat) (herr : f-v ≤ e)
    (hf : f ≤ M) (hM : 0 ≤ M) (ha : 1 ≤ a) (hR : a ≤ R) :
    a*f ≤ v+e+(R-1)*M := by
  have h := Rat.mul_le_mul_of_nonneg_left hf (show 0 ≤ a-1 by grind)
  have k := Rat.mul_le_mul_of_nonneg_right (show a-1 ≤ R-1 by grind) hM
  grind

/-- The quadratic step in the overlap estimate once the moment loss is
    bounded below by h/4. -/
theorem moment_overlap (m second h : Rat) (hh : 0 ≤ h) (loss : second ≤ m-h/4) :
    h*second ≤ m^2 := by
  have p := Rat.mul_le_mul_of_nonneg_left loss hh
  by_cases hm : h ≤ 2*m
  · have e := Rat.pow_nonneg (n:=2) (show 0 ≤ 2*m-h by grind)
    grind
  · have e := Rat.pow_nonneg (n:=2) (show 0 ≤ h-2*m by grind)
    grind

end MidpointPurity

#print axioms MidpointPurity.midpoint_derivative
#print axioms MidpointPurity.cooling_derivative
#print axioms MidpointPurity.cubic_identity
#print axioms MidpointPurity.rational_seed
#print axioms MidpointPurity.conditional_weight_error
#print axioms MidpointPurity.moment_overlap
