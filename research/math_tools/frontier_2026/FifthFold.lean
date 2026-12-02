import Std

namespace FifthFold
open Std Lean.Grind

def d (u : Rat) : Rat := u^4-4*u^2+2
def p (u : Rat) : Rat := u^3-3*u
def h (t : Rat) : Rat := t^6-5*t^4+6*t^2+6
def a (t : Rat) : Rat := 3*t^4-4*t^2-2

theorem tangent_identity (u t : Rat) :
    h t*u - a t*p u + 2*t^3*d u =
      (u-t)^2*(t^4*u+2*t^3*u^2+4*t^2*u+4*t+2*u) := by
  unfold h a p d
  grind

theorem tangent_nonnegative (u t : Rat) (hu : 0 ≤ u) (ht : 0 ≤ t) :
    0 ≤ h t*u - a t*p u + 2*t^3*d u := by
  rw [tangent_identity]
  have s : 0 ≤ (u-t)^2 := by
    by_cases ge : t ≤ u
    · exact Rat.pow_nonneg (show 0 ≤ u-t by grind)
    · have := Rat.pow_nonneg (n:=2) (show 0 ≤ t-u by grind)
      grind
  have m₁ := Rat.mul_nonneg (Rat.pow_nonneg (n:=4) ht) hu
  have m₂ := Rat.mul_nonneg (Rat.pow_nonneg (n:=3) ht) (Rat.pow_nonneg (n:=2) hu)
  have m₃ := Rat.mul_nonneg (Rat.pow_nonneg (n:=2) ht) hu
  exact Rat.mul_nonneg s (by grind)

theorem midcircle_fifth (u : Rat) (hu : 2 ≤ u) :
    18582720*p u - 7023616*d u ≤ 15787961*u := by
  have b := tangent_nonnegative u (19/8) (by grind) (by grind)
  unfold h a at b
  grind

theorem calibrated_fifth (w₁ w₂ w₃ w₅ : Rat)
    (h₂ : 40*w₂=w₁) (h₃ : 72*w₃=w₁)
    (row : 18582720*w₃ - 7023616*w₂ ≤ 15787961*w₅) :
    176792*w₁ ≤ 33831345*w₅ := by grind

/-- A largest visible transfer value z with normalized mass at least w
    gives this two-time moment inequality, with z already raised to time s. -/
theorem top_weight_overlap (w z first second : Rat) (hw : 0 ≤ w) (hf : 0 ≤ first)
    (mass : w*z ≤ first) (support : second ≤ z*first) : w*second ≤ first^2 := by
  have b := Rat.mul_le_mul_of_nonneg_left support hw
  have c := Rat.mul_le_mul_of_nonneg_right mass hf
  grind

/-- Numerator of the derivative of the folded fifth kernel. -/
theorem window_derivative (x : Rat) :
    (4*x^3+6*x^5)*(1+x^10)-(x^4+x^6)*(10*x^9) =
      2*x^3*(2*(1-x^12)+3*x^2*(1-x^8)) := by grind

/-- Pointwise integration gives q * tail ≤ mean at a positive threshold q. -/
theorem window_cap (q tail mean : Rat) (positive : 0 < q)
    (window : q*tail ≤ mean) (budget : 64*mean ≤ q) : 64*tail ≤ 1 := by
  have h : q*(64*tail) ≤ q*1 := by grind
  exact Rat.le_of_mul_le_mul_left h positive

end FifthFold

#print axioms FifthFold.tangent_nonnegative
#print axioms FifthFold.midcircle_fifth
#print axioms FifthFold.calibrated_fifth
#print axioms FifthFold.top_weight_overlap
#print axioms FifthFold.window_derivative
#print axioms FifthFold.window_cap
