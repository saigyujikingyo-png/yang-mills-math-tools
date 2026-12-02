import Std

namespace FrontierWilson
open Std Lean.Grind

/-- The coefficients of a common-leg Gram form can be arbitrary signed rationals. -/
theorem shared_leg_bound (norm diag paired cap : Rat)
    (gram : ∀ x y : Rat, 0 ≤ x^2 * norm - 2*x*y*paired + y^2*diag)
    (hCap : norm ≤ cap) (hPos : 0 < cap) : paired^2 ≤ cap*diag := by
  have tested := gram paired cap
  have replaceNorm := Rat.mul_le_mul_of_nonneg_left hCap (OrderedRing.sq_nonneg (a := paired))
  by_cases strict : cap*diag < paired^2
  · have contradiction := Rat.mul_lt_mul_of_pos_left strict hPos
    grind
  · grind

/-- An upper bound on the left diagonal gives an explicit separating direction. -/
theorem outside_shared_leg (norm diag paired cap : Rat)
    (hCap : norm ≤ cap) (hPos : 0 < cap) (bad : cap*diag < paired^2) :
    paired^2*norm - 2*paired*cap*paired + cap^2*diag < 0 := by
  have replaceNorm := Rat.mul_le_mul_of_nonneg_left hCap (OrderedRing.sq_nonneg (a := paired))
  have strict := Rat.mul_lt_mul_of_pos_left bad hPos
  grind

end FrontierWilson

#print axioms FrontierWilson.shared_leg_bound
#print axioms FrontierWilson.outside_shared_leg
