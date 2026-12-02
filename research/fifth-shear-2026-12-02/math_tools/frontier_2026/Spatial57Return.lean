import Std

namespace Spatial57Return
open Std Lean.Grind

/-- A zero even/odd Gram cross term lets the two fixed variational scores add. -/
theorem independent_scores (a b u v cross : Rat) (h : cross = 0) :
    (a+b)-(u+v+2*cross) = (a-u)+(b-v) := by grind

/-- Use the worst equal-time denominator without dividing by a random estimate. -/
theorem twelve_ruler (a b : Rat) (hb : b ≤ 64/9) :
    (9/256)*a^2 ≤ (9/128*a)*a-(9/128*a)^2*b := by
  have hp : 0 ≤ (9/128*a)^2 := OrderedRing.sq_nonneg
  have h := Rat.mul_le_mul_of_nonneg_left hb hp
  grind

/-- The source-cyclic return bound and a top atom imply the cubic filter. -/
theorem edge_cap (y q w c : Rat) (hy : 0 ≤ y) (hD : y*(1-w) ≤ q)
    (hm : w*y^3 ≤ c) : y^2*(y-q) ≤ c := by
  have hs := Rat.mul_nonneg hy hy
  have h := Rat.mul_le_mul_of_nonneg_left hD hs
  grind

theorem paid_budget (b₁ b₂ b₃ w η e o H : Rat)
    (h : H ≤ 13*b₁+44*b₂+7*b₃-η*w-e-o)
    (hbudget : 13*b₁+44*b₂+7*b₃ ≤ η*w+e+o) : H ≤ 0 := by grind

/-- Conditional covariance and variance restore the score of an overlapping test. -/
theorem projected_test (xf fc ff vf t : Rat) :
    2*t*(xf-fc)-t^2*(ff-vf) = (2*t*xf-t^2*ff)-2*t*fc+t^2*vf := by grind

end Spatial57Return

#print axioms Spatial57Return.independent_scores
#print axioms Spatial57Return.twelve_ruler
#print axioms Spatial57Return.edge_cap
#print axioms Spatial57Return.paid_budget
#print axioms Spatial57Return.projected_test
