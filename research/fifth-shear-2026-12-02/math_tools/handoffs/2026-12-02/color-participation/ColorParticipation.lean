import Std

namespace ColorParticipation
open Std Lean.Grind

theorem adjacent_residue (m r : Int) :
    0 ≤ (m-r)*(m-r-1) := by
  by_cases h : m ≤ r
  · exact Int.mul_nonneg_of_nonpos_of_nonpos (by omega) (by omega)
  · exact Int.mul_nonneg (by omega) (by omega)

theorem order_cost_identity (m r : Int) :
    r*(r+1) - 2*r*m + m*(m-1) = (m-r)*(m-r-1) := by grind

theorem second_order_certificate (i k b : Rat) (upper : 4*i-2*k ≤ 6*b) :
    (2*i-k)/3 ≤ b := by grind

theorem adjacent_equality (a b r : Rat) :
    2*r*(r*a+(r+1)*b)-(r*(r-1)*a+r*(r+1)*b)
      = r*(r+1)*(a+b) := by grind

theorem pair_cost (x y : Rat) (h : 0 ≤ (x-y)^2) :
    (x+y)^2 ≤ 2*(x^2+y^2) := by grind

theorem cutoff_threshold (p u : Rat) :
    p*(1-u)-(1-p)*u = p-u := by grind

theorem rotation_costs (a b c s : Rat) :
    (a*c-b*s)^2+(a*s+b*c)^2 = (a^2+b^2)*(c^2+s^2) := by grind

end ColorParticipation

#print axioms ColorParticipation.adjacent_residue
#print axioms ColorParticipation.order_cost_identity
#print axioms ColorParticipation.second_order_certificate
#print axioms ColorParticipation.adjacent_equality
#print axioms ColorParticipation.pair_cost
#print axioms ColorParticipation.cutoff_threshold
#print axioms ColorParticipation.rotation_costs
