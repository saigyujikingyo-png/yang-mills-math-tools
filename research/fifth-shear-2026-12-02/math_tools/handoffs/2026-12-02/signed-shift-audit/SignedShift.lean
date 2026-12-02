import Std

namespace SignedShift
open Std Lean.Grind

theorem triangle_gain (d c : Rat) : (d+2*c)-(d-2*c) = 4*c := by grind

theorem multiply_captures (v captured remainder factor : Rat)
    (split : v = captured+remainder) (loss : remainder ≤ factor*v) :
    (1-factor)*v ≤ captured := by grind

theorem ratio_from_outward_bounds (d a : Rat)
    (lo : 1318256229/1000000000000 ≤ d) (hi : a ≤ 6401974/100000000000) :
    (2059/100)*a < d := by grind

theorem separate_half (d u j : Rat) (upper : j ≤ u) : d-u/2 ≤ d-j/2 := by grind

theorem cancel_shared_norm (b l midpoint err gain : Rat)
    (fit : err ≤ b-l) (os : 64*b-midpoint-64*err ≤ gain) :
    64*l-midpoint ≤ gain := by grind

theorem four_fifths (d u j margin : Rat) (upper : j ≤ u)
    (reported : margin < d-4*u/5) : margin < d-4*j/5 := by grind

end SignedShift

#print axioms SignedShift.triangle_gain
#print axioms SignedShift.multiply_captures
#print axioms SignedShift.ratio_from_outward_bounds
#print axioms SignedShift.separate_half
#print axioms SignedShift.cancel_shared_norm
#print axioms SignedShift.four_fifths
