import Std

namespace SpatialReturn
open Std Lean.Grind

theorem tetra_error (d signed c : Rat)
    (reflection : 0 ≤ signed + 3*c) (diag : c ≤ d) :
    13*d - signed ≤ 16*d := by grind

theorem reflected_gain (b lo hi mid gain err : Rat)
    (lower : lo ≤ b) (residual : err ≤ hi-lo)
    (payment : 13*b-mid-16*err ≤ gain) :
    29*lo-16*hi-mid ≤ gain := by grind

theorem shared_block_gain (b lo hi mid gain err : Rat)
    (upper : b ≤ hi) (residual : err ≤ b-lo)
    (payment : 13*b-mid-16*err ≤ gain) :
    16*lo-3*hi-mid ≤ gain := by grind

theorem full_spatial_gain (b lo mid gain err : Rat)
    (residual : err ≤ b-lo) (payment : 64*b-mid-64*err ≤ gain) :
    64*lo-mid ≤ gain := by grind

theorem half_return (j upper gain margin : Rat)
    (cost : j ≤ upper) (test : margin ≤ gain-upper/2) :
    margin ≤ gain-j/2 := by grind

theorem signed_difference (u v x y : Rat) :
    (u+v)^2+(x-y)^2-(u-v)^2-(x+y)^2 = 4*(u*v-x*y) := by grind

theorem central_square (x y : Rat) : x - 2*(x*y) + x*y^2 = x*(1-y)^2 := by grind

end SpatialReturn

#print axioms SpatialReturn.tetra_error
#print axioms SpatialReturn.reflected_gain
#print axioms SpatialReturn.shared_block_gain
#print axioms SpatialReturn.full_spatial_gain
#print axioms SpatialReturn.half_return
#print axioms SpatialReturn.signed_difference
#print axioms SpatialReturn.central_square
