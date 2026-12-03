import Std

namespace SpatialTail
open Std Lean.Grind

theorem cubic (x a : Rat) : (x-a)^2*(x+2*a)=x^3-3*a^2*x+2*a^3 := by grind

theorem threshold_difference (x b a : Rat) :
    x^3-3*a^2*x-(b^3-3*a^2*b)=(x-b)*(x^2+x*b+b^2-3*a^2) := by grind

theorem upper_band_cost (x b a : Rat) :
    x^2+x*b+b^2-3*a^2-(x-a)^2
      =(x-b)*(b+2*a)+2*(b-a)*(b+2*a) := by grind

theorem extremal_tangent (x a : Rat) :
    x^3-a^3-3*a^2*(x-a)=(x-a)^2*(x+2*a) := by grind

theorem fitted_square (s c b : Rat) :
    (s*c-b)^2=s*(s*c^2-2*b*c)+b^2 := by grind

theorem traced_pairs (x y z u v w : Rat) (h : x+y+z=0) :
    (x-y)*(u-v)+(y-z)*(v-w)+(z-x)*(w-u)=3*(x*u+y*v+z*w) := by grind

end SpatialTail

#print axioms SpatialTail.cubic
#print axioms SpatialTail.threshold_difference
#print axioms SpatialTail.upper_band_cost
#print axioms SpatialTail.extremal_tangent
#print axioms SpatialTail.fitted_square
#print axioms SpatialTail.traced_pairs
