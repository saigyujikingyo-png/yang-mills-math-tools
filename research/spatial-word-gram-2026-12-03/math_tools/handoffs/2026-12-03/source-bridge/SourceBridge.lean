import Std

namespace SourceBridge
open Std Lean.Grind

theorem pencil_square (x y t : Rat) :
    (1-t)*x^2+t*y^2-t*(1-t)*(x+y)^2 = ((1-t)*x-t*y)^2 := by grind

theorem projection_numerator (b c d u v z : Rat)
    (hu : u*d=c) (hz : z=b-u*v) : d*z=d*b-c*v := by grind

theorem orthogonal_gain (a b t : Rat) :
    a^2-2*t*a*b+(t*b)^2=(a-t*b)^2 := by grind

theorem two_word_exterior (u v : Rat) :
    (u^2+2*u*v+v^2)/4=(u+v)^2/4 := by grind

theorem two_word_interior (u v : Rat) :
    (u^2-2*u*v+v^2)/4=(u-v)^2/4 := by grind

theorem endpoint_threshold (s p : Rat) :
    s^2*p^2-(1-s^2)*(1-p^2)=s^2+p^2-1 := by grind

end SourceBridge

#print axioms SourceBridge.pencil_square
#print axioms SourceBridge.projection_numerator
#print axioms SourceBridge.orthogonal_gain
#print axioms SourceBridge.two_word_exterior
#print axioms SourceBridge.two_word_interior
#print axioms SourceBridge.endpoint_threshold
