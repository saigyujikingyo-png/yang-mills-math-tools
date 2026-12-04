import Std

namespace SewnSourceNorm
open Std Lean.Grind

theorem signedPairs (a b c x y z : Rat) :
    (a*x+b*y+c*z)^2 =
    a^2*x^2+b^2*y^2+c^2*z^2+2*a*b*x*y+2*a*c*x*z+2*b*c*y*z := by grind

theorem sourceSquare (x : Rat) :
    (x-44*x^2+256*x^3)^2=x^2-88*x^3+2448*x^4-22528*x^5+65536*x^6 := by grind

theorem homogeneous (a b c x y : Rat) :
    (a*x^2*y+b*x*y^2+c*y^3)^2=
    a^2*x^4*y^2+2*a*b*x^3*y^3+(b^2+2*a*c)*x^2*y^4+2*b*c*x*y^5+c^2*y^6 := by grind

theorem commonSplit (w b c : Rat) :
    w+b*(w-w)+c*(w-w)=w := by grind

theorem r1 (q h : Rat) : q-h/2=(q-h/16)-(7/16)*h := by grind
theorem r0 (q h : Rat) : q-h/2=(q-h/4)-h/4 := by grind
theorem risk : (15/1000+15/1000+5/1000+4/1000 : Rat)=39/1000 := by grind
theorem normWeights : ((1+44+256)/256 : Rat)=301/256 := by grind
theorem sameArm : ((1+1)/2 : Rat)=1 := by grind
theorem differentArms : ((1-1-1+1)/4 : Rat)=0 := by grind

end SewnSourceNorm
