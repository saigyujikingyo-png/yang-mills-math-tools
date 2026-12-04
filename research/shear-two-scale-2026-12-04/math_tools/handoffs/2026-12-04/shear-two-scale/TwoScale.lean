import Std

namespace TwoScale
open Std Lean.Grind

theorem contactRatio : (19/486 : Rat)/(379/2)=19/92097 := by grind

theorem endpointValue : (1-11/64+1/256 : Rat)=213/256 := by grind

theorem quadraticVertex (t : Rat) :
    t^2-11*t/64+1/256=(t-11/128)^2-57/16384 := by grind

theorem dyadicPair (t a b : Rat) :
    t^2*(1-t^2)*a^2+t^4*(1-t^4)*b^2 =
    t^2*(1-t^2)*(a^2+t^2*(1+t^2)*b^2) := by grind

theorem dyadicPotential (t a c b : Rat) :
    t^2*(1-t^2)*b^2 - ((c*t^2-a*t*(1-t^2))-(c*t^4-a*t^2*(1-t^4))) =
    t*(1-t^2)*(t*(b^2-c)+a*(1-t-t^3)) := by grind

theorem telescopingTwo (x y z : Rat) : (x-y)+(y-z)=x-z := by grind

theorem reciprocalTangent (x r v d : Rat) (hx : x ≠ 0) :
    x*(v+r*d*(1-r/x))=x*v+r*d*(x-r) := by grind

theorem harmonicAngle (a : Rat) : 4*a-(4*a-a^2)=a^2 := by grind

theorem correctedStencil (a b : Rat) : (16*a-b)/12-a=(4*a-b)/12 := by grind

theorem backwardStencil (a b : Rat) : (16*a-b)/12-b/4=(4*a-b)/3 := by grind

theorem secondStencil (a : Rat) : a+a^2/12=(16*a-(4*a-a^2))/12 := by grind

theorem twoArm (a b c : Rat) : a-2*b+c=(a-b)-(b-c) := by grind

theorem quadraticWitness (a b c x : Rat) :
    a*(a*x^2+2*b*x+c)=(a*x+b)^2+a*c-b^2 := by grind

end TwoScale
