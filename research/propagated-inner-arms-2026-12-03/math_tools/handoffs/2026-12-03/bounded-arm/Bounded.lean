import Std
namespace BoundedArm
open Std Lean.Grind

theorem energy (h r d t : Rat) :
    h-(2*t*r-t^2*d)=h-2*t*r+t^2*d := by grind

theorem tangent (d s u : Rat) :
    (u^2*(d+s)+d)^2-4*u^2*d*(d+s)=(u^2*(d+s)-d)^2 := by grind

theorem row (v k w a t b : Rat) :
    v-k*w-(2*t*b-(t^2+k)*w)=(v-2*t*a+t^2*w)+2*t*(a-b) := by grind

theorem skew1 (x : Rat) :
    (1-x)*(x+1)^2=1+x-x^2-x^3 := by grind

theorem skew2 (x s : Rat) :
    (1-x)*(x+s)^2=-x^3+(1-2*s)*x^2+(2*s-s^2)*x+s^2 := by grind

theorem pair (x y : Rat) :
    (1+x*y)^2-(x+y)^2=(1-x^2)*(1-y^2) := by grind

theorem convex_num (x : Rat) :
    4*(x-1)*(x^2-2*x-2)=4*(1-x)*(3-(1-x)^2) := by grind

theorem fair_z : (2:Rat)/3*(2/3)=(2/5)*(1+(1-2/3)^2) := by decide +kernel

theorem small : (1+(420:Rat)^2/1000000)*1000000000 < 583473007*(1+420/1000)^2 ∧
    ((420:Rat)/1000)^7 < (188/400)^8 := by decide +kernel

theorem large : (1+(256:Rat)^2/1000000)*1000000000 < 675653956*(1+256/1000)^2 ∧
    ((256:Rat)/1000)^7 < (82/400)^6 := by decide +kernel
end BoundedArm
