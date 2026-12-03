import Std
namespace EdgeResidual
open Std Lean.Grind
theorem energy (x a : Rat) : (1-x^2)*a^2 = a^2-(x*a)^2 := by grind
theorem slope (x : Rat) : 3*x^2+(1-x^2)*2 = 2+x^2 := by grind
theorem sphere (x y : Rat) : (2+x)*y+3*(1-y)=(x-1)*y+3 := by grind
theorem score (x : Rat) : (2+6*x)+(4+6*x)-3=3+12*x := by grind
theorem color (x y : Rat) : (x+y)^2+(x-y)^2=2*(x^2+y^2) := by grind
theorem four (a b c d : Rat) :
    (a-b)^2+(a-c)^2+(a-d)^2+(b-c)^2+(b-d)^2+(c-d)^2 =
    4*(a^2+b^2+c^2+d^2)-(a+b+c+d)^2 := by grind
theorem curl (u v x y : Rat) :
    (u*x-v*y)^2+(u*y+v*x)^2=(u^2+v^2)*(x^2+y^2) := by grind
theorem comp (x : Rat) :
    469-(1+3*4*(3+12*x))=144*(3-x) := by grind
theorem comp2 (x : Rat) : 469*x-(x+36*(3+12*x))=36*(x-3) := by grind
theorem calibration (y z s : Rat) :
    (1+s)*s*y^2+(1+s)*z^2-s*(y+z)^2=(s*y-z)^2 := by grind
theorem tilt (x : Rat) :
    8*81*x^2-6*(4+6*x)*(3+12*x)=(x-2)*(216*x+36) := by grind
theorem budget (x : Rat) :
    196*x^2-64*(x+2)*(x+1)=132*(x-2)^2+336*(x-2)+16 := by grind
theorem numeric : (81:Rat)*104=8424 := by grind
theorem split (d r : Rat) :
    16849*(d^2+r^2)-(d^2+8424*(r+d)^2)=8424*(d-r)^2+r^2 := by grind
theorem recover (w y : Rat) : w^2-(w-y)^2=2*w*y-y^2 := by grind
theorem sign (x : Rat) : (x-1)^2-(x+1)^2= -4*x := by grind
theorem moment (x r : Rat) : x*(x-r)-r*(x-r)=(x-r)^2 := by grind
theorem angles (a b c : Rat) :
    (a*b+c)^2+(a*c-b)^2=(1+a^2)*(b^2+c^2) := by grind
end EdgeResidual
