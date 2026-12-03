import Std
namespace SpatialSlab
open Std Lean.Grind

theorem radial (z h h' : Rat) :
    -(2*h+z^2*h')=(-2*h)+z^2*(-2*h')/2 := by grind

theorem triangle (j b : Rat) :
    (j^2-b^2)^2+(2*j*b)^2=(j^2+b^2)^2 := by grind

theorem slope (u v : Rat) :
    1-(1-v)*u=1-u+v*u := by grind

theorem shift (q h c : Rat) :
    (1+q^2)*h-2*q*c=(1-q)^2*h+2*q*(h-c) := by grind

theorem minimizer (c q : Rat) :
    (1+q^2-2*q*c)^2-(1-q^2)^2*(1-c^2)=(c*(1+q^2)-2*q)^2 := by grind

theorem score (b g t : Rat) :
    b^2-g*(2*t*b-t^2*g)=(b-t*g)^2 := by grind

theorem wrap (x : Rat) :
    3*x*(1-(1-x)^2)-4*x^2=x^2*(2-3*x) := by grind

theorem noise (b : Rat) :
    107*b^2*(b-2)+440*b*(b-2)+256*(b-2)=
    107*(b+2)*b^2+196*b^2-184*b*(b+2)-256*(b+2) := by grind

theorem generic (b : Rat) :
    196*b^2-64*b*(b+2)-64*(b+2)=132*(b-2)^2+336*(b-2)+16 := by grind

theorem opposite : (8*32*(1-3/64)^2 : Rat)=3721/16 ∧ (3721/16:Rat)>216 := by grind

theorem ratio : (1+104*1458/19 : Rat)=151651/19 := by grind
end SpatialSlab
