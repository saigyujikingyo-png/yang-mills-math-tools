import Std
namespace MomRank
open Std Lean.Grind
theorem arm (h r : Rat) : (h+r)^2-h^2-r^2=2*h*r := by grind
theorem projection (x y : Rat) : x^2-(2*x*y-y^2)=(x-y)^2 := by grind
theorem penalty (e x y : Rat) : e^2*x^2+y^2-2*e*x*y=(e*x-y)^2 := by grind
theorem three (a b c x y z : Rat) :
    a*b*c-x*y*z=(a-x)*b*c+x*(b-y)*c+x*y*(c-z) := by grind
theorem powers (x y a b c : Rat) :
    (x-a)*(x-b)*(x-c)-(y-a)*(y-b)*(y-c)=
    (x-y)*((x-b)*(x-c)+(y-a)*(x-c)+(y-a)*(y-b)) := by grind
theorem cyclic (x y z : Rat) : (x-y)+(y-z)+(z-x)=0 := by grind
theorem mirror (x y : Rat) : 2*(x^2+y^2)-(x-y)^2=(x+y)^2 := by grind
theorem binomial (x y : Rat) :
    x^4-4*x^3*y+6*x^2*y^2-4*x*y^3+y^4=(x-y)^4 := by grind
theorem cap (x y : Rat) : 4*x^2*y^2-(2*x*y)^2=0 := by grind
theorem shell (n : Rat) : (2*n+1)^3-(2*n-1)^3=24*n^2+2 := by grind
theorem trace (x y z : Rat) :
    (x+y+z)^2-(x^2+y^2+z^2)=2*(x*y+x*z+y*z) := by grind
theorem root (x s : Rat) :
    (x^2+s^2)^2-(2*x*s)^2=(x^2-s^2)^2 := by grind
theorem number : 3*(3*(2:Rat)^2)^2=432 := by grind
theorem colors : 4*3*(4:Rat)^3=768 := by grind
theorem width : 4*3*(7:Rat)^3=4116 := by grind
theorem finite (a b : Rat) : 2*a*b+2*(a-b)*a-a^2=a^2 := by grind
end MomRank
