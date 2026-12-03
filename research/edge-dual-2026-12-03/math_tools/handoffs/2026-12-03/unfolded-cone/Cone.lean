import Std
namespace Unfold
open Std Lean.Grind
theorem square (q u : Rat) :
    (1-q*u)^2 - (q-u)^2 = (1-u^2)*(1-q^2) := by grind
theorem critical (v x : Rat) :
    v^2*(1+v^2-2*v*x)-x*(2*v-(1+v^2)*x)=(1+v^2)*(x-v)^2 := by grind
theorem numerator (q z : Rat) :
    (1-q*z+z*(q-z))^2=(1-z^2)^2 := by grind
theorem denominator (q z : Rat) :
    q*(1+z)^2-(1+q)^2*z=(q-z)*(1-q*z) := by grind
theorem jou (z : Rat) :
    (1+z)^2*((1+z)^2-4*z)=(1-z^2)^2 := by grind
theorem disk (x y a : Rat) :
    (1-a*x)^2+(a*y)^2-(x-a)^2-y^2=(1-a^2)*(1-(x^2+y^2)) := by grind
theorem sector (r c : Rat) :
    (1-r^2)^2-4*r^2*(1-c^2) =
      ((1-r)^2-2*r*(1-c))*(1+r)^2+
        2*r*(1-c)*((1-r)^2+2*r*(1-c)) := by grind
theorem smaller (x r : Rat) :
    25*r^2-20*x+4-9=5*(r-1)*(7*r-1)-10*(2*x-4*r+1+r^2) := by grind
theorem cut (w : Rat) :
    49-(2-5*w)^2=5*(1+w)*(9-5*w) := by grind
theorem power (m x : Rat) :
    (m+x)^2/4-x^2=(m^2-x^2)/2-(m-x)^2/4 := by grind
theorem bar (x r : Rat) :
    (1+4*x^2-2*r+r^2)/4-r =
    2*((1+2*x+r)^2/16-r)+(1-2*x+r)^2/8 := by grind
theorem witness : (-3/5 : Rat)*(4/5+3/5) = -21/37*(1+12/25) := by grind
theorem third : (2088/2401 : Rat)^3 / 2 < 1/3 := by grind
theorem rate : (12800 : Rat)*3/(49*8*400)<1/4 := by grind
theorem two (x : Rat) : (1+x)^2-4*x=(1-x)^2 := by grind
end Unfold
