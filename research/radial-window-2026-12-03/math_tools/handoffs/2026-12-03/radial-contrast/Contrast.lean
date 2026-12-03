import Std
namespace Contrast
open Std Lean.Grind

theorem halfSquare (a b : Rat) :
    (a-b)^2=a^2+b^2-2*a*b := by grind
theorem response (a b : Rat) :
    a^2/2 - (a*b-b^2/2) = (a-b)^2/2 := by grind
theorem cone (r c : Rat) :
    (1-r^2)^2-4*r^2*(1-c^2) =
      ((1-r)^2-2*r*(1-c))*(1+r)^2+
        2*r*(1-c)*((1-r)^2+2*r*(1-c)) := by grind
theorem angular (r c : Rat) :
    1-r^2*(2*c^2-1)=(1-r^2)+2*r^2*(1-c^2) := by grind
theorem beam (a b x y : Rat) :
    (a^2+b^2)*(x^2+y^2)-(a*x+b*y)^2=(a*y-b*x)^2 := by grind
theorem secant (x y u v : Rat) :
    x*u+y*v-x*v-y*u=(x-y)*(u-v) := by grind
theorem reciprocal (x y : Rat) :
    (1+x*y)^2 + (x-y)^2=(1+x^2)*(1+y^2) := by grind
theorem norm (r t : Rat) :
    (1-r^2)*(t+r^2*t)=(1-r^4)*t := by grind
theorem radius (r a : Rat) :
    (r+a)^2+(r-a)^2=2*(r^2+a^2) := by grind
theorem laplace (x y : Rat) :
    (x+y)*(x-y)=x^2-y^2 := by grind
theorem tangent (x : Rat) :
    1+2*x+2*x^2+1-4*x = 2*(x-1/2)^2+3/2 := by grind
theorem finite : (3300191264/10000000000 : Rat)>33/100 := by grind
end Contrast
