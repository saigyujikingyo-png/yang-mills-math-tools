import Std
namespace HeightTable
open Std Lean.Grind
set_option maxHeartbeats 2000000

theorem finiteStep (r t h c d : Rat) :
    (r+t)*(c-d) = (r+t)*c-(r+t+h)*d+h*d := by grind

theorem residualTrace (x a j h b : Rat) (e : x=(a-1)*j+h*b) :
    x-a*h*b=(a-1)*(j-h*b) := by grind

theorem odds (d t : Rat) (h : d+t=1) :
    d*(1+t)=1-t^2 := by grind

theorem radial (x y : Rat) :
    2*(1-x^2+y^2)=(1-x^2+y^2)^2+4*x^2*y^2+1-(x^2+y^2)^2 := by grind

theorem pair (x y a b : Rat) :
    (x^2+y^2)*(a^2+b^2)-(x*a+y*b)^2=(x*b-y*a)^2 := by grind

theorem stencil (x y z : Rat) :
    x^2+y^2+(z-x)^2+y^2+z^2-(x^2+y^2+z^2)=(x-z)^2+y^2 := by grind

theorem cross (a b c : Rat) :
    a*(a-b)+c*(c-b)=(a^2+c^2-2*b^2+(a-b)^2+(c-b)^2)/2 := by grind

theorem odd (t : Rat) :
    (2*t^2+1/2)-(t^4-2*t^2-1/4)=3/4+t^2*(4-t^2) := by grind

theorem even (t : Rat) :
    (2*t^2+1/2)+(t^4-2*t^2-1/4)=t^4+1/4 := by grind

theorem sharp (s : Rat) :
    (s^4+1/4)*(2*s^2+1/2)-2*(s^3-s)^2=(6*s^2-1)^2/8 := by grind

theorem sharpCost : (319:Rat)/4+125/16=1401/16 := by decide +kernel

theorem polar (r b e j : Rat) (g : e=r+b-2*j) :
    2*j=r+b-e := by grind

theorem tangent (x b : Rat) :
    4*(x+b)^3-27*b^2*x=(2*x-b)^2*(x+4*b) := by grind

theorem sixth (x b : Rat) :
    16*(x+b)^6-729*b^4*x^2 =
      (4*(x+b)^3+27*b^2*x)*((2*x-b)^2*(x+4*b)) := by grind

theorem mixed (j w k : Rat) :
    j^3*(8*k*j-w^2)=8*k*j^4-j^3*w^2 := by grind

theorem calibration (s x e : Rat) (g : e=1-(1-s)*x) :
    (1-s)^2*x^2=(1-e)^2 := by grind

theorem poly (s u t v : Rat) :
    (1-s)*(2*(4*s-1)*u-t+8*v) =
    6*v-2*(4*s-1)*(v-(1-s)*u)-(1-s)*t := by grind

theorem squared (d z : Rat) : (d-z)^2=d^2-2*d*z+z^2 := by grind

theorem inverseRatio (n a c e : Rat) :
    e*(c+a+n*e)-c=e*(a+n*e)-c*(1-e) := by grind

theorem radius (k e a : Rat) :
    k+a-k*(1-e)=a+k*e := by grind

theorem rootSum (x y z : Rat) :
    x*(z-y)-y*(z-x)=(x-y)*z := by grind

theorem rootGap (x y d : Rat) :
    y-d*(x-y)=(1+d)*y-d*x := by grind

theorem finiteDisk (x y r : Rat) :
    2*r*x-x^2-y^2=r^2-((x-r)^2+y^2) := by grind

theorem checkBound : (1742466:Rat)^2 * 10^48 > 30361 * (10:Rat)^56 := by decide +kernel

theorem checkPrefix : (1:Rat)/36 - 45/7744 > 0 := by decide +kernel

theorem checkPrevious :
    (63643027:Rat)^2*64*7 > 9*44*(67184640:Rat)^2 := by decide +kernel

end HeightTable
