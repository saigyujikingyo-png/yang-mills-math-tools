import Std
namespace SlowSource
open Std Lean.Grind

theorem pressureRate :
    (1:Rat)/2-2/6=1/6 ∧ 1-1/3=(2:Rat)/3 := by decide +kernel
theorem sharperWindow :
    (3:Rat)*(7/20)-2/50=101/100 ∧ (2:Rat)/50<1/6 := by decide +kernel
theorem anisotropic (x y z : Rat) :
    ((x+y)^2+z^2)/2-x^2/2=x*y+(y^2+z^2)/2 := by grind
theorem middleSplit (x y u v s t : Rat) :
    x*u*s-y*v*t=x*u*(s-t)+x*(u-v)*t+(x-y)*v*t := by grind
theorem sqrtTest (x y : Rat) :
    (x+y)^2-y^2=x^2+2*x*y := by grind
theorem squareError (p q z : Rat) :
    (p+z)^2-(q+z)^2=(p-q)*(p+q+2*z) := by grind
theorem adjacent (y z : Rat) :
    z*y^2-2*z*y+z=z*(y-1)^2 := by grind
theorem continuousDifference (x a b : Rat) :
    a-b*x-(1-x)*a=x*(a-b) := by grind
theorem filterProduct (x y u v : Rat) :
    (x+u*y)*(x+v*y)=x^2+(u+v)*x*y+u*v*y^2 := by grind
theorem parabola (j n : Rat) :
    2*(j+1)*(n-j)-j*(n-j+1)-(j+2)*(n-j-1)=2 := by grind
theorem sumStep (n : Rat) :
    n*(n+1)*(n+2)/12-(n-1)*n*(n+1)/12=n*(n+1)/4 := by grind
theorem gradient (a b : Rat) :
    (a-b)^2=a^2+b^2-2*a*b := by grind
theorem inverseBudget (b : Rat) :
    196*b^2-64*(b+1)*(b+2)=132*(b-2)^2+336*(b-2)+16 := by grind
theorem operatorCost :
    (2:Rat)*(64+56+32+16)=336 := by decide +kernel
theorem laplacePrice (x t : Rat) :
    1+x^2-2*x*t=(1-x)^2+2*x*(1-t) := by grind
theorem forwardReverse (x y t : Rat) :
    (x-y)^2*(1+t)=(x^2-2*x*y+y^2)+t*(x^2-2*x*y+y^2) := by grind
theorem circleRatio (x y : Rat) :
    (1+x)*(1-y)-(1-x)*(1+y)=2*(x-y) := by grind
theorem spectralCut :
    (1:Rat)/(15/16)-1=1/15 ∧ 2*(128-1)<(283:Rat) := by decide +kernel
theorem slowArc (k b v w : Rat) :
    k^2*(b+v)/2+k^2*(v+w)/2=k^2*(b+2*v+w)/2 := by grind
theorem matchedVariance (u v x y : Rat) :
    (u*x+v*y)^2+(u*y-v*x)^2=(u^2+v^2)*(x^2+y^2) := by grind
end SlowSource
