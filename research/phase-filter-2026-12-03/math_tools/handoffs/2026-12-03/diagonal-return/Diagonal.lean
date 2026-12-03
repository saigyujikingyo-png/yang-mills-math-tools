import Std

namespace DiagonalReturn
open Std Lean.Grind

theorem amgmGap (a b x : Rat) :
    x^2*a^2+x^2*b^2-2*(x^2*a*b)=x^2*(a-b)^2 := by grind

theorem shifted (n h r : Rat) (he : 2*h+4*r=n) :
    (h-n/4)+(h+n/4)+4*r=n := by grind

theorem twoPeriods (n : Rat) :
    2*(n/2)+n=2*n ∧ 2*(n/2)-n=0 := by grind

theorem torusArea (n : Rat) :
    n/2*n+n/2*n=n^2 := by grind

theorem mirror (x t j : Rat) :
    (j-x)+(j-t)=2*j-(x+t) ∧ (j-x)-(j-t)=t-x := by grind

theorem normalShift (t x delta : Rat) :
    (t+delta)+(x+delta)=t+x+2*delta := by grind

theorem xBudget (a u : Rat) (h : (1-a)*u=2-a) :
    (1-a)*(u-1)=1 := by grind

theorem timeBudget (a u : Rat) (h : (1-a)*u=1/2-a) :
    (1-a)*(1-u)=1/2 := by grind

theorem areaCancel (n : Rat) :
    4*(n/4)*(2*n)+3*n*n=5*n*n := by grind

theorem shapeOffset (x y z b w : Rat) :
    4*(x+b+2*w)+(y+b+12*w)-5*(z+b+4*w)=4*x+y-5*z := by grind

theorem entropyLine (a z b c : Rat) :
    4*(a-2*c)+(b-3*z)-2*(z-4*c)=4*a+b-5*z := by grind

theorem layerLine (n : Rat) :
    4*(n/4+2*n+2*n)+(3*n+n+2*n)-5*(4*n)=3*n := by grind

theorem weakGap (x y z : Rat) :
    (x-y-z)^2-4*y*z=x^2+y^2+z^2-2*x*y-2*x*z-2*y*z := by grind

theorem transfer (a u v w : Rat) (h : u=v*w) :
    (1-a*u)-v*(1-a*w)=1-v := by grind

theorem firstDiff (x y : Rat) :
    1-x*y=(1-x)+x*(1-y) := by grind

theorem orientation (x y : Rat) :
    (1-x*y)^2=(1-x)^2+2*(1-x)*x*(1-y)+x^2*(1-y)^2 := by grind

theorem variance (a b x y : Rat) :
    (a^2+b^2)*(x^2+y^2)-(a*x+b*y)^2=(a*y-b*x)^2 := by grind

theorem purity (x y : Rat) :
    x^4+y^4-2*(x*y)^2=(x^2-y^2)^2 := by grind

end DiagonalReturn
