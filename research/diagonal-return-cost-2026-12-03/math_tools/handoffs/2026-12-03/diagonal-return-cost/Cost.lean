import Std
namespace DiagonalCost
open Std Lean.Grind

theorem fold (c : Rat) :
    (2-c)^2-1-(1-c^2)=2*(1-c)^2 := by grind

theorem disk (x y : Rat) :
    (1-x^2+y^2)^2+4*x^2*y^2=(1-x^2-y^2)^2+4*y^2 := by grind

theorem phase (u v a b : Rat) :
    ((u^2-v^2)*a-2*u*v*b)^2+((u^2-v^2)*b+2*u*v*a)^2 =
       (u^2+v^2)^2*(a^2+b^2) := by grind

theorem realPrice (x y : Rat) :
    (1-x^2+y^2)^2-(1-x^2-y^2)^2=4*y^2*(1-x^2) := by grind

theorem diskWarning :
    ((3/4:Rat)*(18/25)+24/25)=5/3*(5/4)*(18/25) := by grind

theorem poisson (s t : Rat) :
    (1-2*s*t+s^2)-(1-s^2)*(1-t^2)=(t-s)^2+s^2*(1-t^2) := by grind

theorem normQ (a b c : Rat) :
    a^2+b^2+(c-a)^2+b^2+c^2-(a^2+b^2+c^2)=(a-c)^2+b^2 := by grind

theorem five (s : Rat) :
    ((2*s^2+1/2)+(s^4-2*s^2-1/4))*(2*s^2+1/2)-2*(s^3-s)^2 =
    (6*s^2-1)^2/8 := by grind

theorem riccati (r : Rat) :
    (r+4)^2-3*(r+4)-r^2-4=5*r := by grind

theorem crossing (r : Rat) :
    (2*(9/8)-3)*(r^2+9/8*r+6)+(4+r)*(2*r+9/8) =
    5/4*r^2+265/32*r := by grind

theorem timeArm (s : Rat) :
    (1-s^2)*s*(1-s)=s*(1+s)*(1-s)^2 := by grind

theorem stationary (x b : Rat) :
    (x+b)^6*16-729*x^2*b^4 =
    (2*x-b)^2*(4*x^4+28*b*x^3+87*b^2*x^2+160*b^3*x+16*b^4) := by grind

theorem inversePrice :
    (18/467:Rat)-45/7744=118377/3616448 := by grind

theorem laguerre (j a : Rat) :
    (j+a)+j=2*j+a := by grind

theorem weightStep (x d : Rat) :
    x^4-d^4=(x-d)*(x+d)*(x^2+d^2) := by grind

end DiagonalCost
