import Std
namespace BentShear
open Std Lean.Grind

theorem fixedWave (x y : Rat) : x/256-11*y/64+(11*y/64-x/256)=0 := by grind

theorem foldSubtraction (q m a b : Rat) :
    (q-m)*(a+b)=q*a+q*b-m*a-m*b := by grind

theorem traceFloor (s c z : Rat) :
    4*s^2-2*s*(s-c)+(s-c)^2*z^2=2*s^2+2*s*c+((s-c)*z)^2 := by grind

theorem rawCost (m g : Rat) : (m+g)^2=m^2+2*m*g+g^2 := by grind

theorem sourceCost (a b c d e f : Rat) :
    (a-88*b+512*c+1936*d-22528*e+65536*f)/65536=
    a/(256^2)+2*(1/256)*(-11/64)*b+2*c/256+(-11/64)^2*d-22*e/64+f := by grind

theorem armProduct (a b c d u v w x : Rat) :
    (a+b+c+d)*(u+v+w+x)-(a*u+b*v+c*w+d*x)=
    a*(v+w+x)+b*(u+w+x)+c*(u+v+x)+d*(u+v+w) := by grind

theorem gaussianPin (x y : Rat) :
    ((x+y)^2-x^2-y^2)/2=x*y := by grind

theorem twoPositions (a b c l eta : Rat) :
    a-2*l*c+l^2*b-eta*a=(1-eta)*a-2*l*c+l^2*b := by grind

theorem neighbourCompletion (a b c l eta : Rat) :
    b*((1-eta)*a-2*l*c+l^2*b)=(1-eta)*a*b-c^2+(b*l-c)^2 := by grind

theorem reverseCircle (x z : Rat) :
    x^2*(1+x^2*z)-2*x*(x+x*z)+(x^2+z)=z*(1-x^2)^2 := by grind

theorem counts : 2*32*20*12=15360 ∧ 4*3=12 ∧ 2*(9+3*6+10)=74 ∧
    88+16=104 ∧ 94+16=110 ∧ 168+336=504 := by decide
end BentShear
