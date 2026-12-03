import Std
namespace PropagatedPair
open Std Lean.Grind

theorem cosetPlus (x y z : Rat) : z*(x+y)+z*(x-y)=2*z*x := by grind
theorem cosetMinus (x y z : Rat) : z*(x+y)-z*(x-y)=2*z*y := by grind
theorem poleCancel (x y z w : Rat) : z*(x-y)+z*y-z*w=z*(x-w) := by grind
theorem dividedNext (x y a b c : Rat) (h : (x-y)*a=b-c) :
    (x-y)*(x*a+c)=x*b-y*c := by grind
theorem doubleIntegral (x y z w : Rat) :
    (x-y)*(z-w)-(x*z+y*w)=-(x*w+y*z) := by grind
theorem slitCost (x y z : Rat) :
    (x-y)^2+2*x*y*(1-z)=x*x+y*y-2*x*y*z := by grind
theorem upperDerivative (t : Rat) :
    32-27*(1+t)*(1-t*t)=(3*t-1)^2*(3*t+5) := by grind
theorem lowerDerivative (t : Rat) :
    32-27*(1-t)*(1-t*t)=(3*t+1)^2*(5-3*t) := by grind
theorem commonNode (x y z : Rat) :
    (x-y)*(x-z)-(x*x-y*x+x*(-z))=y*z := by grind
theorem liftedEnergy (c d e r : Rat) (h : r*c=d) :
    c*(e-2*r*d+r*r*c)=c*e-d*d := by grind
theorem leftGram (a b c r : Rat) (h : r*c=b) :
    c*(a-2*r*b+r*r*c)=a*c-b*b := by grind
theorem middleCross (a b c r s : Rat) (h : r*b=a) :
    b*(b-r*c-s*a+r*s*b)=b*b-a*c := by grind
theorem rawResponse (a b c d s : Rat) (h : s*c=d) :
    c*(b-a*s)=c*b-a*d := by grind
theorem momentGap (x y a b : Rat) :
    (x-y)*(a-b)=x*a+y*b-x*b-y*a := by grind
theorem logConvex (x y u v : Rat) :
    (u+v)*(u*x^2+v*y^2)-(u*x+v*y)^2=u*v*(x-y)^2 := by grind
theorem oldD (a b c d x y z w : Rat) :
    (a-x)*(b-y)-(c-z)*(d-w)-(a*b-c*d)=
       -x*(b-y)-a*y+z*(d-w)+c*w := by grind
theorem compression (d a b : Rat) :
    (d+a)^2-4*b^2=(d-a)^2+4*(d*a-b^2) := by grind
theorem proportion (d n : Rat) :
    (n-1)*d-n*d/4-n*d/4=(n-2)*d/2 := by grind
theorem jumpFloor : 2*(256-83)*6>8*256 := by decide
theorem paidCost : 16*6000^2<2^30 := by decide
theorem firstExponent : 3900+26+60+28=4014 := by decide
theorem secondExponent : 3817+26+60+28=3931 := by decide
theorem oldScale : 12672<2^14 ∧ 4070+14=4*1021 ∧ 3987+14<4*1001 := by decide
theorem newCube : 12*4-4*6=24 := by decide
theorem boxLoss : 2*(2007+3)=4020 := by decide
end PropagatedPair
