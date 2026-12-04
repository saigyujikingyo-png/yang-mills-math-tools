import Std
namespace JointRow
open Std Lean.Grind

theorem controlProduct (x y k l : Rat) :
    (x-l*k)*(y-l*k) = x*y-l*k*(x+y)+l^2*k^2 := by grind
theorem crossStep (h k v d : Rat) (p : Rat) (hv : h*(p-k)=v*d) :
    p*h = k*h+d*v := by grind
theorem blindRank (a b k : Rat) : a*(k*b)-b*(k*a)=0 := by grind
theorem oldDet (a b v d : Rat) : v*(a*b+d)-v*a*b=v*d := by grind
theorem inverseRowOne (r a b v x y : Rat) :
    b*r*(v*x+v*a*y)-a*v*(b*x+b*r*y)=v*b*(r-a)*x := by grind
theorem inverseRowTwo (r a b v x y : Rat) :
    v*(b*x+b*r*y)-b*(v*x+v*a*y)=v*b*(r-a)*y := by grind
theorem columnShear (h2 h1 v2 v1 b a : Rat) :
    (h2-h1/8-b*(v2-v1/8))+(1/8-a)*(h1-b*v1)
    = (h2-b*v2)-a*(h1-b*v1) := by grind
theorem costShift (a b c : Rat) : (c-b/4+a/64)+(b-a/8)/4+a/64=c := by grind
theorem diagCost (a b t : Rat) : (a-t*b)^2 = a^2-2*t*a*b+t^2*b^2 := by grind
theorem twoRowCost (x y a b : Rat) :
    (a^2+b^2)*(x^2+y^2)-(a*x+b*y)^2 = (a*y-b*x)^2 := by grind
theorem doubletTrace (x y : Rat) : (1+2*x)*(1+2*y) = 1+2*x+2*y+4*x*y := by grind
theorem zeroLagDoublet (x : Rat) : 1+x+x = 1+2*x := by grind
end JointRow
