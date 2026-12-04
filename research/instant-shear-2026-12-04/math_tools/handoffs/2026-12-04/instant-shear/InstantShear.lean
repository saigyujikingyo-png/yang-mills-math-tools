import Std

namespace InstantShear
open Std Lean.Grind

theorem twoCost (x : Rat) : (1+x)^2=1+2*x+x^2 := by grind
theorem traceTilt (x : Rat) : x^2/4-(x-1)=(x-2)^2/4 := by grind
theorem tvCost (u a b : Rat) :
    2*u*a*b+(2*u*a)*(2*u*b)=(2*u+4*u^2)*a*b := by grind
theorem circleCost (x y z : Rat) :
    x*(y+z)=x*y+x*z := by grind
theorem volumeCap : (4^2*16^2 : Rat)/(6*24)=256/9 := by grind
theorem schurProduct (d s r : Rat) :
    (d*r)^2*s=d*(d*s)*r^2 := by grind
theorem finiteTailStep (x b : Rat) :
    x*(b-x)+x^2=x*b := by grind
theorem fairGain : (2/5 : Rat)*(3/5)=6/25 := by grind
theorem signedFraction : (6/25:Rat)-(18/95)=24/475 := by grind
theorem sixRow (a b : Rat) :
    a/256-b*11/64+(-a/256+b*11/64)=0 := by grind
theorem matchedWeight (x y z : Rat) : (x-y)^2=(x+z-y-z)^2 := by grind
end InstantShear
