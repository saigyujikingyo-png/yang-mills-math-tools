import Std
namespace BridgeWidth
open Std Lean.Grind

theorem centeredPair (a b m n : Rat) :
  (a-m)*(b-n)+m*(b-n)+n*(a-m)+m*n=a*b := by grind

theorem radial (t : Rat) :
  8*t*(1+15*t)-(4*t+32*t^2)=4*t*(1+22*t) := by grind

theorem heatFloor (x y : Rat) : (1+x)*(1+y)=1+(x+y)+x*y := by grind

theorem loss (x y : Rat) :
  1-(1-x)*(1-y)=x+(1-x)*y := by grind

theorem tiltedAxis (x r : Rat) :
  (3+r*x)*(1-x^2)+r*x*(1-x^2)=(3+2*r*x)*(1-x^2) := by grind

theorem coneSum (x : Rat) : (x-1)^2-4*x=x^2-6*x+1 := by grind

theorem htv (a b : Rat) :
  (a-b)^2*(a+b)^2=(a^2-b^2)^2 := by grind

theorem effect (x y : Rat) :
  (x-y)^2+4*x*y=(x+y)^2 := by grind

theorem axialCost (w x y : Rat) :
  (w+x*y)^2-(w-x*y)^2=4*w*x*y := by grind

theorem discr (k : Rat) : (18+3*k)^2-36*(8+3*k)=9*(4+k^2) := by grind
end BridgeWidth
