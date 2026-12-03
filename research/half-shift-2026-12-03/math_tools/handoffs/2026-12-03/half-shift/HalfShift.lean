import Std
namespace HalfShift
open Std Lean.Grind

theorem oddDiff (x y : Rat) : (x-y)^2 = x^2+y^2-2*x*y := by grind
theorem gramReserve (x u g : Rat) :
   x^2-(2*g*u-g^2)=(x^2-u^2)+(g-u)^2 := by grind
theorem orthProj (r x y : Rat) :
   (r*x+y)^2+(x-r*y)^2=(1+r^2)*(x^2+y^2) := by grind
theorem multiplier (r x y : Rat) :
   r*(x-r*y)+y-r*x-r^2*y-((1-2*r^2)*y)=0 := by grind
theorem reflectedKernel (a b : Rat) :
   (a+b)^2-(a-b)^2=4*a*b := by grind
theorem evenShare (r : Rat) :
   (1+r)^2=1+r^2+2*r := by grind
theorem inverseNorm (r : Rat) : 1+r^2-2*r=(1-r)^2 := by grind
theorem shellWeight (a b c : Rat) :
   (a+b*c)^2=a^2+2*a*b*c+b^2*c^2 := by grind
theorem angularZero (y : Rat) :
   3*(1-y)^2+8*y*(1-y)+8*y^2=3+2*y+3*y^2 := by grind
theorem angularStrict (x y : Rat) :
   x*(1+y^2)-y*(1+x^2)=(x-y)*(1-x*y) := by grind
theorem weightedPair (u v s t : Rat) :
   u^2*s^2+v^2*t^2-2*u*v*s*t=(u*s-v*t)^2 := by grind
theorem threeOrder (x y : Rat) :
   (x-y)^3=x^3-3*x^2*y+3*x*y^2-y^3 := by grind
theorem threeCost (m : Rat) :
   15*m^3-12*m*(3*m^2)+36*m^2*m=15*m^3 := by grind
theorem coefficientPair (x y z : Rat) :
   (x-y)^2+2*(x-y)*(y-z)+(y-z)^2=(x-z)^2 := by grind
theorem angleNorm (a b x y : Rat) (h : a^2+b^2=1) :
   (a*x-b*y)^2+(b*x+a*y)^2=x^2+y^2 := by grind
theorem shiftPressure (x y : Rat) :
   (x+y)^2+(x-y)^2=2*(x^2+y^2) := by grind
theorem oldCap : (612467:Rat)/1048576 < 584095/1000000 := by decide +kernel
theorem massGate : (177069:Rat)/500000 > 3541/10000 := by decide +kernel
end HalfShift
