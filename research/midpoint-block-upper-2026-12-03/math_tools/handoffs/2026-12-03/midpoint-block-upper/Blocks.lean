import Std
namespace Blocks
open Std Lean.Grind
theorem cert (d t : Rat) :
 d^2/2-(d*t-t^2/2)=(d-t)^2/2 := by grind
theorem twoSides (d t m a : Rat) :
 d^2/2+m^2-(d*t-t^2/2)-(2*m*a-a^2)=(d-t)^2/2+(m-a)^2 := by grind
theorem centre (x y p : Rat) :
 (x-p)^2+(y-p)^2=2*((x+y)/2-p)^2+(x-y)^2/2 := by grind
theorem paid (q h l v : Rat) :
 q-h-l-v=(q-l)-(h+v) := by grind
theorem crossover (a b x y : Rat) :
 (a-b)*(x-y)=a*x+b*y-a*y-b*x := by grind
theorem fourth (a b x y : Rat) :
 ((a-b)*(x-y))^2 =
 a^2*x^2+b^2*y^2+a^2*y^2+b^2*x^2+4*a*b*x*y
 -2*(a*b*(x^2+y^2)+x*y*(a^2+b^2)) := by grind
theorem hsq (p d m s : Rat) :
 (1-p^2)*(2*m+2*s+4*d^2)-4*d^2=2*((1-p^2)*(m+s)-2*p^2*d^2) := by grind
theorem crossTerm (x y r : Rat) :
 x-2*r*(x-y)+r^2*(x-y) = y+(1-r)^2*(x-y) := by grind
theorem thermal (x : Rat) :
 (1+x)^2-2*(1+x^2) = -(1-x)^2 := by grind
theorem diameter (m b r : Rat) :
 4*((2*b*(2+m)*r)^2/4)/8=b^2*(2+m)^2*r^2/2 := by grind
theorem width (b r : Rat) :
 4*(3*b*r)^2/2 = 18*b^2*r^2 := by grind
theorem binomial (a b t : Rat) :
 (a+b*t)^2=a^2+2*a*b*t+b^2*t^2 := by grind
theorem threshold : (999:Rat)/1000*(947308/1000000) > 94636/100000 := by decide +kernel
theorem area : 3*12^3-(12^3-1)=3457 := by decide +kernel
end Blocks
