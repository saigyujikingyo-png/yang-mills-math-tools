import Std
namespace PrefixCost
open Std Lean.Grind

theorem gramCongruence (a b c t x y : Rat) :
  a*(x-t*y)^2+2*b*(x-t*y)*y+c*y^2
    = a*x^2+2*(b-t*a)*x*y+(c-2*t*b+t^2*a)*y^2 := by grind
theorem gramMinor (a b c t : Rat) :
  a*(c-2*t*b+t^2*a)-(b-t*a)^2=a*c-b^2 := by grind
theorem completeSquare (a b c x y : Rat) :
  a*(a*x^2+2*b*x*y+c*y^2)=(a*x+b*y)^2+(a*c-b^2)*y^2 := by grind
theorem meanDiff (x y : Rat) :
  ((x+y)/2)^2=(x^2+y^2)/2-(x-y)^2/4 := by grind
theorem twoChain (c1 c2 d1 d2 h1 h2 : Rat) :
  ((c1+c2)^2-c1^2-c2^2)-((d1+d2)*(h1+h2)-d1*h1-d2*h2)
    =2*c1*c2-d1*h2-d2*h1 := by grind
end PrefixCost
