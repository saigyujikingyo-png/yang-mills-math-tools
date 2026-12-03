import Std
namespace NetTime
open Std Lean.Grind
set_option maxHeartbeats 1000000

theorem doubleOdd (b a c d : Rat) :
    (b - a) - (c - d) = b - c - (a - d) := by grind

theorem oddSingleX (a b : Rat) : a - a - b + b = 0 := by grind
theorem oddSingleY (a b : Rat) : a - b - a + b = 0 := by grind

theorem tangentNorm (r c : Rat) : c - 2*r*r + r^2 = c - r^2 := by grind

theorem scoreAverage (r b x y z : Rat) :
    (3*r-b*(x+2*y))+(3*r-b*(x+2*z))=2*(3*r-b*(x+y+z)) := by grind

theorem oppositeSign (r b x y z : Rat) :
    (3*r-b*(x+2*y))-(3*r-b*(x+2*z))=2*b*(z-y) := by grind

theorem sphereScore (r a x : Rat) :
    (3+x)*a+3*r^2-a = (2+x)*a+3*r^2 := by grind

theorem capRemainder (b a x r : Rat) :
    (2+6*b)*(a+r^2)-((2+x)*a+3*r^2)=(6*b-x)*a+(6*b-1)*r^2 := by grind

theorem alternateKernel (n x y : Rat) :
    n*(1+x)^2 - 2*x*(n*(1+x)-(1-y)) = n*(1-x)*(1+x)+2*x*(1-y) := by grind

theorem alternateError (x : Rat) : (1+x)^2-4*x=(1-x)^2 := by grind

theorem alternateCost (x : Rat) : 2-(1-x)=1+x := by grind

theorem twoSites (x y : Rat) : (x-y)^2+(x+y)^2=2*(x^2+y^2) := by grind

theorem fourColours (a b c d : Rat) :
    4*(a^2+b^2+c^2+d^2)-(a+b+c+d)^2 =
    (a-b)^2+(a-c)^2+(a-d)^2+(b-c)^2+(b-d)^2+(c-d)^2 := by grind

theorem mixCost (x y z : Rat) :
    (1+z^2)*(x^2+y^2)-(x+z*y)^2=(z*x-y)^2 := by grind

theorem detPair (x y z w a b c : Rat) :
    (a*x^2+2*b*x*z+c*z^2)*(a*y^2+2*b*y*w+c*w^2)-
    (a*x*y+b*(x*w+y*z)+c*z*w)^2=(a*c-b^2)*(x*w-y*z)^2 := by grind

theorem schurWeight (a b c x y : Rat) :
    a*(a*x^2+2*b*x*y+c*y^2)-(a*x+b*y)^2=(a*c-b^2)*y^2 := by grind

theorem missOld (a b x y : Rat) :
    (-b)*a+a*b=0 ∧ (-b)*x+a*y=a*y-b*x := by grind

theorem shiftedOld (a b c r : Rat) :
    b-r*a-(c-r*b)=b-c-r*(a-b) := by grind

theorem rawTime (a b r : Rat) : (1-r)*a-(b-r*a)=a-b := by grind

theorem shiftedNorm (x y z r : Rat) :
    (z-2*r*y+r^2*x)+2*r*(y-r*x)+r^2*x=z := by grind

theorem determinantShift (a b c d r : Rat) :
    a*(d-r*c)-(b-r*a)*c=a*d-b*c := by grind

theorem splitReward (x a b k : Rat) :
    k*(2*a*x-k*x^2)+ (a-k*x)^2+b^2 = a^2+b^2 := by grind

theorem shellConvex (u y l : Rat) :
    (2*l^2)*u+(2*y-1)*l+2 = 2*u*l^2+2*y*l-l+2 := by grind

theorem inverseComparison (x y : Rat) :
    (1-x)^2 - (1-y)*(1-x) - (y-x)*(1-y) = (y-x)^2 := by grind

theorem twoStepThermal (a b : Rat) :
    (1+a)^2*(1+b^2)-(1+b)^2*(1+a^2)=2*(a-b)*(1-a*b) := by grind

theorem roundCap : (43:Nat)*10^6<9^8 := by decide

end NetTime
