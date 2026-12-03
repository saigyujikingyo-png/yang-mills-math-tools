import Std
namespace TwoFaces
open Std Lean.Grind

theorem first : ((2:Rat)^1 / 2) = 1 := by grind
theorem second : ((2:Rat)^2 / 6) = 2/3 := by grind
theorem shared : (2/3:Rat) - 1 = -1/3 := by grind
theorem centered : (1:Rat) - (1/2)^2 = 3/4 := by grind
theorem leakage : (-1/3:Rat)*(3/4) = -1/4 := by grind
theorem pivot : (1/2:Rat)*(1/4) = 1/8 := by grind
theorem cost : (16:Rat)*(3/8)*(1/2) = 3 := by grind
theorem levels : 7+15=22 ∧ 9+14>22 := by grind
theorem blind : (1/8:Rat)-(1/2)*(1/4)=0 := by grind
theorem twoEdges (a b c d : Rat) :
    a*(d+b/2)-b*(c+a/2)=a*d-b*c := by grind
theorem secondColumn (a b c d h : Rat) :
    a*(d-h*c)-(b-h*a)*c=a*d-b*c := by grind
theorem inverseCross (a b c d e f : Rat) :
    d*(a*e+b*f)-b*(c*e+d*f)=(a*d-b*c)*e := by grind
theorem lowerCross (a b c d e f : Rat) :
    a*(c*e+d*f)-c*(a*e+b*f)=(a*d-b*c)*f := by grind
theorem oldCorrection (r y a : Rat) :
    (r-a)^2-(r-y)^2=(a-y)^2-2*(a-y)*(r-y) := by grind
theorem newCorrection (t x y : Rat) :
    t^2*x^2+y^2-2*t*x*y=(t*x-y)^2 := by grind
theorem unequalSteps (x y : Rat) :
    1-(1-x)*(1-y)=x+y-x*y := by grind
theorem threeTimes (x : Rat) : 1-(1-x)^2=2*x-x^2 := by grind
theorem harmonic (a b : Rat) :
    (a^3+b^3)*(a+b)-(a^2+b^2)^2=a*b*(a-b)^2 := by grind
theorem sixthPower :
    ((5:Rat)*(5/2)+(9/2)*(3/4))^3/6^3/(9/2)^2 = 2048383/2239488 := by grind
theorem strictPower : (2048383:Rat)/2239488<1 := by grind
end TwoFaces
