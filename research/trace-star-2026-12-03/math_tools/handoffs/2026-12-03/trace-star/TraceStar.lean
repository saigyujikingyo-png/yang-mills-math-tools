import Std
namespace TraceStar
open Std Lean.Grind

theorem haarArm : 3*(768 : Rat)/4^11 = 9/16384 := by grind
theorem degrees : 80 + 2*22 + 4*2 + 5*4 = 152 := by decide
theorem edges : 80+22+2+4 = 108 := by decide
theorem upCost : 48*9^3*132*(6*48) = 1330255872 := by decide
theorem fibre : (5/192 : Rat)/(1/373248) = 9720 := by grind
theorem sixMoment (x y : Rat) :
   (5*x^6/16+75*x^4*y^2/32+45*x^2*y^4/16+5*y^6/16)
     -5*(x^2+y^2)^3/16 = 45*x^4*y^2/32+15*x^2*y^4/8 := by grind
theorem crossCost (o n : Rat) : (o+n)^2=o^2+2*o*n+n^2 := by grind
theorem angleIdentity (K c : Rat) (hc : K*c^2=K-1) :
    K*(1-c)*(1+c)=1 := by grind
theorem diagonalControl (x y:Rat) : (x-y)/2 = x-(x+y)/2 := by grind
theorem spinBridge (x : Rat) : (1+x^2)^2-4*x^2=(1-x^2)^2 := by grind
theorem polyShift (b : Rat) :
    8343*b^4*(b+2)-(104*b^2*(b+2)-196*b^2+64*b*(b+2)+64*(b+2))
    *(3*(3+12*b)*(4+6*b))/4 =
    9*(b-2)*(303*b^4+1432*b^3+1190*b^2+480*b+64) := by grind

end TraceStar
