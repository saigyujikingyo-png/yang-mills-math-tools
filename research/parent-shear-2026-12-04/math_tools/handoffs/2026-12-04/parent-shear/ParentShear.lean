import Std

namespace ParentShear
open Std Lean.Grind

theorem preserveDet (a b c d u : Rat) :
    a*(d-u*c)-c*(b-u*a)=a*d-b*c := by grind

theorem transformMother (x y z a b u : Rat) :
    x*(a-u*b)^2+2*y*(a-u*b)*b+z*b^2 =
    x*a^2+2*(y-u*x)*a*b+(z-2*u*y+u^2*x)*b^2 := by grind

theorem differenceNorm (a b : Rat) :
    a^2+b^2-2*a*b=(a-b)^2 := by grind

theorem detTimesAdj (a b c d x y z : Rat) :
    (z*a^2-2*y*a*c+x*c^2)*(z*b^2-2*y*b*d+x*d^2)-
      (z*a*b-y*a*d-y*b*c+x*c*d)^2=(x*z-y^2)*(a*d-b*c)^2 := by grind

theorem correctedCost (s a b u : Rat) :
    s*((a-u*b)^2+b^2)=s*a^2-2*u*s*a*b+s*(1+u^2)*b^2 := by grind

theorem uniformMeanCap (a b : Rat) : 2*(a^2+b^2)-(a+b)^2=(a-b)^2 := by grind

theorem heatOrder (a b : Rat) : (a+b)^2-a^2-b^2=2*a*b := by grind

theorem compactDet (x : Rat) :
    (3/2-x)*(105/8-(15/4)*x)-(15/4-(3/2)*x)^2 =
    (3/2)*(x^2-5*x+15/4) := by grind

theorem motherDet : (15/4-(3/2)^2 : Rat)=3/2 := by grind

theorem lowerGramScale : ((3/2)/(19/4) : Rat)=6/19 := by grind

theorem gaussianFloor :
    (5-(31623/10000 : Rat))/6-2*(19/6)*(33/2*(2/5)^18+6/64^3)>306/1000 := by grind

theorem twoSignThreshold :
    (14/100000 : Rat)^2 < 57183/10000000000 ∧
    (88717/10000000000 : Rat) < 14/100000 := by grind

theorem frameAccounts : 2*32*24+64*40+32*16=4608 ∧ 8*7*4*4=896 := by decide

end ParentShear
