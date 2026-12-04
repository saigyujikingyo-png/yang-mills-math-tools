import Std

namespace LocalPlane
open Std Lean.Grind

theorem determinantSplit (b t c u d : Rat) :
    t*(b-t)*(b*d-c*c)-(b*u-t*c)^2 =
    b*(t*(b-t)*d-(b-t)*u^2-t*(c-u)^2) := by grind
theorem vectorScalar (x y a b c : Rat) :
    x*(a*x+b*y)+y*(b*x+c*y)=a*x^2+2*b*x*y+c*y^2 := by grind
theorem oldShift (raw projected gamma old : Rat) :
    (raw-gamma*old)-(projected-gamma*old)=raw-projected := by grind
theorem symArm (f g k l : Rat) :
    (f+k)*(g+l)-(f-k)*(g-l)=2*(f*l+k*g) := by grind
theorem twoBranchLinear (a b x y s t : Rat) :
    (s*a+t*b)*(s*x+t*y)=s^2*(a*x)+s*t*(a*y+b*x)+t^2*(b*y) := by grind
theorem normSum (x y : Rat) : 2*(x^2+y^2)-(x+y)^2=(x-y)^2 := by grind
theorem finiteCaps (q : Rat) :
    (q/256-11*q^2/64+q^3)=(q-44*q^2+256*q^3)/256 := by grind
theorem positiveCapExample : (1/10:Rat)*(1-9/10)=(1/10)^2 := by grind
theorem lowerSharp :
    (1-1/10:Rat)*(1-((9/50)^2/(1/10)))=(3/5+9/50)^2 := by grind
theorem upperSharp :
    (1-1/10:Rat)*(1-((3/10)^2/(1/10)))=(3/5-3/10)^2 := by grind
theorem aliasOld : (((1:Rat)+(-1))/2)^2=0 ∧ (1^2+(-1:Rat)^2)/2=1 := by grind
theorem nonzeroNet : (-1:Rat)-1=2-4 ∧ (-1:Rat)-1 < 0 := by grind
theorem ordinaryRisk : (4:Rat)/100+2*(15/1000)=7/100 := by grind
theorem independentRisk : (1:Rat)/100+2*(15/1000)=4/100 := by grind
theorem optionalCapRisk : (4:Rat)/100+1/100+2*(15/1000)+25/1000=105/1000 := by grind
theorem siteTarget :
    (21022170:Rat)/1000000000 < 1/20 ∧ (15071022:Rat)/1000000000 < 1/20 := by grind

end LocalPlane
