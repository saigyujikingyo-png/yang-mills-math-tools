import Std

namespace RealCrossing
open Std Lean.Grind

theorem jointSigns (r v a d : Rat)
    (h : (a-r)*(1+r)=v) (k : (r-d)*(1-r)=v) :
    (1+r)*(1-a)=(1-r)*(1+d) := by grind

theorem fieldRead (x y : Rat) : (x+y)^2-(x-y)^2=4*x*y := by grind

theorem symmetrize (x y : Rat) :
    2*(x^2+y^2)=(x+y)^2+(x-y)^2 := by grind

theorem twoBound (d : Rat) (h : 0 ≤ d) (g : d < 1) :
    1 ≤ 1+d ∧ 1+d < 2 := by grind

theorem interiorWeight (x s : Rat) (b : x ≤ 3*s) :
    x ≤ 3*((3*s-x)+(x-2*s)) := by grind

theorem rightWeight (x s : Rat) (a : 3*s ≤ x) :
    x ≤ 3*(x-2*s) := by grind

theorem crossing (x y : Rat) :
    (x^2+y^2)^2-(2*x*y)^2=(x^2-y^2)^2 := by grind

theorem collisionCost (x p : Rat) :
    3+(1-p)*x-1=2+x-p*x := by grind

theorem stageGain (i x e : Rat) (hx : 2*i+1/4 ≤ x) (he : e < 1/4) :
    2*i+3 < 3+x-e := by grind

theorem twoSteps (i : Rat) :
    ((2*i+1)+(((2*i+1)+(2*i-2))/2))/2=2*i+1/4 := by grind

theorem leafStep (i : Rat) :
    i*(i+3)-(i-1)*(i+2)=2*(i+1) := by grind

theorem pairVariance (x y a b : Rat) :
    (a+b)*(x^2*a+y^2*b)-(x*a+y*b)^2=a*b*(x-y)^2 := by grind

theorem projectionPower (p r s t u w h : Rat) :
    -(p-t-w)*r-(t-w)*s =
    -(p-u)*r/2-u*s/2+(s-r)*(u/2+h-t)-(p/2-h-w)*r-(h-w)*s := by grind

end RealCrossing
