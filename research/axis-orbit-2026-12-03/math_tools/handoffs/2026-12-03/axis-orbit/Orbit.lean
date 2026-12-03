import Std
namespace OrbitBudget
open Std Lean.Grind

theorem deficit (x y a b : Rat) :
 (a*y-b*x)^2=a^2*y^2+b^2*x^2-2*a*b*x*y := by grind

theorem six (x y : Rat) : (x+6*y)^2-x^2-6*y^2=12*x*y+30*y^2 := by grind

theorem block (v s x y : Rat) :
  (v*x+s*y)^2+(v*y-s*x)^2=(v^2+s^2)*(x^2+y^2) := by grind

theorem ray (x y c a : Rat) :
  (x+6*y)-6*a*y-c*(1+x+6*y)=(1-c)*x+6*(1-a-c)*y-c := by grind

theorem probEdge (x y e : Rat) :
  6*y-e*(1+x+6*y)=6*(1-e)*y-e-e*x := by grind

theorem hessian (s b : Rat) :
  (b-1)*(1+s)-b*s=b-1-s := by grind

theorem orbitCap (x : Rat) : 6*(1-((1-x)^2+x^2/6))=12*x-7*x^2 := by grind

theorem monotoneCap (x y : Rat) :
  6*((1-x)^2+x^2/6-((1-y)^2+y^2/6))=(y-x)*(12-7*(x+y)) := by grind

theorem replacement (p r : Rat) :
  (1-r)^2+r^2-p=((1-2*r)^2-(2*p-1))/2 := by grind

theorem split (x y : Rat) :
  (x-y)^2+y^2/6-x^2=y*(7*y/6-2*x) := by grind

theorem reported : (1-(38:Rat)/10000)^2+(38:Rat)^2/600000000 < 99241685/100000000 := by decide +kernel
theorem sufficient : (1-(344:Rat)/10000)^2+(344:Rat)^2/100000000 < 9336/10000 := by decide +kernel

end OrbitBudget
