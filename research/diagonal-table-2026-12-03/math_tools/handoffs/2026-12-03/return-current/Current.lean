import Std
namespace Current
open Std Lean.Grind

theorem twoColumns (a b c r : Rat) (h : a*r=b) :
    a*(c-r*b)=a*c-b^2 := by grind

theorem pairGram (a b x y : Rat) :
    (a+b)*(a*x^2+b*y^2)-(a*x+b*y)^2=a*b*(x-y)^2 := by grind

theorem pairResponse (a b c d x y : Rat) :
    (a*x+b*y)*(c+d)-(a+b)*(c*x+d*y)=(x-y)*(a*d-b*c) := by grind

theorem bracket (x y k : Rat) :
    (1-y^2)-k*(1-x^2)-(x^2-y^2)=(1-k)*(1-x^2) := by grind

theorem gramProjection (g a b : Rat) :
    (g-a)-(a-b)=g-2*a+b := by grind

theorem trial (r k t : Rat) :
    k*(2*r*t-k*t^2)+(r-k*t)^2=r^2 := by grind

theorem telescoping (a b c : Rat) : (a-b)+(b-c)=a-c := by grind

theorem timeLoss (x : Rat) : 1-x^2-2*x*(1-x)=(1-x)^2 := by grind

theorem weighted (x : Rat) :
    588*x^2-64*x*(x+2)-48*(x+2)
    =524*(x-2)^2+1920*(x-2)+1648 := by grind

theorem unweighted (x : Rat) :
    196*x^2-64*x*(x+2)-64*(x+2)
    =132*(x-2)^2+336*(x-2)+16 := by grind

theorem radial (x u : Rat) :
    (16*x-32*(x-3/2)*u+16*(x+2)*u^2-80)*(x+2)+196
    =16*((x+2)*u-(x-3/2))^2 := by grind

theorem pivots (v a r : Rat) (h : r*v=v-a^2) :
    (2*r-1)*v=v-2*a^2 := by grind

theorem boundedLabels (x y e : Rat) (h : x≤y+e) (k : 2*e≤x) : 2*y≥x := by grind
end Current
