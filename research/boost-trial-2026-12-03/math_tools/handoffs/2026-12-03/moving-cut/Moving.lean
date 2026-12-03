import Std
namespace Moving
open Std Lean.Grind

theorem tower (a b c : Rat) : (a-b)+(b-c)=a-c := by grind

theorem mean_shift (x y z : Rat) :
    (x-z)^2=(x-y)^2+(y-z)^2+2*(x-y)*(y-z) := by grind

theorem ibp (f g fp : Rat) :
    -2*(g-f)*fp=2*(f-g)*fp := by grind

theorem mgf (t c d : Rat) :
    (t*c-d)^2 + 2*t*c*d = (t*c)^2+d^2 := by grind

theorem normBound (s : Rat) :
    1-4*s*(1-s)=(2*s-1)^2 := by grind

theorem osc (a b s : Rat) :
    (1-s)*(a-((1-s)*a+s*b))+s*(((1-s)*a+s*b)-b)=2*s*(1-s)*(a-b) := by grind

theorem weighted (x y r : Rat) :
    (1-r)*x^2+r*y^2-((1-r)*x+r*y)^2=r*(1-r)*(x-y)^2 := by grind

theorem gradient (x y : Rat) : 2*(x^2+y^2)-(x-y)^2=(x+y)^2 := by grind

theorem paired (a b c : Rat) :
    (a-b)^2+(a-c)^2=2*(a-(b+c)/2)^2+(b-c)^2/2 := by grind

theorem shifted (x y p : Rat) :
    2*(x-p)*(y-p)=(x-p)^2+(y-p)^2-(x-y)^2 := by grind

theorem whole (c : Rat) (h : c<7/16) : 3/2-2*c>5/8 := by grind

theorem outer (c : Rat) (h : c<7/16) : 3/2-c>17/16 := by grind

theorem remaining (c : Rat) (h : c<7/16) : 1-2*c>1/8 := by grind

theorem slope : (513947 : Rat)/1183152 < 7/16 := by grind

theorem green : (27 : Rat)/64 + 8*(26/256) < 2 := by grind
end Moving
