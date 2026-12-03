import Std
namespace Quarter
open Std Lean.Grind

theorem residual (a b c : Rat) :
  (a-b)^2=(a-c)^2+(c-b)^2+2*(a-c)*(c-b) := by grind

theorem weighted (a b t : Rat) :
  (1-t)*a^2+t*b^2-t*(1-t)*(a+b)^2=((1-t)*a-t*b)^2 := by grind

theorem square (v u a b : Rat) :
  (a+b)*(a*(v-u)^2+b*u^2)-a*b*v^2=((a+b)*u-a*v)^2 := by grind

theorem dual (b z : Rat) :
  (1-b^2*z^2)-((1-z)*(1+b*z)+(1+z)*(1-b*z))/2=b*(1-b)*z^2 := by grind

theorem mixed (x y : Rat) :
  2*(1+x*y)^2+2*(x-y)^2=2*(1+x^2)*(1+y^2) := by grind

theorem quarterTurn (x y : Rat) :
  (1-x*y)^2+(x+y)^2=(1+x^2)*(1+y^2) := by grind

theorem angle (p q : Rat) :
  (1-p*q)^2-(1-p^2)*(1-q^2)=(p-q)^2 := by grind

theorem gram (a b c : Rat) :
  (a+b)^2+c^2-2*(a*b+a*c+b*c)=(a-c)^2+(b-c)^2-c^2 := by grind

theorem phase (x y z w : Rat) :
  (x^2+y^2)*(z^2+w^2)-(x*z+y*w)^2=(x*w-y*z)^2 := by grind

theorem limits (x y : Rat) :
  (x+y)^2-x^2-y^2=2*x*y := by grind

theorem threshold : (3:Rat)/7 - 2*(39/20)/(7*(157/50)) > 251/1000 := by grind

theorem rational (r : Rat) (h : r≥157/50) : 1250*r>3900 := by grind

theorem helm (x b : Rat) :
  b*(1-b)*x^2*(1+b)=b*((1-b^2*x^2)-(1-x^2)) := by grind

theorem determinant :
  (63/50 - 1 : Rat)*(63/250 - 9/64) - (63/150 - 1/4)^2 > 0 := by grind

theorem parity (x y a b : Rat) :
  2*(a*x^2+2*b*x*y+a*y^2)=(a+b)*(x+y)^2+(a-b)*(x-y)^2 := by grind

theorem cancellation (x y : Rat) :
  (1-x)^2-(1-y)^2=(y-x)*(2-x-y) := by grind
end Quarter
