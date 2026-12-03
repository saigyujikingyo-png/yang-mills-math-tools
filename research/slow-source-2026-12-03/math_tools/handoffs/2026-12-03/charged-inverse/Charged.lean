import Std
namespace Charged
open Std Lean.Grind

theorem wick2 (x y v : Rat) :
  (x^2-v)*(y^2-v)+v*(x^2+y^2+4*x*y)+2*v^2 =
    x^2*y^2+4*v*x*y+3*v^2 := by grind

theorem difference (x y : Rat) :
  x^2-2*x*y+y^2=(x-y)^2 := by grind

theorem diagonal (r a b : Rat) :
  (a+b)-r*(a+b)=(1-r)*a+(1-r)*b := by grind

theorem charge_loss (r a t : Rat) :
  a+48+128*t-(r*a+48*r^2+128*r*t)=(1-r)*(a+48*(1+r)+128*t) := by grind

theorem ratio (x : Rat) :
  (1+x^2/2)^2-(1+x^2)=x^4/4 := by grind

theorem tangential (l u : Rat) :
  1-2*l*u+l*l=(l-u)^2+1-u^2 := by grind

theorem inverse_cost (x : Rat) :
  (1-x^2)^2=(1-x^2)*(1-x)*(1+x) := by grind

theorem convex (a b c d : Rat) :
  a*(1+b)-c*d=(a*b-c*d)+a := by grind

theorem sinh_six (b : Rat) :
  b^2-1+1=b*b := by grind

theorem bracket (l a c : Rat) :
  l^2-(a-c)^2=(l-a+c)*(l+a-c) := by grind

theorem filter (p q u v : Rat) :
  (p-q)^2*(u^2+v^2)=((p-q)*u)^2+((p-q)*v)^2 := by grind

theorem op_constant : 2*(32*2+56+64/2+64/4 : Rat)=336 := by decide +kernel

theorem e_bound : (5/3:Rat)^3 < (2*(2/5)*(65/24))^2 := by decide +kernel

theorem tail_bound : 136+(92:Rat)/5+128/25<162 := by decide +kernel

theorem gate : 162+(369:Rat)/2=693/2 := by decide +kernel

end Charged
