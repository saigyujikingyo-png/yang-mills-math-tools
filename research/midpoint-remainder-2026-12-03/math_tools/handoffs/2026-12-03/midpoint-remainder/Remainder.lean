import Std
namespace MidpointRemainder
open Std Lean.Grind

theorem avg_fourth (x y m : Rat) :
  4*((x+y)/2-m)^2+(x-y)^2=2*(x-m)^2+2*(y-m)^2 := by grind

theorem split (a b x y : Rat) :
 (a+b)*(a*x^2+b*y^2)-(a*x+b*y)^2=a*b*(x-y)^2 := by grind

theorem node (d a p : Rat) :
 (a-d*p)^2=a^2-d*(2*a*p-d*p^2) := by grind

theorem gain (s t c : Rat) :
 (1+c)*s-c*t=s-c*(t-s) := by grind

theorem weighted_loss (d r : Rat) :
 d*(1-r)+d*r=d := by grind

theorem branch (x y p : Rat) :
 (x-p)*(y-p)+p*(x+y-p)=x*y := by grind

theorem binned (m u x : Rat) :
 (u-m)^2-(x-m)^2=(u-x)^2+2*(u-x)*(x-m) := by grind

theorem product_gram (x y a b : Rat) :
 (a*x+b*y)^2=a^2*x^2+2*a*b*x*y+b^2*y^2 := by grind

theorem two_sided (p x y : Rat) :
 (p*x+(1-p)*y)^2+p*(1-p)*(x-y)^2=p*x^2+(1-p)*y^2 := by grind

theorem contraction (q a : Rat) :
 q+(1-q)*a=1-(1-q)*(1-a) := by grind

theorem remainder (m s h k : Rat) :
 (s-h)^2+(m-s)^2+2*(s-h)*(m-s)+k=(m-h)^2+k := by grind

theorem monotone (a b : Rat) :
 a^3-b^3=(a-b)*(a^2+a*b+b^2) := by grind

theorem tthree (x r : Rat) :
 2*x^3-3*r*x^2+r^3=(x-r)^2*(2*x+r) := by grind

theorem tfive (x r : Rat) :
 4*x^5-5*r*x^4+r^5=(x-r)^2*(4*x^3+3*x^2*r+2*x*r^2+r^3) := by grind

theorem recurrence (x r a b : Rat) :
 x*(a-b)+r*b=x*a-(x-r)*b := by grind

theorem tangent (a b c r e h w : Rat) :
 (a+e*h)*(b-r*w)-(c-a*r*w)=(a*b-c)+e*h*(b-r*w) := by grind

theorem scale (s r e l : Rat) :
 (r*(1+e)-e)*s+e*l*s=r*(1+e)*s-e*(s-l*s) := by grind

theorem same_filter (p x y c : Rat) :
 (p*x+(1-p)*y)-c=p*(x-c)+(1-p)*(y-c) := by grind

theorem rare_bin : (9:Rat)/80000<9/2500 ∧ (9:Rat)/2500<9/800 := by decide +kernel
theorem hidden_sign : (0:Rat)<1/4 ∧ (1:Rat)/4<1/2 := by decide +kernel
theorem schedule : (1:Rat)-(1/64)*(2-1)=63/64 := by decide +kernel
theorem one_step : (115:Rat)/1000000*66<764/100000 := by decide +kernel
theorem two_steps : (27:Rat)/1000000000*280000<764/100000 := by decide +kernel
theorem third_cost : (96:Rat)/100000*115/1000000=1104/10000000000 := by decide +kernel

theorem removeFloor (a b t : Rat) :
 (a-t*b)^2+(2*t-t^2)*b^2-a^2=2*t*b*(b-a) := by grind

theorem sameExterior (u c n t : Rat) :
 (u-2*t*c+t^2*n)-(u-(2*t-t^2)*c)=t^2*(n-c) := by grind

theorem filtered (x t : Rat) :
 (1-t*x)^2=1-2*t*x+t^2*x^2 := by grind

theorem residual_norm (x t : Rat) :
 1-2*t*x+t^2*x^2-(1-t)^2=t*(1-x)*(2-t-t*x) := by grind

theorem finite_inverse (x : Rat) :
 (1-x)^2*(1+2*x+3*x^2+4*x^3)+x^4*(5-4*x)=1 := by grind

theorem latent (p b : Rat) :
 (1-p*b)-(1-p)*(1-b)-b*(1-p*b)=p*(1-b)^2 := by grind

theorem lift_sign (x y : Rat) :
 x+y-y*(1+x*y)=x*(1-y^2) := by grind

theorem hidden_cost (x y : Rat) :
 (x-y)^2-(x+y)^2= -4*x*y := by grind

end MidpointRemainder
