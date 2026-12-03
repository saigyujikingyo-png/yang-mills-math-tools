import Std
namespace HardWindow
open Std Lean.Grind

theorem tree_factor (w t z : Rat) : (w*t)*z = w*(t*z) := by grind

theorem rare_ratio (u v r c : Rat) :
  (u-c*v)*r = u*r-c*(v*r) := by grind

theorem mixed_ratio (a b u v p : Rat) :
 ((1-p)*a+p*b)*u*v-((1-p)*a*v+p*b*u)*((1-p)*u+p*v) =
 p*(1-p)*(a*v-b*u)*(u-v) := by grind

theorem spectral_contacts (p d B : Rat) (h : B*d=3*d+p) :
  p+d-B*d = -2*d := by grind

theorem riccati (l r t : Rat) :
  (l+1)^2-r^2-1+t^2 = l*(l+2)-(r+t)*(r-t) := by grind

theorem soft_balance (d : Rat) :
  2*(1-d)^2*(d+6*d^2)-(1-(1-d)^2) = d^2*(9-22*d+12*d^2) := by grind

theorem soft_factor (d : Rat) :
  9-22*d+12*d^2=1+(1-2*d)*(8-6*d) := by grind

theorem slope (x y : Rat) :
  (1-x)*(1-y)-(1-x-y) = x*y := by grind

theorem chord_error (r t u v p : Rat) (h : p*r=t) :
  (1-t*u+v)-((1-p)+p*(1-r*u)) = v := by grind

theorem exp_margin (a t : Rat) (h : (a+1)*8*t=1) :
  8*(a+1)*(3/8-t)=3*a+2 := by grind

theorem upgrade_exponent : (1:Rat)-1/3=2/3 := by decide +kernel

theorem quadratic (x c : Rat) (h : x≥0) (g : c≥0) :
  0 ≤ x+c := by grind

theorem transfer (x y z : Rat) :
  (x-y)^2-(x-z)^2=(z-y)*(2*x-y-z) := by grind

theorem transfer3 (a b c : Rat) :
  a-2*b+c=(a-b)+(c-b) := by grind

theorem mass_direction (x a b : Rat) :
  a*x+b*x-(a+b)= (a+b)*(x-1) := by grind

theorem norm_error (x y : Rat) :
  (x^2+y^2-(x-y)^2)^2=4*x^2*y^2 := by grind

theorem variance (x y a b : Rat) :
  (a+b)*(a*x^2+b*y^2)-(a*x+b*y)^2=a*b*(x-y)^2 := by grind

theorem hinge (x y p : Rat) :
  x^2*p+(1-p)*y^2-(p*x+(1-p)*y)^2=p*(1-p)*(x-y)^2 := by grind

theorem cantelli (u v m q : Rat) :
  (u-q*m)^2+(m*v-u^2)=m*(v-2*q*u+q^2*m) := by grind

theorem threshold (x : Rat) :
  9*x*(1-x)-2=(3*x-1)*(2-3*x) := by grind

theorem peak (x : Rat) :
  9-36*x*(1-x)=9*(2*x-1)^2 := by grind

theorem reverse (x : Rat) :
  4*x^3-27*(x-1)=(x+3)*(2*x-3)^2 := by grind

theorem reverse_sq (x : Rat) :
  16*x^6-729*(x-1)^2=(x+3)*(2*x-3)^2*(4*x^3+27*(x-1)) := by grind

theorem dyadic (x : Rat) : x*(1-x)+x^2*(1-x^2)=x-x^4 := by grind

theorem shifts (x a b : Rat) :
  (a-b*x)^2=a^2-2*a*b*x+b^2*x^2 := by grind

theorem three_row (x : Rat) :
  (9*x*(1-x))^2=81*(x^2-2*x^3+x^4) := by grind

theorem variance_square (x a : Rat) :
  x^2*(a-1)^2=x^2*a^2-2*x^2*a+x^2 := by grind

theorem dyadic_overlap : (2:Rat)/3*(2/3)>1/3 := by decide +kernel
theorem base_upper : ((9:Rat)/2*(1/3)*(1-1/3))=1 := by decide +kernel
theorem base_lower : ((9:Rat)/2*(2/3)*(1-2/3))=1 := by decide +kernel
theorem peak_value : ((9:Rat)/2*(1/2)*(1-1/2))=9/8 := by decide +kernel
theorem reverse_value :
 ((9:Rat)/2*(3/2)*(1-3/2))^2=(4/9)*(3/2)^8 := by decide +kernel
theorem example_lower :
 (81/64-(1:Rat)-1/576)/(81/64-1)=152/153 := by decide +kernel
theorem slow_hidden :
  ((9:Rat)/8)^58+999*((27:Rat)/32)^58<1000 := by decide +kernel
theorem slow_shows :
  ((9:Rat)/8)^60+999*((27:Rat)/32)^60>1000 := by decide +kernel

theorem charge_operator (b l : Rat) (h : (b+2)*l=b-7/4) :
 (b+2)*(16*b*(1-l)^2+32*l^2+24+56*l-112) = -225 := by grind

theorem op_surplus (b : Rat) :
 225*b^2-64*(b+1)*(b+2)=161*(b-2)^2+452*(b-2)+132 := by grind

theorem heat_curve (b l : Rat) (h : (b+2)*l=b-3/2) :
 (b+2)*(16*b*(1-l)^2+32*l^2+24+48*l-104) = -196 := by grind

theorem heat_surplus (b : Rat) :
 196*b^2-64*(b+1)*(b+2)=132*(b-2)^2+336*(b-2)+16 := by grind

theorem max_cost :
 (240:Rat)^2*(15/11)^3<((1121:Rat)/5*(91743023117/53820703125))^2 := by decide +kernel

theorem tail_beta (x : Rat) :
 8*(6+x)^2*(8+x)+98*(6+x)^2-92*(6+x)*(8+x)-128*(8+x) =
 392+816*x+166*x^2+8*x^3 := by grind

theorem monotone_charge (p q l : Rat) :
 (2*l*p-l^2)-(2*l*q-l^2)=2*l*(p-q) := by grind

theorem charge_mixed (a b r : Rat) :
 (a^2+b^2)*r-2*r*a*b = r*(a-b)^2 := by grind

theorem commutator_square (x y p : Rat) :
 (x-y)^2*p = x^2*p+y^2*p-2*x*y*p := by grind

theorem heat_leak (x : Rat) :
 (1+x)^2*(1-x) = (1-x^2)*(1+x) := by grind

theorem curve6 (d z x : Rat) :
 (z+x)*d^2-(d*x)^2 = d^2*(z+x-x^2) := by grind

theorem path_slope (u v p q : Rat) :
 p*(1+u)-q*v = p+(p*u-q*v) := by grind

theorem path_block (x y t : Rat) :
 x^2+2*t*x*y+t^2*y^2=(x+t*y)^2 := by grind

theorem scalar_pass (x y : Rat) :
 (x^2+y^2)*((25/4:Rat)*x^2+49/4*y^2+(x^2+y^2)/16+x*y/2)-
 (5/2*x^2+7/2*y^2)^2=(x*y+(x^2+y^2)/4)^2 := by grind

theorem signed_block : (2:Rat)/16-1/2= -3/8 := by decide +kernel

theorem heat_lower :
 (1/400000:Rat)*(104+1/400000)<(7/432:Rat)^2 := by decide +kernel

theorem color_coverage :
 (2/3:Rat)*(1/12)*2*(7/48)=7/432 := by decide +kernel

theorem gate_full : 2*(1451/10:Rat)=1451/5 := by decide +kernel

theorem joint_tail : (2:Rat)*144<3117/10 := by decide +kernel
end HardWindow
