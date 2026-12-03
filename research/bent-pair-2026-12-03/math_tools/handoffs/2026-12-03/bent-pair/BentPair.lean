import Std
namespace BentPair
open Std Lean.Grind

theorem casimir (n m : Rat) :
  (n+m)*(n+m+2)-n*(n+2)-m*(m+2)=2*n*m := by grind

theorem harmonic (n m k : Rat) :
  (n+m)*(n+m+2)-(n+m-2*k)*(n+m-2*k+2)=4*k*(n+m+1-k) := by grind

theorem riccati (s n t : Rat) :
  (t^2+(n+1)^2-(s+1)^2) = t^2+n*(n+2)-s^2-2*s := by grind

theorem at_crossing (x u n t : Rat) :
 (t^2+n*(n+2)-x^2-2*x)-(t^2-u^2-2*u) =
 2*(n+u-x)-(x^2-n^2-u^2) := by grind

theorem derivative (s c x y n : Rat) :
 s*x-c*y = (s-c)*y+s*(x-y-2*(n+c-s))+2*s*(n+c-s) := by grind

theorem strict_square (x u n : Rat) :
 (n+u)^2-x^2=2*n*u-(x^2-n^2-u^2) := by grind

theorem lorentz (s t n m : Rat) :
 (s*t-n*m)^2-(s^2-n^2)*(t^2-m^2)=(s*m-t*n)^2 := by grind

theorem variance_projection (a p z h : Rat) :
 a*(1-p^2)-3*(1+h)*p^2 =
 (1+h)*(a*(1-z)-3*p^2)+a*(z-p^2-h*(1-z)) := by grind

theorem axial (R : Rat) :
 (4*R^2+25)-(5+R)^2=R*(3*R-10) := by grind

theorem q_root (b c p : Rat) :
 (9*b*p+2*c)^2-((9*b)^2+4*c^2)=9*b*(4*c*p-9*b*(1-p^2)) := by grind

theorem complement (u : Rat) :
 (4*u)^2-8*u*u+1=1+8*u^2 := by grind

theorem spin_two (r : Rat) :
 (1+8*((1+3*r^3)/4))/9=(1+2*r^3)/3 := by grind

theorem root_mismatch : (2:Rat)-2*1=0 ∧ (2:Rat)+2*1=4 := by decide +kernel

theorem root_score (q m a b d : Rat) :
 q*(8*a^2+10*b^2+8*d^2+2*(a+b+d)^2+4*d^2+2*a^2)+2*a^2*m =
 (10*q+2*m)*a^2+10*q*b^2+12*q*d^2+2*q*(a+b+d)^2 := by grind

theorem three_weights (a b d x y z : Rat) :
 (x*a^2+y*b^2+z*d^2)*(x*y+y*z+x*z)-x*y*z*(a+b+d)^2 =
 z*(x*a-y*b)^2+y*(x*a-z*d)^2+x*(y*b-z*d)^2 := by grind

theorem convex_gap (t : Rat) :
 (1+t)*(1+t)-4*t=(1-t)^2 := by grind

theorem rectangular (p q b : Rat) :
 9*b*p+3*b*p+12*b*q=12*b*(p+q) := by grind

theorem meanD (a b : Rat) :
 (a+b)*(a+b)-4*a*b=(a-b)^2 := by grind

theorem four_signed (u p d r : Rat) :
 (8-4*d-16*u*p+8*u^2)+(8-4*d-8*r^2)=8*(2-d-2*u*p+u^2-r^2) := by grind

theorem cost_row (u v : Rat) :
 2-2*u*v+v^2-u^2=2-2*u^2+(v-u)^2 := by grind

theorem frobenius (l : Rat) : 4*8*l^2/2=16*l^2 := by grind

theorem late (b : Rat) :
 16*(b^2-(b-3/2)^2)+32=48*b-4 := by grind

theorem energy (x : Rat) :
 (1-x^2)^2=x*(1-x)*(1-x^2)+(1-x)*(1-x^2) := by grind

theorem old_tail (b : Rat) :
 92*(b+2)-98*b=184-6*b := by grind

theorem new_tail : 112+(128:Rat)/12+128/144=1112/9 ∧ (1112:Rat)/9<125 := by decide +kernel

theorem upper_end :
 (1636655576733:Rat)/10000000000<164 ∧ (1249042399007:Rat)/10000000000<125 ∧
 (2885697975739:Rat)/10000000000<289 ∧ (2494583720492:Rat)/10000000000<250 := by decide +kernel

theorem heat_one :
 (4968773145932:Rat)/10^18*((1172084597108:Rat)/10^10/((2299188:Rat)/10^6)^2+4968773145932/10^18)
 ≤ ((10496140330:Rat)/10^12)^2 := by decide +kernel

theorem heat_two :
 (4316533846530:Rat)/10^18*((1135695514019:Rat)/10^10/((2510363:Rat)/10^6)^2+4316533846530/10^18)
 ≤ ((8819867427:Rat)/10^12)^2 := by decide +kernel

end BentPair
