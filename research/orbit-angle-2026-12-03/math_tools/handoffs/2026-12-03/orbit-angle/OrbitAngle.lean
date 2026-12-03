import Std
namespace OrbitAngle
open Std Lean.Grind

theorem net (c d r q a : Rat) : (c-d)-(r-q)=(c-a)+(a-r)+(q-d) := by grind
theorem split (x y z : Rat) : (x-z)^2=(x-y)^2+(y-z)^2+2*(x-y)*(y-z) := by grind
theorem amgm (u v : Rat) : (u^2+v^2)/2-u*v=(u-v)^2/2 := by grind
theorem odds (x y z c a b : Rat) :
  x+y+z-a*y-b*z-c*(1+x+y+z)=(1-c)*x+(1-c-a)*y+(1-c-b)*z-c := by grind
theorem hessian (b s : Rat) : (b-1)*(1+s)-b*s=b-1-s := by grind
theorem annihilate (x y m a t : Rat) :
  a*x+t*y-(a*(x-m)+t*y)=a*m := by grind
theorem completion (x y s v : Rat) :
  x+2*v*y+v^2*s-x=v*(2*y+v*s) := by grind
theorem clipLoss (x y t : Rat) :
  x+y-(x+t*y)=(1-t)*y := by grind
theorem spike : (208430:Rat)-166*1262= -1062 := by grind
theorem fineSpike : (117316:Rat)-116*1020= -1004 := by grind
theorem corner : (2:Nat)^3*6/6=8 := by decide
theorem orbitCount : (1:Nat)+15+17+27+132+24=216 := by decide

theorem cross (a b c : Rat) :
  (a+b)^2-4*(a*b-c^2)=(a-b)^2+4*c^2 := by grind
theorem discriminant (a b c : Rat) :
  (4*(a+b))^2-32*(2*(a*b-c^2))=16*((a-b)^2+4*c^2) := by grind
theorem lapse (a b d : Rat) : (4*b-8*d)+(4*a-8*d)=4*(a+b)-16*d := by grind
theorem chain (s d : Rat) :
  (2*s-8*d)*s-2*d*(2-s)=2*s^2-6*d*s-4*d := by grind
theorem norm (a b d : Rat) : b*d-d^2+(a*d-d^2)=d*(a+b)-2*d^2 := by grind
theorem bound (e t : Rat) : 4*e+12-(2*e+6+2*t)=2*(e+3-t) := by grind
theorem root (e : Rat) : (e+3)^2-e*(e+6)=9 := by grind
theorem fisher (x h s : Rat) :
  (x+h*s/2)^2=x^2+x*h*s+h^2*s^2/4 := by grind
theorem arm (x y a b : Rat) : (x-y)*(a-b)/2=(x*a+y*b-x*b-y*a)/2 := by grind
theorem centered (x y z a b c : Rat) :
  (x-a)*(y-b)*(z-c)=x*y*z-a*y*z-b*x*z-c*x*y+a*b*z+a*c*y+b*c*x-a*b*c := by grind
theorem chi : (1:Rat)/(2*2*(1+3*3)^2)=1/400 := by grind
theorem eig : (1:Rat)/(2*2*(1+3*3))=1/40 := by grind
theorem graph : (4:Nat)*4=16 := by decide
theorem ratio : (3:Rat)*(3/5)-2*(2/5)=1 ∧ 3*(2/5:Rat)-2*(3/5)=0 := by grind
theorem variance (a b p q : Rat) (h : p+q=1) :
  p*a^2+q*b^2-(p*a+q*b)^2=p*q*(a-b)^2 := by grind
theorem lengthBudget (s : Nat) (h : 1 ≤ s) :
  24*(s-1)+4=24*s-20 := by omega
theorem slow (e : Rat) : 1-(1-e)^2=e*(2-e) := by grind
theorem bridgeConstant : (12:Rat)/(4+6*3)^2=3/121 := by grind
end OrbitAngle
