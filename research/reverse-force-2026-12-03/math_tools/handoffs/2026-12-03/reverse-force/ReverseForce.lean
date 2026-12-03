import Std
namespace ReverseForce
open Std Lean.Grind

theorem split (v p q : Rat) :
 (v-2*p)^2+(v-2*q)^2=2*((v-p-q)^2+(p-q)^2) := by grind
theorem endpoint (v p q r : Rat) :
 (v-2*p)^2+(v-2*q)^2-2*(v-2*r)^2=
 4*(2*(v*r-r^2)-(v*p-p^2)-(v*q-q^2)) := by grind
theorem heatFactor (r : Rat) : 4*(1-r)+4*(r-1)=0 := by grind
theorem normOrder : (1:Rat)-5/6*(6/5)=0 ∧ (1:Rat)-5/6*(12/5) = -1 := by grind
theorem momentSlope (x y : Rat) :
  6*((5:Rat)/6*x+1/6*y)-5*x=y := by grind
theorem anchor (m v x : Rat) :
 (v-2*x)^2-(v-2*m)^2=4*(x-m)^2-4*(v-2*m)*(x-m) := by grind
theorem stationary (m v x y : Rat) :
 (v-2*x)*(v-2*y)=(v-2*m)^2+4*(x-m)*(y-m)-2*(v-2*m)*(x+y-2*m) := by grind
theorem changetime (r t d : Rat) (h : (t+d)^2=t^2+r^2) :
   d*(2*t+d)=r^2 := by grind
theorem angular (x y c s : Rat) :
 (x*c+y*s)^2+(x*s-y*c)^2=(x^2+y^2)*(s^2+c^2) := by grind
theorem shiftSquare (d c : Rat) : d^2-c^2=(d-c)*(d+c) := by grind
theorem joint (z a b : Rat) :
 (z*a+b)^2-z*(z+2)*(2*a*b-b^2)=(z*a-(1+z)*b)^2 := by grind
theorem young (t a b : Rat) :
 t*(2*a*b-b^2)+(t*a-b)^2=t^2*a^2+(1-t)*b^2 := by grind
theorem angleOptim (a x u : Rat) :
 x^2*(1+a)-(1+a*u^2)=
 a*x^2*(1-u^2)-(1-x^2)*(1+a*u^2) := by grind
theorem bestAngle (a u b c : Rat) :
 a*(1+a*u^2)*(b-c*u)^2-a*b^2+c^2*(1+a*u^2)=(a*u*(b-u*c)-c)^2 := by grind
theorem noise (v x y : Rat) : (v-2*x)*(v-2*y)=(v-x-y)^2-(x-y)^2 := by grind
theorem twoArms (x y : Rat) : 2*(x^2+y^2)-(x+y)^2=(x-y)^2 := by grind
theorem periodic (a b c d : Rat) :
 (b-a)+(c-b)+(d-c)+(a-d)=0 := by grind
theorem gapCost (c d p q r : Rat) (h : c+p+q=d+2*r) :
  c-d=2*r-p-q := by grind

end ReverseForce
