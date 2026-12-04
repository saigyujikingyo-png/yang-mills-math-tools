import Std

namespace OddPhysical
open Std Lean.Grind

theorem detElimination (a b c d t : Rat) :
  a*(d-t*c)-(b-t*a)*c = a*d-b*c := by grind
theorem phaseSquare (g e c b x : Rat) (h : (g+e)*x=c) :
  (g+e)*x^2 - (2*b*c-(g+e)*b^2)=(g+e)*(x-b)^2 := by grind
theorem shiftedCost (g e b : Rat) :
  b*((g+e)*b)-e*b^2=g*b^2 := by grind
theorem exactAdjugate (a b c d u v : Rat) :
  (a*(d*u-b*v)+b*(-c*u+a*v)=(a*d-b*c)*u) ∧
  (c*(d*u-b*v)+d*(-c*u+a*v)=(a*d-b*c)*v) := by grind
theorem weakCombination (a b u v t : Rat) :
  (a*u+b*v)=(a*(u+t*v)+(b-t*a)*v) := by grind
theorem motherDet (x : Rat) : x*(x+1)-x^2=x := by grind
theorem twoColumns (x : Rat) : x*(x+1)*(x+2)-(x+1)^2*x=x*(x+1) := by grind
theorem motherParity (u v : Rat) : (u-v)+(v-u)=0 := by grind
theorem uncut (x : Rat) :
  (x+1)*(x+2)-2*(2*x+2)*(x+1)+(2*x+2)^2=(x+1)*(x+2) := by grind
end OddPhysical
