import Std
namespace HalfBudget
open Std Lean.Grind

theorem halfStep (c a b d : Rat) : (c-a)*b + a*b - d = c*b-d := by grind
theorem halfH2 (x y : Rat) :
   (x-x^3)*(1-y^4)-(y-y^3)*(1-x^4)
   = (x-y)*(1-x^2)*(1-y^2)*(1-x*y) := by grind
theorem weightFloor (x y : Rat) :
   1-x*y-(1-x^2)*(1-y^2) = (x-y)^2+x*y*(1-x*y) := by grind
theorem orthogonalK1 (x y : Rat) :
   x*(x-y)-y*(x-y)=(x-y)^2 := by grind
theorem slopeFactor (x y : Rat) :
   (1-x^2)*y-(1-y^2)*x=(y-x)*(1+x*y) := by grind
theorem shiftedPair (x y a : Rat) :
   x*(x-a)-y*(y-a)=(x-y)*(x+y-a) := by grind
theorem normalEquation (x y z t : Rat) (h : x*t=y) :
   x*(z-2*t*y+t^2*x)=x*z-y^2 := by grind
theorem weightedCancellation (x y z a b : Rat) :
   (x-y)*(a-b)-z*(a-b)=(x-y-z)*(a-b) := by grind
theorem crossIdentity (gm gp qm qp y : Rat) :
   (gm-y)-(gp-qp)=(gm-gp)-(qm-qp)-(y-qm) := by grind
theorem normCost (t n u : Rat) : t-n+(n-u)=t-u := by grind
theorem splitRoot (x y : Rat) :
   (x+y)^2-(x^2+y^2)=2*x*y := by grind
theorem signCombined (v w h d c z : Rat)
    (a : (h-d)*(v-w) ≤ h*c*w+d*z) :
    (h-d)*v-d*z ≤ (h-d+h*c)*w := by grind
theorem signCharge (d h x y : Rat) :
   h*x-(d*x+d*y)=(h-d)*x-d*y := by grind
theorem projectedVariance (x y u : Rat) (h : x+y=u) :
   x^2+2*x*y+y^2=u^2 := by grind
theorem mest (i j : Rat) :
    (i+j+1)^2-(i-j)^2=(2*i+1)*(2*j+1) := by grind
theorem cauchyWeight (x y : Rat) :
    (x+y+1)^2-(2*x+1)*(2*y+1)=(x-y)^2 := by grind
theorem gridCancellation (x y z t : Rat) :
    (x+y*z)^2-t=x^2-t+2*x*y*z+y^2*z^2 := by grind
theorem shiftedPower (x y : Rat) :
    x^3-y^3=(x-y)*(x^2+x*y+y^2) := by grind
theorem nuCounter (x y : Rat) :
    x^2-(x+y)*x+x*y=0 := by grind

end HalfBudget
