import Std

namespace ShearDilation
open Std Lean.Grind

theorem angularQuadratic (d z v : Rat) : (z-v)^2*d = d*z^2-2*d*v*z+d*v^2 := by grind
theorem meanGrad (w0 w1 : Rat) : 2*(w0-w1)=2*w0-2*w1 := by grind
theorem secondNeighbour (v x y : Rat) : 4*(v-2*x+y)+2*(v-y)=6*v-8*x+2*y := by grind
theorem frameTerm (x u v : Rat) : (x*u)^2+(x^2*v)^2=x^2*(u^2+x^2*v^2) := by grind
theorem tailIdentity (x a : Rat) : a-(1-x^2)*a=x^2*a := by grind
theorem dualLine (s r v w : Rat) :
    s*(v+r*w)-r^2*w=s*v-(r^2-r*s)*w := by grind
theorem negativeCov (u v a b : Rat) :
    (u-v)*(a-b)=u*a+v*b-u*b-v*a := by grind
theorem stepScale (d u : Rat) :
    (1+2*(d+1))*u-(1+2*d)=(1+2*d)*(u-1)+2*u := by grind
theorem secondNeighbourCost (b : Rat) : (1+2+1)*(6+8+2)*b=64*b := by grind
theorem saturatingMass (m r g : Rat) :
    (m*(1-r^2))*g=m*g-r^2*m*g := by grind

end ShearDilation
