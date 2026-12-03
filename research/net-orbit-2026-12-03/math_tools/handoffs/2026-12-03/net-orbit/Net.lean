import Std
namespace NetOrbit
open Std Lean.Grind

theorem variance (x y z : Rat) :
  6*x+64*y+96*z=6*(x+8*y+16*z)+16*y := by grind

theorem cross (x y a b : Rat) :
  (x+a)*(y+b)-x*y-x*b-a*y=a*b := by grind

theorem upperTwo (x : Rat) :
  1-(1-x^2) = x^2 := by grind

theorem upperFour (x : Rat) :
  2*x^2-(x^2+x^4)=x^2*(1-x^2) := by grind

theorem upperRoot (u : Rat) :
  (1-u^2)-2*(1-u)+(1-u)^2=0 := by grind

theorem spectral (r q : Rat) :
  6*(1-(1-r)^2-(r-q)^2)-q^2=12*r*(1-r)+12*r*q-7*q^2 := by grind

theorem critical (a b : Rat) :
  12*b-7*b^2-(12-7*b-12*(1-a)*(1-b*(1-a)))*b =
  12*(b*(1-a))*(1-b*(1-a)) := by grind

theorem slope (r s q : Rat) :
  (r*(1-r)+r*q)-(s*(1-s)+s*q)=(r-s)*(1+q-r-s) := by grind

theorem concave (c a q b : Rat) :
  12*(c+a*q)*(1-c-a*q)+12*(c+a*q)*q-7*q^2
    -12*c*(1-c)-(12*a*(1-2*c)+12*c-(12*a^2-12*a+7)*b)*q
    =(12*a^2-12*a+7)*q*(b-q) := by grind

theorem positiveCoefficient (a : Rat) :
  12*a^2-12*a+7=3*(2*a-1)^2+4 := by grind

theorem secondSlope (l q b : Rat) :
 (12*q-7*q^2-l*q)-(12*b-7*b^2-l*b)=(q-b)*(12-l-7*(q+b)) := by grind

theorem MH (x y : Rat) :
  (x+y)^2-4*x*y=(x-y)^2 := by grind
end NetOrbit
