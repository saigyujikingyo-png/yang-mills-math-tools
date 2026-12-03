import Std
namespace ShearCorners
open Std Lean.Grind

theorem middle (a b y x : Rat) :
  a^2-2*a*b*y*(1-x)+b^2*y^2*(1-2*x)=(a-b*y)*(a-b*y+2*x*b*y) := by grind

theorem forward (a b y x : Rat) :
  a-b*y+2*x*b*y=a-(1-2*x)*b*y := by grind

theorem whole (a b c d x y : Rat) :
  a*(c^2-2*c*d*y*(1-x)+d^2*y^2*(1-2*x))-
  b*y*(c^2-2*c*d*y*(1-x)+d^2*y^2*(1-2*x))=
  (a-b*y)*(c-d*y)*(c-d*y+2*x*d*y) := by grind

theorem mixed (r u a b c d : Rat) :
  -(2*(a-r*b/2)+u*(c-r*d/2))=(-2*a)+r*b-u*c+u*r*d/2 := by grind

theorem split (a b t : Rat) :
  (a-t*b)^2=a^2-2*t*a*b+t^2*b^2 := by grind

theorem asymptotic (u : Rat) :
  1+(1-u)^2-2*(1-u)*(1-u^2/2)=u*(1-(1-u)^2) := by grind

theorem cap (u : Rat) :
  u*(1-(1-u)^2)-u^2*2*(1-u)=u^3 := by grind

theorem exponential : (4287317/5505024 : Rat)>3894/5000 := by grind

theorem threshold : (9253239717376/23148312890625 : Rat)<2/5 := by grind
end ShearCorners
