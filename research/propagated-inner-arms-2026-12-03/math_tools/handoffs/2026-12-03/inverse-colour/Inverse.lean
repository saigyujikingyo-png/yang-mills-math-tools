import Std
namespace InverseColour
open Std Lean.Grind

theorem inverse_square (x : Rat) :
  (1-x^2)^2-x*(1-x)*(1-x^2)=(1-x)*(1-x^2) := by grind

theorem upper (x : Rat) :
  (1-x^2) - 2*x*(1-x)=(1-x)^2 := by grind

theorem covariance (u : Rat) :
  1-(1-u)^2=u*(2-u) := by grind

theorem cubic_optimal (a b v l r : Rat) (h : (b-a+v)*r=b-a) :
  (b-a)*(1-l)^2+v*l^2-((b-a)*(1-r)^2+v*r^2)=(b-a+v)*(l-r)^2 := by grind

theorem best (a b v r : Rat) (h : (b-a+v)*r=b-a) :
  (b-a+v)*((b-a)*(1-r)^2+v*r^2)=(b-a)*v := by grind

theorem raw_mixed (t : Rat) :
  (1+4*t)^4-1-16*t=2*(48*t^2+128*t^3+128*t^4) := by grind

theorem raw_cap (t : Rat) :
  216*t^2-(120*t^2+128*t^3+128*t^4)=32*t^2*(1-2*t)*(3+2*t) := by grind

theorem lower_cap (b : Rat) :
  108*b^2-(4+6*b)*(3+12*b)=(b-2)*(36*b+6) := by grind

theorem propagation (x q : Rat) :
  x*(1+q)^2 - q*(1+x)*(1+q) - (x-q)*(1+x) = -(x-q)^2 := by grind

theorem radial (t : Rat) :
  152*t^2-(48*t^2+32*t^2+24*t^2+64*t^3+64*t^4)=16*t^2*(1-2*t)*(3+2*t) := by grind

theorem tangent (z : Rat) :
  4-1-1+z^2=2+z^2 := by grind

theorem threshold : 100/(12*(65/24:Rat)^2)<8/7 := by decide +kernel

theorem sparse : 100/(24*(65/24:Rat)^2)<4/7 := by decide +kernel

theorem moment : 32*(10/7:Rat)/(65/24)^2 < 25/4 := by decide +kernel

theorem angular (p s c : Rat) :
  (3*s+c)-(s*(1-p)+c*p)=2*s+c+(s-c)*p := by grind
end InverseColour
