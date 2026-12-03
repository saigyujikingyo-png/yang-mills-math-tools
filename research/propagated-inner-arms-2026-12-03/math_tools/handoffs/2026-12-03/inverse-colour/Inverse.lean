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

theorem legacy_low_beta_cap (t : Rat) :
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
theorem raw_counter : 8*(32:Rat)*(1-3/64)^2 = 3721/16 ∧ (3721:Rat)/16>216 := by decide +kernel

theorem radial_pair (b l : Rat) :
  (b+2)*(8*b-8*(2*b-3)*l+8*(b+2)*l^2-40)+98 =
  2*(2*(b+2)*l-(2*b-3))^2 := by grind

theorem centered_z (b : Rat) :
  4*((2*b)^2-(2*b-3)^2)=48*b-36 := by grind

theorem shear_cap (b : Rat) :
  379*(b+2)*b^2-2*((136*b^2+92*b+128)*(b+2)-98*b^2) =
  (b-2)*(107*b^2+440*b+256) := by grind

theorem face_cap (b : Rat) :
  196*b^2-64*(b+2)*(b+1)=132*(b-2)^2+336*(b-2)+16 := by grind

theorem sharp_lower (b : Rat) :
  486*2*b^2*(9+24*b)-19*(4+6*b)*(3+12*b)^2 =
  18*(b-2)*(384*b^2+190*b+19) := by grind

theorem ratios : (19:Rat)/486/(379/2)=19/92097 ∧
  (19:Rat)/92097/(1+19/92097)=19/92116 ∧ (19:Rat)/486/3=19/1458 := by decide +kernel

theorem gram_counts : 63*6≤379 ∧ 379<64*6 ∧ 31*12≤379 ∧ 379<32*12 := by decide +kernel
end InverseColour
