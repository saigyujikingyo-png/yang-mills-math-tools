import Std

namespace ConditionalOrder
open Std Lean.Grind

theorem mask_union (p q : Rat) :
  1-(1-p)*(1-q)=p+q-p*q := by grind

theorem square_response (x : Rat) :
  2*(1-x)-(1-x^2)=(1-x)^2 := by grind

theorem two_colour_response (a q : Rat) :
  2*(1-a)-(1-q)=(1-a)^2-(a^2-q) := by grind

theorem one_coordinate (p : Rat) :
  2*(1-(1-p/2))-(1-(1-p))=0 := by grind

theorem hit_square (p : Rat) :
  (1-p/2)^2-(1-p)=p^2/4 := by grind

theorem telescoping (a q p : Rat) :
  (a*(1-p/2))^2-q*(1-p)=(a^2-q)*(1-p/2)^2+q*p^2/4 := by grind

theorem hit_increment (p q : Rat) :
  1-q*(1-p)=1-q+p*q := by grind

theorem colour_bound (a q u : Rat)
  (h : (1-q)^2 ≤ 4*(1-a)^2) (k : 4*(a^2-q) ≤ u*(1-q)) :
  (1-q)^2 ≤ 4*(1-2*a+q)+u*(1-q) := by grind

theorem three_groups (w u v : Rat) :
  w-w*(1-2*u+v)=w*(2*u-v) := by grind

theorem positive_corner (x y z t : Rat) :
 (x-y-z+t)^2 = x^2+y^2+z^2+t^2-2*(x*y+x*z-x*t-y*z+y*t+z*t) := by grind

theorem sharp_quadratic (x y a b : Rat) :
 (x-a)*(x-b)-(y-a)*(y-b)=(x-y)*(x+y-a-b) := by grind

theorem bad_cross_budget (g h c e t b r : Rat)
  (hg : (1-r)*h ≤ g) (hb : b ≤ e) (hb0 : 0 ≤ r*b)
  (hc : c ≤ t) :
  (1-r)*(h+b) ≤ g+e-c+t := by grind

theorem threshold_split (d l h m a c : Rat)
  (d0 : d=l+h) (l0 : l ≤ a) (h0 : h ≤ m+c) :
  d ≤ m+a+c := by grind

theorem two_point_majorant (x a b : Rat) :
  x^2-(a+b)*x+a*b=(x-a)*(x-b) := by grind

theorem threshold_support (x a b l : Rat) :
  (l-a)*(l-b)-(x-a)*(x-b)=(x-l)*(a+b-l-x) := by grind

theorem spectral_exponent (t : Rat) :
  t-(4-2*((20-t^2)/16))=1/2-(t-4)^2/8 := by grind

theorem orthogonal_direction (x y : Rat) :
  (1-x)*(1-y)+(1-y)*(-(1-x))=0 := by grind

theorem lambda_loss (p r s : Rat) :
  (1-p)*r+p*s-((1-p)*r^2+p*s^2)=(1-p)*r*(1-r)+p*s*(1-s) := by grind

theorem marker_variance (p r s : Rat) :
  (1-p)*r^2+p*s^2-((1-p)*r+p*s)^2=p*(1-p)*(r-s)^2 := by grind

theorem fixed_window :
  ((22/7 : Rat)^2*(3/4)^15+2/21<1/4) := by decide +kernel

theorem rate_lower_certificate :
  (48*3*27:Nat)<64^2 := by decide +kernel

theorem leading_factor :
  ((24435/10000 : Rat)^2 < 4*(8/7)^3 ∧ 4*(8/7 : Rat)^3 < (24437/10000)^2) := by decide +kernel

theorem alternating_edge (v w : Rat) :
  2*(v^2-v*w)-(v-w)^2 = v^2-w^2 := by grind

theorem alternating_ratio (r : Rat) :
  (1-r^2)*(1+r)=(1-r)*(1+r)^2 := by grind

theorem fejer_error (t : Rat) :
  (1+t)^2-4*t=(1-t)^2 := by grind

theorem critical_point (x : Rat) (h : x^2+x=1) :
  2*x^2*(1-x)=(10*x-6)*(1+x) := by grind

theorem gap_budget (target low mid high cap : Rat)
  (h : target ≤ low+mid+high) (u : high ≤ cap) :
  target-low-cap ≤ mid := by grind

theorem rational_threshold :
  ((1/4 : Rat)-241519343534/1000000000000=8480656466/1000000000000) := by decide +kernel

end ConditionalOrder
