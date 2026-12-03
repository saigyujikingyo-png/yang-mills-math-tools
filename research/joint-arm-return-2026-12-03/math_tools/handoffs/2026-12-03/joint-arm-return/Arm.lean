import Std

/-! Algebraic checks only. No axiom for the Wilson measure or its mass gap. -/
namespace WilsonArm
open Std Lean.Grind

theorem second_hit (s : Rat) :
    1 - (1-s)^2 = s + s*(1-s) := by grind

theorem independent_layers (q a b : Rat) :
    q^2 - (q-a)*(q-b) = q*a+(q-a)*b := by grind

theorem product_surplus (q a b t : Rat) :
    1-t*(q-a)*(q-b) = 1-q^2+q*a+(q-a)*b+(1-t)*(q-a)*(q-b) := by grind

theorem old_anchor (q x y : Rat) :
    1-q^2+(q-y)*x+q*y = 1-(q-x)*(q-y) := by grind

theorem combine (q b y x a h j m loss t : Rat) :
    q*(x*b+a*h*t)+y*(q*b-(x*b+a*h*t))+a*(q-m)*j*t-loss*t =
    ((q-y)*x+q*y)*b+((q-y)*a*h+a*(q-m)*j-loss)*t := by grind

theorem recurrence_difference (q m l s r : Rat) :
    (q-l*s)*r - (q-m+(m-l)*s)*r = m*(1-s)*r := by grind

theorem binary_erasure (K p : Rat) :
    (K-1)*(1+(K^2-1)*p)-(K+1)*(K^2-1)*p*(1-p) =
    (K-1)*((K+1)*p-1)^2 := by grind

theorem odds_gap (H K : Rat) :
    H*(H+K)*(K+1)-2*K^2*(H+1) =
      (H-K)*(H*(K+1)+2*K) := by grind

theorem success_odds (R D p : Rat) :
    (R-1)*(1+(D-1)*p)-(D-1)*(1+(R-1)*p) = R-D := by grind

theorem balanced_submass (H t : Rat) :
    (H-1)*t+2*t=(H+1)*t := by grind

theorem one_gain (r : Rat) :
    (1-r)*(1+r)-(1-r)=(1-r)*r := by grind

theorem erase_terms (c d x y : Rat) :
    c*(1-x)*(1-y)+d*(x*(1-y)+(1-x)*y)+x*y =
    c+(d-c)*(x+y)+(1-2*d+c)*x*y := by grind

theorem erase_product (r : Rat) :
    (1-2*(1-r))*(1+r)+(1-r)=2*r^2 := by grind

theorem merge_step (h k x y : Rat) :
    h-k*(x+y)-(h-k*x)*(h-k*y) =
      (1-h)*h-(1-h)*k*(x+y)-k^2*x*y := by grind

theorem merge_floor (r : Rat) :
    (1-r)*2*r-2*(1-r)^2*r-(1-r)^2*r^2 =
      (1-r)*(1+r)*r^2 := by grind

theorem two_survivors (h k x y : Rat) :
    (2*h-k*(x+y))^2-4*(h-k*x)*(h-k*y)=k^2*(x-y)^2 := by grind

theorem spare (c h k a : Rat) (hh : h=1-c) :
    1-(h-k*a)^2-(c+2*k*a)=c*h-2*c*k*a-k^2*a^2 := by grind

theorem full_cost (a b d : Rat) :
    (a+b+d)^2=(a+2*b)*(a+2*d)+(b-d)^2 := by grind

theorem mixed_cost (a b d u v w : Rat) :
    2*(a+b+d)*(u+v+w)=(a+2*b)*(u+2*w)+(a+2*d)*(u+2*v)+2*(b-d)*(v-w) := by grind

theorem outer_arc (m v w : Rat) :
    (m+2*v+2*w)-(m+2*v-2*w)=4*w := by grind

theorem arm_projection (f a n : Rat) :
    2*f*a-(a^2+n)=f^2-(f-a)^2-n := by grind

theorem energy_identity (f l x y n : Rat) :
    2*(f^2-x^2)=2*(2*f*l-l^2-n)+2*y^2+
       ((f-l)^2-(x-y)^2)+((f-l)^2+2*n-(x+y)^2) := by grind

theorem linear_endpoint (a b : Rat) :
    2*a-(a+b)/2=(3*a-b)/2 := by grind

theorem residual_square (u v t : Rat) :
    t*(u-v)^2 - (t*(1-t)*u^2-(1-t)*v^2)=(t*u-v)^2 := by grind

theorem signed_update (r c p g b v : Rat) :
    2*(r+v*p)-(c+2*v*g+v^2*b)=2*r-c+2*v*(p-g)-v^2*b := by grind

theorem direct_minus_residual (t v b y n a c : Rat) :
    2*t*v*(a-b)-(t*v)^2*c-(t*(2*v*a-v^2*c)-y*n)=
    t*(1-t)*v^2*c-2*t*v*b+y*n := by grind

theorem direct_square (t v c b : Rat) :
    (1-t)*c*(t*(1-t)*v^2*c-2*t*v*b)+t*b^2 =
    t*((1-t)*v*c-b)^2 := by grind

theorem closed_circle :
    (322525 : Rat)/1742221 =
      11055625/106275481+64800/1742221+4665600/106275481 := by decide +kernel

end WilsonArm
