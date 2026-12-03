import Std

namespace WilsonCyclicTransfer
open Std Lean.Grind

theorem time_tangent (x c : Rat) :
    x^2*(3/2+x)^2/2 - c^2*(3/2+c)^2/2 - (x-c)*c*(3/2+c)*(3/2+2*c)
    = (x-c)^2*(9/8+3*(x+2*c)/2+(x^2+2*x*c+3*c^2)/2) := by grind

theorem time_and_two_step (x : Rat) :
    x^2*(3/2+x)^2/2 + (x^2-x^4)/2 = x^2*(13/8+3*x/2) := by grind

theorem joint_tangent (x c : Rat) :
    x^2*(13/8+3*x/2)-c^2*(13/8+3*c/2)-(x-c)*(13*c/4+9*c^2/2)
    = (x-c)^2*(13/8+3*(x+2*c)/2) := by grind

theorem response_tangent (x c : Rat) :
    x^2*(1-x)-c^2*(1-c)-(x-c)*(2*c-3*c^2)
    = (x-c)^2*(1-x-2*c) := by grind

theorem angular_energy_tangent (x c : Rat) :
    x^2*(1-x^2)-c^2*(1-c^2)-(x-c)*(2*c-4*c^3)
    = (x-c)^2*(1-x^2-2*x*c-3*c^2) := by grind

theorem ratio_order (x y : Rat) :
    (13+12*x)*(3+2*y)^2-(13+12*y)*(3+2*x)^2
    = 4*(y-x)*(12+13*(x+y)+12*x*y) := by grind

theorem moment_variance (x y : Rat) :
    x*y^3 + y*x^3 - 2*x^2*y^2 = x*y*(x-y)^2 := by grind

theorem matched_and_sym (r b : Rat) :
    2*r^2+(r+3*b)^2 = 6*b^2+3*(r+b)^2 := by grind

theorem signed_cross_cost (a b u v : Rat) :
    (a+b)^2+(u-1)*a^2+(v-1)*b^2=u*a^2+2*a*b+v*b^2 := by grind

theorem opposite_arms (a p m y z : Rat) :
    (y*(a+2*m)+z*(a+2*p))/2 =
    (y+z)*(a+p+m)/2+(y-z)*(m-p)/2 := by grind

theorem schur_capacity (a h k b c d u : Rat) :
    (a*(k-u)-h^2)*d-((k-u)*b^2-2*h*b*c+a*c^2)
    = (a*d-b^2)*(k-u)-(d*h^2-2*b*h*c+a*c^2) := by grind

theorem angular_eigenline (u p : Rat) :
    u*p^2*(1-p)^2/8192+u*p^2*(1-p^2)/8192 = u*p^2*(1-p)/4096 := by grind

theorem preserved_sign (x d : Rat) : (x+d)*(x-d) = x^2-d^2 := by grind

theorem sign_perturbation : (1/10000000 : Rat)/16=1/160000000 := by decide +kernel

theorem spectral_bound : (9/10 : Rat)^8 > 43/100 := by decide +kernel

theorem tangent_region : (9/10 : Rat)+2*(11/1000)<1 ∧
    (9/10 : Rat)^2+2*(9/10)*(11/1000)+3*(11/1000)^2<1 := by decide +kernel

theorem one_trial (b h : Rat) :
    2*b/10000-h/100000000 = (20000*b-h)/100000000 := by grind

theorem trace_cancel (x y a b g h k : Rat) :
    (2*y*b-y^2*k)+(2*x*(a-y*h)-x^2*g)
    = 2*(x*a+y*b)-(x^2*g+2*x*y*h+y^2*k) := by grind

theorem projection_remainder (h s t : Rat) :
    h*s^2-(2*t*(h*s)-t^2*h) = h*(s-t)^2 := by grind

theorem endpoint_compression (rho w z h a b c : Rat) :
    rho*w-z-(2*c*(rho*a-b)-c^2*h)
    = (rho*w-z)-2*c*(rho*a-b)+c^2*h := by grind

end WilsonCyclicTransfer
