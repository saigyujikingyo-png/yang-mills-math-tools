import Std

namespace WilsonJointOmission
open Std Lean.Grind

theorem split_once (h0 h1 h2 : Rat) :
    2*(h0-h1) = (h0-h2)+(h0-2*h1+h2) := by grind

theorem same_source (w4 w5 a2 a3 b3 b4 : Rat) :
    (2*(b3-b4)-a2+a3-w4/16)
    + ((w4-2*b3+a2)-(w5-2*b4+a3)) = 15*w4/16-w5 := by grind

theorem inverse_rate_square (r k f s u : Rat) (hk : r*k=1) :
    r*f^2 - (2*u*f*s-k*u^2*s^2) = k*(r*f-u*s)^2 := by grind

theorem time_trial_omission (a b : Rat) :
    a^2-2*(a*b-b^2/2) = (a-b)^2 := by grind

theorem triangular_profile (g h a b : Rat) :
    (g*(a^2+2*(a/2)^2+2*(3*b/4)^2+2*(b/4)^2)
       +4*h*(a*(3*b/4)+(3*b/4)*(a/2)+(a/2)*(b/4)))
      = 3*g*a^2/2+5*g*b^2/4+5*h*a*b := by grind

theorem four_layers_schur (x : Rat) :
    1-6*x+10*x^2-4*x^3=(1-2*x)*(1-4*x+2*x^2) := by grind

theorem two_thirds_comparison (z : Rat) :
    3*(1+6*z+z^2)-2*(1+z)*(1+5*z)=(1-z)*(1+7*z) := by grind

theorem triangle_upper_comparison (z : Rat) :
    (1+z)*(1+5*z)-(1+6*z+z^2)=4*z^2 := by grind

theorem binary_sharp_profile :
    ((1+(3/5 : Rat))^4-(1-3/5)^4)/((1+3/5)^4+(1-3/5)^4)=255/257 := by decide +kernel

theorem true_bridge_exceeds_dictionary :
    (4101/4655 : Rat)-2*(163/273)/(1+(163/273)^2)=158604/235305595
    ∧ (158604/235305595 : Rat)>0 := by decide +kernel

theorem alternating_error (p : Rat) :
    ((1-5/2-p)*p)^2/2 = 9*p^2/8+3*p^3/2+p^4/2 := by grind

theorem cost_after_neighbor (g c energy l : Rat) :
    c^2*g - (c^2*g-2*c*energy+l) - c*energy = c*energy-l := by grind

theorem crossed_derivative_budget (a b : Rat) :
    a^2+b^2-2*a*b=(a-b)^2 := by grind

theorem conditional_variance_square (a b : Rat) :
    (a^2-b^2)-(a-b)^2=2*b*(a-b) := by grind

theorem quartic_constant :
    ((2*(9017/100000 : Rat)+11)^2>125) := by decide +kernel

theorem one_purity_constraint (x r : Rat) :
    (2*x+r)^2-(2*x^2+r^2)=2*x*(x+2*r) := by grind

theorem same_wave_affine (z u a b c d l k s w : Rat) :
    2*z*(2*(a-b-c+d)+l-(u*(1+s)+k)/2)-(z^2+1/4)*w =
    4*z*a-4*z*b-4*z*c+4*z*d+2*z*l-z*u*(1+s)-z*k-(z^2+1/4)*w := by grind

end WilsonJointOmission
