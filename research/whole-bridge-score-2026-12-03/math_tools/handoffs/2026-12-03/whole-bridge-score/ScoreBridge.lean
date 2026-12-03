import Std
namespace ScoreBridge
open Std Lean.Grind

theorem tent_cost (s g w h : Rat) :
    g*s + 2*h*(s-w) = g*w + (s-w)*(g+2*h) := by grind

theorem split_plus (x : Rat) :
    1+x^2-2*x=(1-x)^2 := by grind

theorem split_minus (x : Rat) :
    1+x^2+2*x=(1+x)^2 := by grind

theorem square_arm (a b : Rat) :
    (a+b)^2=(a-b)^2+4*a*b := by grind

theorem projection_test (v f : Rat) :
    2*f*v-v^2=f^2-(f-v)^2 := by grind

theorem interval_bound (n u r q : Rat) :
    n^2-2*(n^2-n^2*(n-1)*u/2)+n*q+n*(n-1)*(1+r)
      = n^2*(n-1)*u + n*(q-1) + n*(n-1)*r := by grind

theorem second_moment (M t : Rat) :
    (2+2*M)*t^2 - 8 + 2+2*M = (2+2*M)*(1+t^2)-8 := by grind

theorem cancel_linear (n s : Rat) :
    (4-6*n*s)*(2+3*n*s)-8 = -18*n^2*s^2 := by grind

theorem curvature (z : Rat) :
    1-(1-3*z/2)^2-3*z*(1-3*z/2)-3*z^2/2=3*z^2/4 := by grind

theorem lower_four :
    (1:Rat)/2 * (15/16)^8 > 29835973/100000000 := by decide +kernel

theorem lower_six :
    (3:Rat)/5 * (15/16)^12 > 27657095/100000000 := by decide +kernel

theorem circle :
    (4:Rat)*3*(1/3)^6/(1+2*(1/3)^6) = 12/731 := by decide +kernel

end ScoreBridge
