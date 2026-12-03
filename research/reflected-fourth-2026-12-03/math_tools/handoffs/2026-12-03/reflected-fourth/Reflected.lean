import Std
namespace ReflectedFourth
open Std Lean.Grind

theorem dual_square (a l t v : Rat) :
    4*a*(a*v^2-(l-t)*v)+(l-t)^2=(2*a*v-(l-t))^2 := by grind

theorem split_cost (d e s x : Rat) :
    d*x+e*(s-x)=e*s+(d-e)*x := by grind

theorem trade (d e s x a k l : Rat) :
    l-a*(1+(k-1)*(s-x))-e*s-(d-e)*x =
    l-a-d*x-(e+a*(k-1))*(s-x) := by grind

theorem split_axes (a b u : Rat) :
    2*((a+u)^4+(b+u)^4+(-a-b+u)^4) =
    6*u^4+12*u^2*(a^2+b^2+(-a-b)^2)+24*u*a*b*(-a-b)+(a^2+b^2+(-a-b)^2)^2 := by grind

theorem mixed_example : (3:Rat)^4/3-(1+12+6)=8 := by decide +kernel

theorem short_gain (x : Rat) :
    x^2*(3/2+x)^2/2=9*x^2/8+3*x^3/2+x^4/2 := by grind

theorem short_tangent (x a : Rat) :
    (x^2*(3/2+x)^2-a^2*(3/2+a)^2)/2 -
      (x-a)*(9*a/4+9*a^2/2+2*a^3) =
    (x-a)^2*(9/8+3*(x+2*a)/2+(x^2+2*x*a+3*a^2)/2) := by grind

theorem norm_tangent (w t : Rat) : w^2-(2*t*w-t^2)=(w-t)^2 := by grind

theorem projector (b c a : Rat) : (a-b)^2-(a-c)^2=(c-b)*(2*a-b-c) := by grind

theorem paired_lags (x n : Rat) : n-(n-1)*x=1+(n-1)*(1-x) := by grind

theorem remove_all_offdiag :
    (10*(-3/4:Rat)+9*(-3/4:Rat)^2+8*(-3/4:Rat)^3+7*(-3/4:Rat)^4+
    6*(-3/4:Rat)^5+5*(-3/4:Rat)^6+4*(-3/4:Rat)^7+
    3*(-3/4:Rat)^8+2*(-3/4:Rat)^9+(-3/4:Rat)^10)/55 = -4675647/57671680 :=
  by decide +kernel

theorem upper_tenth : (31622777:Rat)^2/10^16>1/10 := by decide +kernel

theorem outer_six :
    (875:Rat)/1000 - 10145/1000000 -
    (1155126/1000000+10145/1000000*(10871/100-1))*162313/1000000 > 1/2 :=
  by decide +kernel

theorem outer_four :
    (61904:Rat)/100000 - 7535/1000000 -
    (338806/1000000+7535/1000000*(4936/100-1))*41986/100000 > 31622777/100000000 :=
  by decide +kernel

theorem outer_four_second :
    (61904:Rat)/100000-7535/1000000-703264/1000000*41986/100000>31622777/100000000 :=
  by decide +kernel

theorem outer_six_second :
    (875:Rat)/1000-10145/1000000-1678937/1000000*162313/1000000>1/2 :=
  by decide +kernel

end ReflectedFourth
