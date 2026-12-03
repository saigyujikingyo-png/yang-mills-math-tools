import Std
namespace AdjacentProduct
open Std Lean.Grind

theorem two_masks (p q u v : Rat) :
    1 - ((1-p)*(1-q)+(1-u)*(1-v))/2 =
    (p+q+u+v-p*q-u*v)/2 := by grind

theorem subtract_original (z s d : Rat) :
    (z-d)^2 = z^2 - d^2 - 2*(z-s)*d - 2*(s-d)*d := by grind

theorem riccati (r : Rat) :
    (4+r)^2-3*(4+r)-r^2-4 = 5*r := by grind

theorem complete (a b c x : Rat) :
    c*(a-2*x*b+c*x^2) = a*c-b^2+(b-c*x)^2 := by grind

theorem transverse (x y : Rat) :
    (2+x)*(2+y)-(4+5*(x+y)/2)^2/20 =
    16/5+(x+y)*(1-5*(x+y)/16)+x*y := by grind

theorem orientation_count : (4:Rat)/2*4*(16/5)=128/5 := by decide +kernel

theorem first_floor :
    (128:Rat)/(5*(4+6*2299188/1000000)^2)>8084212/100000000 := by decide +kernel

theorem first_union :
    (128:Rat)/(5*(4+6*2299188/1000000)^2*(1-(91/200)^2))>10194788/100000000 :=
  by decide +kernel

theorem second_floor :
    (128:Rat)/(5*(4+6*2510363/1000000)^2)>7045225/100000000 := by decide +kernel

theorem second_union :
    (128:Rat)/(5*(4+6*2510363/1000000)^2*(1-(91/200)^2))>8884549/100000000 :=
  by decide +kernel

theorem separate_costs : (5:Rat)/3-1/4=17/12 ∧ (17:Rat)/12>4/3 := by decide +kernel

theorem traceless (x : Rat) :
    (1+x^2)/2-x^2/3=1/2+x^2/6 := by grind

theorem two_planes : (4:Rat)/2*4*(4/2+1/6)=52/3 := by decide +kernel

theorem wall_floor :
    (52:Rat)/(3*(4+6*2299188/1000000)^2)>5473685/100000000 := by decide +kernel

theorem wall_union :
    (52:Rat)/(3*(4+6*2299188/1000000)^2*(1-(91/200)^2))>6902721/100000000 :=
  by decide +kernel

end AdjacentProduct
