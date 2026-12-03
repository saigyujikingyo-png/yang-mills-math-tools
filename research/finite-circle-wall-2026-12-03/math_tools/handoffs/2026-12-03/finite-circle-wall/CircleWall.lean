import Std
namespace CircleWall
open Std Lean.Grind

theorem pair_factor (q : Rat) :
    (1+q^2)^2-4*q^2=(1-q^2)^2 := by grind

theorem good_short : (1:Rat)-(8/17)^2=225/289 := by decide +kernel

theorem clipped_left (j l : Rat) :
    j - (j-l) = l := by grind

theorem clipped_right (j l : Rat) :
    l - (j-l) = 2*l-j := by grind

theorem prediction_subtraction (j l u : Rat) :
    2*j*l*u^2-j*l*u^2=j*l*u^2 := by grind

theorem heat_difference (u v : Rat) :
    (u-v)^2=u^2-2*u*v+v^2 := by grind

theorem counter_identity (v : Rat) :
    (1+v^2)*1 - 1 = v^2 := by grind

theorem chord_step (r x : Rat) :
    2*(2*r+12*x)/6+x=2*r/3+5*x := by grind

theorem bulk_estimate :
    let r := (177263/6561000:Rat)
    6-6/1000-2*r^2-(2*r+3/1000)^2>43/250+250/43 := by decide +kernel

theorem square_path (a b : Rat) :
    (a-b)^2 = a^2+b^2-2*a*b := by grind

theorem geometric_root (r : Rat) (hr : r^2-6*r+1=0) :
    6*r=1+r^2 := by grind

theorem odd_gain : (2:Rat)*(1-43/250)^2>1 := by decide +kernel

theorem even_gain : (1-(43/250:Rat)^2)^2/3>43/250 := by decide +kernel

end CircleWall
