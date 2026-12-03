import Std
namespace TranslatedWalls
open Std Lean.Grind

theorem log_cost :
    ((1:Rat)+4/3*(22/7)^2)/3 < 19/4 := by decide +kernel

theorem root_bounds : (99/70:Rat)^2 > 2 ∧ (4261/1000:Rat)^2 > 490/27 ∧
    (12:Rat)+8*(99/70)<70/3 := by decide +kernel

theorem alignment :
    ((3*(99/70:Rat)+4261/1000)^2+19/4*(70/3)/16)/2<40 := by decide +kernel

theorem young_slack (x y t : Rat) :
    t*(t*y^2)+(t+1)*x^2-t*(2*x*y+x^2)=(x-t*y)^2 := by grind

theorem energy_fee (d : Rat) :
    (d+1)^2-(d+2)*d=1 := by grind

theorem chord :
    (3:Rat)/(4*99)<76/10000 ∧ (12:Rat)*(76/100)*(161/4)=9177/25 := by decide +kernel

theorem uniform_margin (n : Rat) (h : n ≥ 24) :
    4*(400*(n-2)-9177/25*(n-1))≥n-2 ∧
    4*(385*(n-2)-9177/25*(n-1))≥n-2 := by grind

theorem projection_loss (s d w : Rat) (h : w+d^2 ≤ 2*s*d) :
    w ≤ s^2 := by
  have hp : 0 ≤ (s-d)^2 := OrderedRing.sq_nonneg
  have eq : (s-d)^2 = s^2+d^2-2*s*d := by grind
  grind

theorem projection_norm (s d : Rat) (hq : d^2 ≤ 2*s*d) :
    d^2 ≤ 4*s^2 := by
  have h : 0 ≤ (d-2*s)^2 := OrderedRing.sq_nonneg
  have eq : (d-2*s)^2 = d^2+4*s^2-2*(2*s*d) := by grind
  grind

theorem harmonic_pair (a b u v : Rat) :
   (a+b)*(a*u^2+b*v^2)-(a*u+b*v)^2=a*b*(u-v)^2 := by grind

theorem pinning :
   (4:Rat)*1999/(1+1999)^2 = 1999/1000000 := by decide +kernel

theorem union_cost (c s : Rat) :
   4*c*s-(c+s)^2= -(c-s)^2 := by grind

theorem staple (u v : Rat) :
   (u+v)^2+(u-v)^2=2*u^2+2*v^2 := by grind

theorem bare_small :
   let b : Rat := 2299188/1000000
   3/((4+6*b)*(3+12*b))/64>86110686/1000000000000 := by decide +kernel

theorem bare_large :
   let b : Rat := 2299188/1000000
   4/3*(3/((4+6*b)*(3+12*b)))/216>34019036/1000000000000 := by decide +kernel

end TranslatedWalls
