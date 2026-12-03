import Std
namespace CutStability
open Std Lean.Grind

theorem split_tilt (x y z h : Rat) :
  (1-h)*x+y/12-((1+h)*z+y/24)=(1-h)*(x-z)+(y/24-2*h*z) := by grind

theorem trace_defect (r : Rat) :
  4*(r-1)*r^3-r^4+1-3*(r-1)^2*r^2 = 2*r^3-3*r^2+1 := by grind

theorem bound_square (x y a b : Rat) :
  (x^2+y^2)*(a^2+b^2)-(a*x+b*y)^2=(x*b-y*a)^2 := by grind

theorem centre (s y t z : Rat) :
  (1+s*y)*(1+t*z)-1=s*y+t*z+s*t*y*z := by grind

theorem angle (a b x y : Rat) :
  (a*x+b*y)^2+(b*x-a*y)^2=(a^2+b^2)*(x^2+y^2) := by grind

theorem norm_drop (x y : Rat) :
  x^2-y^2=(x-y)*(x+y) := by grind

theorem greedy_rate :
  (10:Rat)/18 < 3/5 ∧ (7:Rat)/18+3/5 < 1 ∧
  (1:Rat)/40-3/1000-1/100 > 1/100 := by decide +kernel

theorem multiplier (x y a b : Rat) :
  ((1+x)-a*x)*((1+y)-b*y)= (1+(1-a)*x)*(1+(1-b)*y) := by grind

theorem adjacent_det : (6:Rat)*6-(-1)*(-1)=35 := by decide +kernel

theorem two_node_gap (x y p : Rat) :
  p*x^2+(1-p)*y^2-(p*x+(1-p)*y)^2=p*(1-p)*(x-y)^2 := by grind

theorem odd_obstruction :
  ((11:Rat)*21^2-9)^3 > (11^3-9^3)*(21^3+1)^2 := by decide +kernel

theorem step_cost (x y : Rat) :
  (x-y)^2 = x^2-2*x*y+y^2 := by grind
end CutStability
