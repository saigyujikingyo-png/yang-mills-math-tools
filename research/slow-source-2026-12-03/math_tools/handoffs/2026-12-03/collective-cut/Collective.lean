import Std
namespace Collective
open Std Lean.Grind

theorem rank (r : Rat) :
  4*(r-1)*r^3-r^4+1 = 3*r^4-4*r^3+1 := by grind

theorem ratio (r p b : Rat) :
  (b*(1-r^2)-p*r)+p*r=b*(1-r^2) := by grind

theorem score (a b l : Rat) :
  (l+1)^2-a^2-(1-b^2)=l*(l+2)-(a+b)*(a-b) := by grind

theorem contact (d p B : Rat) (h : B*d=3*d+p) :
  p+d-B*d = -2*d := by grind

theorem soft (d : Rat) :
  2*(1-d)^2*(d+6*d^2) - (1-(1-d)^2) =
    d^2*((1-2*d)*(9-6*d)+2*d) := by grind

theorem wedge (a b x y : Rat) :
  (a^2+b^2)*(x^2+y^2)-(a*x+b*y)^2=(a*y-b*x)^2 := by grind

theorem wedge_weight (a b x y : Rat) :
  (a+b)*(a*x^2+b*y^2)-(a*x+b*y)^2=a*b*(x-y)^2 := by grind

theorem scalar_shift (r c t : Rat) :
  2*(r*(1-t)/2-c)+(2*t)*r=r+r*t-2*c := by grind

theorem powers : (7:Rat)/20*3-2/100=103/100 := by decide +kernel

theorem score_scale : (1:Rat)/40-2/100=1/200 := by decide +kernel
end Collective
