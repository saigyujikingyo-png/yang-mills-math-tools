import Std
namespace MidpointCells
open Std Lean.Grind

theorem pair_average (x y m : Rat) :
  4*((x+y)/2-m)^2+(x-y)^2=2*(x-m)^2+2*(y-m)^2 := by grind

theorem pair_variance (x y : Rat) :
  (x-y)^2=x^2+y^2-2*x*y := by grind

theorem posterior_cauchy (a b p q : Rat) :
  (a^2*q+b^2*p)*(p+q)-(a+b)^2*p*q=(a*q-b*p)^2 := by grind

theorem mixed_box (a b x y : Rat) :
  (a+b)*(a*x^2+b*y^2)-(a*x+b*y)^2=a*b*(x-y)^2 := by grind

theorem bin_response (p z a : Rat) :
  (p*z^2-2*z*a)*p+a^2=(p*z-a)^2 := by grind

theorem scaled_remainder (p q r : Rat) :
  (r*(1-p)-(p-q))=(r*(1-q)-(1+r)*(p-q)) := by grind

theorem telescope (p t : Rat) :
  t*(1-p^2)-t*(1-p)=t*p*(1-p) := by grind

theorem lag_weight (x : Rat) :
  (1-x)*(1+x+x^2+x^3+x^4)=1-x^5 := by grind

theorem lag_floor (p e : Rat) :
  (5+e)*(1-p)-(1-p^4*(p-e*(1-p))) =
  (1-p)^2*(4+3*p+2*p^2+p^3+e*(1+p+p^2+p^3)) := by grind

theorem homogeneous_cost (p q : Rat) :
  p*(1-p)-(2*q-2*p*q-q*(1-q))=(p-q)-(p-q)^2 := by grind

theorem slope64 : (2:Rat)/66/(1-2/66)/2=1/64 := by decide +kernel
theorem log2_bound : (1:Rat)+7/10+49/200+343/6000>2 := by decide +kernel
end MidpointCells
