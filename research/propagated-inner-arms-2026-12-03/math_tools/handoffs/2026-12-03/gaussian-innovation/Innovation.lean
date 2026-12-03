import Std
namespace Innovation
open Std Lean.Grind

theorem two_half (x a : Rat) :
  2*a*(1-x^2)-4*a*x*(1-x)=2*a*(1-x)^2 := by grind

theorem common_mask (p q : Rat) :
  p*(1-q)+q*(1-p)=(p-q)^2+p*(1-p)+q*(1-q) := by grind

theorem projection (a b t : Rat) :
  a^2-(2*t*a*b-t^2*b^2)=(a-t*b)^2 := by grind

theorem pair (p : Rat) :
  (1-2*p)*(1-(1-2*p))=2*p-4*p^2 := by grind

theorem tail_cost (p e : Rat) :
  1-((1-p)*(1-2*e))^2=p*(2-p)+4*(1-p)^2*e*(1-e) := by grind

theorem turn (k l u : Rat) :
  l*(k+l+2*u)-(k+l^2+2*u^2)=l*(k+2*u)-k-2*u^2 := by grind

theorem cap (k u : Rat) :
  (k+2*u)-2*(k+2*u^2)=2*u-4*u^2-k := by grind

theorem ratio (s t : Rat) :
  (s+2*t)+2*(s-t)=3*s := by grind

theorem claim (u : Rat) (h : u=4/5) :
  1849*(7+2*u^2)=207*(7+2*u)^2 := by subst u; decide +kernel

theorem label (u : Rat) (h : u=4/5) :
  175*2*(7-u^2)=106*3*7 := by subst u; decide +kernel
end Innovation
