import Std
namespace StarDeletion
open Std Lean.Grind

theorem octa_pair (x y : Rat) :
  2*(x^2+y^2) - (x-y)^2 = (x+y)^2 := by grind

theorem cube_split (x y z : Rat) :
  115*x+12*y-121*z = 115*(x-z)+6*(2*y-z) := by grind

theorem variance_deficit (r : Rat) :
  36-r^2-6*(6-r) = r*(6-r) := by grind

theorem reflected_product (s x y : Rat) :
  (1+s*x)*(1+s*y) = 1+s*(x+y)+s^2*x*y := by grind

theorem cauchy_pair (x y a b : Rat) :
  (x^2+y^2)*(a^2+b^2)-(x*a+y*b)^2 = (x*b-y*a)^2 := by grind

theorem monotone_ratio (j k l : Rat) :
  k*(j+l+2)-j*(k+l+2) = (k-j)*(l+2) := by grind

theorem odd_pair (j k : Rat) :
  k*(j+3)-j*(k+3) = 3*(k-j) := by grind

theorem thermal_floor (x y n : Rat) :
  x^2*(y+n)-y^2*(x+n) = (x-y)*(x*y+n*(x+y)) := by grind

theorem positive_part (x y : Rat) :
  (x+y)^2-4*x*y=(x-y)^2 := by grind

theorem signed_cost (u w n : Rat) :
  (2*w+n)*u-w*(w+u)=(w+n)*u-w^2 := by grind

theorem cube_budget :
  (24:Rat)^9*(10/9)^36*(5/2)^6 < 2863*10^13 := by decide +kernel
end StarDeletion
