import Std
namespace SameBridge
open Std Lean.Grind
theorem rareEndpoint (r : Rat) : 2*(1-r)^2-r=(1-2*r)*(2-r) := by grind
theorem residualSquare (m f : Rat) : (m-f)^2=m^2-2*m*f+f^2 := by grind
theorem schur2 (a b c d t u : Rat) :
  a*(b*u-d*t)+b*(c*t-a*u)+(a*d-b*c)*t=0 := by grind
theorem schur2Second (a b c d t u : Rat) :
  c*(b*u-d*t)+d*(c*t-a*u)+(a*d-b*c)*u=0 := by grind
theorem netCost (v h t : Rat) : v^2-(v-t*h)^2=2*t*v*h-t^2*h^2 := by grind
theorem thinCoefficient : (17/16 : Rat)+3/8=23/16 := by grind
theorem disturbance (a b x y : Rat) :
  (a+x)*(b+y)-a*b=x*b+a*y+x*y := by grind
end SameBridge
