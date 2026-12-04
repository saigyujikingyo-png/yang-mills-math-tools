import Std
namespace TraceShift
open Std Lean.Grind
theorem angularCoeff : ((5+2 : Rat)*(4+2))/5=42/5 := by grind
theorem errorFactor (r R : Rat) : (r^2 + R^2/12)*12=12*r^2+R^2 := by grind
theorem radialSecond (p e m : Rat) (h : p=e^2-m^2) :
  p+3*e^2=4*e^2-m^2 := by grind
theorem shiftTest (c d : Rat) : c^2-(d-c)^2=2*c*d-d^2 := by grind
theorem phasePrice (x y a : Rat) : a*(x-y)^2=a*x^2-2*a*x*y+a*y^2 := by grind
end TraceShift
