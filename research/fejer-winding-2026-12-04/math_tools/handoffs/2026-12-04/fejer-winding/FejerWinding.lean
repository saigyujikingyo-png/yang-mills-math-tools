import Std

namespace FejerWinding
open Std Lean.Grind

theorem completeVariance : (1/36 : Rat)^2+2/36*(2/9)^2=41/11664 := by grind
theorem relativeBound : (41/11664 : Rat)/(4*236)=41/11010816 := by grind
theorem gain : (41/11010816 : Rat)*2239488=492/59 := by grind
theorem reciprocalBudget (u : Rat) :
  15040-(18944*u^4+7936*u^3+24832*u^2-640*u+6976)=
  128*(1-2*u)*(74*u^3+68*u^2+131*u+63) := by grind
theorem radialAll (u : Rat) :
  16*u+8*(1-2*u)^2+24+64*u+64*u^2=32+48*u+96*u^2 := by grind
theorem radialShared (u : Rat) :
  8*u+4*(1-2*u)^2+4=8-8*u+16*u^2 := by grind
theorem nSufficient : (7166^2 : Rat)*41 >= 12*15040*11664 := by grind
theorem nNecessaryForBudget : (7165^2 : Rat)*41 < 12*15040*11664 := by grind
theorem originalN : (13439^2 : Rat)*41 >= 12*52900*11664 := by grind
theorem fourthBound : ((11/2 : Rat)/(1957/720))^8*(11/3)^3 < 118^2 := by grind
theorem secondBound : ((7/2 : Rat)/(1957/720))^4*(7/3)^3 < 6^2 := by grind
theorem thirdBound : ((9/2 : Rat)/(1957/720))^6*3^3 < 24^2 := by grind
theorem chebyshevResidual (x : Rat) :
  (1+x)*(6724*x-6624*x^2+5824*x^3-3584*x^4+1024*x^5)=
  2*x*(3363-(1-50*x+400*x^2-1120*x^3+1280*x^4-512*x^5)) := by grind
theorem endpointClamp (x : Rat) : x*(1+x)^2-4*x^2=x*(1-x)^2 := by grind
theorem nonadditiveConstant : (2*(1+2)^2+2*3^2 : Rat)=36 := by grind
theorem rootUpper : (234862/100000000 : Rat)^2 > 5516/1000000000 := by grind

end FejerWinding
