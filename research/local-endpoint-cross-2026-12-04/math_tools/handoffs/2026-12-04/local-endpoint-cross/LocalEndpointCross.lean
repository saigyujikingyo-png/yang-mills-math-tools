import Std

namespace LocalEndpointCross
open Std Lean.Grind

theorem sourceFork (a b : Rat) :
  ((a+b)/2)^2-a*b=((a-b)/2)^2 := by grind
theorem sourceShrink (t a v : Rat) :
  a-2*t*a+t^2*(a+v)=(1-t)^2*a+t^2*v := by grind
theorem readerShrink (s u w : Rat) :
  (1-s)^2*(u-w)+s^2*w=(1-s)^2*u+(2*s-1)*w := by grind
theorem readerGain (v b w : Rat) :
  (v-b)^2-(v-b-w)^2=2*(v-b)*w-w^2 := by grind
theorem twoCorrections (s t f r z y : Rat) :
  f*r-s*t*y*z=f*(r-s*z)+s*(f-t*y)*z := by grind
theorem centeredGram (z h : Rat) : 2*z-h=2*(z-h/2) := by grind
theorem endpointFee (p f₁ f₂ g₁ g₂ : Rat) :
  p*f₁*g₁+(1-p)*f₂*g₂-(p*f₁+(1-p)*f₂)*(p*g₁+(1-p)*g₂)=
  p*(1-p)*(f₁-f₂)*(g₁-g₂) := by grind
theorem squareForkCounter : ((3*(-1)+(-1)*3)/2 : Rat) = -3 := by grind
theorem independentForkCounter : (((3-1)/2)*((3-1)/2) : Rat) = 1 := by grind
theorem fourWaveBound : ((1+44+256)/256*2*8 : Rat)=301/16 := by grind
theorem farFour : (32*(301/16)*12*(42/100)^24 : Rat)<655784/100000000000 := by grind
theorem targetReserve : (1344216/100000000000+655784/100000000000 : Rat)=2/100000 := by grind
theorem sixFar : (32*35*18*(256/1000)^32 : Rat)<3/1000000000000000 := by grind
theorem singleDifference (x : Rat) :
  (x-44*x^2+256*x^3)*(1-x)=x-45*x^2+300*x^3-256*x^4 := by grind

end LocalEndpointCross
