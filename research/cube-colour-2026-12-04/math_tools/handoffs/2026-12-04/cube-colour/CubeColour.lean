import Std

namespace CubeColour
open Std Lean.Grind

theorem productVariance (m n v w : Rat) :
    (m^2+v)*(n^2+w)-(m*n)^2 = v*w+m^2*w+n^2*v := by grind
theorem sameWord (u t v w : Rat) :
    (1-u)*(1-t)-(1-v)*(1-w) = u*t-v*w-(u+t-v-w) := by grind
theorem mixedFlip (u t : Rat) :
    (1+u)*(1+t)-(1+u)*(1-t)-(1-u)*(1+t)+(1-u)*(1-t)=(2*u)*(2*t) := by grind
theorem fieldBound (b : Rat) :
    108*b^2-(4+6*b)*(3+12*b)=(b-2)*(36*b+6) := by grind
theorem deficitBound (b : Rat) :
    16*b-2-15*b=b-2 := by grind
theorem costCross (w x y : Rat) :
    y-4*x+4*w = y+(-2)*x+(-2)*x+(-2)^2*w := by grind
theorem cstar (x y z : Rat) :
    256*(x/256-11*y/64+z)=x-44*y+256*z := by grind
theorem scalarShare : (36*64^2+2*15^2*1296)*2654208=43*236*1296*36*64^2 := by decide
theorem nineFold : 559872*43*128=1161*2654208 := by decide
theorem momentCap : (11*720)^8*11^3 < 118^2*(2*1957)^8*3^3 := by decide
theorem traceTerms (s t : Rat) : ((1+s)/2)*t+s*((1+t)/2)=(s+t)/2+s*t := by grind
theorem oldPrediction (x y : Rat) : (x/4+y/8)-(x/8+y/4)/2=3*x/16 := by grind

end CubeColour
