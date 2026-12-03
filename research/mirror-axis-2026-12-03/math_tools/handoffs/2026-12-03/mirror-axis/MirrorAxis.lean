import Std
namespace MirrorAxis
open Std Lean.Grind

theorem posteriorCost (x y z w : Rat) :
  x*z-y*w = (x-y)*z+y*(z-w) := by grind

theorem quadrature (x y : Rat) : (x+y)^2-x^2-y^2 = 2*x*y := by grind

theorem fold (x u v y : Rat) :
  (x-u)*(v-y)-(x-v)*(u-y)=(v-u)*(x-y) := by grind

theorem matchedArm (x y z : Rat) :
  (x-z)^2-(x-y)^2=(y-z)^2+2*(x-y)*(y-z) := by grind

theorem kernelRight (r u v : Rat) :
  r*(r*u+v)-(r*v+u)=(r^2-1)*u := by grind

theorem kernelLeft (r u v : Rat) :
  (r*u+v)-r*(r*v+u)=-(r^2-1)*v := by grind

theorem signedDelay (x y t : Rat) :
  (1-x)*t+(x-y)*t=(1-y)*t := by grind

theorem coneRemainder (r : Rat) :
  39*(42+8*r-13*r^2) + (13*r-4)^2*3 = 1686 := by grind

theorem abelIdentity (b l : Rat) :
  (1-b*l)^2-(b-l)^2=(1-l^2)*(1-b^2) := by grind

theorem peakDifference (n b q : Rat) :
  n-(n+1)*b*q=(n-(n+1)*b*b)+(n+1)*b*(b-q) := by grind

theorem signDet (u v : Rat) :
  2*(u^2+v^2)-(u+v)^2=(u-v)^2 := by grind

theorem twoLayers (b c a d z : Rat) :
 (b+a)*(c+d)-z^2 = b*d+(a*d-z^2)+c*(a+b) := by grind

theorem gramLoss : 2*(216+163940+1)=328314 := by decide
theorem externalEdges : 3*(12*6-6*4)=144 := by decide
theorem layerOne : 2*12*35+90*12+(2*65536+2)*18=2361252 := by decide
theorem layerTwo : 2361252+2*144*41+90*144+(2*524288+2)*21=24406158 := by decide
theorem seamNet : 25000000-24406158-12=593830 := by decide
theorem foldedBound : 32*29^6<270^2*8^6 := by decide
theorem oldWall : 3168*1000000<189*2^24 := by decide
theorem freeGram : 54*12*144*24^2*4=214990848 := by decide
end MirrorAxis
