import Std
namespace StripContinuation
open Std Lean.Grind

/- Arithmetic only. No claim of formalized analytic or lattice arguments. -/

theorem sameVolume (a b r : Rat) :
   a*b+a*(2*r-b)-2*a*r=0 := by grind

theorem tiltCurve (x y z m u r : Rat) :
    x+y-2*z=(x-z+m*(u-r))+(y-z+m*((2*r-u)-r)) := by grind

theorem fourCircles (x y z w v : Rat) :
    (2*x-y)-(2*z-w)-(x+v-2*z)=(x-y)-(v-w) := by grind

theorem longBudget (s t r : Rat) :
    (s+t)+(r-s)+(r-t)=2*r := by grind

theorem complementary (x y a b : Rat) :
   (x-y)+(a-b)=(x-b)-(y-a) := by grind

theorem twoKls (s t z g : Rat) :
    (s-z-g)+(t-z+g)=s+t-2*z := by grind

theorem tiltedStep (m a b r g f : Rat) :
    (g-(r-2*b)*m)-(f-(r-2*(b+a))*m)=g-f-2*a*m := by grind

theorem adjacentCost (s t a b c : Rat) :
   (s-t-c)+(a-b-c)+2*c=(s-b)-(t-a) := by grind

theorem clippedMarginal (x y u v : Rat) :
    (x*v-u*y)=(x*(v-y)-y*(u-x)) := by grind

theorem likelihoodChange (p q x y z : Rat) :
    (p-q)*(x+y-z)=p*x+p*y-p*z-q*x-q*y+q*z := by grind

theorem transferShift (a b c d : Rat) :
  (a-b)*(c-d)+(a+b)*(c+d)=2*(a*c+b*d) := by grind

theorem alternatingGram (u v z : Rat) :
   (u+z)^2+(v-z)^2=u^2+v^2+2*z*(u-v)+2*z^2 := by grind

theorem halfDifference (p q x y : Rat) :
   (p+q)*(p*x-q*y)-(p-q)*(p*x+q*y)=2*p*q*(x-y) := by grind

theorem conditional (r u v : Rat) :
   (1+r)*u-(1-r)*v-r*((1+r)*u+(1-r)*v)=(1-r^2)*(u-v) := by grind

theorem minimumWeight (z : Rat) :
   (1-z)*(1+z)=1-z^2 := by grind

theorem binaryLoss (p : Rat) :
   (1+p)*(1-p)^2+(1-p)*(1+p)^2=2*(1-p^2) := by grind

theorem covariance (x y z : Rat) :
   x*(y-z)-z*(y-z)=x*y-x*z-y*z+z^2 := by grind

theorem slope (a b c : Rat) :
   (a-b)^2-(c-b)^2=(a-c)*(a+c-2*b) := by grind

theorem dualProjection (u v g : Rat) :
   2*(u-g)*(v-g)=2*u*v-2*g*(u+v)+2*g^2 := by grind

theorem shiftHalf (z h : Rat) :
    (z+h)^2+(z-h)^2=2*(z^2+h^2) := by grind

theorem massOfAngles (p u v : Rat) :
   p*u^2+(1-p)*v^2-(p*u+(1-p)*v)^2=p*(1-p)*(u-v)^2 := by grind

theorem equalSteps (g w r n : Rat) :
    n*(2*w+r+(2*g-r))=2*n*(w+g) := by grind

theorem factorDyadic : (2:Nat)*81*3<511 := by decide

theorem entropySlope : (14:Nat)*2*13>15*3*8 := by decide

theorem bottleneck : (26:Nat)*22<96*7 := by decide

theorem stripConstant : (2:Nat)^20=16*2*32768 := by decide

theorem mixOrdinary : (9:Nat)*4*128*4*4<2^17 := by decide

theorem shellSum : (16:Nat)+2*16=48 := by decide

theorem positiveRatio (a x y : Rat) (h : x=a*y) :
    1-a=(1-x)+a*(y-1) := by grind

theorem oppositeRatio (a x y : Rat) (h : y=a*x) :
    1-a=(1-y)+a*(x-1) := by grind

theorem shiftOfWidth (t e f w d : Rat) :
    -(t-2*(w+d))*e-d*(e+f)=-(t-2*w)*e-d*(f-e) := by grind

theorem survival (a b c d : Rat) :
    (a-b)^2*c+(c-d)^2*b=c*a^2-2*c*a*b+c*b^2+b*c^2-2*b*c*d+b*d^2 := by grind

theorem chargeCancel (R t w x y : Rat) :
    (R-t)*(y-x)-(R-2*w)*(y-x)=-(t-2*w)*(y-x) := by grind

theorem flow3 (h k a b x y z : Rat) :
    h*(x-a*y)+k*(y-b*z)=h*x+(k-a*h)*y-b*k*z := by grind

theorem pathCost (p q r u v : Rat) :
    p-(q+r)+(u-v)=p-q-r+u-v := by grind

theorem pressureSplit (a b c d e : Rat) :
    a+b-2*c=(a-c-d)+(b-c-e)+d+e := by grind

end StripContinuation
