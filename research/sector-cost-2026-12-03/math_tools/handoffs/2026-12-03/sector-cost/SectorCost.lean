import Std
namespace SectorCost
open Std Lean.Grind
set_option maxHeartbeats 2000000

theorem realScale (n h k t : Rat) :
    k*(n+2*t*h-t^2*k)+(h-t*k)^2=k*n+h^2 := by grind

theorem commonZero (n h t k : Rat) (e : h=t*k) :
    n+2*t*h-t^2*k=n+t^2*k := by grind

theorem tangent (n h k s t : Rat) :
    n+2*s*h-s^2*k=(n+2*t*h-t^2*k)+2*(s-t)*(h-t*k)-(s-t)^2*k := by grind

theorem slopes (a b : Rat) : (-b)*a+a*b=0 := by grind

theorem oldRemainder (w y p q t : Rat) :
    p^2+2*t*(w*y-p*q)-t^2*(y^2-q^2)=2*t*w*y-t^2*y^2+(p-t*q)^2 := by grind

theorem fixedOld (u x : Rat) :
    2*x*u-x^2+(u-x)^2=u^2 := by grind

theorem costly (n eta a c g : Rat) :
    c-g*n+g*eta*a=c+g*(eta*a-n) := by grind

theorem zeroFails (x y : Rat) :
    x^2*x^2+(x*y)^2=x^2*(x^2+y^2) := by grind

theorem pauli (x y : Rat) :
    (x^2-y^2)^2+(2*x*y)^2=(x^2+y^2)^2 := by grind

theorem directTwo (u : Rat) :
    3*(1-u)/16+(u/2+(1-u)/8)^2-3/16=(u/2+(1-u)/8-1/4)^2 := by grind

theorem coneSquare (c g u : Rat) :
    (c*u+g)^2-4*c*g*u=(c*u-g)^2 := by grind

theorem commonBound (t B r g c a x : Rat) (e : B*t=r*g) :
    2*t*r*x-B*t^2-t*r*c*a=t*r*(2*x-g-c*a) := by grind

theorem multiplyError (x s r e : Rat) (h : r*x=x-e) :
    r*x*s=x*s-e*s := by grind

theorem correction (s b : Rat) :
    1-(1-s)*b=(1-b)+s*b := by grind

theorem spanNorm (x y : Rat) :
    2*(x^2+y^2)-(x+y)^2=(x-y)^2 := by grind

theorem neumann (x : Rat) :
    (1-x)*(1+x+x^2+x^3)=1-x^4 := by grind

theorem fourPositions (z : Rat) :
    (1-z)^2*(1-z/4)=1-9*z/4+3*z^2/2-z^3/4 := by grind

theorem cancelLog (a b : Rat) :
    a-9*(a+b)/4+3*(a+2*b)/2-(a+3*b)/4=0 := by grind

theorem cancelQuadratic (a : Rat) :
    a-9*(4*a)/4+3*(16*a)/2-64*a/4=0 := by grind

theorem fourVariation : (1:Rat)+9/4+3/2+1/4=5 := by grind

theorem transferPower (q z w : Rat) :
    (1-q*z)^2*w=w-2*q*z*w+q^2*z^2*w := by grind

theorem scaleCross (x y z : Rat) :
    x-2*y+z=(x-y)-(y-z) := by grind

theorem signedTail (x y a : Rat) :
    (x+a*y)-(x-a*y)=2*a*y := by grind

theorem momentExample : ((1:Rat)-1/4)^2*(1-1/16)=135/256 := by grind

theorem coneCharge (x y : Rat) :
    16*x^2+y^2=15*x^2+(x^2+y^2) := by grind

theorem priceExample : (1:Rat)+15/8=23/8 := by grind

theorem poisson (r x y : Rat) :
    (1-2*r*y+r^2)-(1-2*r*x+r^2)=2*r*(x-y) := by grind

theorem pairWeight (u v a b : Rat) :
    (u-v)*(a-b)=u*a+v*b-u*b-v*a := by grind

theorem costGain (x y k r : Rat) :
    (k^2*x)*(r^2*y)=(k*r)^2*(x*y) := by grind

theorem traceBudget : (48:Rat)*6=288 := by grind

theorem noOrthogonalSum (x y : Rat) :
    (x+y)^2-x^2-y^2=2*x*y := by grind

theorem eigenSign (s t : Rat) :
    s^3-t^3=(s-t)*(s^2+s*t+t^2) := by grind
end SectorCost
