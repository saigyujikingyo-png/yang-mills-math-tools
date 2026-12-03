import Std
namespace RitzFrame
open Std Lean.Grind
set_option maxHeartbeats 2000000

theorem squareShift (x t u : Rat) :
    (x - t*u)^2 - (x^2 + t^2*u^2) = -2*t*x*u := by grind

theorem dividedDifference (s t : Rat) :
    (s-t)*(s^3+s^2*t+s*t^2+t^3) = s^4-t^4 := by grind

theorem determinantPair (a b x y : Rat) :
    (a+b)*(a*x^2+b*y^2)-(a*x+b*y)^2 = a*b*(x-y)^2 := by grind

theorem tiltTwo (a b x y p q : Rat) :
    (a+b)*(a*x*p+b*y*q)-(a*x+b*y)*(a*p+b*q) = a*b*(x-y)*(p-q) := by grind

theorem normResidual (y r : Rat) :
    2*y*(y-r)+r^2-y^2=(y-r)^2 := by grind

theorem smallNegative (y r : Rat) :
    4*y*(y-r)+r^2=(2*y-r)^2 := by grind

theorem coneSquare (u t c : Rat) :
    (1-t)^2*c - u*t = c-(2*c+u)*t+c*t^2 := by grind

theorem twoSteps (s : Rat) :
    (1-s^2)^2-4*s*(1-s)^2=(1-s)^4 := by grind

theorem threeSteps (s : Rat) :
    (1-s^3)^2-9*s^2*(1-s)^2=(1-s)^4*(1+4*s+s^2) := by grind

theorem multiplier (t : Rat) :
    (1+t)^2=(1-t)^2+4*t := by grind

theorem coneRoot (y k c j : Rat) :
    (2*y-k)^2-(k^2+4*k*c*j) = 4*(y^2-k*y-k*c*j) := by grind

theorem energySquare (w z t : Rat) :
    (1-t)^2*w^2-2*(1-t)*w*z+z^2=((1-t)*w-z)^2 := by grind

theorem prefixFour (t : Rat) :
    (1-t)*(1+t+t^2+t^3)=1-t^4 := by grind

theorem signedFourth (t : Rat) :
    (1-t)*(1+t+4*t^3) = 1-t^2*(2*t-1)^2 := by grind

theorem contactPower (x : Rat) :
    1-(1-x)^3 = x*(3-3*x+x^2) := by grind

theorem stagger (s q : Rat) :
    (1-s*q)*(1+s*q+(s*q)^2+(s*q)^3)=1-(s*q)^4 := by grind

theorem gramCross (x y u v : Rat) :
    (x^2+y^2)*(u^2+v^2)-(x*u+y*v)^2=(x*v-y*u)^2 := by grind

theorem reverseNorm (s : Rat) :
    4-(4*s-1)^2*(1-s)-3 = s*(4*s-3)^2 := by grind

theorem coneCancel (c a b d g r : Rat) :
    g+(c*((a+r)-2*(b+r)+(d+r))-g)=c*(a-2*b+d) := by grind

theorem complementary (c t u : Rat) :
    u*(1-t)+c*(1-t)^2-(c*(1-t)^2-t*u)=u := by grind

theorem projectionRemainder (x p t : Rat) :
    x-(1-t)*(2*p*x-(1-t)*p^2*x)=x*(1-(1-t)*p)^2 := by grind

theorem commonResidual (a b r : Rat) :
    a*r^2+b*r^2=(a+b)*r^2 := by grind

theorem secondChebyshev (t : Rat) :
    (1-t)*(16*t^2-12*t+1)^2+t*(16*t^2-20*t+5)^2=1 := by grind

theorem mOneFactor (t : Rat) :
    1-(4*t-1)*(4*t-1) = 8*t*(1-2*t) := by grind

theorem jointSchur (x y c h v : Rat) :
    h*(x^2*c-2*x*v*y+h*y^2)=x^2*(h*c-v^2)+(h*y-v*x)^2 := by grind

theorem fixedFit (x a u : Rat) :
    a*(2*x*u-x^2*a)=u^2-(a*x-u)^2 := by grind

theorem signedReadout (x y a b c d : Rat) :
    2*x*(3*a-2*b)-x^2*(3*c-2*d) - y =
      3*(2*x*a-x^2*c-y)-2*(2*x*b-x^2*d-y) := by grind

theorem twoPrices (s : Rat) :
    s*(1-s+s^2)-s^2=s*(1-s)^2 := by grind

end RitzFrame
