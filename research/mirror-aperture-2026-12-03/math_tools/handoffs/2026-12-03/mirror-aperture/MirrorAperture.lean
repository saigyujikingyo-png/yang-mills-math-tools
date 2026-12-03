import Std

namespace MirrorAperture
open Std Lean.Grind

theorem thetaNorm (a b c d : Rat) :
    (a*c+b*d)^2+(a*d-b*c)^2=(a^2+b^2)*(c^2+d^2) := by grind

theorem angleMargin (x y z t : Rat) :
  t*(x^2-2*x*y+y^2) + (t*z-y)^2 =
    t*x^2-2*t*x*y+(1+t)*y^2+t^2*z^2-2*t*z*y := by grind

theorem angleSquare (u : Rat) :
    2*(1-u)-(1-u^2)=(1-u)^2 := by grind

theorem radialDensity (t : Rat) :
    2-(3*t-t^3)=(1-t)^2*(t+2) := by grind

theorem radialLower (t : Rat) :
    (3*t-t^3)/2-t=t*(1-t)*(1+t)/2 := by grind

theorem radialSlope (t h : Rat) :
    3*(t+h)-(t+h)^3-(3*t-t^3)=h*(3-3*t^2-3*t*h-h^2) := by grind

theorem gaussianProduct (t u v : Rat) :
    (t-u)^2+(2*v)^2=(t+u)^2+4*(v^2-t*u) := by grind

theorem laguerreRow (j : Rat) :
    (j+7/4)^2-(j+1)*(j+5/2)=9/16 := by grind

theorem laguerreLeft (j : Rat) :
    (j+3/4)^2-j*(j+3/2)=9/16 := by grind

theorem laguerreTotal (j : Rat) :
    (j+3/4)+(2*j+5/2)+(j+7/4)=4*j+5 := by grind

theorem tiltDensity (x y a b : Rat) :
    (x-y)*(a-b)=x*a+y*b-x*b-y*a := by grind

theorem diskFactor (x y r : Rat) :
    (r^2-x*y)^2-r^2*(x-y)^2=(r^2-x^2)*(r^2-y^2) := by grind

theorem complexGuard (s u b r : Rat) (h : s^2=1-r^2) :
    (u*s-2*b)^2-((u-2*b)^2-u^2*r^2)=4*u*b*(1-s) := by grind

theorem diskRadius : (1/8+1/2 : Rat) = (2/3)*(1-1/16) := by grind

theorem angularOperator (u z x y w : Rat) :
    (1+z^2)*(u*x-u*z*w)-u*z*(y+z*x-(1+z^2)*w)=u*x-u*z*y := by grind

theorem signedTime (T d p a : Rat) :
    (T+d)*p*a-T*p*a=d*p*a := by grind

theorem positiveShell (E m : Rat) :
    2*E*(E-m)-(E^2-m^2)=(E-m)^2 := by grind

theorem criticalSplit (x c : Rat) :
    x^2-2*c*x=(x-c)^2-c^2 := by grind

theorem angularTilt : (3/4 : Rat)*2*(1/3-1/5)=1/5 := by grind

theorem blind : (3:Rat)*1+1*(-3)=0 := by grind

theorem nearEarly : (3722973253 : Nat)>20*179365111 := by decide
theorem nearLate : (12248 : Nat)*50000>2*179365111 := by decide
theorem middleEarly : (4247086519 : Nat)>20*206242795 := by decide
theorem middleLate : (166557 : Nat)*50000>2*206242795 := by decide

end MirrorAperture
