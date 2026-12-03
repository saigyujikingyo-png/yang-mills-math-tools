import Std
namespace Boost
open Std Lean.Grind

theorem half (a b : Rat) :
  (a-b)^2+(a+b)^2=2*(a^2+b^2) := by grind

theorem gram (a b c d : Rat) :
  (a^2+b^2)*(c^2+d^2)-(a*c+b*d)^2=(a*d-b*c)^2 := by grind

theorem project (x y r : Rat) :
  (x-r*y)^2+(r*x+y)^2=(1+r^2)*(x^2+y^2) := by grind

theorem domain (x r : Rat) :
  x^2+(r*x)^2-2*r*x^2=(1-r)^2*x^2 := by grind

theorem oddLift (x u : Rat) :
  (1-x)*u^2 - (2*u-(1-x)*u^2) = 2*u*((1-x)*u-1) := by grind

theorem lowerBarrier (r : Rat) :
  (4+r)^2-3*(4+r)-r^2-4=5*r := by grind

theorem derivative (r : Rat) :
  6*(4+r)-3*(3+2*r)=15 := by grind

theorem charStep (x u w : Rat) :
  x*(2*x*u-w)+u=2*x^2*u-x*w+u := by grind

theorem det (c0 c1 c2 r : Rat) (h : r*c0=c1) :
  c0*(c2-2*r*c1+r^2*c0)=c0*c2-c1^2 := by grind

theorem ray (a b c t : Rat) (h : t*a=b) :
  a*(c-2*t*b+t^2*a)=a*c-b^2 := by grind

theorem moments (x y a b : Rat) :
  x*a+y*b-x*b-y*a=(x-y)*(a-b) := by grind

theorem angle (x y : Rat) :
  2*(x^2+y^2)-(x+y)^2=(x-y)^2 := by grind

theorem budget : (3/484-4*(1/44)^2 : Rat)/44=1/10648 := by grind

theorem quarter : (1 : Rat)-(355/113)/4>2146/10000 := by grind
end Boost
