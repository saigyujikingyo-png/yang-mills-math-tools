import Std
namespace DiagonalTable
open Std Lean.Grind

theorem disk (x y : Rat) :
  2*(1-x^2+y^2)-((1-x^2+y^2)^2+4*x^2*y^2)=1-(x^2+y^2)^2 := by grind

theorem poisson (s c : Rat) :
  1-2*s*c+s^2-(1-s^2)*(1-c^2)=(s-c)^2+s^2*(1-c^2) := by grind

theorem stencil (a b c : Rat) :
  a^2+b^2+(c-a)^2+b^2+c^2-(a^2+b^2+c^2)=(a-c)^2+b^2 := by grind

theorem product (a b x y : Rat) :
  (a^2+b^2)*(x^2+y^2)-(a*x+b*y)^2=(a*y-b*x)^2 := by grind

theorem gram (a b c x : Rat) :
  a*(a*x^2+2*b*x+c)-(a*x+b)^2=a*c-b^2 := by grind

theorem third (u v w x y z : Rat) :
  u*(v*z-w*y)+v*(w*x-u*z)+w*(u*y-v*x)=0 := by grind

theorem cost (a b : Rat) :
  4*a^2*b^2-(a^2+b^2)^2= -(a^2-b^2)^2 := by grind

theorem lyapunovEntry (x y t e c a : Rat)
    (he : (x+y+t)*e=a*c) :
    (x+t/2)*e+e*(y+t/2)=a*c := by grind

theorem pairTilt (x y r s : Rat) :
  x*r+y*s-x*s-y*r=(x-y)*(r-s) := by grind

theorem laguerre (k a : Rat) :
  k^2*(a+1)-k*(k-1)*a=k*(k+a) := by grind

theorem probability (u v : Rat) :
  u*(1-v)+(1-u)*v-(u-v)^2=u*(1-u)+v*(1-v) := by grind

theorem scalarBudget : ((1/36-36/44^2)/105 : Rat) = 2/22869 := by grind
theorem probe : ((1/6-6/44)^2 : Rat) = 1/1089 := by grind
theorem physical : ((1-2368/10000)^3 : Rat) > (2/3)^2 := by grind
end DiagonalTable
