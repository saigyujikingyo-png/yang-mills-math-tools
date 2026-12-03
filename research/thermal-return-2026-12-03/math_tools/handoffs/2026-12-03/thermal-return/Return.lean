import Std
namespace ThermalReturn
open Std Lean.Grind

theorem width (n r h : Rat) (cond : 2*h=n-4*r) : 2*h+4*r=n := by grind

theorem regularizer (r p : Rat) :
    1-2*r*p+r^2 = 1-p^2+(r-p)^2 := by grind

theorem determinant (u v x y : Rat) :
    (u^2+v^2)*(x^2+y^2)-(u*x+v*y)^2=(u*y-v*x)^2 := by grind

theorem response (p x u : Rat) :
    (1-p*u*x)-u*(1-p*x)=1-u := by grind

theorem twoStep (x y u : Rat) :
    (1-u*x)*(1-u*y)-u^2*((1-x)*(1-y)) =
    (1-u)*(1+u-u*(x+y)) := by grind

theorem budget (a : Rat) : 1-(1-a)^2=2*a-a^2 := by grind

theorem quarter (m t : Rat) (h : t=2*m) :
    4*(m/2)=t := by grind

theorem power (p u l : Rat) :
    (p*u^2)*(p*l^2)=(p*u*l)^2 := by grind

theorem noOffset (t n u : Rat) :
    t*u+(2*n-t)*u-2*n*u=0 := by grind

theorem twoHeat (n t : Rat) :
    2*(2*n-t)+2*t=4*n := by grind

theorem cost (a b c : Rat) :
    (a^2-b-c)^2-4*b*c=a^4-2*a^2*(b+c)+(b-c)^2 := by grind

theorem twoAxis (a b : Rat) :
    (1-a)*(1-b)=1-a-b+a*b := by grind

theorem count (x : Rat) :
    (1+2*x)^3=1+6*x+12*x^2+8*x^3 := by grind

theorem degree : 27*8*4*2=(1728:Nat) := by decide

end ThermalReturn
