import Std
namespace ReturnWidth
open Std Lean.Grind

theorem residual (x y u v : Rat) :
    (x-y)^2*u*v=(u+v)*(u*x^2+v*y^2)-(u*x+v*y)^2 := by grind
theorem pairSign (x y a : Rat) :
    (1-y^2-a*(1-x^2))-(x^2-y^2)=(1-a)*(1-x^2) := by grind
theorem varianceCost (x y z : Rat) :
    (x-z)^2+(y-z)^2=((x-y)^2+(x+y-2*z)^2)/2 := by grind
theorem projected (x y z : Rat) :
    (x-y)-(x-2*y+z)=y-z := by grind
theorem powers (x : Rat) : (1-x^2)*(1-x)=(1+x)*(1-x)^2 := by grind
theorem telescoping (x y s : Rat) :
    s*(1-x)+s*x*(1-y)=s*(1-x*y) := by grind
theorem supportPower : (32:Rat)/81 < 2/5 := by decide +kernel
theorem gapMix (u z : Rat) (h : u+z^2=1) :
    7*u^2-2*u+5*z^2-4*u=7*u^2-11*u+5 := by grind
theorem smallField (s : Rat) :
    28*(7*s^2-11*s+5)=(14*s-11)^2+19 := by grind
theorem bochner (q u w : Rat) (h : q=5*w) :
    q-6*w+9*u=9*u-q/5 := by grind
theorem labelLoss (u v a b : Rat) :
    (u^2+v^2)*(a^2+b^2)-(u*a+v*b)^2=(u*b-v*a)^2 := by grind
theorem codeDistance (l m x : Rat) :
    l^2-4*m*(l*x-m*x^2)=(l-2*m*x)^2 := by grind
theorem arcCross (x y z : Rat) :
    (x-y)^2+(y-z)^2+2*(x-y)*(y-z)=(x-z)^2 := by grind
theorem rowCost (x y : Rat) :
    x^2+y^2-2*x*y=(x-y)^2 := by grind
theorem shortComplement (x y r : Rat) :
    x^2+y^2-2*r*x*y=(y-r*x)^2+(1-r^2)*x^2 := by grind
theorem twoLabels (p q r a b : Rat) :
    (p+q)*a^2+(r+q)*b^2-(p*a^2+2*q*a*b+r*b^2)=q*(a-b)^2 := by grind
theorem oneMode (x y z a b : Rat) :
    (x*a^2+2*y*a*b+z*b^2)+(x*a^2-2*y*a*b+z*b^2)=2*(x*a^2+z*b^2) := by grind
theorem windowPair (x y a b : Rat) :
    (x*a+y*b)^2=x^2*a^2+2*x*y*a*b+y^2*b^2 := by grind
theorem triangleCost (a b c : Rat) :
    (a+b+c)^2-(a+b)^2-c^2=2*c*(a+b) := by grind
theorem strictTest : (12:Rat)<85/4 := by decide +kernel
end ReturnWidth
