import Std
namespace SpectralInterval
open Std Lean.Grind

theorem wedge (x y : Rat) :
    x^2 + y^2 - 2*x*y = (x-y)^2 := by grind

theorem gramNorm (a b c : Rat) :
    a^2*c - 2*a*b*b + b^2*a = a*(a*c-b^2) := by grind

theorem gramShift (a b c d : Rat) :
    b*(a^2*d-2*a*b*c+b^3)-(a*c-b^2)^2=a^2*(b*d-c^2) := by grind

theorem mixedNorm (a b c r : Rat) (h : b=a*r) :
    a*(c-2*b*r+a*r^2)=a*c-b^2 := by grind

theorem loss (a b c d q : Rat) :
    (a*(a*c-b^2) - (a^2*d-2*a*b*c+b^3)) - (1-q)*a*(a*c-b^2)
       = q*a*(a*c-b^2)-(a^2*d-2*a*b*c+b^3) := by grind

theorem twoNodes (x y u v : Rat) :
    (u+v)*(u*x^2+v*y^2)-(u*x+v*y)^2 = u*v*(x-y)^2 := by grind

theorem twoShift (x y u v : Rat) :
    (u*x+v*y)*(u*x^3+v*y^3)-(u*x^2+v*y^2)^2 = x*y*(u*v*(x-y)^2) := by grind

theorem crossing (a b c d q : Rat) :
    q^2*(a*c-b^2)-(b*d-c^2)=c*(a*q^2+c)-b*(b*q^2+d) := by grind

theorem atomControl (a b : Rat) :
    (1-a)*(1+b)+(a-b) = 1-a*b := by grind

theorem spectralTest (x b : Rat) :
    (1+b)*x-b-x^2=(1-x)*(x-b) := by grind

theorem edgeBound (x b : Rat) :
    (1-b)*(1+x)-2*(x-b)=(1+b)*(1-x) := by grind

theorem energySplit (m e : Rat) :
    (m+e)^2-m^2=e*(2*m+e) := by grind

theorem cutoff (a : Rat) (h : a^4=8) : (8*a)^4=32768 := by grind

theorem oldCost : (1425375:Rat)/16^6 < 85/1000 := by decide +kernel

theorem falsePositive : (9:Rat)/10>3/5 ∧ (3:Rat)/10*(9/10)<(3/5)^2 := by decide +kernel

theorem likelihood (x y : Rat) :
    (y-x)^2-(y^2-1)*(1-x^2)=(x*y-1)^2 := by grind

theorem signCorrection (a u v : Rat) :
    2*(a*(1-(2*a-1))*u+(1-a)*(-1-(2*a-1))*v)
       =(1-(2*a-1)^2)*(u-v) := by grind

theorem oldNew (p : Rat) :
    p*(1-p)^2+(1-p)*p^2=p*(1-p) := by grind

theorem closePair (a x y b : Rat) (h : x≥a) (g : y≤a/4) (k : b≤a/4) :
    x-y-b≥a/2 := by grind

theorem commonCut :
    28*(2510363:Rat)/1000000/100000000000 < 4/1000000000 := by decide +kernel

end SpectralInterval
