import Std
namespace PropagatedCut
open Std Lean.Grind

theorem triangular (a t p r s : Rat) (h : a≥3*t/4) (u : r≤t/8)
    (v : s≤t/8) (w : p≥a-r-s) : p≥t/2 := by grind

theorem centre (x y r s : Rat) (a : x≥1-r) (b : y≤s) :
    x-y≥1-r-s := by grind

theorem loss (x : Rat) : 2*(1-x)-(1-x^2)=(1-x)^2 := by grind

theorem singleTest (a b x : Rat) :
    (a-b)^2+2*(a-b)*(b-x)+(b-x)^2=(a-x)^2 := by grind

theorem twoBranches (s t : Rat) :
    ((s+t)/2)^2-((s-t)/2)^2=s*t := by grind

theorem rankHaar : (1:Rat)-1/3-1/3=1/3 := by decide +kernel

theorem profile (x s : Rat) :
    (1-x)^2+x*s=1+x^2-x*(2-s) := by grind

theorem evenPay (x y z : Rat) :
    x^2-2*x*z+z^2 + (y^2-2*y*z+z^2)
    = (x-y)^2/2+2*((x+y)/2-z)^2 := by grind

theorem sharpRoot (x y : Rat) :
    (1-x)^2*(1+y)^2-(1+x)^2*(1-y)^2=4*(y-x)*(1-x*y) := by grind

theorem poisson (t d : Rat) :
    (1+d-t)*(1-t)-((1-t)^2-2*t*d)=d*(1+t) := by grind

theorem ratio (m M b D : Rat) :
    2*m*((1-b)^2-2*b*D)-(M-m)*(1+b)^2*D =
    m*(1-b)^2*(2+D)-M*(1+b)^2*D := by grind

theorem inverseError (l r : Rat) :
    (l+r)*(l-r)=l^2-r^2 := by grind

theorem timeTail (x : Rat) : (1-x)^2*(1+x)=(1-x)*(1-x^2) := by grind

theorem tagFloor (x : Rat) :
    2*(1-x)^3-(1-x)^3*(1+x)=(1-x)^4 := by grind

theorem testRho (r e z : Rat) (h : r≥4/1000000000)
    (a : e≤1/1000000000) (b : z≥r-2*e) : z≥2/1000000000 := by grind

theorem trialCost (a t s : Rat) (h : t≥a) (g : s≥a) : (s+t)/2≥a := by grind

theorem endpointM : (1:Rat)/2*(1+1/9)=5/9 := by decide +kernel
theorem endpointRatio : ((1-(4:Rat)/5)/(1+4/5))^2=(5/9)/5*((1-1/2)/(1+1/2))^2 := by decide +kernel

end PropagatedCut
