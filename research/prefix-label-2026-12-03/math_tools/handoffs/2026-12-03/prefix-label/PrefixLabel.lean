import Std

namespace PrefixLabel
open Std Lean.Grind

theorem nsq (x : Rat) : 0≤x^2 := by
  by_cases h : 0≤x
  · have k := Rat.mul_nonneg h h
    grind
  · have j : 0≤-x := by grind
    have k := Rat.mul_nonneg j j
    grind

theorem midpoint (a b : Rat) :
    (a-b)^2+4*a*b=(a+b)^2 := by grind

theorem grouped (x h : Rat) :
    (1+x)*h-2*x - x^2*(2-x^2)*(1+x)*h =
     (1+x)*(1-x^2)^2*h-2*x := by grind

theorem firstTerms (x : Rat) :
    (1+x)*(2*x-(10/3)*x^3)-2*x =
       x^2*(2-(10/3)*(1+x)*x) := by grind

theorem tailDifference (n : Rat) :
    2*(2*n-3)*(2*n-1) - 4*(2*n-3)*(2*n+1) +
       2*(2*n-1)*(2*n+1) = 16 := by grind

theorem tailLaw (n : Rat) :
    4*((2*n+1)-(2*n-3))=16 := by grind

theorem tailNorm (n : Rat) :
    (2*n-1)*(2*n+1)=4*n^2-1 := by grind

theorem boundNegative (r : Rat) (h : 0≤r) :
    3*r≤5*(1+r) := by grind

theorem phiDerivative (x : Rat) :
    (1-x)^2*(1+x)=1-x-x^2+x^3 := by grind

theorem curvature (x : Rat) (hx : -1≤x) (hy : x≤1) :
    (1-x)*(1-x^2)≤2 :=
  by
    have h := nsq x
    have k : 0≤(1-x)*x^2 := Rat.mul_nonneg (by grind) h
    grind

theorem independentLoss (a b m : Rat) :
    (m-a)^2+(m-b)^2 = (a-b)^2/2+2*(m-(a+b)/2)^2 := by grind

theorem relativeUpper (l r e : Rat) (h : r-l≤e*l) :
    r≤(1+e)*l := by grind

theorem relativeLower (l r e : Rat) (h : l-r≤e*l) :
    (1-e)*l≤r := by grind

theorem binaryTail (a b : Rat) :
    (a+b)^2-4*a*b=(a-b)^2 := by grind

theorem harmonicDiscriminant (y w : Rat) :
    1-4*(1-w)*y=(1-2*y)^2+4*y*(w-y) := by grind

theorem harmonicInverse (w z : Rat) :
    1-4*(1-w)*(z-(1-w)*z^2)=(1-2*(1-w)*z)^2 := by grind

theorem monotoneMissing (z w t : Rat) (h : w≤t) :
    z-(1-w)*z^2≤z-(1-t)*z^2 :=
  by
    have k : 0≤(t-w)*z^2 := Rat.mul_nonneg (by grind) (nsq z)
    grind

theorem gaussianInverse (d l y : Rat) (h : y^2*(1+4*l^2*d)≤4*l^2*d) :
    y^2≤4*l^2*d*(1-y^2) := by grind

theorem constantBound (b : Rat) :
    2*3*24*b+2+(10/3)*2+(4/3)*2=144*b+34/3 := by grind

theorem fourCycle : (1:Rat)/8*(1/4)*(1/64)^2=1/131072 := by grind

theorem fiveCut : (8:Rat)/(4*5^2-1)=8/99 := by grind

theorem resolvent (a b y : Rat) :
    a*(1+b*y)+(b-a)=b*(1+a*y) := by grind

theorem resolventCost (x y k : Rat) :
    k*x + (k-1)*y = (2*k-1)*x+(k-1)*(y-x) := by grind

theorem originSix : (3:Rat)*18-2*7=40 := by grind

theorem nearSix : (3:Rat)*7-18-3=0 := by grind

theorem farSix : (3:Rat)*3-7-2=0 := by grind

theorem oppositeSix : (3:Rat)*2-2*3=0 := by grind

theorem gaussianCondition (u v x y : Rat) :
    (u^2+1-x)-(v^2+1-y)=u^2-v^2-x+y := by grind

theorem transportShift (k j : Rat) :
    (k-j)-j=k-2*j := by grind

theorem sharedDenominator (x y n d : Rat) :
    x*d+y*n-(x+y)*d=y*(n-d) := by grind

end PrefixLabel
