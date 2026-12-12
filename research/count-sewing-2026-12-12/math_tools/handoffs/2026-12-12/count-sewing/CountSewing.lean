import Std
namespace CountSewing
open Std Lean.Grind

/- Scalar algebra only. The probabilistic and analytic statements are in the notes. -/

theorem endpointMinor (a b c d : Rat) :
    (a*d-b*c)^2=a^2*d^2-2*(a*b)*(c*d)+b^2*c^2 := by grind

theorem signedSquares (a b : Rat) :
    (a+b)^2-(a-b)^2=4*a*b := by grind

theorem mixedSlope (m mu v u : Rat) (h : u=mu^2+v) :
    (mu-u)+m*v=mu*(1-mu)+(m-1)*v := by grind

theorem bias (a b : Rat) :
    (a-1/2)^2+(b-a)*(a-1/2)=(a-1/2)*(b-1/2) := by grind

theorem widthConstant (a b : Rat) :
    (2*a-b)^2+4*a*b=4*a^2+b^2 := by grind

theorem chord (a b c d e : Rat) :
    (a+c-2*b)+2*(b+d-2*c)+(c+e-2*d)=a+e-2*c := by grind

theorem centreBound (x r s : Rat) (h : 2*s ≤ 3*r) (h' : x ≤ 2*r) :
    x ≤ 4*((2*r-x)+(x-s)) := by grind

theorem rightBound (x r s : Rat) (h : 2*s ≤ 3*r) (h' : 2*r ≤ x) :
    x ≤ 4*(x-s) := by grind

theorem twoCuts (x y : Rat) :
    1-x*y=(1-x)+(1-y)-(1-x)*(1-y) := by grind

theorem orientation (r : Rat) :
    2*((1+r)^2+(1-r)^2)-4*(1+r)*(1-r)=8*r^2 := by grind

theorem kernelDeficit (a b : Rat) :
    (a+b)^2-(a-b)^2=4*a*b := by grind

theorem signalProduct (a b c d : Rat) :
    a*b-c*d=(a-c)*b+c*(b-d) := by grind

theorem momentRemainder (u v : Rat) :
    (1-u*v)^2-(u-v)^2=(1-u^2)*(1-v^2) := by grind

theorem erasureCap (r : Rat) : 1-(1-r)^2=2*r-r^2 := by grind

theorem concaveMean (x y u : Rat) :
   2*(u*x+(1-u)*y)-(u*x+(1-u)*y)^2
     -(u*(2*x-x^2)+(1-u)*(2*y-y^2))=u*(1-u)*(x-y)^2 := by grind

theorem rootCost (r h k : Rat) :
   (1+r)*h-(h-r*k)=r*(h+k) := by grind

theorem backwardOverlap (a b x y : Rat) :
   (a*x+b*y)^2-(a*x-b*y)^2=4*a*b*x*y := by grind

theorem biasedKernel (p x y : Rat) :
   p*x^2+(1-p)*y^2-(p*x+(1-p)*y)^2=p*(1-p)*(x-y)^2 := by grind

theorem spanCost (c d A B C g h : Rat) :
   1-2*c*g-2*d*h+c*(A*c+B*d)+d*(B*c+C*d)
    =1-2*(c*g+d*h)+A*c^2+2*B*c*d+C*d^2 := by grind

theorem exactSwitch (delta a b p : Rat)
    (h : a=p+delta*(1-p)) (k : b=p+delta*(-1-p)) :
    a-b=2*delta := by grind

theorem heatCross (r w : Rat) :
    2*r*w-r^2=w^2-(w-r)^2 := by grind

theorem twoLabels (s u x y : Rat) :
    (s-x)-(u-y)=(s-u)+(y-x) := by grind

theorem slopeAdd (x y c : Rat) :
    (x+y+c)+(x-y)-c=2*x := by grind

theorem labelShift (x y c d : Rat) :
    (x+y+c)-(d+c)+(x-y)=2*x-d := by grind

theorem sameCone (z : Rat) :
    4+8*z-3*(1+z)^2=(1-z)*(1+3*z) := by grind

theorem signedCS (a b : Rat) :
    3*a^2+4*b^2-2*(a^2+2*a*b)=(a-2*b)^2 := by grind

theorem midpointRemainder (u r a b : Rat)
   (ha : 2*u=a+b) (hr : (u-r)^2=a*b) :
   8*r*u=4*r^2+(a-b)^2 := by grind

theorem gridAllowance : (1:Rat)/16+4*(14+1/4)<58 := by grind

theorem slopeFactor (g A D : Rat) (h : 2*A*g=A+D) :
    4*A^2*(g-1/2)^2=D^2 := by grind

theorem evenCharge (p d a b : Rat) (h : p=a+b) (k : d=a-b) :
    p^2-d^2=4*a*b := by grind

theorem countDirichlet (a b : Rat) :
    (a-b)^2/2=(a^2+b^2)/2-a*b := by grind

theorem pairedBias (g h : Rat) :
    (g-1/2)*(h-1/2)=g*h-(g+h)/2+1/4 := by grind
theorem windowDiscard (x y d : Rat) :
    2*x-(2*(x-y)-d)=2*y+d := by grind

theorem posteriorGap (p q : Rat) :
    (p+q)^2 - (p-q)^2=4*p*q := by grind

theorem jointVote (x : Rat) :
    2*((1+x)/2)*((1-x)/2)=(1-x^2)/2 := by grind

theorem recurrence (x y u a : Rat) (hu : u ≤ x+a*(x-y)) :
    u+a*y ≤ (1+a)*x := by grind

theorem capTail (n b c : Rat) (hc : 2*(n+1)*c=(2*n+1)*b) :
    2*n*b+b=2*(n+1)*c := by grind

theorem doubleTilt (x y : Rat) :
    (x+y)^2=x^2+2*x*y+y^2 := by grind

theorem denominatorLoss (x y a b : Rat) :
    (x-a)*(y-b)+x*b+y*a=x*y+a*b := by grind

theorem durationOpt (u v : Rat) :
    (1+v^2)-2*u*v-(1-u^2)=(u-v)^2 := by grind

end CountSewing
