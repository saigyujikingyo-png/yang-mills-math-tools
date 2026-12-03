import Std
namespace CirclePins
open Std Lean.Grind

theorem gramPositions (x y z : Rat) :
    x+z-y=(x-y)+z ∧ y+z-y=z := by grind

theorem fourWidth (r n : Rat) : 2*(n/2-2*r)+4*r=n := by grind

theorem spectralExponents (r n t : Rat) :
    (n-2*r)-(n-t)/2=n/2+t/2-2*r ∧ n/2-t/2=(n-t)/2 := by grind

theorem centeredIdentity (h u v s : Rat) (e : u=s*v) :
    (1-h*u)-s*(1-h*v)=1-s := by grind

theorem entropyPair (p q r : Rat) :
    (r-p)+(r-q)=2*(r-(p+q)/2) := by grind

theorem chamber (n : Rat) : 3*n^3-(n^3-1)=2*n^3+1 := by grind

theorem radialSquare (a b : Rat) :
    a^2-2*a*b+b^2=(a-b)^2 := by grind

theorem kernelDerivative (u v r : Rat) :
    (1+r)*u-v+(v-u)=r*u := by grind

theorem branchBound (b x : Rat) :
    2*(12*b)*((2*x)^2)/2=48*b*x^2 := by grind

theorem signedCross (a b x y : Rat) :
    (a-b)*(x-y)=a*x+b*y-a*y-b*x := by grind

theorem highStop (u : Rat) : 3*(u-1)^2-4*u=(u-3)*(3*u-1) := by grind

theorem lowStop : (3:Rat)+2/(1-1/3)^2=15/2 := by grind

theorem capUpper : (3:Rat)+(3/2)*3+3=21/2 := by grind

theorem capKL : (1:Rat)/2+1+1=5/2 := by grind

theorem chordLength (t n : Rat) :
    ((n+t)/2+(3*n-t)/2)/2=n := by grind

theorem fiveCircle (t a n b u : Rat) :
    (t+n-2*a)+2*(a+b-2*n)+(n+u-2*b)=t+u-2*n := by grind

theorem fiveBudget (x y v w : Rat) (h : x*(1-y)*(1-v)^2*(1-w)=1) :
    x*(1-v)^2*(1-w)-1=x*(1-v)^2*(1-w)*y := by grind

theorem angleRearrange (h d s : Rat) :
    s^2*(1-h^2)-h^2*d^2=(1-h^2)*(s^2+d^2)-d^2 := by grind

theorem parityLoss (x y : Rat) :
    (1+x^2)*(1+y^2)-(1+x*y)^2=(x-y)^2 := by grind

theorem twistedLoss (x : Rat) : (1+x)-(1-x)=2*x := by grind

end CirclePins
