import Std
namespace PairedPaths
open Std Lean.Grind

theorem vacShift (h l c : Rat) :
    2*h*c + 2*l*c - 2*(h+l)*c=0 := by grind
theorem opposite (a b : Rat) : (a*b)^2=a^2*b^2 := by grind
theorem seamSym (a b : Rat) :
    2*(a^2+b^2)=(a+b)^2+(a-b)^2 := by grind
theorem overlap (u v : Rat) : (u^2+v^2)-2*u*v=(u-v)^2 := by grind
theorem curvature (s : Rat) :
    (1+s)^4-16*s^2=(1-s)^2*((1+s)^2+4*s) := by grind
theorem halfPair (f g u v : Rat) : f*u*(g*v)=f*v*(g*u) := by grind
theorem tilted (a b f g : Rat) : a^2*f*(b*g)=a*b*(a*f*g) := by grind
theorem armGap (a b : Rat) : (a^2+b^2)/2-a*b=(a-b)^2/2 := by grind
theorem barker (r f g : Rat) :
    (f+r*g)*(r*f+g)-(1+r)^2*f*g=r*(f-g)^2 := by grind
theorem momentResidual (x h l : Rat) :
    (x-h*l)^2=x^2-2*h*x*l+h^2*l^2 := by grind
theorem weightMix : (1:Rat)/2*(1+1/4)=5/8 := by grind
theorem independentMix : ((1:Rat)/2*(1+1/2))^2=9/16 := by grind
theorem normLoss (a b c d : Rat) : (a-b)+(b-c)+(c-d)=a-d := by grind
theorem recurrence (a b x y z : Rat) :
    b*(a*x+y)+z=b*a*x+b*y+z := by grind
theorem rootForm (x a c : Rat) :
    (x-a)^2-c*(1-x^2)=(1+c)*x^2-2*a*x+a^2-c := by grind
theorem discrim (a c : Rat) :
    a^2-(1+c)*(a^2-c)=c*(1+c-a^2) := by grind
theorem finiteScan (t : Rat) :
    1-(1-t)*(1+t+t^2+t^3)=t^4 := by grind
theorem secondDiff (x y z : Rat) :
    (x-y)-(y-z)=x-2*y+z := by grind
theorem sumWeights (x y z : Rat) :
    (1-x)*y*z+(1-y)*z+(1-z)=1-x*y*z := by grind
theorem budget (V b : Rat) : (48*b*V-(-48*b*V))/4=24*b*V := by grind
theorem atFour : (24:Nat)*2510363*216*100<318*1000000*4096 := by decide
theorem posterior : (3:Rat)/4*(1/2)+1/4=5/8 := by grind
theorem rejectSame : ((9:Rat)/2+1)/10=11/20 := by grind
theorem wrongCoin : 2*((1:Rat)/2)^2=1/2 := by grind
theorem rankExponents (t r : Rat) : r*(1-t)+t*(r-1)=r-t := by grind
theorem rankTotal (t r : Rat) : (1-t)+(r-1)=r-t := by grind
theorem shifted (i m : Nat) : m*i+m=m*(i+1) := by grind
theorem circleSizes (h l : Nat) : 2*h+2*l=2*(h+l) := by omega
theorem schedule (K i : Nat) (h : i≤K) : K-(K-i)=i := by omega
theorem aperture : 32*2=64 := by decide
end PairedPaths
