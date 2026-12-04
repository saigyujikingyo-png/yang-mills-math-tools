import Std
namespace RestPair
open Std Lean.Grind

theorem oddMidpoint (a b c d : Rat) :
    (a-b)*(c-d)=a*c+b*d-a*d-b*c := by grind
theorem bothWords (a b c d x y z w : Rat) :
    (a-b)*(x-y)+(c-d)*(z-w)=(a*x-b*x-a*y+b*y)+(c*z-d*z-c*w+d*w) := by grind
theorem oldPivot (a b c z l r : Rat) :
    a*(z-l*b-c*r+l*a*r)-(c-l*a)*(b-a*r)=a*z-c*b := by grind
theorem centeredMinor (a b c d s t : Rat) :
    a*(d-t*c-s*(b-t*a))-(b-t*a)*(c-s*a)=a*d-b*c := by grind
theorem borderedMinor (v a b h i j k : Rat) :
    (v*i-h*a)*(v*k-i*b)-(v*j-h*b)*(v*j-i*a)
      =v*(v*(i*k-j*j)-a*(h*k-i*j)+b*(h*j-i*i)) := by grind
theorem criticalSlope (a b c x delta : Rat) :
    a*(x+delta)-b*c-(a*x-b*c)=a*delta := by grind
theorem adjugateProduct (a b c d l m r s : Rat) :
    (l*d-m*c)*r+(m*a-l*b)*s=l*d*r-l*b*s-m*c*r+m*a*s := by grind
theorem frozenRemainder (a b c d u v p q : Rat) :
    (u*a+v*c)*p+(u*b+v*d)*q = u*(a*p+b*q)+v*(c*p+d*q) := by grind
theorem projectionPrice (a b c p q r s : Rat) :
    (a*p^2+2*b*p*r+c*r^2)*(a*q^2+2*b*q*s+c*s^2)-
    (a*p*q+b*(p*s+q*r)+c*r*s)^2=(a*c-b^2)*(p*s-q*r)^2 := by grind
theorem cubicUnbias (x y z : Rat) : x*y*z-x*y*z-x*z*y-y*z*x+2*x*y*z=0 := by grind
theorem normUnits (a b c t : Rat) : a*t^2-2*b*t+c=c-t*b-t*(b-t*a) := by grind
theorem strictGate (a b d h : Rat) : (a+b)^2-d*h=a^2+2*a*b+b^2-d*h := by grind
theorem sampleCounts : 2*16*16+2*24*32+2*48*48=6656 ∧ 2*(16+24+48)=176 := by decide
theorem sectorCounts : 3*(7+7)=42 ∧ 3*7-1=20 := by decide
end RestPair
