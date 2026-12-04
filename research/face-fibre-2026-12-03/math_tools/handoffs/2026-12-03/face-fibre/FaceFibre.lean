import Std
namespace FaceFibre
open Std Lean.Grind

theorem twoByThree : 2*2*3+2+3 = 17 ∧ 3*(2*3) = 18 := by decide
theorem internalPairs : (2-1)*3+(3-1)*2 = 7 := by decide
theorem haarPrice : 2^7*(5*(5+2)+5*(4*(4+2))) = 19840 := by decide
theorem termCount : 2*50+99 = 199 := by decide
theorem directionCount : (1+4+2+4+4+1 : Nat) = 16 := by decide

theorem eigenDifference (a b c t : Rat) :
    (a*t+b*(-t))=(a-b)*t ∧ (c*t+c*(-t))=0 := by grind
theorem trueSplit (s a x y b : Rat) :
    ((s-b*a*(x+2*y))+(s-b*a*(x+2*b)))/2 =
    s-b*a*(x+y+b) := by grind
theorem armDifference (s g p n v w : Rat) :
    (((s-2*g*n)-(s-2*g*p))*v+((s-2*g*p)-(s-2*g*n))*w)/4 =
    g*(p-n)*(v-w)/2 := by grind
theorem priceDet (a b c x y z u : Rat) :
    (a*x^2+2*b*x*y+c*y^2)*(a*z^2+2*b*z*u+c*u^2)-
    (a*x*z+b*(x*u+y*z)+c*y*u)^2=(a*c-b^2)*(x*u-y*z)^2 := by grind
theorem signedLift (l a b : Rat) :
    a*(1-l^2)+l*(b+l*a) = a+l*b := by grind
theorem shiftedNorm (a b c q : Rat) :
    a*q^2-2*q*b+c=(c-q*b)-q*(b-q*a) := by grind
theorem gramCross (r s t a b : Rat) :
    r*a^2+2*s*a*b+t*b^2=(r-s)*a^2+(t-s)*b^2+s*(a+b)^2 := by grind
theorem minorOne (a b c d e f : Rat) :
    (a^2+c^2+e^2)*(b^2+d^2+f^2)-(a*b+c*d+e*f)^2=
    (a*d-b*c)^2+(a*f-b*e)^2+(c*f-d*e)^2 := by grind
theorem twoSigns (a b c d : Rat) :
    (a+b)*(c+d)-(a-b)*(c-d)=2*(a*d+b*c) := by grind
theorem tautControl (a b c d : Rat) :
    a*b-c*d=(a-c)*b+c*(b-d) := by grind

/-- Adding a weighted row to a two-column Gram pays all of its signed cross terms. -/
theorem appendRow (a b c x y w : Rat) :
    (a+w*x^2)*(c+w*y^2)-(b+w*x*y)^2 =
    a*c-b^2+w*(a*y^2-2*b*x*y+c*x^2) := by grind

end FaceFibre
