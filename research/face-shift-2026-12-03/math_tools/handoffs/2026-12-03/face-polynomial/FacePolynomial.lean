import Std
namespace FacePolynomial
open Std Lean.Grind

theorem signature (x y z : Rat) :
    (x^2-y^2)*(y^2-z^2)-(x*y-y*z)^2 + (x*z-y^2)^2 = (0 : Rat) := by grind

theorem traceNorm (x y z : Rat) :
    (x^2-2*y^2+z^2)^2+4*y^2*(x-z)^2=(x^2-z^2)^2+4*(x*z-y^2)^2 := by grind

theorem areaBound (x y z : Rat) :
    4*(x*z-y^2)^2 ≤ (x^2-2*y^2+z^2)^2+4*y^2*(x-z)^2 := by
  rw [traceNorm]
  have h : 0 ≤ (x^2-z^2)^2 := OrderedRing.sq_nonneg
  grind

theorem pairUpper (x y z : Rat) :
    (x^2-2*y^2+z^2)^2+4*y^2*(x-z)^2=
    ((x+y)^2+(y+z)^2)*((x-y)^2+(y-z)^2) := by grind

theorem realQuadratures (p q : Rat) :
    (p^2-q^2)^2+(2*p*q)^2=(p^2+q^2)^2 := by grind

theorem haarGain : (2:Rat)/8+2*(1/4:Rat)^2-((1/4:Rat)^2-1/8)=7/16 := by grind

theorem twoTails (v a b c e : Rat) (h : a ≥ v) (g : b ≥ a-e)
    (i : c ≥ b-e) : c ≥ v-2*e := by grind

theorem fourCases (u l : Rat) : 1+l*u+l*u+l*u^2=1+l*(2*u+u^2) := by grind

theorem pinSize (j : Rat) :
    (j+1)*(j+2)*(2*j+3)-j*(j+1)*(2*j+1)=6*(j+1)^2 := by grind

theorem privateLink (b : Rat) :
    108*b^2-(4+6*b)*(3+12*b)=(b-2)*(36*b+6) := by grind

theorem radialChoice (b l : Rat) :
    (4*b-8*l*(b-3/2)+4*b*l^2+8*l^2+24-44)*(b+2)+49=
      (2*(b+2)*l-(2*b-3))^2 := by grind

theorem noiseCap (b : Rat) :
    (80-44)*b^2*(b+2)+49*b^2-64*(b+1)*(b+2)=
    36*(b-2)^3+273*(b-2)^2+468*(b-2)+4 := by grind

theorem inverseBudget (n w : Rat) (a : n ≤ 320) (b : 1 ≤ 9*w) :
    w+n ≤ 2881*w := by grind

theorem cancelReference (a x y t : Rat) :
    t*(x+a)*(y+a)-t*(x-a)*(y-a)=2*t*a*(x+y) := by grind

theorem twoSigns (a x y : Rat) :
    (x+a)*(y+a)+(x-a)*(y-a)=2*(x*y+a^2) := by grind

theorem crudeFloor : (18:Rat)*240*(25/2+16)=123120 := by grind

theorem bareFloor : (4:Rat)*9*(25/2)=450 := by grind

theorem seamGram (a b c : Rat) :
    (1-a^2)*(1-b^2)-(c-a*b)^2=1+2*a*b*c-a^2-b^2-c^2 := by grind

end FacePolynomial
