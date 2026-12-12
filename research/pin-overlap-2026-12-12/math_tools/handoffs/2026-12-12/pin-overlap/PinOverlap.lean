import Std
namespace PinOverlap
open Std Lean.Grind

/- Scalar and polynomial identities only. No infinite-dimensional analytic claims. -/

theorem squarePlusMinus (x y : Rat) :
    (x+y)^2 + (x-y)^2 = 2*x^2+2*y^2 := by grind

theorem twoRemainders (x y w : Rat) :
    2*(w-x-y)^2+2*(x-y)^2 =
       2*w^2+4*(x^2+y^2)-4*w*(x+y) := by grind

theorem altExpansion (D A B N C : Rat) :
    D-4*(2*A)+4*(B+2*C)+4*(2*N-2*C)=D-8*A+4*B+8*N := by grind

theorem jointExpansion (rr H W X P B A : Rat) :
    4*H+4*(W+P-2*X)+(rr+4*(2*X-2*A)+4*(B-P)) =
      rr+4*H+4*W-8*A+4*B := by grind

theorem shiftAdjustment (c d N : Rat) (h : c*d=1) :
    (c^2+d^2-2)*N=(c-d)^2*N := by grind

theorem weightedEndpoints (c d l r : Rat) :
    4*((c+d)/2)*(l+r)=2*(c*l+c*r+d*l+d*r) := by grind

theorem maskedCost (A B N Ng : Rat) (eq : A=B+Ng) :
    -8*A+4*B+8*N = -4*A+4*(2*N-Ng) := by grind

theorem noPotential (D R C : Rat) :
    2*R+(R-2*C)+(D-4*R+(R+2*C))=D := by grind

theorem scalarParallel (a b x y : Rat) :
    (a+b)*(a*x^2+b*y^2)-a*b*(x+y)^2=(a*x-b*y)^2 := by grind

theorem lossPolynomial (x : Rat) :
    4-(1+x)^2=(1-x)*(3+x) := by grind

theorem lossRemainder (x : Rat) :
    4*(1-x)-(4-(1+x)^2)=(1-x)^2 := by grind

theorem rareConditional : (1/1000 : Rat)*(1-1/1000)/(1/1000) > 2/1000 := by native_decide

theorem radialGradient (s H t : Rat) :
    (3+H*t)*s-(-3*t+H*s)*t=3*(s+t^2) := by grind

theorem axialSquare (t H : Rat) :
    4*(1-t^2)+H*t*(1-t^2)-3 = (1-t^2)-3*t^2+H*t*(1-t^2) := by grind

theorem derivativeGap (a H t : Rat) :
    (1-t)*(1-6*a*(1+t)-2*a*(H+a)*(1+t)^2) =
      2*(1+t)*(-3*a*(1-t)-a*(H+a)*(1-t^2))+(1-t) := by grind

theorem linearTrial (H y : Rat) :
    (3+H-H*y)*(1+y/2)+(H*(2*y-y^2)-5+5*y)/2 -
      (H+1/2)*(1+y/2)=(15/4)*y-H*y^2 := by grind

theorem exponentPower (k H : Rat) :
    (k+1)*(k+3)+(2*k+1)*H=k*(k+4)+3+H*(2*k+1) := by grind

theorem angularTail (a b c d h k e : Rat)
    (eq : a=2*e*b-4*h*d*(k+1)^2*(2*k+5)*c) :
    2*e*b-(k+1)*(2*k+5)*d*(4*h*(k+1)*c)=a := by grind

theorem twoColour (x y : Rat) :
    x*(1+y)+y*(1+x)=x+y+2*x*y := by grind

theorem falseAverage :
    (2*11*2+121/10 : Rat)<(21/10)*(1+10*(11/20))^2 := by native_decide

theorem allOrdersFlag (q : Rat) :
    3*q*(1+q)^2=3*q+6*q^2+3*q^3 := by grind

theorem sameSource (s a : Rat) :
    4*s*a-4*a^2+(s-2*a)^2=s^2 := by grind

theorem conditionalProjection (s a z : Rat) :
    (s-2*a)^2-(s-2*z)^2-4*(a-z)^2 = -4*(a-z)*(s-2*z) := by grind

theorem youngCost (s t e : Rat) :
    e*(s-2*t)^2-e*(1-e)*s^2+4*(1-e)*t^2=(e*s-2*t)^2 := by grind

theorem tiltRadial (s r : Rat) (eq : r^2=25/4+s^2) :
    (3/2+r)^2-3*(3/2+r)-s^2=4 := by grind

theorem twoGramSources (x y a b : Rat) :
    (x+y)*(a+b)+(x-y)*(a-b)=2*(x*a+y*b) := by grind

theorem signedInnovation (x y u v : Rat) :
    ((x-2*u)-(y-2*v))^2=
       (x-y)^2-4*(x-y)*(u-v)+4*(u^2+v^2-2*u*v) := by grind

theorem slopeThree (t : Rat) :
    (t^2+(1-t)^2)^2=1-4*t+8*t^2-8*t^3+4*t^4 := by grind

theorem threeRate : (2*3/(7/15) : Rat) = 90/7 := by native_decide

theorem shiftedEnergy (Ei Ej s t r l v : Rat) (h : l*t=s) (k : v*(r-t)=2*s) :
    -(l*t)*(Ei+Ej)+v*(r-t)*Ei= -s*(Ej-Ei) := by
  rw [h, k]
  grind

end PinOverlap
