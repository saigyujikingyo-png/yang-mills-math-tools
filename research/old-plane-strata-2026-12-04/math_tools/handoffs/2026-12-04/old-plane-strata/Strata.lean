import Std
namespace Strata
open Std Lean.Grind

theorem splitNumerator (a b x y : Rat) :
    b*(a+b)*x^2+a*(a+b)*y^2-a*b*(x+y)^2=(b*x-a*y)^2 := by grind

theorem splitReader (p q r : Rat) :
    (p+q)*(r+r)-(p+q)^2=2*r*p+2*r*q-p^2-2*p*q-q^2 := by grind

theorem signedMass (w a b : Rat) :
    w*(a-b)=2*w*a-w*(a+b) := by grind

theorem bothWalls (x y a m : Rat) :
    ((x+y)/2-a)*m+((x-y)/2)*m=(x-a)*m := by grind

theorem crossCost (e o : Rat) : (e+o)^2=e^2+2*e*o+o^2 := by grind

theorem literalCost (g m : Rat) :
    (g+3*m/5)^2=g^2+6*g*m/5+9*m^2/25 := by grind

theorem fourArms (a b c d : Rat) :
    (a+b+c+d)^2-(a^2+b^2+c^2+d^2)=2*(a*b+a*c+a*d+b*c+b*d+c*d) := by grind

theorem tiltedNull (a b x y : Rat) : a*x+b*y+(-a*x-b*y)=0 := by grind

theorem signedEllipsoid (a b x y : Rat) :
    a^2*x^2+2*a*b*x*y+b^2*y^2=(a*x+b*y)^2 := by grind

theorem finiteCircle : 2*(2*19+9+6+2+1+4)=120 ∧
    2*(6+2+3+3+1)=30 ∧ 2*24*24*16=18432 := by decide
end Strata
