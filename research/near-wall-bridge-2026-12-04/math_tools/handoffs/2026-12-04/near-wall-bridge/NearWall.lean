import Std

namespace NearWall
open Std Lean.Grind

theorem monomialMetric (x y z : Rat) :
    (x^2+y^2+z^2)^2=x^4+y^4+z^4+2*((x*y)^2+(x*z)^2+(y*z)^2) := by grind

theorem symmetricReal (a b c d x y : Rat) :
    x*(a*x+b*y)+y*(c*x+d*y)=a*x^2+(b+c)*x*y+d*y^2 := by grind

theorem perpendicularDirection (x y : Rat) :
    x/256-11*y/64+(11*y/64-x/256)=0 := by grind

theorem symSchur (a c p q : Rat) (ha : a ≠ 0) :
    (q-c*p/a)^2*a^2=(a*q-c*p)^2 := by grind

theorem youngRemainder (x h : Rat) : x^2-4*h*(x-h)=(x-2*h)^2 := by grind

theorem finiteReader (a b : Rat) : (a-b)^2=a^2-2*a*b+b^2 := by grind

theorem twoPlanes (r e : Rat) (h : r=1-e) : (1+r)/2=1-e/2 := by grind

theorem threePlanes (r e : Rat) (h : r=1-e) : (1+2*r)/3=1-2*e/3 := by grind

theorem twoProbePooled (y : Rat) : (y-y)/2=0 := by grind

theorem scalarDoublet (x y : Rat) : (x+2*y)^2-8*x*y=(x-2*y)^2 := by grind

theorem riskCharge : (2*(7188:Rat)/1000000 + 15*175/10000/94 + 15/1000)
    < 3217/100000 := by grind

end NearWall
