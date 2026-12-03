import Std
namespace ForwardRank
open Std Lean.Grind

theorem cutCount : (1:Nat)+4*(4-1)=13 := by decide
theorem weight : (2:Nat)*(13+4)+4=38 := by decide
theorem rangeMin : (6:Nat)^4>900 ∧ (18:Nat)^4>5400 := by decide
theorem badSigns (r : Rat) :
    8*r-4*(1+r)/1800-1/2000 = (14396*r-4)/1800-1/2000 := by grind
theorem margin : (8:Nat)*1800*2000>4*(2881+1)*2000+1800*2881 := by decide
theorem scalarCost : (6:Nat)^8>8*400^2 := by decide
theorem exponent : (19:Nat)+5*54+3<300 := by decide
theorem charBudget (v : Rat) (h : 3 ≤ v) :
    4*v ≥ 288/25 := by grind
theorem character (a b c d : Rat) :
    (a*b^4+c*d^4)/2-a*b^4/2=c*d^4/2 := by grind
theorem split (x y : Rat) :
    (x-y)^2=x^2+y^2-2*x*y := by grind
theorem twoPoints (a b x y : Rat) :
   (a+b)*(a*x^2+b*y^2)-(a*x+b*y)^2=a*b*(x-y)^2 := by grind
theorem tilt (a b x y : Rat) :
  (a*x+b*y)*(a*x^3+b*y^3)-(a*x^2+b*y^2)^2=a*b*x*y*(x-y)^2 := by grind
theorem crossed (a b x y : Rat) :
   (a*x+b*y)*(a*x^4+b*y^4)-(a*x^2+b*y^2)*(a*x^3+b*y^3)=
     a*b*x*y*(x-y)^2*(x+y) := by grind
theorem comparison (a b x y : Rat) :
  (a*x+b*y)*(a*y+b*x)-(a+b)^2*x*y=a*b*(x-y)^2 := by grind
theorem twoTimes (x y : Rat) :
  (x^2-y^2)^2-4*x*y*(x-y)^2=(x-y)^4 := by grind
theorem coldSmall : (100:Nat)*(100^2+43^2)<58*143^2 := by decide
theorem coldBig : (100:Nat)*(100^2+27^2)<67*127^2 := by decide
theorem thermalSmall : (2:Nat)*43^27*10^13 < 2540*100^27 := by decide
theorem thermalBig : (2:Nat)*27^21*10^15 < 2290*100^21 := by decide
theorem circleSmall : (126558559396:Nat)*201996059-4929096895^2=1268334030410779339 := by decide
theorem circleBig : (126873602679:Nat)*245871890-4989763689^2=6296910809731904589 := by decide
end ForwardRank
