import Std
namespace CasimirPlane
open Std Lean.Grind

theorem tangent (p : Rat) : (1-p^2)^2+(1-p^2)*p^2=1-p^2 := by grind
theorem casimir (p b : Rat) :
  b*(1-p^2)-3*p=(2*b+3)*(1-p)-3-b*(1-p)^2 := by grind
theorem mix (p b : Rat) : b*(8*p^2-2)+9*p =
  8*(b*p^2+3*p-b)+6*b-15*p := by grind
theorem high (p : Rat) : 9*(8*p^2-3)=8*(3*p-2)*(3*p+2)+5 := by grind
theorem low (p b : Rat) (h : 3*p ≤ 2) (hb : 2 ≤ b) :
    b ≤ 6*b-15*p := by grind
theorem first (a b x : Rat) :
  (a+b*x)^2=a^2+2*a*b*x+b^2*x^2 := by grind
theorem step2 (x y : Rat) :
   (x-y)*(x+y)=x^2-y^2 := by grind
theorem commutator (i j : Rat) :
  i^3*j-j^3*i=i*j*(i-j)*(i+j) := by grind
theorem endmask (a u s : Rat) : 1-(s+u)*a=1-s*a-u*a := by grind
theorem residual (p r a c : Rat) :
  (p-r)*(a-c)=p*a-p*c-r*a+r*c := by grind
theorem response (w c p b r y : Rat) :
   w*(y-b*p-r*(c-b*w))-(c-b*w)*(p-r*w)=w*y-c*p := by grind
theorem proxy (g b w c : Rat) :
  w*(g-2*b*c+b^2*w)-(c-b*w)^2 = w*g-c^2 := by grind
theorem positiveGap (p q : Rat) :
  p^2 + q^2 - 2*p*q = (p-q)^2 := by grind
theorem heatCross (a b : Rat) :
  1+2*a*b+a^2*b^2=(1+a*b)^2 := by grind
theorem difference (a b : Rat) :
  2*(a^2+b^2)-(a-b)^2=(a+b)^2 := by grind
theorem normcap : (145:Nat)*(9*10^32+10^11+165^2)+81+165*9≤10^37 := by decide
theorem firstcap : (2:Nat)*8000^2*75+3840^2≤10^11 := by decide
theorem neighbourhood : (1:Nat)+12+12*11=145 := by decide
theorem scoreBudget : (38:Nat)*27^2=27702 := by decide
theorem cutCount : (8:Nat)*7=56 := by decide
theorem entireCount : (2:Nat)*(64+16)*56=8960 := by decide
end CasimirPlane
