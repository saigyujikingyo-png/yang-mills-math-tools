import Std

namespace LineWindow
open Std Lean.Grind

theorem cubicWindow (x : Rat) :
   1-(1-3*x)*(12*x-1)^2=3*x*(12*x-3)^2 := by grind

theorem cubicFloor (x : Rat) :
   3*x*(12*x-3)^2-81 = 27*(4*x-3)*(4*x^2+x+1) := by grind

theorem monotoneDen (z g d : Rat) :
    (1+g*z^2)*(d+g*z)^2-(d+g*z^2)*(1+g*z)^2 =
     (d-1)*(d+g*z^2*(d+1)+2*g^2*z^3-g^2*z^2) := by grind

theorem eightExtremal (z : Rat) :
    1-8*z*(1-2*z)=(4*z-1)^2 := by grind

theorem purRoot (p z g : Rat) :
    p*(1+g*z)^2-(1+g*z^2)=(p*g^2-g)*z^2+2*p*g*z+(p-1) := by grind

theorem support4 :
    (58 : Nat)*(10^80 + 6*6944475950^8)^2 >
    100*(10^160+6*6944475950^16) := by decide

theorem support6 :
    (67 : Nat)*(10^60 + 6*5793692768^6)^2 >
    100*(10^120+6*5793692768^12) := by decide

theorem orbit4 : (58 : Nat)*(4^8+6*3^8)^2>100*(4^16+6*3^16) := by decide

theorem orbit6 : (67 : Nat)*(4^6+6*3^6)^2>100*(4^12+6*3^12) := by decide

theorem tailSix (x b u : Rat) :
   (b^2+2*b*u+3*u^2)*x^2-2*u*(b+u)^2*x+b*(b+2*u)*u^2-x^4 =
   (b-x)*(x-u)^2*(x+b+2*u) := by grind

theorem linearPenalty (r h e : Rat) :
   (r-(1-e)*h-e*(1-h))^2-4*e*(1-e)*h*(1-h) =
   (r-h-e)^2-4*e*h*(1-r) := by grind

theorem gramAngle (a b c d : Rat) :
   (a*c+b*d)^2+(a*d-b*c)^2=(a^2+b^2)*(c^2+d^2) := by grind

theorem overlapCounts : (10 : Nat)+60+30=10^2 := by decide

theorem fiveMoment (a b t : Rat) :
   25+200*a^2+4*(10*t+60*b*a^2+30*a^4) =
   (5+20*a^2)^2+40*(t-a^4)+240*a^2*(b-a^2) := by grind

theorem fourthIsotropic (w : Rat) :
   (1-3*w)^2+3*w^2=1-6*w+12*w^2 := by grind

theorem wronskian (g h m k l d a : Rat) :
   h*(m+l-2*d*k)-k*(g+a-2*d*h)=(h*m-k*g)+(h*l-k*a) := by grind

theorem phase (x y : Rat) :
   (1-x*y)^2+(x+y)^2=(1+x^2)*(1+y^2) := by grind

theorem normOne (u y s : Rat) :
   s*(1-u*y)+u*(1+s*y)=s+u := by grind

theorem derivativeSquare (h z : Rat) :
    (z+1)^2-(z+h)^2=(1-h)*(2*z+1+h) := by grind

theorem filterLower (t : Rat) :
   (t^2-4)*t^2-(t^2-4)^2=4*(t^2-4) := by grind

theorem phiPeriod (x y : Rat) :
   (1-x^2)*y=(1-x)*(1+x)*y := by grind

theorem mergeInput (s h : Rat) :
    2*(s^2+h^2)-(s-h)^2=(s+h)^2 := by grind

theorem widthCoarse : 450*(7541850 : Nat)<3501469848 := by decide

theorem widthFine : 450*(22408922 : Nat)<11082544176 := by decide

theorem coarseGain : 25*(111553 : Nat)*25000000000000 < 72075901*1000000000000 := by decide

theorem fineGain : 25*(25371 : Nat)*1562500000000 < 2228543*500000000000 := by decide

end LineWindow
