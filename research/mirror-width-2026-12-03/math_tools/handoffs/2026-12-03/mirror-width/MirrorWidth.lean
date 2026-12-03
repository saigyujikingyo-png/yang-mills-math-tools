import Std
namespace MirrorWidth
open Std Lean.Grind
set_option maxHeartbeats 1600000

theorem aliasBound (r u : Rat) :
    (1-r*u)^2 + r^2*(1-u^2) = 1-2*r*u+r^2 := by grind
theorem opposite (x y : Rat) : (x+y)^2-(x-y)^2=4*x*y := by grind
theorem twoSheets : 2*2*3*2*3^3=648 := by decide +kernel
theorem foldedMarginal : (648:Rat)/3+3^3=243 := by decide +kernel
theorem positiveTail : (648:Rat)/2+243=567 := by decide +kernel
theorem inverseSum : 567+243=810 := by decide +kernel
theorem split (a b x y : Rat) :
    (a^2+b^2)*(x^2+y^2)-(a*x+b*y)^2=(a*y-b*x)^2 := by grind
theorem cothTest : (1:Rat)/4+2+7/4=4 := by decide +kernel
theorem sinhBound : 3*(41:Rat)/160<4/5 := by decide +kernel
theorem ball : (10:Rat)/9*(41/40)*(100/97)<(11/10)^2 := by decide +kernel
theorem maxIntegral : 1+3*(1+3+6+6)=49 := by decide +kernel
theorem old :
    1/(271/100:Rat)^8+810*(11/10)^3/(6*(314/100)^2)*49/(16*(271/100)*4^4)<82/1000 :=
  by decide +kernel
theorem other :
    1/(271/100:Rat)^10+1944*(11/10)^3/(6*(314/100)^2*5^4)<71/1000 :=
  by decide +kernel
theorem sqrtCut : (287/1000:Rat)^2>82/1000 := by decide +kernel
theorem innovation : 99/100-(1/10+287/1000:Rat)^2>84/100 := by decide +kernel
theorem phase (a b s t : Rat) :
    (a*t-b*s)^2+(a*s+b*t)^2=(a^2+b^2)*(s^2+t^2) := by grind
theorem jumpAngle : (7/8:Rat)^2>3/4 := by decide +kernel
theorem jumpDeduct : (1/8:Rat)-2*(1/55+1/2^42)>1/16 := by decide +kernel
theorem cap : (255/256:Rat)^128>=1/2 := by decide +kernel
theorem jumpNorm : (1:Rat)/2^120-1/2^225>1/2^121 := by decide +kernel
theorem lowMoment : 128^2*5^4<2^24 := by decide +kernel
theorem highDegree : 4*(2*2^14+1+256)<2^18 := by decide +kernel
theorem minGram : 2*(527+2^23)<2^25 := by decide +kernel
theorem boundary : 2*3*(12+6)=108 := by decide +kernel
theorem packing : 3*9^3*5*108*16<2^25 := by decide +kernel
theorem window : (16-8)^3*(16-4)*16>=16^4 := by decide +kernel
theorem grow : 17+4*4096<2^15 := by decide +kernel
theorem sizes : (2^30:Nat)*(2^15)^3=2^75 := by decide +kernel
theorem horizon : (15:Nat)+2^75+2^28<2^79 := by decide +kernel
theorem ratio : (2:Rat)/2^10<1/100 := by decide +kernel
theorem doublePoint (a b c d : Rat) :
    (a-b)^2+(c-d)^2=a^2+c^2-2*(a*b+c*d)+b^2+d^2 := by grind
theorem Schur (g x b : Rat) :
    g*(2*b*x-g*b^2)+(x-g*b)^2=x^2 := by grind
theorem paired (a b x y : Rat) :
    a*x+b*y=(a+b)*(x+y)/2+(a-b)*(x-y)/2 := by grind
theorem signChange : (-20:Rat)/(5*12^4)= -1/5184 := by decide +kernel
theorem radiusFour : (20475:Rat)/1000000>1/100 := by decide +kernel
theorem radiusFive : (7282:Rat)/1000000<1/100 := by decide +kernel
theorem greenBudget :
    (1:Rat)/2^41+1/2^52+1/2^70+1/2^42<1/2^40 := by decide +kernel
theorem tailBudget : (2:Rat)^40*2^12*8/2^126<1/2^70 := by decide +kernel
theorem twoTimeWidth : (2^15:Nat)*22*2^22+1=3023656976385 := by decide +kernel
theorem uniformPhase : 2*108*16*2^2*7^3*5<2^32 := by decide +kernel
theorem growthPhase : (3/2:Rat)^2*(9/7)^3*(7/5)<16 := by decide +kernel
theorem fieldScale : (7/5:Rat)^9<2^8 := by decide +kernel
theorem radiusScale : (45:Nat)^3*5^9<=2^(24+15) := by decide +kernel
theorem liftDegree : 9+4*24<=128 := by decide +kernel
theorem twoStepRelative : (2^24:Nat)+2+10<22*2^20 := by decide +kernel
theorem gramMirror (p q x y : Rat) :
    (p-x)*(q-y) = p*q - p*y - x*q + x*y := by grind
theorem blockRate (m : Nat) (h : 22<=m) : 2*(m+1)<4*m := by omega
theorem blockBudget :
    (13:Nat)*4*2=104 ∧ 2^8/2-104=24 := by decide +kernel
theorem residualCross (x y a b : Rat) :
    (a^2+b^2)*(x^2+y^2)-(a*x-b*y)^2=(a*y+b*x)^2 := by grind
theorem pairContraction (x y r : Rat) :
    x^2-y^2+(y-r)^2 = x^2-2*y*r+r^2 := by grind
end MirrorWidth
