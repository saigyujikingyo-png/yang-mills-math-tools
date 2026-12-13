import Std

/- Rational checks for the scalar parts of the accompanying estimates.
   These theorems do not formalize the field construction, the measured inputs
   or the statements about all phases. -/
namespace EightState

theorem split (a : Rat) :
    (1+3*a)^2 + 3*(1-a)^2 = 4 + 12*a^2 := by grind

theorem endpoint (z : Rat) :
    (4-3*z)^2 + 3*z^2 = 4 + 12*(1-z)^2 := by grind

theorem second (a : Rat) :
    (1+3*a)^2-(1-a)^2 = 8*a*(1+a) := by grind

theorem curvature (a : Rat) :
    6-16*a*(1-a) = 2+4*(2*a-1)^2 := by grind

theorem fill :
    8*(11/90:Rat)^2 + (1-8*(11/90:Rat))^2 = 3/25 := by decide +kernel

theorem auxTotal :
    (8:Rat)*(11/640)/(11/90)=1+1/8 := by decide +kernel

theorem ordinaryFirst :
    (8:Rat)*(11/640)/(3/25) = 1+7/48 := by decide +kernel

theorem cooled :
    (1:Rat)/(1+(7/48)^2)^2 > 958/1000 := by decide +kernel

theorem characters :
    (1:Rat)+63*(4/100)^4/(12/100)^3 = 1+7/75 := by decide +kernel

theorem circleBudget :
    (8:Rat)*(16/125)+(9/8)*(101/1125)=9/8 := by decide +kernel

theorem radiusBudget :
    (8:Rat)*(16/125)*(1+9/100+(9/100)^2/(2*(1-(9/100)/3))) < 9/8 := by decide +kernel

theorem lostLabel (l m : Rat) :
    2*(l^2+m^2)-(l+m)^2=(l-m)^2 := by grind

theorem prefixRemainder (a b c d : Rat) :
    (a^2+b^2)*(c^2+d^2)-(a*c+b*d)^2 = (a*d-b*c)^2 := by grind

theorem binaryCost (a b : Rat) :
    (a+b)^2-a^2-b^2=2*a*b := by grind

theorem mergeMargin :
    3*(9/8:Rat)/8 < 4/(169/100)-1 := by decide +kernel

theorem logMajorant (r : Rat) :
    (1+r)*(1-r/2+r^2/3) = 1+r/2-r^2/6+r^3/3 := by grind

theorem twoExtensions (x b c : Rat) :
    b*(b*x-(b-1)*c)-(b-1)*c = b^2*x-(b^2-1)*c := by grind

theorem tailStep (u z v : Rat) :
    (1+u)^2*(2*z+v+2*u)-((1+u)^2-(1-z)^2*(1-v)) =
    z^2*(1-v)+2*z*v+3*u^2+2*u^3+(2*z+v)*(2*u+u^2) := by grind

theorem quarterCheck :
    (1011/1000:Rat)*(8/100)^2*(212/100)^2 < 4/100 := by decide +kernel

theorem threeAxes :
    (1011/1000:Rat)*(212/100)^3 < 10 := by decide +kernel

theorem firstPressure (u v : Rat) :
    v^3 + 6*u^2*v-u^3 = (v-u)*(v^2+u*v+u^2)+6*u^2*v := by grind

theorem cellPenalty (h b e : Rat) :
    (h-e)-2*(b+e) = h-2*b-3*e := by grind

theorem twelveTimes :
    (8:Rat)*(15/100)/(1-20/100)=3/2 := by decide +kernel

theorem nineTimes :
    4096*((8:Rat)*(14/100)/(1-19/100)-1)^9 < 1 := by decide +kernel

theorem twentyFourTimes :
    4096*((8:Rat)*(16/100)/(1-25/100)-1)^24 < 1 := by decide +kernel

theorem seamCount (j : Rat) :
    1+2*(j-1)+(j-1)^2=j^2 := by grind

theorem visiblePair :
    (7:Rat)*(20/1000+1/1000)+49/1000=196/1000 := by decide +kernel

theorem visibleEight :
    (1+63*(3/1000:Rat))/(1-1/5)<3/2 := by decide +kernel

theorem scrambledKernel (a b : Rat) :
    a^2-b^2-(a-b)^2=2*b*(a-b) := by grind

end EightState
