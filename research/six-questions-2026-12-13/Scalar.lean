import Std

/- Arithmetic audit of the scalar reductions. No analytic continuation, RG, or
   phase theorem is assumed to be machine-checked in this file. -/
namespace PhysicalAudit

theorem cycleIdentity (a b c d e f : Rat) :
    (a*b*c)*(d*e*f) = (a*f)*(b*d)*(c*e) := by grind

theorem twin (v : Rat) :
    12*(1+v^2)*(1-v^2)-3*(1+v^2)*(1-v^3)-8*(1-v^3) =
    (1-v)*(1+v-2*v^2+9*v^3-3*v^4) := by grind

theorem twinSlack (v : Rat) :
    1+v-2*v^2+9*v^3-3*v^4-6*v^3 =
    (1-v)*(1+2*v+3*v^3) := by grind

theorem cutoff (v : Rat) :
    2*(1-v^2)-(1-v^3)-(1-v) = v*(1-v)^2 := by grind

theorem threeHalves (a b : Rat) :
    a^3 + b^3 = (a^2+b^2-a*b)*(a+b) := by grind

theorem twoRootThird (a b : Rat) :
    2*(a^3+b^3)-3*(a+b)*(a^2+b^2)+(a+b)^3 = 0 := by grind

theorem triple (a b c : Rat) :
    2*(a^3+b^3+c^3)-3*(a+b+c)*(a^2+b^2+c^2)+(a+b+c)^3 =
    6*a*b*c := by grind

theorem sameWeight (d o : Rat) :
    (1-d+o)^2=1-2*d+2*o+(d-o)^2 := by grind

theorem halfTail (x : Rat) :
    (1+x^2+(1-x)^2)^2 = 2*(1+x^4+(1-x)^4) := by grind

theorem pressureChange (x y z : Rat) :
    2*(2*x-y)=3*x-z+(x+z-2*y) := by grind

theorem pressureLower (x y z : Rat) (hy : 9*y ≤ 4*x+3*z) :
    x+3*z ≤ 9*(x+z-2*y) := by grind

theorem pressureFourteen (x y z : Rat) (hz : 0 ≤ z)
    (hedge : x+3*z ≤ 9*(x+z-2*y)) :
    2*x-y ≤ 14*(x+z-2*y) := by grind

theorem cycleSquare (w h v : Rat) :
    (v - w + 2 * h) * w = (v*w - (w - h)^2)+h^2 := by grind

theorem twoWeightedArms (x y a b : Rat) :
    (a+b)*(a*x^2+b*y^2) - (a*x+b*y)^2 = a*b*(x-y)^2 := by grind

theorem twoSteps (x : Rat) :
    2*(1-x)-(1-x^2)=(1-x)^2 := by grind

theorem mass (c x : Rat) :
    c+(1-c)*(1-x)=1-(1-c)*x := by grind

theorem tripleContribution (x y : Rat) :
    1-(x+y)^3 + x^3+y^3 = 1 - 3*x*y*(x+y) := by grind

theorem meetingFactors (w : Rat) :
    (w-1/5)^2-(9/50)*w = (w-1/2)*(w-2/25) := by grind

theorem threeQuarter (v d : Rat) :
    v^2+d*(1-v^2-d)=(1-d)*(v^2+d) := by grind

theorem newTerm (x0 x1 x2 x3 x4 : Rat) :
    (x0+x4-2*x2) =
        (x0+x2-2*x1)+2*(x1+x3-2*x2)+(x2+x4-2*x3) := by grind

theorem meetingGate :
    (1-(41:Rat)/50)*(1-1/2) = (1-1/2-1/5)^2 := by decide +kernel

theorem realExit :
    (7:Rat)/4 * (3892/1000 - 388866/100000) > 331/100000 := by decide +kernel

theorem threeTimes :
    (175:Rat)/10000/((7:Rat)/4*3) > 331/100000 := by decide +kernel

theorem cool104 :
    (69:Rat)/100/(2*104) > 331/100000 := by decide +kernel

theorem pressureExponent :
    (18:Rat)*7*7>8*5*22 := by decide +kernel

theorem shellSlope (x : Rat) :
    4*(1+x)*(45+90*x+20*x^2)-15*x*(45+30*x+4*x^2) =
      (20*x+58)*(x-17/10)^2+22*x/5+619/50 := by grind

theorem kernelExponent (u m s : Rat) (h : u^2 = 2*s*m) :
    (4*u)^2 = 32*s*m := by grind

theorem twoCovers (x y : Rat) :
    2*x^2 + 2*y^2 = (x+y)^2 + (x-y)^2 := by grind

theorem smallWindow (y : Rat) :
    ((1+y)^4-y^4)-(1+2*y+5*y^2) = 2*y+y^2+4*y^3 := by grind

theorem originLoss :
    (4:Rat)/9 = 25*(4/225) := by decide +kernel

theorem spinPolynomial (u : Rat) :
    45*u^2 + 30*u*(1-u)+4*(1-u)^2 =
          4*(1+11*u/2+19*u^2/4) := by grind

theorem angularDerivative (u : Rat) :
    4*(2*(1-u)*(11/2+19*u/2)-(1+11*u/2+19*u^2/4)) =
            40+10*u-95*u^2 := by grind

theorem shellCutoff :
    (221:Rat)*(4059/1250) < 720-(201/200)^6 := by decide +kernel

theorem shellEndpoint :
    let u : Rat := (200/201)^2
    (1-u)*(1+11*u/2+19*u^2/4)^2 > 1 := by decide +kernel

theorem shellAsymptotic :
    ((4059:Rat)/1250)/(720^2-(201/200)^6)<627/100000000 := by decide +kernel

end PhysicalAudit
