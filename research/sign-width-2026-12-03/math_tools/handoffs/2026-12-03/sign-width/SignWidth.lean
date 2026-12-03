import Std
namespace SignWidth
open Std Lean.Grind
set_option maxHeartbeats 1800000

theorem contact (t u : Rat) :
    (t-u)^2 = t^2 + u^2 - 2*t*u := by grind
theorem jump_sign (x : Rat) : -((-x)*x) = x^2 := by grind
theorem anti (t u t' u' : Rat) :
    t*u' - t'*u = -(u*t'-u'*t) := by grind
theorem contact_mass : (8:Rat)*(49/50-(49/50)^3/3)/(22/7)^2 > 53/100 := by decide +kernel
theorem cutoff : (2:Rat)*(16/255)*(1-12/100*113/100)>107/1000 := by decide +kernel
theorem strip_cost : (2:Rat)*8/10^15/(9/10)<2/10^14 := by decide +kernel
theorem old_response : (4:Rat)/10^9/10-2/10^14 > 4/10^9/20 := by decide +kernel
theorem moment2 (a b c d : Rat) :
    a*(c^2*b-2*b*c*d+a*d^2)-(a*d-b*c)^2 = b*c^2*(a-b) := by grind
theorem moment_shift (b c d : Rat) :
    b*(b^2*d-2*b*c*c+c^2*b) = b^2*(b*d-c^2) := by grind
theorem moment_product (a b c d : Rat) :
    (a*c-b^2)*d^2 = (a*d)*(c*d)-(b*d)^2 := by grind
theorem measurePair (p q x y : Rat) :
    (p+q)*(p*x^2+q*y^2)-(p*x+q*y)^2=p*q*(x-y)^2 := by grind
theorem twoPointProduct (p q x y : Rat) :
    (p*x+q*y)*(p*x^3+q*y^3)-(p*x^2+q*y^2)^2=p*q*x*y*(x-y)^2 := by grind
theorem cancelOne (a b c d : Rat) :
    b*c-a*d=-(a*d-b*c) := by grind
theorem gini (a b c d : Rat) :
    (a*c-b^2)*(b*d-c^2) =
      a*b*c*d-a*c^3-b^3*d+b^2*c^2 := by grind
theorem crossDet (a b c d x y z : Rat) :
    (a*x+b*y)*(c*y+d*z)-(a*y+b*z)*(c*x+d*y)=(a*d-b*c)*(x*z-y^2) := by grind
theorem angleTrace (a b : Rat) : (1-a)+(1-b)-(1-a*b)=(1-a)*(1-b) := by grind
theorem normTransfer (a b : Rat) :
    (a-b)^2-a^2/4=(a/2-b)*(3*a/2-b) := by grind
theorem elapse (x y : Rat) :
    (x-y)*(x^3-y^3)=(x-y)^2*(x^2+x*y+y^2) := by grind
theorem tiltLoss (u v : Rat) : (u+v)^2+(u-v)^2=2*(u^2+v^2) := by grind
theorem coincidence (u : Rat) :
    2*(1-u^2)-u^2=2-3*u^2 := by grind
theorem traceConstant : (213:Rat)+20*4+(6/5)*15=311 := by decide +kernel
theorem vertical : (999:Rat)/1000/45-622/37^3-(32/5)/37^2>1/200 := by decide +kernel
theorem uniformVertical :
    (999:Rat)/1000/(51/10)-(19/5)/4^3-(11/20)/4^2>1/10 := by decide +kernel
theorem cost : (3:Rat)/2+(306/10)*(33/10)+(102/10)*4<144 := by decide +kernel
theorem exponent : (4:Rat)+7/5+12+2+144<164 := by decide +kernel
theorem inverseOne : 16395*16+150+4*91<263000 := by decide +kernel
theorem stencilTwo : 7*(1+4*3)=91 := by decide +kernel
theorem inverseTwo : 456521*21+264000+6*1183<9900000 := by decide +kernel
theorem radius : 9900000+18+3500<10000000 := by decide +kernel
theorem ratio : 14*10000 < 2^98 := by decide +kernel
theorem phase (n : Nat) :
    2*(540000+36000*(n+1))≤330*(3500+1000*n) := by omega
theorem anglePower (a b c d : Rat) :
    (a*c+b*d)^2+(a*d-b*c)^2=(a^2+b^2)*(c^2+d^2) := by grind
theorem schur (a b c x y : Rat) :
    a*(a*x^2+2*b*x*y+c*y^2)=(a*x+b*y)^2+(a*c-b^2)*y^2 := by grind
theorem uniformIdentity (n : Rat) : (n+2)^2-(n+1)*(n+3)=1 := by grind
theorem residualSquare (c r u x : Rat) :
    (c*x-r*u)^2=c^2*x^2-2*c*x*r*u+r^2*u^2 := by grind
theorem interiorBound : 7*8*2^12 < 2^20 := by decide +kernel
end SignWidth
