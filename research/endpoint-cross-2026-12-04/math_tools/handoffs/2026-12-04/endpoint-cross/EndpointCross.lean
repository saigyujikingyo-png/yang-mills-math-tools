import Std

namespace EndpointCross
open Std Lean.Grind

theorem affineCorner (a a' b b' : Rat) :
    (a+b)-(a'+b)-(a+b')+(a'+b')=0 := by grind
theorem rowSwap (a b c d : Rat) :
    c-a-d+b=-(a-c-b+d) := by grind
theorem colSwap (a b c d : Rat) :
    b-d-a+c=-(a-c-b+d) := by grind
theorem twoLabels (s a b c d : Rat) :
    s*(a-c-b+d)=s*a+(-s)*c+(-s)*b+s*d := by grind
theorem numeratorOne (h u a d : Rat) (eq : h*u=a+d) :
    u-a=d-(h-1)*u := by grind
theorem numeratorTwo (h u a d : Rat) (eq : h*u=a+d) :
    h*(u-a)=d-(h-1)*a := by grind
theorem trueJointCost (h u a : Rat) :
    (u-a)*(h*(u-a))=h*(u-a)^2 := by grind
theorem fourthPower (l : Rat) : (l*l)^2=l^4 := by grind
theorem remainderGram (r s k a b : Rat) :
    (a-k*r*r)*(b-k*s*s)=a*b-k*(a*s*s+b*r*r)+k*k*r*r*s*s := by grind
theorem staticRaw (raw fixed extra : Rat) :
    (raw-fixed)-extra=raw-(fixed+extra) := by grind
theorem orientedDiff (r s a b : Rat) :
    (r+a)-(s+b)-(r-s)=a-b := by grind
theorem frozenCoefficients : (1/256-11/64+1 : Rat)=213/256 := by grind
theorem signedAbsoluteBudget : (1/64+1/256+11/64+1 : Rat)=305/256 := by grind
theorem workingRisk : (72:Rat)*(5/100)/128=9/320 := by grind
theorem oppositeSign : (-5997/81923750 : Rat)<0 ∧ (17739/524312000 : Rat)>0 := by grind
theorem staticFee : 16*(301/16:Rat)*12*(42/100)^24 < 3278920/1000000000000 := by grind
theorem unpinnedFee : 6*(301/16:Rat)*12*(42/100)^48 < 1117/1000000000000000000 := by grind

end EndpointCross
