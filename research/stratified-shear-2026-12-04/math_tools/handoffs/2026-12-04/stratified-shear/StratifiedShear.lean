import Std

namespace StratifiedShear
open Std Lean.Grind

theorem splitOldLabel (a x : Rat) : ((1+a)*x-(1-a)*x)/2=a*x := by grind
theorem recoverBare (s m : Rat) : (s-3/5)*m+3*m/5=s*m := by grind
theorem remoteContrast (n f m : Rat) :
    ((n+f)/2-3/5)*m-(n-f)*m/2=(f-3/5)*m := by grind
theorem recenterRow (a h m n : Rat) :
    n-(a+h)*m=(n-a*m)-h*m := by grind
theorem threeCentered (a b c : Rat) :
    3*(a^2+b^2+c^2)-(a+b+c)^2=(a-b)^2+(a-c)^2+(b-c)^2 := by grind
theorem signedPair (g h u v : Rat) :
    (g-h)*(u-v)=g*u+h*v-g*v-h*u := by grind
theorem blindRow (a b c d e f : Rat) :
    a*(b*f-c*e)+b*(c*d-a*f)+c*(a*e-b*d)=0 := by grind
theorem livePositive : (3/1024:Rat)>0 := by grind
theorem asymptoticCoefficient : (440/36:Rat)=110/9 := by grind

end StratifiedShear
