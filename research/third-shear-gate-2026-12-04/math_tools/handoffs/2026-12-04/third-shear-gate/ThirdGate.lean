import Std
namespace ThirdGate
open Std Lean.Grind

theorem crossFirst (a b c d e f : Rat) :
    a*(b*f-c*e)+b*(c*d-a*f)+c*(a*e-b*d)=0 := by grind

theorem crossSecond (a b c d e f : Rat) :
    d*(b*f-c*e)+e*(c*d-a*f)+f*(a*e-b*d)=0 := by grind

theorem jointPrice (h w u : Rat) :
    (1-u)*h^2+u*w^2-u*(1-u)*(h+w)^2=((1-u)*h-u*w)^2 := by grind

theorem circleRow (a b x : Rat) :
    (a*x+b*x^2+x^3)^2=x^2*(a+b*x+x^2)^2 := by grind

theorem quadraticChord (s t u a b : Rat) :
    u*(s^2+b*s+a)+(1-u)*(t^2+b*t+a)-
      ((u*s+(1-u)*t)^2+b*(u*s+(1-u)*t)+a)=u*(1-u)*(s-t)^2 := by grind

theorem backwardSquare (a b x : Rat) :
    (1+b*x+a*x^2)-(1+b)=a*x^2+(-b)*(1-x) := by grind

theorem changedEntry (p q v x y z h : Rat) :
    p*x+q*y+(v+h)*z-(p*x+q*y+v*z)=h*z := by grind

theorem keepGram (a b c x y z u v w : Rat) :
    a*(u*a+x*b+y*c)+b*(x*a+v*b+z*c)+c*(y*a+z*b+w*c)=
      u*a^2+v*b^2+w*c^2+2*x*a*b+2*y*a*c+2*z*b*c := by grind

theorem fourRange :
    (1/25 : Rat)^2-(842/4096)*(1/25)+13/4096<0 ∧
    (3/16 : Rat)^2-(842/4096)*(3/16)+13/4096<0 := by grind

theorem sixRange :
    (9/250 : Rat)^2-(659/4096)*(9/250)+17/4096<0 ∧
    (1/8 : Rat)^2-(659/4096)*(1/8)+17/4096<0 := by grind

theorem endpoints : 2*(9+5+6+6+7)=66 ∧ 4*4*8=128 ∧ 2*24*24=1152 := by decide

end ThirdGate
