import Std
namespace CharacterShift
open Std Lean.Grind

theorem sameArm (s0 s1 s2 a : Rat) (h : a*s1=s2) :
  s1*(s1-a*s0)=s1^2-s0*s2 := by grind

theorem wrongArm (s1 s2 a : Rat) (h : a*s1=s2) :
  s2-a*s1=0 := by grind

theorem diffSquare (x a : Rat) :
  x*(1-x)*(x-a)^2-x*(1-x)^2*(x-a)^2=x^2*(1-x)*(x-a)^2 := by grind

theorem synthetic (a q r x : Rat) :
  2*a*r+x*r^2+2*(a+x*r)*q+x*q^2=2*a*(r+q)+x*(r+q)^2 := by grind

theorem detGap (a b c d e : Rat) :
  (a*c-b^2)*(c*e-d^2)-(b*d-c^2)^2 =
    c*(a*c*e+2*b*c*d-a*d^2-b^2*e-c^3) := by grind

theorem blind1 (a b c d : Rat) :
  a*(b*d-c^2)+b*(b*c-a*d)+c*(a*c-b^2)=0 := by grind

theorem blind2 (a b c d : Rat) :
  b*(b*d-c^2)+c*(b*c-a*d)+d*(a*c-b^2)=0 := by grind

theorem response (a b c d e : Rat) :
  c*(b*d-c^2)+d*(b*c-a*d)+e*(a*c-b^2) =
   a*c*e+2*b*c*d-a*d^2-b^2*e-c^3 := by grind

theorem lift (x y r : Rat) (h : (1-x)*y=1-r) :
   (1-x)^2*y^2=1-2*r+r^2 := by grind

theorem interval (x : Rat) :
   1-(4*x-1)^2=8*x*(1-2*x) := by grind

theorem newton (a b c : Rat) :
   (a-b-c)^2-4*b*c=a^2+b^2+c^2-2*a*b-2*a*c-2*b*c := by grind

theorem coshRec (x u v : Rat) :
   2*(4*x-1)*u-v=6*u-v-8*(1-x)*u := by grind

theorem firstCharge (x u r : Rat) :
   2*x*u=(2*x*u-r)+r := by grind

theorem hinge (a b c d : Rat) :
   (a*b+c*d)^2+(a*d-c*b)^2=(a^2+c^2)*(b^2+d^2) := by grind

theorem price : (32:Rat)/88-2/11=2/11 := by grind

theorem tail (a b c x y : Rat) :
  a*(x-y)+b*(y-c)=a*x+(b-a)*y-b*c := by grind

theorem phase (a b c d : Rat) :
  a^2+2*a*b*c+b^2-(a+b*d)^2=2*a*b*(c-d)+b^2*(1-d^2) := by grind

theorem grid (r t : Rat) :
  (r^2-1)-(t^2-1)=(r-t)*(r+t) := by grind
end CharacterShift
