import Std
namespace PhaseDifference
open Std Lean.Grind

theorem cleared (d a b h x y : Rat) :
  (d*a+h*x)*(d*b+h*y)-d*(d*a*b+h*(a*y+b*x)+d*x*y) =
    (h^2-d^2)*x*y := by grind
theorem maxDecomposition (u v a b : Rat) :
  u*a^2+2*v*a*b+v*b^2=(u-v)*a^2+v*(a+b)^2 := by grind
theorem sharp (j l : Rat) :
  (2*j+1+2*l)^2-(2*j+1)*(2*j+1+4*l)=4*l^2 := by grind
theorem square (x a b c d : Rat) :
  x^2*(d*b-a^2)+(d*c-x*a)^2=d*(d*c^2-2*x*a*c+x^2*b) := by grind
theorem scaled (a b v k : Rat) :
  (a+k*b)*v-(a+b)*v=(k-1)*b*v := by grind
theorem denominator (t c q a b d e : Rat) :
 (1+t*c^2)*(q*d-e) -
 (2*c*(b-d)-c^2*(a-b+t*(b-d))-(1+t*c^2)*(1-q)*d) =
 d-e-2*c*(b-d)+c^2*(a-b+t*(b-e)) := by grind
theorem row (a b d e : Rat) :
 6144*(d-e-2*(1/32)*(b-d)+(1/32)^2*(a-b+1/6*(b-e)))=
 6*a-389*b+6528*d-6145*e := by grind
theorem primary (a b d : Rat) :
 49152*((b-d)/16-(a-b+(b-d)/6)/1024-(1+1/6144)*d/8)=
 -48*a+3112*b-(3064+6145)*d := by grind
theorem modes (a b d : Rat) :
 24576*((b-d)/16-(a-b+(b-d)/6)/1024-(1+1/6144)*d/4)=
 -24*a+1556*b-(1532+6145)*d := by grind
theorem filterOne (z : Rat) : 1-(2*z-z^2)=(1-z)^2 := by grind
theorem filterTwo (z : Rat) : 1-(6*z^2-8*z^3+3*z^4)=(1-z)^3*(1+3*z) := by grind
theorem firstMax (y : Rat) :
  4*y^3-27*(y-1)=(2*y-3)^2*(y+3) := by grind
theorem secondMax (y : Rat) :
  4*y^3-27*(y-1)^2=(y-3)^2*(4*y-3) := by grind
theorem bothSigns (u v a b : Rat) :
  (a-b)-2*(u*a-v*b)+(u^2*a-v^2*b)=a*(1-u)^2-b*(1-v)^2 := by grind
theorem flip (x y : Rat) : (x-y)^2+(x+y)^2=2*(x^2+y^2) := by grind
theorem flux (z a b c d e f g : Rat) :
 (z+a+b+c+d+e+f+g)+(z-a+b-c+d-e+f-g)=2*(z+b+d+f) := by grind
theorem charge (p q : Rat) :
 (p+q)^2+(p-q)^2=2*(p^2+q^2) := by grind
theorem fullCone (z a b c d e f g : Rat) :
 (z+a+b+c+d+e+f+g)-(z-a-b+c-d+e+f-g)=2*(a+b+d+g) := by grind
theorem crossed (u v x y : Rat) :
 (u*x+v*y)^2+(u*y-v*x)^2=(u^2+v^2)*(x^2+y^2) := by grind
theorem shifts : 1+2+2+2+2+1=10 := by decide
theorem observations : 32*64+48*72=5504 := by decide
theorem correction : (1/((2*(1:Rat)+1)*(1+1)))=1/6 := by grind
theorem noiseLine : (1+(1:Rat)/6*((1:Rat)/32)^2)=6145/6144 := by grind
theorem bound : 2857378*6144>2856913*6145 := by decide
end PhaseDifference
