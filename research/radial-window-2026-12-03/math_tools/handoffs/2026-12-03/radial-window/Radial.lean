import Std
namespace RadialWindow
open Std Lean.Grind

theorem stage1 (z : Rat) :
   (1-z)^2=1-2*z+z^2 := by grind

theorem stage2 (z : Rat) :
   (1-z)^2*(1-z/4)^2=1-5/2*z+33/16*z^2-5/8*z^3+z^4/16 := by grind

theorem shortRow (z : Rat) :
   (1-z)^2*(1-z/2)^2=1-3*z+13/4*z^2-3/2*z^3+z^4/4 := by grind

theorem oddRow (z : Rat) :
   (1-z)^2*(1-z/4)=1-9/4*z+3/2*z^2-z^3/4 := by grind

theorem negativeMode :
   (1:Rat)-2*(1/2)-1/2= -1/2 := by grind

theorem strictCorrection :
   (9/4:Rat)*(1-8/1000)*(2/3)>148/100 := by grind

theorem laplace (s q : Rat) :
   (s+q)-(s+1)=q-1 := by grind

theorem simplification (s b : Rat) :
   (s+b)^2-4*s*b=(s-b)^2 := by grind

theorem derivative (s b : Rat) :
   6*s*(s+b)^5-2*(s+b)^6 = 2*(2*s-b)*(s+b)^5 := by grind

theorem realPair (x y : Rat) :
   (x^2-y^2)*(x^2-y^2)=(x-y)^2*(x+y)^2 := by grind

theorem parity (a b : Rat) :
   (a+b)^2+(a-b)^2=2*(a^2+b^2) := by grind

theorem virtual (x y u v : Rat) :
   x*(u-v)+y*(v-u)=(x-y)*(u-v) := by grind

theorem stencil (d b : Rat) :
   (d+b)+(d-b)=2*d := by grind

theorem casimir (a b r : Rat) :
   (r*(a-b)^2-3*(a-b))-(r*b^2-3*b) = -3*(a-2*b)+r*a*(a-2*b) := by grind

theorem sphere (r u a v : Rat) :
   3*a+r*u*a+3*v-a=3*v+(2+r*u)*a := by grind

theorem drift (s b x : Rat) :
   (s+b)^2*x-4*s*b*x=x*(s-b)^2 := by grind

theorem split (p : Rat) :
   15-9*(1-3*p/2)+12-9*p=18+9*p/2 := by grind

theorem cost :
   (108:Rat)+6*(81/4)=459/2 := by grind

theorem cap :
   (441-459/2-34:Rat)^2>4*(459/2)*34 := by grind

theorem band :
   (330:Rat)+8*21^2=3858 := by grind

end RadialWindow
