import Std
namespace Prediction
open Std Lean.Grind

theorem slack (c ell w r q d a : Rat) (h : r=1-w) :
   (c-a*d)-(r-a*q)=(c-ell)+(w-(1-ell))+a*(q-d) := by grind

theorem variance (a b h : Rat) :
   (a-b*h)^2=a^2-2*a*b*h+b^2*h^2 := by grind

theorem ray (a z v : Rat) (h : z*a^2=v^2) :
   z*(1-a^2)=z-v^2 := by grind

theorem affinity (a : Rat) :
   1-a^2=(1-a)*(2-(1-a)) := by grind

theorem concave (x y t : Rat) :
   (t*x+(1-t)*y)*(2-(t*x+(1-t)*y))-
   (t*x*(2-x)+(1-t)*y*(2-y))=t*(1-t)*(x-y)^2 := by grind

theorem twoSides (a b r s : Rat) (h : r*s=1) :
   (r*a-s*b)^2=r^2*a^2+s^2*b^2-2*a*b := by grind

theorem root (a b s : Rat) :
   2*(a-s)^2+2*(b-s)^2-(a-b)^2=(a+b-2*s)^2 := by grind

theorem meanSplit (a h b d : Rat) :
   d*a^2=d*(a-b*h)*(a+b*h)+b^2*d*h^2 := by grind

theorem cap (w u k d : Rat) :
   2*u^2*d-(d-2*k^2)*(2*(u+k*w)^2-d*w^2)=((d-2*k^2)*w-2*u*k)^2 := by grind

theorem grid (x s v : Rat) :
   s*2*(x-v)^2-2*(s-v)*(x^2-v*s)=2*v*(x-s)^2 := by grind

theorem dual (c d a b z h : Rat) :
   (c*h+d-z*h)*a^2-d*h*b^2=h*(c*a^2-z*a^2-d*b^2)+d*a^2 := by grind

theorem decomp (q l d a : Rat) :
   l-a*q=(l-d)+(1-a)*d-a*(q-d) := by grind

theorem centre (x y : Rat) : 1-(1-x)*(1-y)=x+y-x*y := by grind

theorem nested (a b d g u e : Rat) :
   d*g+b*u+(a-b-d)*g+e=a*g+b*(u-g)+e := by grind

theorem impostor :
   ((1:Rat)/9*(1/18)-(1/18)^2)=(1-(1/18:Rat)^2)/323 := by grind

theorem coefficient (c a b x y z : Rat) :
   x+(1-a)*y+(1-b)*z-c*(1+x+y+z)=(1-c)*x+(1-c-a)*y+(1-c-b)*z-c := by grind
end Prediction
