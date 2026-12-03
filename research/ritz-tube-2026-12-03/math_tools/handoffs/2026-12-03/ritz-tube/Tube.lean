import Std
namespace RitzTube
open Std Lean.Grind

theorem transfer (a b c d : Rat) :
   (d-c)+(c-b)+(b-a)=d-a := by grind

theorem localDenom (x z w a : Rat) :
   z*x-z*w+z*w-z*a=z*(x-a) := by grind

theorem residual (g z u w : Rat) :
   z*(u-w)-g*(u-w)=(z-g)*(u-w) := by grind

theorem orthogonal (u w : Rat) :
   (u-w)^2+2*w*(u-w)+w^2=u^2 := by grind

theorem facePair (s r t : Rat) :
   s*r-s*t=s*(r-t) := by grind

theorem doubleTime (s : Rat) :
   2*(1-s)-(1-s^2)=(1-s)^2 := by grind

theorem cost (g e u v : Rat) :
   (g-e)^2-(u-v)^2=(g-e-u+v)*(g-e+u-v) := by grind

theorem response (a b : Rat) :
   a^2+b^2-2*a*b=(a-b)^2 := by grind

theorem jointFee (t a b : Rat) :
   t*(t*a^2-2*a*b)+b^2=(t*a-b)^2 := by grind

theorem oldGram (a b c : Rat) :
   (a-c)*(b-c)=a*b-a*c-b*c+c^2 := by grind

theorem diagonal : ((20:Rat)^2*2)<(60/2)^2 := by grind

theorem halfMargin (d k : Rat) :
   d*k-d*k/2-d*k/4=d*k/4 := by grind

theorem twoSquares (x y a b : Rat) :
   (x^2+y^2)*(a^2+b^2)-(x*a+y*b)^2=(x*b-y*a)^2 := by grind

theorem alternating (r x : Rat) :
   x-r=(1-r)*x+r*(x-1) := by grind

theorem twoRoot (x s t : Rat) :
   (x-s)*(x-t)=(1-s)*(1-t)*x^2+((1-s)*t+s*(1-t))*x*(x-1)+s*t*(x-1)^2 := by grind

def pathInc (f : Nat → Rat) : Nat → Rat
| 0 => 0
| n+1 => pathInc f n + (f (n+1)-f n)

theorem telescope (f : Nat → Rat) (n : Nat) : pathInc f n = f n - f 0 := by
  induction n with
  | zero => rw [pathInc]; grind
  | succ n ih => rw [pathInc, ih]; grind

theorem edited (t : Rat) :
   (1+t^2)-2*t=(1-t)^2 := by grind

theorem missingReal (t : Rat) :
   (1+t*t)^2-4*t*t=(1-t*t)^2 := by grind

theorem falseVertex : (1:Rat)+2*(-1/2)=0 := by grind

theorem counterGram (a b : Rat) :
   (a+b)^2-(a-b)^2=4*a*b := by grind

theorem signedVertex (a b u v r : Rat) (ha : a ≥ r*u) (hb : b ≥ r*v)
   (t : Rat) (h0 : 0 ≤ t) (h1 : t ≤ 1) :
   (1-t)*a+t*b ≥ r*((1-t)*u+t*v) := by
   have hx : 0 ≤ (1-t)*(a-r*u) := Rat.mul_nonneg (by grind) (by grind)
   have hy : 0 ≤ t*(b-r*v) := Rat.mul_nonneg (by grind) (by grind)
   grind

theorem orderedCross (x y z : Rat) :
   x^2-(y^2-z^2)=(x-y)*(x+y)+z^2 := by grind

theorem tubeCost (d : Rat) :
   (d-d/4)^2=9*d^2/16 := by grind

theorem cap : (16:Rat)/25 < 1 := by grind
end RitzTube
