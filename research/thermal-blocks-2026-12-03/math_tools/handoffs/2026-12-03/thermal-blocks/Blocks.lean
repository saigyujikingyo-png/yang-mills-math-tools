import Std
namespace Blocks
open Std Lean.Grind

theorem four (n r : Rat) : 2*(n/2-2*r)+4*r=n := by grind
theorem width (t : Rat) : (t/2)/2=t/4 := by grind
theorem angular (u z : Rat) : (u+z)-z=u := by grind
theorem split (a b c d : Rat) :
    (a^2+b^2)*(c^2+d^2)-(a*c+b*d)^2=(a*d-b*c)^2 := by grind
theorem window (x y c w : Rat) (k : w*y=x) :
    (1-c*x)-w*(1-c*y)=1-w := by grind
theorem residual (c h : Rat) : 1+c^2-2*c*h=1-h^2+(c-h)^2 := by grind
theorem saving (a b : Rat) : (a+b)^2-(a^2+b^2)=2*a*b := by grind
theorem shell : 27*8*4*2=1728 := by decide

theorem step (u r : Rat) : (1-u*r)-(1-u)=u*(1-r) := by grind
theorem squared (u r : Rat) :
    2*u^2*(1-r)-(u^2-(u*r)^2)=u^2*(1-r)^2 := by grind
theorem extra (a : Rat) : (1-a^2)-(1-a)=a*(1-a) := by grind
theorem capped (b : Rat) : 1-(1-2*b)^2=4*b-4*b^2 := by grind
theorem comp (x y : Rat) : 1-x*y=(1-x)+x*(1-y) := by grind
theorem lower (x y : Rat) (h : x^2≤1-y) : y≤1-x^2 := by grind
theorem upper (z b : Rat) (hz : 0≤1-z) (h : 1-z≤2*b) : 1-z^2≤4*b := by
  have h2 := Rat.mul_nonneg hz hz
  grind
theorem independent : (1:Rat)-(1/2)^2 > 1/2 := by grind
theorem two (r : Rat) : 1-(1-r)^2=r*(2-r) := by grind
theorem mixture (a b c d : Rat) :
    (a^2+c^2)*(b^2+d^2)-(a*b+c*d)^2=(a*d-c*b)^2 := by grind

theorem ray (x y z : Rat) : x^2-2*x*y+y^2+z^2=(x-y)^2+z^2 := by grind
theorem cone (x y : Rat) : (4*x-y)+y=4*x := by grind
theorem exampleGram : 62*6=19^2+11 := by decide
theorem swap (a b : Rat) : a^2+b^2-2*a*b=(a-b)^2 := by grind
theorem labels (v c : Rat) :
    v^2*(1+c^2)-2*v*c=(v-c)^2-c^2*(1-v^2) := by grind
theorem lineOdd (d h s : Rat) :
    (1-h^2)*(s-d^2)-d^2*h^2=s*(1-h^2)-d^2 := by grind
theorem timeCheck : 3*16*96*9=41472 := by decide
theorem columns : 48*2*49=4704 := by decide
theorem coeff : 37*38*75=17575*6 := by decide
theorem amount : 4*6^3+2=866 := by decide
end Blocks
