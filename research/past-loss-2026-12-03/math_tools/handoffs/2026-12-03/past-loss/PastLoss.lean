import Std
namespace PastLoss
open Std Lean.Grind
set_option maxHeartbeats 1600000

theorem magnet (m e k : Rat) : m*(m*e)*k = m^2*e*k := by grind
theorem mixHaar (a b c d x : Rat) :
    (a+b+c+d)*x = a*x+b*x+c*x+d*x := by grind
theorem localWeight (w0 w1 a b l m t s : Rat)
    (p : w0*l=t) (q : w1*m=s) : a*l*w0+b*m*w1=a*t+b*s := by grind
theorem perEnd (a b c d x y : Rat) :
    (a*x+b*y)*(c+d)-(c*x+d*y)*(a+b)=(a*d-b*c)*(x-y) := by grind
theorem tilt (x r : Rat) :
    (1-x)*(r-x)=r-(1+r)*x+x^2 := by grind
theorem tiltGram (a b c r : Rat) (p : a*r=b) :
    a*(c-2*r*b+r^2*a)=a*c-b^2 := by grind
theorem energy (x t : Rat) :
    (1-x)*t^2-((1-x)*t)^2=x*(1-x)*t^2 := by grind
theorem middle (a b : Rat) : a^2+b^2-2*a*b=(a-b)^2 := by grind
theorem reciprocal : (1/2:Rat)^8*(2-1/2)^2*(1-2) = -9/1024 := by decide +kernel
theorem reversed : (1/2:Rat)^8*(2-1/2)^2*(1-2)^2/2 = 9/2048 := by decide +kernel
theorem costFold (x y : Rat) :
    1+x*y-(x+y)=(1-x)*(1-y) := by grind
theorem poisson (x a u : Rat) :
    (a+x*u)^2+(1-x^2)*u^2=a^2+2*a*x*u+u^2 := by grind
theorem adjacent (y : Rat) :
    (y-1)*(2-y) = 3*y-y^2-2 := by grind
theorem adjacentDen (y : Rat) :
    (y+1)*(2+y) = 3*y+y^2+2 := by grind
theorem quotient : (3-171573/1000000:Rat)^2<8 := by decide +kernel
theorem factorialSeed : 19*362880^2*1000^16 > (5829:Nat)^16 := by decide
theorem budget : 5*(8+4)+2+2=(64:Nat) := by decide
theorem arms : (8:Nat)*255*10^12*171573^20 < 1000000^20 := by decide
theorem cap : (2:Nat)*171573^20*10^18 < 978*1000000^20 := by decide
theorem realCost (x y a b : Rat) (hr : a+b=1) :
    a*x^2+b*y^2-a*b*(x-y)^2=(a*x+b*y)^2 := by grind
theorem reset (k a t : Rat) :
    k-t*(k-a)=(1-t)*k+t*a := by grind
theorem residual (r a x : Rat) :
    (x-r)*x-a*(1-r*x)=x^2-r*(1-a)*x-a := by grind
theorem meanZero (r m a : Rat) (p : a*(1-r^2)=m-r^2) :
    m-r*(1-a)*r-a=0 := by grind
theorem next (r m a h v ell : Rat) (p : a*(1-r^2)=m-r^2)
    (q : v=m-r^2) (l : v*ell=h-2*r*m+r^3) :
    h-r*(1-a)*m-a*r=v*(ell+a*r) := by grind
theorem positiveTilt (x u v r a : Rat) (h : u-v=r*(1-a)) (k : u*v=a) :
    x^2-r*(1-a)*x-a=(x-u)*(x+v) := by grind
theorem recur (x u w : Rat) :
    x*(x-u)*w=u*(x-u)*w+(x-u)^2*w := by grind
theorem capStretch (r x : Rat) :
    (1-r^2)*(1+r)*x=(1+r)^2*(1-r)*x := by grind
theorem direction (p a l : Rat) :
    p+(1-p)*a*(1+l)=(p+(1-p)*a)+(1-p)*a*l := by grind
theorem oldNew (x y t : Rat) :
    x^2+y^2-2*t*x*y-((1-2*t^2)*x^2+y^2/2)=(2*t*x-y)^2/2 := by grind
theorem schur (a b c h x y : Rat) :
    (a-h)*((a-h)*x^2+2*b*x*y+(c-h)*y^2) =
    ((a-h)*x+b*y)^2+((a-h)*(c-h)-b^2)*y^2 := by grind
theorem schurKernel (a b c h x y : Rat) (ha : a=h) :
    (a-h)*x^2+2*b*x*y+(c-h)*y^2=2*b*x*y+(c-h)*y^2 := by grind
theorem noTimeFactor (r f x y : Rat) :
    (r*x+f*y)^2-(r*x)^2=2*r*f*x*y+f^2*y^2 := by grind

end PastLoss
