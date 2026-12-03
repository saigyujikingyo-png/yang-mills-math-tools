import Std
namespace PrefixForce
open Std Lean.Grind

theorem diff (a b x y : Rat) :
 (a-b)*(x-y)=a*x+b*y-(a*y+b*x) := by grind

theorem force (c a b x y : Rat) :
 x*(c+2*a)+y*(c+2*b)-(x+y)*(c+a+b)=(x-y)*(a-b) := by grind

theorem tangent (t c r : Rat) :
 r^2-c*(2*t*r-t^2*c)=(r-c*t)^2 := by grind

theorem slope (x u a : Rat) :
 (3*x+u*a)^2+(3*a-u*x)^2=(9+u^2)*(x^2+a^2) := by grind

theorem contraction (x a b : Rat) :
 (x-a)^2-(x-b)^2=2*x*(b-a)+a^2-b^2 := by grind

theorem slab (x : Rat) :
 (1-x^2)*(1+x)-4*x*(1-x)=(1-x)^3 := by grind

theorem order (x y n : Rat) :
 x^2+(n-1)*y^2=n*x^2+(n-1)*(y^2-x^2) := by grind

theorem mass (x y z a : Rat) :
 (z-a*(x-y))^2=z^2-2*a*(x*z-y*z)+a^2*(x^2-2*x*y+y^2) := by grind

theorem product (p q t : Rat) :
 (t*p+(1-t)*q)*((1-t)*p+t*q)-p*q=t*(1-t)*(p-q)^2 := by grind

theorem dual (r w u : Rat) :
 r^2-w*(2*r*u-w*u^2)=(r-w*u)^2 := by grind

theorem symmetric (a b x y : Rat) :
 (a*x+b*y)^2=a^2*x^2+2*a*b*x*y+b^2*y^2 := by grind

theorem drop (p a b : Rat) :
 let m := p*a+(1-p)*b
 m*(1-m)-p*a*(1-a)-(1-p)*b*(1-b)=p*(1-p)*(a-b)^2 := by grind

theorem pairing (a b u v : Rat) :
 (a-u)*(b-v)+(a-v)*(b-u)=2*a*b-(a+b)*(u+v)+2*u*v := by grind

theorem schur (b c d r : Rat) :
 (b+c)^2-2*d*(b+c)+r^2 = (b-d)^2 + 2*c*(b-d)+c^2+r^2-d^2 := by grind

theorem earlyTerm (w2 w3 w4 e c : Rat) :
 2*e*(w3-w4-c)-e^2*(w2-w3)=
 -e^2*w2+(2*e+e^2)*w3-2*e*w4-2*e*c := by grind

theorem cubic (x y s h : Rat) :
 (x^3-2*s*x^2+h*x)-(y^3-2*s*y^2+h*y)-(3*y^2-4*s*y+h)*(x-y)=
 (x-y)^2*(x+2*y-2*s) := by grind

theorem twoPoint (x y p : Rat) :
 (1-p)*x+p*y=x+p*(y-x) := by grind

theorem recover (a b c x : Rat) :
 a*(b-c*x)+a*c*x=a*b := by grind

theorem endpoint (x y p : Rat) :
 (x-y)^2-(x-p)^2-2*(x-p)*(p-y)=(p-y)^2 := by grind

theorem bessel (x y a : Rat) :
 (1-a)*x-(1-4*a)*y=x-y+a*(4*y-x) := by grind

theorem testRatio : (2:Rat)*(9+36*(2299188/1000000)^2)=398611113072768/1000000000000 := by decide +kernel
theorem partialTake : (1-9/(32:Rat))*(1-63/575)=16/25 := by decide +kernel
theorem firstSign : (3/5:Rat)*(1-(3/5)^2)/(1+(3/5)^2)=24/85 := by decide +kernel
theorem mixtureFits : (1-3457*(301:Rat)/100000000)^2>94636/100000 := by decide +kernel
theorem four (x y : Rat) :
 x^4-y^4=(x-y)*(x^3+x^2*y+x*y^2+y^3) := by grind

theorem extraction (a b p q : Rat) :
 (1-b)*a*p-(1-a)*b*q-(a-b)*p=b*(1-a)*(p-q) := by grind

theorem variancePair (x m v : Rat) :
 x^2-2*m*x+(m^2+v)=(x-m)^2+v := by grind

theorem adaptive (a c d : Rat) :
 d*a^2-(2*c*d*a-c^2*d)=d*(a-c)^2 := by grind

theorem bernoulliCost (p q : Rat) :
 p*(1-q)+q*(1-p)=(p-q)^2+p*(1-p)+q*(1-q) := by grind

theorem signedCost (c r t g h j : Rat) :
 c*(2*t*h-t^2*r)+(g-2*t*j+2*t^2*r)=g-2*t*(j-c*h)+(2-c)*t^2*r := by grind

theorem interim : (2937:Rat)/24649<3/25 := by decide +kernel
theorem seam : ((2:Rat)*(97/16-16/25))/(3*(97/16))=1446/2425 := by decide +kernel
theorem oldRetention : (78148:Rat)/10000000000/9-3/100000000>838/1000000000 := by decide +kernel
theorem newRetention : (44644:Rat)/10000000000/9-3/100000000>466/1000000000 := by decide +kernel

end PrefixForce
