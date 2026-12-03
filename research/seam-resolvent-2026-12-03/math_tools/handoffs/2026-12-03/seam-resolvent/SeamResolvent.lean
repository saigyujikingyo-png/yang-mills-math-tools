import Std
namespace SeamResolvent
open Std Lean.Grind

theorem square (x : Rat) : 1-(1-x)^2=x*(2-x) := by grind
theorem earlier (a b : Rat) : b*(2-b)-a*(2-a)=(b-a)*(2-b-a) := by grind
theorem increment (a h b : Rat) : a-(a*(1-h/2)+b)=a*h/2-b := by grind
theorem cost (x d w : Rat) : (x-d/2)^2-w*x*(2-x)=(1+w)*x^2-(d+2*w)*x+d^2/4 := by grind
theorem shift (x l : Rat) : (1-x+l)-(1-x)=l := by grind
theorem toeplitz (x n a : Rat) :
    (1+x)*(1+a-x)-a*x*(n*(1-x)+2*x)=(1-x)*(1+x+a*(1-(n-2)*x)) := by grind
theorem segment (x : Rat) : 1+x+(1/63)*(1-127*x)=(64/63)*(1-x) := by grind
theorem coefficient : (2047:Rat)+1/(1/63)=2110 := by grind
theorem ratio : ((1:Rat)+7/1000)/(1-7/1000)=1007/993 := by grind
theorem center (a b c : Rat) : (a-c)-(b-c)=a-b := by grind
theorem pairs (x y : Rat) : (x-y)^2/2=(x^2+y^2)/2-x*y := by grind
theorem variance (x y a : Rat) : a*x^2+(1-a)*y^2-(a*x+(1-a)*y)^2=a*(1-a)*(x-y)^2 := by grind
theorem lift (a b c d : Rat) : (a*b-c*d)=(a-c)*b+c*(b-d) := by grind
theorem cross (a b : Rat) : 1-a*b=(1-a)+a*(1-b) := by grind
theorem cut (x y : Rat) : (x+y)^2-4*x*y=(x-y)^2 := by grind
theorem rowA : (6*3+6*5:Rat)/3=16 := by grind
theorem rowB : (2*3+13*5+2*6:Rat)/5=83/5 := by grind
theorem rowC : (12*5+6*6:Rat)/6=16 := by grind
theorem localBound : (83/5:Rat)*(53/1000)=4399/5000 := by grind
theorem relativeCap : (4399/5000:Rat)^2/(1-(4399/5000:Rat)^2)=19351201/5648799 := by grind
theorem strong : (1+(4399/5000:Rat))/(2*(1-4399/5000))*
     (1728*(53/1000)^2*(3+15*(3*53/2000)^2)/2048)=1764900614739951/30771200000000000 := by grind
theorem slack : (1764900614739951/30771200000000000:Rat)+1/1000000000000000 < 57356/1000000 := by grind
theorem target : (57356/1000000:Rat)<611654072/10000000000 := by grind
theorem range (x : Rat) : x^2-16*x+36=(x-14)^2+12*(x-14)+8 := by grind
theorem coeff : (23*4-80:Rat)*4^3+8*(4^2-16*4+36)*3^2+(5*4^2-2*4-8)*2^4=928 := by grind
theorem rationalSlope : (720/576:Rat)=5/4 := by grind
theorem comparison (x d : Rat) : 48*x-d*(4+5*x)=(48-5*d)*x-4*d := by grind
theorem stronger (d : Rat) : 4*d*(12+d)-d*(48-5*d)=9*d^2 := by grind
theorem improved : ((4:Rat)*2)/(48-5*2)=4/19 := by grind
end SeamResolvent
