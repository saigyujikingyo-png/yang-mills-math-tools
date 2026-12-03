import Std
namespace BufferResidual
open Std Lean.Grind
set_option maxHeartbeats 1600000

theorem mixed (x a b : Rat) :
    -(b*(-(1-x^2))+3*x*a)=(1-x^2)*b-3*x*a := by grind
theorem lapG (p t : Rat) :
    -(2-8*p^2)+9*p*t=8*p^2-2+9*p*t := by grind
theorem radius (s d : Rat) :
    (2*s-d*s^2)-3*(1-d*s)=2*s-3+d*(3*s-s^2) := by grind
theorem separation (j k : Rat) :
    j*(j+2)-k*(k+2)=(j-k)*(j+k+2) := by grind
theorem wickTwo (x y h : Rat) :
    x^2*y^2+4*x*y*h+2*h^2=(x*y+2*h)^2-2*h^2 := by grind
theorem arc (x y : Rat) :
    x^2-y^2=(x-y)*(x+y) := by grind
theorem casimirRatio (n : Rat) :
    2*(n+1)*n^2*2=2*n*(2*n+2)*n := by grind
theorem expTail : 5*(68/25:Rat)^3/256<2/5 := by decide +kernel
theorem expHalf : (2/5:Rat)*(5/3)<1 := by decide +kernel
theorem weight (x : Rat) :
    (2-2*x)*(4-(2-2*x))=4*(1-x^2) := by grind
theorem stieltjes (u v s : Rat) :
    (s+v)-(s+u)=v-u := by grind
theorem derivative (u s : Rat) :
    u*(1+s)-(u+s)=(u-1)*s := by grind
theorem positiveGap (u v s : Rat) :
    v*(s+u)-u*(s+v)=s*(v-u) := by grind
theorem three (s : Rat) :
    (s+2)*(s+3)-4*(s+1)*(s+3)+3*(s+1)*(s+2) = -2*s := by grind
theorem threeEnd (s : Rat) :
    3*(s+2)*(s+3)-8*(s+1)*(s+3)+3*(s+1)*(s+2) = -2*s*(s+4) := by grind
theorem complete (b m g : Rat) :
    (1+b)*((m-g)^2+b*g^2)=((1+b)*g-m)^2+b*m^2 := by grind
theorem six (a b : Rat) :
    10*((a-b)/2-2*(a+b)/5)=a-9*b := by grind
theorem sixProj (a b : Rat) :
    10*(a^2+b^2)-(a-3*b)^2=(3*a+b)^2 := by grind
theorem nested (x y : Rat) :
    y*(1-x)-(y-x)=x*(1-y) := by grind
theorem optimize (d : Rat) :
    4*(2*d+d*(2-d))^2=d*(4-d)*(2*d)*(2*d+4*(2-d)) := by grind
theorem displacement (c : Rat) :
    (2-2*c)*(4-(2-2*c))=4*(1-c^2) := by grind
theorem twoColumn (x y u v : Rat) :
    (x^2+y^2)*(u^2+v^2)-(x*u+y*v)^2=(x*v-y*u)^2 := by grind
theorem coeff (a b c : Rat) :
    (a+16*b)^2+c=a^2+32*a*b+256*b^2+c := by grind
theorem projected (n a b x y : Rat) :
    (n*a-x*y)^2-(n*b)^2=(n*(a-b)-x*y)*(n*(a+b)-x*y) := by grind
theorem ratio6 : 1+(27/100:Rat)^2<67/100*(1+27/100)^2 := by decide +kernel
theorem tails : 48*((35/1000:Rat)/48)+15/1000=1/20 := by decide +kernel
theorem oldLine : (13648447651:Rat)/10^12>13648447/10^9 := by decide +kernel
theorem oldLocal : (13606006002:Rat)/10^12>13606006/10^9 := by decide +kernel
theorem newLine :
    (278113744397-6992891505:Rat)^2*10^7 >
      18985*300996736271855*128633242149 := by decide +kernel
theorem oldSite : (1992128316:Rat)/10^12>19921/10^7 := by decide +kernel
end BufferResidual
