import Std
namespace Passage
open Std Lean.Grind

theorem orderSum (a b c : Rat) : (b-a)+(c-b)=c-a := by grind
theorem tail (k i j s : Rat) : (k-i)+(i-j+s)=k-j+s := by grind
theorem logShift : (13:Rat)/2+7=27/2 := by grind
theorem offset : (697:Rat)/200+(17:Rat)/10000*128>369/100 := by grind
theorem theta : ((1:Rat)+(1/40)^2)/(1+1/40)^2=1601/1681 := by grind
theorem colder : (697:Rat)/200+(17:Rat)/10000*16384>31 := by grind
theorem complement (p q : Rat) : 1-p*q=(1-p)+p*(1-q) := by grind
theorem matrix (a b x y : Rat) :
    (a^2+b^2)*(x^2+y^2)-(a*x+b*y)^2=(a*y-b*x)^2 := by grind
theorem midpoint (u v : Rat) : (u+v)^2-4*u*v=(u-v)^2 := by grind
theorem signed (a b : Rat) : (a+b)^2-(a-b)^2=4*a*b := by grind
theorem cond (x g : Rat) : x^2-(2*x*g-g^2)=(x-g)^2 := by grind
theorem upper (k b : Rat) : 2*(1-b)*(1-k)+b^2-(1-k^2)=(b-(1-k))^2 := by grind
theorem tangent (d : Rat) : 2*d-d^2=1-(1-d)^2 := by grind
theorem leak : (64:Rat)/165<48/121 := by grind
theorem budget : 2*(198597:Rat)/100000000-(198597/100000000:Rat)^2 < 3968/1000000 := by grind
theorem forest : 2*12*(12^2-1)=3432 := by decide
theorem forest2 : 2*24*(24^2-1)=27600 := by decide
theorem rootCap : (98527/100000:Rat)^2 < 97077/100000 := by grind
theorem moveCap : (98527/100000-4/1000000:Rat)^2>9707/10000 := by grind
theorem charCap (c : Rat) : (1+c)/2-((1+c)/2)^2=(1-c^2)/4 := by grind
theorem jointCap (x y : Rat) : 3*(x^2+y^2/2)-(x+y)^2=(2*x-y)^2/2 := by grind
theorem filter (w : Rat) : 1-(w/4+1-w)=3*w/4 := by grind
theorem average (h : Rat) : 1-h^2-(1-h)=h*(1-h) := by grind
theorem transfer (h d : Rat) : 1-h^2*(1-d)^2=1-h^2+h^2*d*(2-d) := by grind
theorem spectator : (4573:Rat)/12100 < 2311/6050 := by grind
end Passage
