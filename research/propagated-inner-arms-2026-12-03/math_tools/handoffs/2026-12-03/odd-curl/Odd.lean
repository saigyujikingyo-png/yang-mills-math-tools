import Std
namespace OddCurl
open Std Lean.Grind

theorem geometric (p x r : Rat) :
  1 + (1+x)*(p+r)=(1+(1+x)*p)+(1+x)*r := by grind

theorem first (x : Rat) :
  3+(1+x)*(-2)=1-2*x := by grind

theorem second (x : Rat) :
  17+(1+x)*(-16+8*x)=1-8*x+8*x^2 := by grind

theorem third (x : Rat) :
  99+(1+x)*(-98+80*x-32*x^2)=1-18*x+48*x^2-32*x^3 := by grind

theorem cycle (x : Rat) :
  (1+x)*(1-x+x^2-x^3+x^4)=1+x^5 := by grind

theorem cycleTwo (x : Rat) :
  17*(1+x^5)+(1+x)*(-16*(1+x^4)+8*(x+x^3))=
  1-8*x+8*x^2+x^5-8*x^4+8*x^3 := by grind

theorem spin (a b c : Rat) :
   (c*b-b*c)^2=0 ∧ (b^2+c^2)*(1+a^2)=(b^2+c^2)+(a*b)^2+(a*c)^2 := by grind

theorem rate (x b p : Rat) :
  x^2+p^2-(x+b)^2=p^2-b^2-2*x*b := by grind

theorem wick (u : Rat) :
  16*(1-6*u)+16*(1-4*u)=32*(1-5*u) := by grind

theorem normalized (n x : Rat) :
  n^2+x^2-5*x^2=n^2-4*x^2 := by grind

theorem axis2 (a b c : Rat) :
  (a^2+b^2-2*c*a*b)+(a^2+b^2+2*c*a*b)=2*(a^2+b^2) := by grind

theorem firstGap : (1609/1000:Rat)^2-(15708/10000)^2>4*(174/1000)^2 := by decide +kernel
theorem secondGap : (31415/20000:Rat)^2-(1387/1000)^2>4*(97/1000)*(1387/1000) := by decide +kernel
theorem base : 2*(3:Rat)^2-1=17 ∧ 2*(3:Rat)*17-3=99 := by decide +kernel
end OddCurl
