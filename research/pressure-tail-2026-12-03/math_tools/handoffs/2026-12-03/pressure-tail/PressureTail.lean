import Std

namespace PressureTail
open Std Lean.Grind

theorem layerCount (n : Rat) : 6*n*(2*n)^3=48*n^4 := by grind

theorem cubicVariance (a p : Rat) :
  a*(a-p)^2=a^3-2*p*a^2+p^2*a := by grind

theorem angleSquare (z : Rat) :
  z^6-z^8=z^6*(1-z^2) := by grind

theorem pressureScale (n p a b : Rat) :
  (2*n*(a-p*b))^2=4*n^2*(a^2-2*a*p*b+p^2*b^2) := by grind

theorem diagonalCenter (a b c : Rat) :
  (a-c)^2-(a-b)^2=2*(a-b)*(b-c)+(b-c)^2 := by grind

theorem gramPair (a b : Rat) :
  (a-1)*(b-1)=a*b-a-b+1 := by grind

theorem gramEntry (y : Rat) :
  ((2*y^2-1)+1)/2-2*y+1=(y-1)^2 := by grind

theorem fixedFilter (y : Rat) :
  (51-20*y+(2*y^2-1))/32=((5-y)/4)^2 := by grind

theorem schur (a b m x : Rat) :
  m*(a+2*b*x+m*x^2)-(m*a-b^2)=(b+m*x)^2 := by grind

theorem momentExample :
  ((2:Rat)+4)/2=1/5+4/5*(7/2) ∧
  ((2:Rat)*2^2-1+(2*4^2-1))/2=1/5+4/5*(2*(7/2)^2-1) := by grind

theorem bandWidth :
  ((3116:Rat)/10000-216/10000)^2*(50000/841)=5 := by grind

theorem coldEdge :
  (7:Rat)/2+32*(175/1000)=91/10 := by grind

theorem orbitPair (a b : Rat) :
  (1-a-b)^2+a^2/4+b^2/4=(1-(a+b))^2+(a+b)^2/4-a*b/2 := by grind

theorem orbitUpper (q : Rat) :
  1-((1-q)^2+q^2/4)=2*q-5*q^2/4 := by grind

theorem orbitDelta (q d : Rat) :
  (2*q-5*q^2/4)-(2*d-5*d^2/4)=(q-d)*(2-5*(q+d)/4) := by grind

theorem orbitJunction : 2*(4:Rat)/5-5*(4/5)^2/4=4/5 := by grind

theorem chamberCount : (6:Rat)*10*12^3=103680 := by grind

theorem criticalCost : (18:Rat)*(1+2)+4*(2/2^3)=55 := by grind

theorem traceBessel (r : Rat) : 2*2^2*(544*r)=4352*r := by grind

theorem ratioStep (x r : Rat) :
  x*(1+x*r)=x+r*x^2 := by grind

end PressureTail
