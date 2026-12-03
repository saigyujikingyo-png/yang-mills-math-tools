import Std
namespace ArmTransport
open Std Lean.Grind

theorem twoWeights (a b r s : Rat) (h : r*s=1) :
  (a*r-b*s)^2=a^2*r^2+b^2*s^2-2*a*b := by grind

theorem starPowers (j v : Rat) : (j*v/2)*(1/6)=j*v/12 := by grind

theorem pairedMeans (x : Rat) :
  6*x*x/12+x*x*x*x/2=(x^2+x^4)/2 := by grind

theorem fourSlack (a b : Rat) :
  (a^2+a^4)-(b^2+b^4)-(2*b+4*b^3)*(a-b)
  =(a-b)^2*(1+a^2+2*a*b+3*b^2) := by grind

theorem envelope (u : Rat) :
  ((1-u^2)+(1-u^2)^2)/2-(1-u)=u*(u-1)^2*(u+2)/2 := by grind

theorem pathScore (a b : Rat) :
  (a^2+b^2)-2*a*b=(a-b)^2 := by grind

theorem lossSplit (p a : Rat) :
  1-p*a=(1-p)+p*(1-a) := by grind

theorem tangent (a b d : Rat) :
  a-((1-d)*a+b)=d*a-b := by grind

theorem normDrop (x : Rat) :
  1-(1-x)^2=x*(2-x) := by grind

theorem dualSquare (b ell u t : Rat) (h : b*ell=u^2) :
  (ell*t-u)^2=ell*(ell*t*t-2*t*u+b) := by grind

theorem resolvent (x d b : Rat) :
  (x-d)^2-2*x*b=(x-d-b)^2-(b^2+2*d*b) := by grind

theorem adjacent (a : Rat) :
  1-a^2=2*(1-a)-(1-a)^2 := by grind

theorem endpoint (v : Rat) :
  2*(1-v)-(1-v^2)=(1-v)^2 := by grind

theorem localCount :
  (12:Rat)+2*12*3*4=300 := by grind

theorem capMargin (b r : Rat) (h : 144*(1+b)*r=1) :
  36*b*r+36*b^2*r=b/4 := by grind

theorem oddIndices (a b : Rat) :
  2*(a^2+b^2)-(a+b)^2=(a-b)^2 := by grind

theorem starSlope (s : Rat) :
  5+(1-s)-s=6-2*s ∧ 5-(1-s)+s=4+2*s := by grind

theorem budget :
  2*(3158:Rat)/100000*(1-3158/100000)=76456759/1250000000 := by grind
end ArmTransport
