import Std
namespace SixStrip
open Std Lean.Grind

theorem blend (x : Rat) : x/256-11*x^2/64+x^3=(x-44*x^2+256*x^3)/256 := by grind
theorem signedContact (c k h a : Rat) :
    c+(1/2-k)*h=(c+(1/2-a)*h)-(k-a)*h := by grind
theorem oldGram (u k g a : Rat) : (u-2*a*k+a*a*g)+2*a*k-a*a*g=u := by grind
theorem endDifference (new old h : Rat) : (new-h)-(old-h)=new-old := by grind
theorem gramSquare (a b c d : Rat) :
    (a*c+b*d)^2+(a*d-b*c)^2=(a^2+b^2)*(c^2+d^2) := by grind
theorem lossSplit (o n e : Rat) : (o+e+n)-e=o+n := by grind
theorem resolventThreshold (a r u : Rat) :
    a*u-r^2= -(r^2-a*u) := by grind
theorem residualDet (a b c d : Rat) :
    c^2*(b-d)-d*(a*b-c^2)=b*(c^2-a*d) := by grind
theorem reversePlane (h k a : Rat) :
    (h-2*a*k)+a*a+2*a*k-a*a=h := by grind
theorem controlSource :
    (((1/2:Rat)/256-11*(1/2)^2/64+(1/2)^3)/100)^2=1849/2621440000 := by grind
theorem controlStrip :
    (63/1280:Rat)+7/8000-7/8000>48/1000 := by grind
theorem controlHeat : ((65/64:Rat)^13-1)<256/1000 := by grind
theorem sixRisk : (2/100:Rat)+12*(2/1200)+15/1000=55/1000 := by grind
theorem fourRisk : (585/10000:Rat)+2*(25/10000)+5/1000=685/10000 := by grind
end SixStrip
