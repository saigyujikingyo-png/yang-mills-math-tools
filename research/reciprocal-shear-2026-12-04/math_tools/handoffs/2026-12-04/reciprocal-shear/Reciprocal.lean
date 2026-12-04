import Std

namespace Reciprocal
open Std Lean.Grind

theorem endpointValue : (1-11/64+1/256 : Rat)^2=45369/65536 := by grind

theorem circleFactor (a b x : Rat) :
  (1+b*x+a*x^2)^2-(a+b*x+x^2)^2 =
  (1-a)*(1-x^2)*((1+a)*(1+x^2)+2*b*x) := by grind

theorem endpointInterpolation (g p v : Rat) :
  g^2-v*p^2=(1-v)*g^2+v*(g^2-p^2) := by grind

theorem denominatorInterpolation (t v : Rat) :
  1-v*t^4=(1-v)+v*(1-t^4) := by grind

theorem foldedSeries (a b t : Rat) :
  t^2*(1-t^2)*(1+b*t+a*t^2)^2 =
  t^2+2*b*t^3+(2*a+b^2-1)*t^4+(2*a*b-2*b)*t^5+
  (a^2-2*a-b^2)*t^6-2*a*b*t^7-a^2*t^8 := by grind

theorem twoSteps (x y z : Rat) : (x-y)+(y-z)=x-z := by grind

theorem anchoredEdge (v w m n : Rat) :
  (v+(1-m)^2)*(w+(1-n)^2)-(1-m)^2*(1-n)^2 =
  v*w+v*(1-n)^2+w*(1-m)^2 := by grind

theorem improvedContact : ((1/36 : Rat)^2+2*(1/36)*(2/9)^2)/236=41/2752704 := by grind

theorem improvement : (41/2752704 : Rat)>8/559872 := by grind

theorem exponentialFourth : ((11/2 : Rat)/(1957/720))^8*(11/3)^3<118^2 := by grind

theorem filterSin : (1/256 : Rat)/(2-1/256)=1/511 := by grind

theorem anchorRoot : (3859/1000000 : Rat)^2<41/2752704 := by grind

theorem anchorCos : (999998/1000000 : Rat)^2<1-(1/511)^2 := by grind

theorem anchorFraction : ((3859/1000000 : Rat)*(999998/1000000)-1/511)^2 >
  36/10000000 := by grind

theorem foldedSpin :
  ((((3/4 : Rat)^6+(3/4)^6)/(1+(3/4)^12)) /
    (1-((3/4)^2+(3/4)^10)/(1+(3/4)^12)))=5971968/6926689 := by grind

end Reciprocal
