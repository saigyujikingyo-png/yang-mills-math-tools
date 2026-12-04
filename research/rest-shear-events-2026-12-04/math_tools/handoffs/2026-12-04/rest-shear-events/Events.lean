import Std
namespace RestEvents
open Std Lean.Grind

theorem thresholdOrder :
    (102657/10000000000 : Rat) < 299761/10000000000 ∧
    (299761/10000000000 : Rat) < 587283/10000000000 := by grind

theorem sameRead (a b u e : Rat) :
    (a+e)+(b+e)-(u+e) = a+b-u+e := by grind

theorem rawCount : 32*32=1024 ∧ 32*32*27=27648 ∧ 12*11=132 := by decide

theorem gram3 (a b c x y z u v w : Rat) :
    a*(u*a+x*b+y*c)+b*(x*a+v*b+z*c)+c*(y*a+z*b+w*c)=
      u*a^2+v*b^2+w*c^2+2*x*a*b+2*y*a*c+2*z*b*c := by grind

theorem darkCenter : (1/20-(1/20 : Rat))^2=0 ∧
    (1/20-(47070/1000000 : Rat))^2>0 ∧
    (1/20-(232/4096 : Rat))^2>0 := by grind

theorem outsideDistance (a b r : Rat) :
    (a-r*b)^2+4*a*b*r=(a+r*b)^2 := by grind

theorem fixedCover (i o : Rat) (hi : 279546/10000000000 ≤ i)
    (ho : 279546/10000000000 ≤ o) : 279546/10000000000 ≤ min i o := by grind

theorem projectedGram (v p q x y : Rat) :
    v-(2*p*x+2*q*y-(x*x+y*y))=
    v-p^2-q^2+(p-x)^2+(q-y)^2 := by grind

end RestEvents
