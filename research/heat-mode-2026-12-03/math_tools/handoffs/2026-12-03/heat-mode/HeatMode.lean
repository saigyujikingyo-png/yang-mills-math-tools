import Std
namespace HeatMode
open Std Lean.Grind

theorem cyclic (a b c : Rat) : (c-b)+(a-c)+(b-a)=0 := by grind

theorem compress (a b c x y : Rat) :
  a*x^2+b*y^2+c*(-x-y)^2=(a+c)*x^2+2*c*x*y+(b+c)*y^2 := by grind

theorem determinant (a b c : Rat) :
  (a+c)*(b+c)-c^2=a*b+a*c+b*c := by grind

theorem square (a b c x y : Rat) :
  a*(a*x^2+2*c*x*y+b*y^2)=(a*x+c*y)^2+(a*b-c^2)*y^2 := by grind

theorem pairBound (a b : Rat) :
  2*(a^2+b^2)-(a+b)^2=(a-b)^2 := by grind

theorem chord (e z y : Rat) :
  ((8*y-1)*e+(8-8*y)*z)/7=(13*e+22*z)/35+
     8*(e-z)/7*(y-9/20) := by grind

theorem barycentric (a b c d x y : Rat) :
  (x*d-b*y)*a+(a*y-c*x)*b=x*(a*d-b*c) := by grind

theorem affine (g d h u b c : Rat) :
  h-(u*h-b*(9*h/20-g)-c*(d-h)) =
  (1-u-3*c/5)*h+b*(9*h/20-g)+c*(d-2*h/5) := by grind

theorem hinge (h u a d : Rat) (e : h=5*(a-d)/3) :
  a-3*h/5+u*h=d+u*h := by grind

theorem lowerHeat (b c h g d k : Rat) :
  (k-2/5)*h+b*(d-h)+c*(9*h/20-g)=
  (k-2/5-3*b/5)*h+b*(d-2*h/5)+c*(9*h/20-g) := by grind

theorem dZero : (13:Rat)/37*(13/27)^2=2197/26973 := by decide +kernel

theorem triples :
  (140030735:Rat)/379254201+29228888/632090335+
    1108430666/1896271005=1 := by decide +kernel

theorem mInv :
  (140030735:Rat)/379254201+29228888/632090335/6+
    1108430666/1896271005/8=9/20 := by decide +kernel

theorem dInv :
  (140030735:Rat)/379254201*(629641/350649)+
  29228888/632090335*(370858549/59259681)+
  1108430666/1896271005*(2197/26973)=1 := by decide +kernel

theorem mWalk :
  (6418376:Rat)/44254515+10609313/88509030/2+
    4337531/5900602/3=9/20 := by decide +kernel

theorem xWindow :
  (4996973489990:Rat)/10^14 < 1/20 ∧
  (42269836076519:Rat)/10^14 > 2/5 := by decide +kernel

theorem heatProduct (a b y : Rat) :
  (a-b*y)^2 + b*(y-y^3)*(a-b*y)=(a-b*y)*(a-b*y^3) := by grind

theorem signs (x y : Rat) :
  1-(1-x)*(1-y)=x+y-x*y := by grind

theorem firstVertex :
  let a : Rat := 1200/169
  let b : Rat := 560/169
  let v := (1+a)*(1+b)^2-1
  2*(2*a+b)<v ∧ 2*((1+a)*(1+b)-1)<v := by decide +kernel

theorem commonBound :
  (2197:Rat)/26973*((1+1200/169)*(1+560/169)^2-1)/2
    =361357960/59259681 := by decide +kernel

theorem independentBound :
  (2197:Rat)/26973*((1+600/169)*(1+280/169)^2-1)
    =50068120/19753227 := by decide +kernel

theorem limitInverse :
  let y : Rat := 190916113379/250000000000
  (1/y^2-1)/4 > 1786816137/10^10 ∧ y^4 < 3401028752/10^10 := by decide +kernel

end HeatMode
