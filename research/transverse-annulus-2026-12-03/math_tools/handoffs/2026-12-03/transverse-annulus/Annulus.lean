import Std
namespace TransverseAnnulus
open Std Lean.Grind

theorem cyclicGram (u v w x y : Rat) :
  u*x^2+v*y^2+w*(-x-y)^2=(u+w)*x^2+2*w*x*y+(v+w)*y^2 := by grind

theorem determinant (u v w : Rat) :
  (u+w)*(v+w)-w^2=u*v+u*w+v*w := by grind

theorem combine (d b c g h : Rat) :
  d-c*h-b*g=(d-h)+(1-c-b*(9/20))*h+b*((9/20)*h-g) := by grind

theorem absolute (m n h : Rat) (hh : 3*h=5*(m-n)) :
  m-(3/5)*h=n := by grind

theorem heat (d b c g h u s a : Rat) :
  u*h+s*(g-h/8)-a*(d-c*h-b*g) =
  (u+s*(9/20-1/8)-a*(1-c-b*(9/20)))*h-(s+a*b)*((9/20)*h-g)-a*(d-h) := by grind

theorem fourier (x y t : Rat) :
  (1+t)*(1+x^2-2*x*y)-(1-t)*(1-x^2)=2*(t+x^2-x*y*(1+t)) := by grind

theorem error :
  (3:Rat)*(200/40^2+3200/16000)=39/40 := by grind

theorem normSplit (x y : Rat) :
  2*(x+y)^2-x^2+2*y^2=(x+2*y)^2 := by grind

theorem walk (w : Rat) :
  (4-w)*((4-w)-2)*(6-(4-w))=16-4*w-4*w^2+w^3 := by grind

theorem zeroth :
  (20:Rat)-32-16+24+4=0 := by grind

theorem first :
  (20:Rat)-32*2-16*4+24*5+4*9=48 := by grind

theorem square (x : Rat) :
  -12*x^2+24*x-12 = -12*(x-1)^2 := by grind

theorem calibration (x : Rat) :
  48*(-12*x^2+27*x-14)=57-(24*x-27)^2 := by grind

theorem positive :
  -12*(4/3:Rat)^2+27*(4/3:Rat)-14=2/3 := by grind

end TransverseAnnulus
