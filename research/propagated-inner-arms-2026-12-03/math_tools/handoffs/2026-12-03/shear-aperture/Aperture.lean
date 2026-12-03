import Std
namespace Aperture
open Std Lean.Grind

theorem curl (p q a b c d : Rat) :
    p*a*d+q*b*c-p*b*c-q*a*d=(p-q)*(a*d-b*c) := by grind

theorem determinantal (x y u v a b : Rat) :
    u*y*b-v*y*a+a*x*v-b*x*u=(y-x)*(u*b-v*a) := by grind

theorem norm (a b c d : Rat) :
    (a*b-c*d)^2+(a*d+c*b)^2=(a^2+c^2)*(b^2+d^2) := by grind

theorem carrier (a b u : Rat) :
   (u*a)*(u*b)=u^2*(a*b) := by grind

theorem score (a b : Rat) :
    b^2-(2*a*b-a^2)=(a-b)^2 := by grind

theorem wrap (x : Rat) :
    9*((1-(2/3:Rat)^2)*(1-x)*(2/5)-(1-2/3)^2*(1+x))=1-3*x := by grind

theorem limit (e : Rat) :
    (1-(1-e)^2)*e-e^2=(1-e)*e^2 := by grind

theorem normalized (x b : Rat) :
    (2*b*x)^2-4*b^2*(2*x-1)=4*b^2*(x-1)^2 := by grind

theorem volume (d e : Rat) :
    (d^2+e^2)^2=d^4+2*e^2*d^2+e^4 := by grind

theorem threshold : (4116666669/10000000000 : Rat)>2/5 := by grind
end Aperture
