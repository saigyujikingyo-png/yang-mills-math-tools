import Std
namespace WallMartingale
open Std Lean.Grind

theorem split (a b u v : Rat) :
 (a-u)*(b-v)+(a-v)*(b-u)=2*a*b-(a+b)*(u+v)+2*u*v := by grind

theorem csSlack (a b p : Rat) :
 p*(a^2+b^2)-2*p*a*b=p*(a-b)^2 := by grind

theorem tangent (x t : Rat) : x^2-(2*t*x-t^2)=(x-t)^2 := by grind

theorem sphere (x t : Rat) :
 4*x^2-1-t*x*(1-x^2) = 3-(4+t)*(1-x^2)+t*(1-x)*(1-x^2) := by grind

theorem gini (x y p : Rat) :
 let m := p*x+(1-p)*y
 m*(1-m)-(p*x*(1-x)+(1-p)*y*(1-y))=p*(1-p)*(x-y)^2 := by grind

theorem cube (r : Rat) :
 6*r^3-(3*r^2*(r+1)+3*r*(r-1)^2)=3*r*(r-1) := by grind

theorem pressure :
 57^171*100000 < (504:Nat)^2*53^171*(100000-228) := by decide +kernel

theorem box : (1824:Rat)/100*(161/4)=73416/100 := by decide +kernel

end WallMartingale
