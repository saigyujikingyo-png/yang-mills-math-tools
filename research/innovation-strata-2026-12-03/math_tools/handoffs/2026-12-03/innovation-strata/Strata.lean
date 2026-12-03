import Std
namespace Strata
open Std Lean.Grind

theorem tangent (x c a : Rat) :
 x^3*(1-x)-a*x^2-(c^3*(1-c)-a*c^2)
 -(3*c/2-2*c^2-a)*(x^2-c^2) =
 (x-c)^2*(x+c/2-(x+c)^2) := by grind

theorem concave (x b c : Rat) :
 b*(x+c/2-(x+c)^2) -
 ((b-x)*(c/2-c^2)+x*(b+c/2-(b+c)^2)) = b*x*(b-x) := by grind

theorem cost (a b c t : Rat) :
 2*t*(a-b)-t^2*(a-c) = (2*t-t^2)*a-2*t*b+t^2*c := by grind

theorem kernel (p p2 a b c : Rat) :
 (p-p2)-(a-2*b+c)=(p-a)-(p2-2*b+c) := by grind

theorem cross (a b x y : Rat) :
 (a-b)*(x-y) = a*x+b*y-a*y-b*x := by grind

theorem overlap (r x : Rat) :
 (r-1)^2-4*r*(1-x)*(r*x-1) = (2*r*x-(r+1))^2 := by grind

theorem group (c s d : Rat) :
 d*c^2-(2*s*d*c-s^2*d)=d*(s-c)^2 := by grind

theorem binpair (a b p : Rat) :
 a*b+(1-a)*(1-b) + a*(1-p)+b*p = 1+2*a*b-a*p-b*(1-p) := by grind

theorem arm (x y a b u : Rat) :
 (x+u*a)*(y+u*b)=x*y+u*(a*y+x*b)+u^2*(a*b) := by grind

theorem gram (n k x s : Rat) :
 k^2*n*x-(k^2+n-1)*s^2=k^2*(n*x-s^2)-(n-1)*s^2 := by grind

theorem project (x y a b : Rat) :
 (x^2+y^2)*(a^2+b^2)-(a*x+b*y)^2 = (a*y-b*x)^2 := by grind

theorem conditional (p q e : Rat) :
 (1-e)*p <= q → (1-e)*(p-q) <= e*q := by
 intro h
 grind
end Strata
