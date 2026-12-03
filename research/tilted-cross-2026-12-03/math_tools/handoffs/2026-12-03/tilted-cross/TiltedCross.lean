import Std
namespace TiltedCross
open Std Lean.Grind

theorem hankel (a c r u v t s l h : Rat) :
 (v-h*u+s*c+t*(r+h*c))-t*r =
 -(l-h*(s+t*h))*a+(s+2*t*h)*c-h*(u+s*a+t*(c+h*a))+(v+l*a) := by grind

theorem schur (a r c d e f g : Rat) :
 a*(r*d*f-c*d*g-c*e*f+a*e*g) =
 d*f*(a*r-c^2)+(a*e-c*d)*(a*g-c*f) := by grind

theorem signedBranch (e x t r z : Rat) :
 (x+z)*e-t*x*r=e*z-x*(t*r-e) := by grind

theorem pairedCost (b k w l a : Rat) :
 2*b*k*(l-w)+a*(w^2-l^2) =
 (l-w)*(2*(b*k-a*l)+a*(l-w)) := by grind

theorem fullTrial (h c u b : Rat) :
 u-(u-2*b*h+c*b^2)=2*b*h-c*b^2 := by grind

theorem unproject (u t e r : Rat) :
 u-2*t*e+t^2*r=u-t*e+t*(t*r-e) := by grind

theorem mixOrder (x y a b : Rat) :
 2*(x*a+y*b)-(x+y)*(a+b)=(x-y)*(a-b) := by grind

theorem mirror (x y : Rat) :
 2*(x^2+y^2)-(x-y)^2=(x+y)^2 := by grind

theorem oddFactor (x : Rat) : (x-(-x))^2=4*x^2 := by grind

theorem wallGram (u v w : Rat) :
 u^2+v^2-2*w-(u^2-w)-(v^2-w)=0 := by grind

theorem auxiliary (u v : Rat) :
 (u+v)^2-u^2-v^2=2*u*v := by grind

theorem shiftStrip (p q b : Rat) :
 (p+q)^2-b*(p+q)+1=(p^2-b*p+1)+(2*p-b)*q+q^2 := by grind

theorem moment4 (g t e r : Rat) :
 (g^2+e^2)^2+e^2*(g+t)^2+e^2*r^2-
 ((g^2+e^2)^2+e^2*(g+t)^2)=e^2*r^2 := by grind

theorem cornerDet (a b c d : Rat) :
 (a*(c+d^2)-b^2)-(a*c-b^2)=a*d^2 := by grind

theorem timeCross (u v w z l : Rat) :
 (z+l*w)^2-l*(v+l*u)^2 =
 z^2-l*v^2+2*l*(z*w-l*v*u)+l^2*(w^2-l*u^2) := by grind

theorem dyadic (p k t z : Rat) :
 p*k*(p*t)*(k*t*z^2)=(p*k*t*z)^2 := by grind

theorem sparseDiscount (i x : Rat) :
 2*(x-(i+1))+(i+1)=2*x-(i+1) := by grind

theorem shellAverage : (15+6+2)*70=23*(2*35) := by decide
theorem piFee : 68943048-26564268=42378780 := by decide
theorem piGain : 471*183326006 < 100*863882681 := by decide
theorem rawGain : 102*75315902 < 7709639475 := by decide
end TiltedCross
