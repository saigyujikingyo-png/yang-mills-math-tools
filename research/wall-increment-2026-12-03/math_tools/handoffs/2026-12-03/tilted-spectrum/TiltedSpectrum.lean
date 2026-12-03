import Std
namespace TiltedSpectrum
open Std Lean.Grind

theorem slit (a t : Rat) :
    (1+a*t)^2+(a^2-1)*(1-t^2)=(a+t)^2 := by grind
theorem massStep (h : Rat) :
    16 * (4*(h^2-1) - 8*(h-1)) = (8*(h-1))^2 := by grind
theorem floor (l r x : Rat) :
    ((l+r)*l-(l*r-x^2))*((l+r)*r-(l*r-x^2))-(l+r)^2*x^2 =
    (l*r-x^2)^2 := by grind
theorem schur (u v a b : Rat) :
    (a+b)*(a*u^2+b*v^2)-(a*u+b*v)^2=a*b*(u-v)^2 := by grind
theorem filter (a b x y : Rat) :
    (a*x^2+b*y^2)-2*x*(a*x+b*y)+x^2*(a+b)=b*(y-x)^2 := by grind
theorem window (x r : Rat) :
    1-4*r*x*(1-(r+1)*x+x^2)=(1-2*r*x)^2+4*r*x^2*(1-x) := by grind
theorem cone (c p : Rat) :
    (1-p)^2-(2-2*c)*p-2*p=1-(6-2*c)*p+p^2 := by grind
theorem folded (h t : Rat) :
    (2*h-t)^2-t^2=4*h*(h-t) := by grind
theorem oldCross (a r c d e f g : Rat) :
    (r*d+c*e)*f+(c*d+a*e)*g=r*d*f+c*(d*g+e*f)+a*e*g := by grind
theorem oldProjection (a r c f g : Rat) :
    a*(r*f-c*g)^2 + 2*c*(r*f-c*g)*(a*g-c*f)+r*(a*g-c*f)^2 =
    (a*r-c^2)*(r*f^2-2*c*f*g+a*g^2) := by grind
theorem sameSlice (a m u : Rat) :
    m^2-u*(2*a*m-a^2*u)=(m-a*u)^2 := by grind
theorem localSquare (b x : Rat) :
    b*(b*(1-x^2)+2*x)+(b*x-1)^2=b^2+1 := by grind
end TiltedSpectrum
