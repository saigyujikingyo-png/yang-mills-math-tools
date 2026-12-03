import Std
namespace FaceTower
open Std Lean.Grind

theorem localGain (n x y A U V c e : Rat) :
    (n*V-y^2)-n*(V-2*c*A-2*e*y+c^2*U+2*e*c*x+e^2*n) =
    n*(2*c*A-c^2*U-2*e*c*x)-(y-e*n)^2 := by grind
theorem projection (n x y A c U : Rat) :
    n*(2*c*A-c^2*U)-2*c*x*y+c^2*x^2 =
    2*c*(n*A-x*y)-c^2*(n*U-x^2) := by grind
theorem envelope (n m t y z : Rat) :
    (t*n+(1-t)*m)*(t*m*y^2+(1-t)*n*z^2) -
      n*m*(t*y+(1-t)*z)^2=t*(1-t)*(m*y-n*z)^2 := by grind
theorem sphere (b p : Rat) :
    b*(b*(1-p^2)-3*p) =
    (2*b+3)*(b*(1-p))-(b*(1-p))^2-3*b := by grind
theorem charDiff (j l : Rat) :
    j*(j+2)-l*(l+2)=(j-l)*(j+l+2) := by grind
theorem rankGain (r w b : Rat) :
    w^2-(w-r*b)^2=2*r*w*b-r^2*b^2 := by grind
theorem sixRadius :
    (12110241:Int)-2*10606790+2*8057371-7011403=0 := by decide
end FaceTower
