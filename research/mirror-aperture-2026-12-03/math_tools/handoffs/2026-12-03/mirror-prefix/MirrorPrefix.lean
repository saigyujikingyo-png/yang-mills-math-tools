import Std
namespace MirrorPrefix
open Std Lean.Grind

theorem residual (p u x y z t h : Rat) :
    t*((1-t)*x^2 - 2*(p*u + x*y) + u^2 + y^2 + t*(p^2+x^2+z^2)) + (1-t)*h =
    t*(x-y)^2 + (t*p-u)^2 + t^2*z^2 + (1-t)*(h-u^2) := by grind

theorem crossed (u v z : Rat) :
    (z*u+v)^2-z*(z+2)*(2*u*v-v^2)=(z*u-(z+1)*v)^2 := by grind

theorem schurGain (l a b r z : Rat) :
    (l-b*z)^2+(r-a*z)^2=(l^2+r^2)-2*z*(b*l+a*r)+z^2*(a^2+b^2) := by grind

theorem wall (x : Rat) : 4-27*x*(1-x)^2=(1-3*x)^2*(4-3*x) := by grind

theorem twoTimes (u v w : Rat) : u*v-w*v=v*(u-w) := by grind

theorem decay (x y : Rat) : 2*(1-x)-(1-x^2*y)=(1-x)^2-x^2*(1-y) := by grind

theorem inverseRatio : (144:Rat)*(40+25/8)=6210 := by grind

theorem timeRatio : (2:Rat)*288*(25/8)=1800 := by grind

theorem wallStart : (27:Nat)^4 ≥ 6*1800*9 := by decide
theorem wallStep : (27:Nat)^6 * 9 ≥ 21 * (6210*2881) := by decide
theorem wallRatio (n : Rat) (h : 0 ≤ n) : 9*(12*n+21) ≤ 21*(12*n+9) := by grind

theorem penalty : (2:Rat)+16/9 < 4 := by grind
theorem laguerre (k : Rat) : (k/(5/2))*(5/2)^2*(7/2) = (35/4)*k := by grind
theorem shiftBound (c : Rat) : 2*(1-c)-(1-c^2)=(1-c)^2 := by grind

theorem nearCorner : (1145914530-268000:Nat)*(285782-268000)>4507005^2 := by decide
theorem twoCorner : (4426708754-6369000:Nat)*(6383970-6369000)>7902364^2 := by decide
theorem clockCorner : (122519552719-27700000:Nat)*(28084799-27700000)>215449206^2 := by decide

end MirrorPrefix
