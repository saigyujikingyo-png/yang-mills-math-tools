import Std
namespace SparseTime
open Std Lean.Grind
theorem tail (n d : Rat) :
    2*d*(n+1/2+d)+n^2 = d*(d+1)+(n+d)^2 := by grind
theorem tune (a d : Rat) :
    d^2+a^2-2*a*d = (d-a)^2 := by grind
theorem scale (n : Rat) :
    (3*n+1/2)+n-1 = 4*n-1/2 := by grind
theorem harmonic (s b : Rat) :
    1+(b-1)*(1-s)-s = b*(1-s) := by grind
theorem cap : (12/11 : Rat)*3/4 = 12*(3/44) := by grind
theorem lagrange : (81/32 : Rat)*(1-1/9) = (3/2)^2 := by grind
theorem interpolation : (1 + 81/64 : Rat)*12 = 435/16 := by grind
theorem cone (a : Rat) :
    (a-a^2/8)*(4+a-a^2/8)-4*a = a^2*(32-16*a+a^2)/64 := by grind
theorem volume : (27/25 : Rat)*(43/20)^2*11 < 6*(314/100)^2 := by grind
theorem volume2 : (27/25 : Rat)*(43/20)*4 < (314/100)^2 := by grind
theorem profile (x : Rat) :
    x^2-9*(x+4) = (x-12)*(x+3) := by grind
theorem angle (x : Rat) :
    3*(1+x)-4*x-3*x*(1-x)*(1+x) = 3-4*x+3*x^3 := by grind
theorem tilt (x : Rat) :
    3-4*x+3*x^3 = 11/9 + (x-2/3)^2*(3*x+4) := by grind
theorem physical (h r : Rat) :
    (r+h)^2-r^2 = h*(2*r+h) := by grind
theorem endpoint (a b : Rat) :
    (1-a)*(1+a+b) = 1+b-a*(a+b) := by grind
end SparseTime
