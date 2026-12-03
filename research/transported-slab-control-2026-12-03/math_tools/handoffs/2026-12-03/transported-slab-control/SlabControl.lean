import Std
namespace SlabControl
open Std Lean.Grind

theorem pair_projection (g e o x : Rat) :
    g-(e+o+2*x)/4 = (g-(e+o)/2)+(e+o-2*x)/4 := by grind

theorem extrapolate (a b c d p t : Rat) :
    a+2*t*(d-a+c)-t^2*(d-p-a-b+2*c) =
    2*t*d-t^2*(d-p)+(1-t)^2*a+t^2*b+2*t*(1-t)*c := by grind

theorem three_halves :
    (3:Rat)/2 * (2-3/2) = 3/4 := by decide +kernel

theorem orbit_variance (a b c d : Rat) :
    4*(a^2+b^2+c^2+d^2)-(a+b+c+d)^2 =
    (a-b)^2+(a-c)^2+(a-d)^2+(b-c)^2+(b-d)^2+(c-d)^2 := by grind

theorem half_square_sum (n : Rat) :
    3*n^2+ (n-1)*n*(2*n-1) = 2*n^3+n := by grind

theorem curvature :
    (1:Rat)/10000+4/(10^8 * 24)*(240000/3+1/(6*240000)) < 1/4000 := by decide +kernel

theorem bound_two_slices :
    (16:Rat)*((22/7)^2/4000+4/(10^8*24)) < 1/25 := by decide +kernel

theorem inverse_distance :
    (100:Rat)/99*48^2 < 49^2 := by decide +kernel

theorem response :
    (12:Rat)*(1-25/96)-2*(22/7)/4000*10 = 12403/1400 := by decide +kernel

theorem linear_cost :
    (25:Rat)/24*(144+(12+16/(6*10^8))*12)<300000001/1000000 := by decide +kernel

theorem total_cost :
    (300000001:Rat)/1000000 + 2*18/100000 + 1/100000^2 < 301 := by decide +kernel

theorem result :
    (12403:Rat)^2/(1400^2*301) > 26075/100000 := by decide +kernel

end SlabControl
