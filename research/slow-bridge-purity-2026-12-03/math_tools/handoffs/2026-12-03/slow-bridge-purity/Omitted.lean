import Std

namespace Omitted
open Std Lean.Grind

theorem trace_block (h a k : Rat) (hk : h=a^2+k) :
    1+2*h-a^2=1+a^2+2*k := by grind

theorem endpoint_derivative (d e n y : Rat) :
    (2*n*y)*(d+n*y)-2*n*(e+n*y^2)=2*n*(y*d-e) := by grind

theorem other_count_derivative (d e k : Rat) :
    (d+k)-2*(e+k)=d-2*e-k := by grind

theorem symmetry_pair (z : Rat) :
    4*(1+2*z-2*(1+2*z^2))= -3-(4*z-1)^2 := by grind

theorem short_sufficient : (1+2*(4/5)^2:Rat)=57/169*(1+2*(4/5))^2 := by decide +kernel
theorem quarter_comparison : (4/5:Rat)^4<(3/4:Rat)^3 := by decide +kernel
theorem compression_counter : (8/81:Rat)^3=2*(4/27:Rat)^4 := by decide +kernel
theorem small_purity : (199/968:Rat)<187/768 ∧ (187/768:Rat)<1/3 := by decide +kernel

end Omitted
