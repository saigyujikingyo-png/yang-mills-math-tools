import Std

namespace SlowBridge
open Std Lean.Grind

theorem five_time_numerator (t u c s : Rat) :
    s*(1-c)^2*(1-t) - (1-u)*(u-c)^2 =
      s*(1-c)^2*(1-t)-c^2+(2*c+c^2)*u-(1+2*c)*u^2+u^3 := by grind

theorem physical_bridge_cost (y v : Rat) :
    (1+y)^2*v^2 - 4*y*(1+y)*v^2 + 2*y*(1+y)*v^2 = (1-y^2)*v^2 := by grind

theorem peak_majorant (u : Rat) :
    4 - 27*(1-u)*u^2 = (3*u-2)^2*(3*u+1) := by grind

theorem two_end_comparison (c : Rat) :
    4*(1-c)^3-27*c^2 = (1-4*c)*(c+2)^2 := by grind

theorem monotone_branch (u c : Rat) :
    (1-c)^2-(u-c)*(3*u-2-c) = (1-u)*(1+3*u-4*c) := by grind

theorem row_at_five (t : Rat) :
    3049805*(1-t)-(1-t^5)*(1024*t^5-243)^2 =
      2990756-3049805*t+556713*t^5-1546240*t^10+1048576*t^15 := by grind

theorem normal_equation (l k a : Rat) :
    l - 2*a*k + a^2/64 = (l-64*k^2)+(a-64*k)^2/64 := by grind

theorem schur_charge (a x y : Rat) (ha : 640*a^2 ≤ x) :
    2*a*y ≤ x/10 + y^2/64 := by
  have hs : 0 ≤ (y-64*a)^2 := by
    by_cases h : 0 ≤ y-64*a
    · have hh := Rat.mul_nonneg h h
      grind
    · have h' : 0 ≤ 64*a-y := by grind
      have hh := Rat.mul_nonneg h' h'
      grind
  grind

theorem filter_cost (t : Rat) :
    9*(1-t) - (1-t)*t*(4*t-1)^2*(4*t-3)^2 =
     9 - 18*t + 105*t^2 - 448*t^3 + 864*t^4 - 768*t^5 + 256*t^6 := by grind

theorem sharp_row : (3/4-13/20:Rat)*(3/4-47/64)=1/640 := by decide +kernel

theorem slow_cut : (1-17/64-781/34560:Rat) = 24599/34560 := by decide +kernel

end SlowBridge
