import Std.Tactic

namespace CasimirReadout

/-- The Taylor sum through degree ten at one, a lower bound for exp(1). -/
private def expLower : Rat := 9864101 / 3628800

private def angular (e : Rat) := 1 / (64 * e^2)
private def timeTail (e : Rat) := (4/e^2 + 27/e^3) / (4*12^2)
private def rectangular (e : Rat) := (1/16 : Rat) * (3/(4*e))^3
private def stencil (e : Rat) :=
  (1/48 : Rat) * (2/(e*(15/4)))^2 + (1/9216 : Rat) * (4/(e*(7/2)))^4

theorem finite_upper_budget :
    angular expLower + timeTail expLower + rectangular expLower < 6702/1000000 := by
  decide +kernel

theorem finite_lower_budget : stencil expLower < 806/1000000 := by
  decide +kernel

/-- 640 times the integral of x^3(1-x)^7 from 0 to 1/2. -/
theorem first_trace_fraction :
    (640 : Rat) * ((1/2)^4/4 - 7*(1/2)^5/5 + 21*(1/2)^6/6 -
       35*(1/2)^7/7 + 35*(1/2)^8/8 - 21*(1/2)^9/9 +
       7*(1/2)^10/10 - (1/2)^11/11) = 227/528 := by
  decide +kernel

end CasimirReadout
