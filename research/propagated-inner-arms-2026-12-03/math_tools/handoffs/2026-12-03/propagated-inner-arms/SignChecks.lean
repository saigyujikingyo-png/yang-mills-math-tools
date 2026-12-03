import Std

namespace InnerArmShear
open Std Lean.Grind

def electricScore (u : Rat) : Rat :=
  let p := u^4
  let s := u^6
  let g := (1-p^2)/2
  let m := (26151 : Rat)/131072
  let r := (-123747 : Rat)/1048576
  (2*m*g*p^2*(1-p)-m^2*p*(1-p)-r^2*s*(1-s)-g^2*p^3/16)/2

theorem electric_negative : electricScore (1/2) < 0 := by decide +kernel
theorem electric_positive : electricScore (4/5) > 0 := by decide +kernel

theorem signed_cost (m r a b c d e f : Rat) :
    -(m^2*a+2*m*r*b+r^2*c)+(m^2*d+2*m*r*e+r^2*f)
    = m^2*(d-a) + 2*m*r*(e-b) + r^2*(f-c) := by grind

theorem word_ceilings : (43 : Rat)/1000 < 1/16 ∧ (23 : Rat)/500 < 1/16 := by decide +kernel
end InnerArmShear
