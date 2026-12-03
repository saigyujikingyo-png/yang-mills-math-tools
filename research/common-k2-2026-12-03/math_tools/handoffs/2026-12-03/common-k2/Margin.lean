import Std

namespace CommonShearMargin
open Std Lean.Grind

theorem adjacent_balance (w u v e f : Rat) :
    w*(u-v-f)-u*(w-u-e) = (u*e-w*f)-(w*v-u^2) := by grind

theorem propagate_slack (w u n m η ε : Rat) :
    w*(m-(η-ε)*u) = (w*m-u*n+ε*w*u)+u*(n-η*w) := by grind

theorem signed_cost (m r a b c d e f : Rat) :
    (m^2*d+2*m*r*e+r^2*f)-(m^2*a+2*m*r*b+r^2*c)
      = m^2*(d-a)+2*m*r*(e-b)+r^2*(f-c) := by grind

theorem gram_margin (w k c b α θ d : Rat) (h : b^2=α*w*k) (h' : c=θ*k) :
    b^2+w*c-(1+d)*w*k = (α+θ-1-d)*w*k := by grind

theorem angular_difference (x y α θ : Rat) (h : x^2=α*θ) (h' : y^2=(1-α)*(1-θ)) :
    (x-y)*(x+y)=α+θ-1 := by grind

def moments (j : Nat) : Rat := (2/5)*(1/2)^j + (3/5)*(31/32)^j
def perfectRow (j : Nat) : Rat := (15/16)*moments (j+2)-moments (j+3)
theorem finite_order_reversal : perfectRow 1 > 0 ∧ perfectRow 2 < 0 := by decide +kernel

def uniformRow (k : Rat) : Rat := (1/(k+4)-1/16)/(k+3)
theorem uniform_signs : uniformRow 1>0 ∧ uniformRow 2>0 ∧ uniformRow 12=0 ∧ uniformRow 13<0 :=
  by decide +kernel

end CommonShearMargin
