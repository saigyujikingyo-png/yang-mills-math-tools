import Std.Tactic

namespace EnergyGapSquare

private def moment (j : Nat) : Rat :=
  1 / ((j+1 : Nat) : Rat)^6 - 2 / ((j+2 : Nat) : Rat)^6 + 1 / ((j+3 : Nat) : Rat)^6

private def factorial : Nat → Nat
  | 0 => 1
  | j+1 => (j+1) * factorial j

private def binomial (n k : Nat) : Nat := factorial n / (factorial k * factorial (n-k))

/-- Coefficients of Tₘ(1-2x/a), a=3/4. We only use positive even m. -/
private def term (m j : Nat) : Rat :=
  (-16/3 : Rat)^j * m / ((m+j : Nat) : Rat) * (binomial (m+j) (2*j) : Rat)
    * moment j

private def sumTerms (m : Nat) : Nat → Rat
  | 0 => 0
  | j+1 => sumTerms m j + term m (j+1)

/-- This sum is 2 times the unnormalized Gamma readout minus 2 times its norm. -/
private def excess (n : Nat) : Rat := sumTerms (2*n) (2*n)

set_option maxRecDepth 50000 in
set_option maxHeartbeats 0 in
theorem first_thirteen : ∀ j : Fin 13, excess (j.val+1) < 0 := by decide +kernel

set_option maxRecDepth 50000 in
set_option maxHeartbeats 0 in
theorem fourteenth : 0 < excess 14 := by decide +kernel

private def linearReading : List Rat → Nat → Rat
  | [], _ => 0
  | x::xs, j => x * moment j + linearReading xs (j+1)

private def bilinearReading (q : List Rat) : List Rat → Nat → Rat
  | [], _ => 0
  | x::xs, j => x * linearReading q j + bilinearReading q xs (j+1)

private def square (q : List Rat) := bilinearReading q q 0 / moment 0

theorem range_trial_budget : square [1,2,12/5,12/5] < 1066/1000 := by decide +kernel

theorem range_trial_residual :
    square [0,0,8/5,12/5,24/5] < (1546/100000)^2 := by decide +kernel

end EnergyGapSquare
