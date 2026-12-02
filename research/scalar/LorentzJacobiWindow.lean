import Std.Tactic

namespace LorentzJacobiWindow

private def m (n : Nat) : Rat :=
  1 / ((n + 1 : Nat) : Rat)^5 - 2 / ((n + 2 : Nat) : Rat)^5
    + 1 / ((n + 3 : Nat) : Rat)^5

private def readout (n : Nat) : Rat :=
  m (n+2) - 26*m (n+3) + 241*m (n+4) - 936*m (n+5) + 1296*m (n+6)

theorem shifted_three_terms :
    readout 0 > 0 ∧ readout 1 / readout 0 = 13053865051075/25585906031784 ∧
    readout 1 > (51/100)*readout 0 := by decide +kernel

private def twoStepSquare (d : Rat) : Rat :=
  let c := (1+d)/(1-d)
  (1+d)^2 / (4*d*(2*c^2-1)^2)

theorem initial_window :
    twoStepSquare (123/200) < (30115/1000000)^2 ∧
    (30115/1000000 : Rat) < 5929/98400 := by decide +kernel

theorem thirteenth_window :
    twoStepSquare (1-9021/10000) < (894026/1000000)^2 := by decide +kernel

end LorentzJacobiWindow
