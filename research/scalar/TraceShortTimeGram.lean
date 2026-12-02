import Std.Tactic

namespace TraceShortTimeGram

private def invEighth (k : Nat) : Rat := 1 / (k : Rat)^8
private def moment (k : Nat) : Rat := invEighth k - 2*invEighth (k+1) + invEighth (k+2)
private abbrev Form := Nat → Nat → Rat
private def pencil (q : Rat) : Form := fun i j =>
  q * moment (1+i+j) - moment (2+i+j)

/-- The trailing quadratic form after clearing the first n coordinates by squares. -/
private def schur (m : Form) : Nat → Form
  | 0 => m
  | n+1 => fun i j =>
    let b := schur m n
    b i j - b i n * b n j / b n n

set_option maxRecDepth 120000 in
set_option maxHeartbeats 0 in
theorem first_five_pivots : ∀ i : Fin 5,
    0 < schur (pencil (481/1000)) i.val i.val i.val := by
  decide +kernel

private def lastTwo (k : Nat) := moment k - 8*moment (k+1) + 16*moment (k+2)

theorem sixth_direction : 0 < lastTwo 9 ∧ lastTwo 9 / 2 < lastTwo 10 := by
  decide +kernel

end TraceShortTimeGram
