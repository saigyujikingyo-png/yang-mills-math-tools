import Std.Tactic

namespace LocalWordMidpoint

private theorem pow_mono (a b : Rat) (ha : 0 ≤ a) (hab : a ≤ b) (k : Nat) :
    a ^ k ≤ b ^ k := by
  have hb := Rat.le_trans ha hab
  induction k with
  | zero => simp [Rat.pow_zero]
  | succ k ih =>
    have h₁ := Rat.mul_le_mul_of_nonneg_right ih ha
    have h₂ := Rat.mul_le_mul_of_nonneg_left hab (Rat.pow_nonneg (n := k) hb)
    simpa only [Rat.pow_succ] using Rat.le_trans h₁ h₂

/-- One oriented band, including an arbitrary spacing k in the time difference. -/
theorem window_floor (lo x hi : Rat) (d k : Nat)
    (hl : 0 ≤ lo) (hx : lo ≤ x) (hh : x ≤ hi) (h1 : hi ≤ 1) :
    lo^d * (1-hi^k)^2 ≤ x^d * (1-x^k)^2 := by
  have nx := Rat.le_trans hl hx
  have nh := Rat.le_trans nx hh
  have hc := pow_mono x hi nx hh k
  have hc1 : hi^k ≤ 1 := by
    have hp := pow_mono hi 1 nh h1 k
    have onePower (t : Nat) : (1 : Rat)^t = 1 := by
      induction t with
      | zero => rfl
      | succ t ih => rw [Rat.pow_succ, ih]; decide +kernel
    rwa [onePower] at hp
  have hsq := pow_mono (1-hi^k) (1-x^k) (by grind) (by grind) 2
  have h₁ := Rat.mul_le_mul_of_nonneg_right (pow_mono lo x hl hx d)
    (Rat.pow_nonneg (n := 2) (show 0 ≤ 1-hi^k by grind))
  exact Rat.le_trans h₁ (Rat.mul_le_mul_of_nonneg_left hsq (Rat.pow_nonneg nx))

/-- Transfer a pointwise floor to a finite positive spectrum, with arbitrary
    nonnegative weights already absorbed in each contribution. -/
theorem sum_floor (cost : Rat) (rows : List (Rat × Rat))
    (each : ∀ p ∈ rows, cost * p.1 ≤ p.2) :
    cost * (rows.map Prod.fst).sum ≤ (rows.map Prod.snd).sum := by
  induction rows with
  | nil => simp
  | cons a rows ih =>
    have ha := each a (by simp)
    have ht := ih (fun p hp => each p (by simp [hp]))
    simp only [List.map_cons, List.sum_cons]
    grind

end LocalWordMidpoint
