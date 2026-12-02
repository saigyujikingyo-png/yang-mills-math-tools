import Std.Tactic

namespace OddSignTransfer
open Std Lean.Grind

variable {R : Type} [CommRing R] [LE R] [LT R]
  [IsLinearOrder R] [LawfulOrderLT R] [OrderedRing R]

def weighted {α : Type} (w f : α → R) : List α → R
  | [] => 0
  | x :: xs => w x * f x + weighted w f xs

/-- If the positive posterior mean is larger, its second moment controls the
square of the total signed mean. The other ordering follows by exchanging p,q. -/
theorem signedMeanSquare (p q a : R) (hq : 0 ≤ q) (hpq : q ≤ p) (ha : p*p ≤ a) :
    (p-q)*(p-q) ≤ a := by
  have h : 0 ≤ 2*p-q := by grind
  have hprod := OrderedRing.mul_nonneg hq h
  grind

/-- The overlap of the two sign-weighted laws is bounded by conditional variance. -/
theorem conditionalSignLoss (p q a b lo : R) (hp : 0 ≤ p) (hq : 0 ≤ q)
    (ha : p*p ≤ a) (hb : q*q ≤ b) (hla : lo ≤ a) (hlb : lo ≤ b) :
    lo ≤ a+b-(p-q)*(p-q) := by
  by_cases h : q ≤ p
  · have hs := signedMeanSquare p q a hq h ha
    grind
  · have h' : p ≤ q := by grind
    have hs := signedMeanSquare q p b hp h' hb
    grind

/-- x and y are twice the individual endpoint error probabilities. -/
theorem twoEndPoint (w x y : R) (hw : 0 ≤ w) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (hx1 : x ≤ 1) :
    w*x ≤ w*(1-(1-x)*(1-y)) ∧ w*(1-(1-x)*(1-y)) ≤ w*(x+y) := by
  have hrest : 0 ≤ 1-x := by grind
  have hlo := OrderedRing.mul_nonneg hw (OrderedRing.mul_nonneg hrest hy)
  have hhi := OrderedRing.mul_nonneg hw (OrderedRing.mul_nonneg hx hy)
  constructor <;> grind

/-- Summed two-arm cancellation with arbitrary nonnegative weights.
On an exchangeable endpoint law, the upper expression is twice the first marginal. -/
theorem weightedTwoEnd {α : Type} (states : List α) (w x y : α → R)
    (hw : ∀ i ∈ states, 0 ≤ w i) (hx : ∀ i ∈ states, 0 ≤ x i)
    (hy : ∀ i ∈ states, 0 ≤ y i) (hx1 : ∀ i ∈ states, x i ≤ 1) :
    weighted w x states ≤ weighted w (fun i => 1-(1-x i)*(1-y i)) states ∧
    weighted w (fun i => 1-(1-x i)*(1-y i)) states ≤
      weighted w (fun i => x i+y i) states := by
  induction states with
  | nil => simp [weighted]
  | cons head tail ih =>
    have rest := ih (fun i hi => hw i (by simp [hi])) (fun i hi => hx i (by simp [hi]))
                    (fun i hi => hy i (by simp [hi])) (fun i hi => hx1 i (by simp [hi]))
    have point := twoEndPoint (w head) (x head) (y head) (hw head (by simp))
                  (hx head (by simp)) (hy head (by simp)) (hx1 head (by simp))
    simp only [weighted]
    constructor <;> grind

def retention (loss : Nat → R) : Nat → R
  | 0 => 1
  | n+1 => retention loss n * (1-loss n)

omit [LE R] [LT R] [IsLinearOrder R] [LawfulOrderLT R] [OrderedRing R] in
theorem telescope (h loss : Nat → R) (step : ∀ j, h (j+1) = h j*(1-loss j)) (n : Nat) :
    h n = h 0 * retention loss n := by
  induction n with
  | zero => simp [retention]; grind
  | succ n ih =>
    rw [step n, ih]
    simp only [retention]
    grind

end OddSignTransfer
