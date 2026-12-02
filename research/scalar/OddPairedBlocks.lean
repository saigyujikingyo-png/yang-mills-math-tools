import Std.Tactic

namespace OddPairedBlocks
open Std Lean.Grind

variable {R : Type} [CommRing R]

/-- Comparing two conditional signs preserves the signed mean and gives the
stated activity probability, with the identities cleared of denominators. -/
theorem agreeLaw (p : R) :
    p*p-(1-p)*(1-p) = 2*p-1 ∧
    2*(p*p+(1-p)*(1-p)) = 1+(2*p-1)*(2*p-1) := by
  constructor <;> grind

/-- The positive envelope exceeds the absolute amplitude by an exact square. -/
theorem envelopeError (c d a f : R) (ha : a*a = d*d)
    (hf : 2*c*f = c*c+d*d) :
    2*c*(f-a) = (c-a)*(c-a) := by
  grind

variable [LE R] [LT R] [IsLinearOrder R] [LawfulOrderLT R] [OrderedRing R]

/-- Each endpoint has conflict probability at most one half. -/
theorem pointLoss (a b : R) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (ha1 : 2*a ≤ 1) (hb1 : 2*b ≤ 1) :
    3*(a+b) ≤ 4*(1-(1-a)*(1-b)) := by
  have la : 0 ≤ 1-2*a := by grind
  have lb : 0 ≤ 1-2*b := by grind
  have p := OrderedRing.mul_nonneg ha lb
  have q := OrderedRing.mul_nonneg hb la
  grind

/-- The two inputs are the integrated endpoint cap and reflection positivity. -/
theorem averageLoss (m joint loss : R) (cap : 2*joint ≤ m)
    (reflection : m*m ≤ joint) (definition : loss = 2*m-joint) :
    3*m ≤ 2*loss ∧ loss ≤ 2*m-m*m := by
  constructor <;> grind

end OddPairedBlocks
