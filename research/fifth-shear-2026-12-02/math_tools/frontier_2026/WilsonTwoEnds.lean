import Std

namespace WilsonTwoEnds
open Std Lean.Grind

/-- Each component of the time-conditioned shear contributes this identity. -/
theorem half_period (x y : Rat) :
    x*y = ((x+y)/2)^2-((x-y)/2)^2 := by grind

theorem split_fibre (w₁ w₆ eta : Rat) (h₁ : 256/27 ≤ w₁)
    (h₆ : w₆ ≤ -64/27) (he : 0 ≤ eta) :
    w₆-eta*w₁ ≤ -64/27-eta*(256/27) := by
  have p := Rat.mul_le_mul_of_nonneg_left h₁ he
  grind

theorem three_components (x y z : Rat) :
    (x-(x+y+z)/3)^2 + (y-(x+y+z)/3)^2 + (z-(x+y+z)/3)^2 =
      ((x-y)^2+(y-z)^2+(z-x)^2)/3 := by grind

def defects (A : Nat → Rat) (j : Nat) : Nat → Rat
  | 0 => 0
  | n+1 => defects A j n + 32^n*(A (j+n)-32*A (j+n+1))

/-- Exact finite identity. The infrared terminal estimate is a separate
    spectral input and is not assumed in this algebraic statement. -/
theorem from_far_end (A : Nat → Rat) (j n : Nat) :
    A j = defects A j n + 32^n*A (j+n) := by
  induction n with
  | zero => simp [defects, Rat.zero_add]
  | succ n ih =>
    simp only [defects, Nat.add_succ, Rat.pow_succ]
    grind

end WilsonTwoEnds

#print axioms WilsonTwoEnds.half_period
#print axioms WilsonTwoEnds.split_fibre
#print axioms WilsonTwoEnds.three_components
#print axioms WilsonTwoEnds.from_far_end
