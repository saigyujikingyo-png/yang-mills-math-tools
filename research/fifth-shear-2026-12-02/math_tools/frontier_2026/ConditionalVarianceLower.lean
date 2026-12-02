import Std

namespace ConditionalVarianceLower
open Std Lean.Grind

def weight : List (Rat × Rat) → Rat
  | [] => 0
  | (p, _) :: xs => p + weight xs

def first : List (Rat × Rat) → Rat
  | [] => 0
  | (p, x) :: xs => p*x + first xs

def about (a : Rat) : List (Rat × Rat) → Rat
  | [] => 0
  | (p, x) :: xs => p*(x-a)^2 + about a xs

theorem shift_identity (xs : List (Rat × Rat)) (a c : Rat) :
    about a xs = about c xs + 2*(c-a)*(first xs-c*weight xs)+(c-a)^2*weight xs := by
  induction xs with
  | nil =>
    simp only [about,first,weight]
    grind
  | cons hd tl ih =>
    rcases hd with ⟨p,x⟩
    simp only [about,first,weight]
    grind

/-- Conditional projection on a finite probability row, for any linear
    combination of the vector observables. -/
theorem row_projection (xs : List (Rat × Rat)) (a m : Rat)
    (hw : weight xs = 1) (hm : first xs = m) :
    about a xs = about m xs + (m-a)^2 := by
  have h := shift_identity xs a m
  grind

theorem row_variance_lower (xs : List (Rat × Rat)) (a m : Rat)
    (hw : weight xs = 1) (hm : first xs = m) : about m xs ≤ about a xs := by
  have h := row_projection xs a m hw hm
  have hsq : 0 ≤ (m-a)^2 := OrderedRing.sq_nonneg
  grind

end ConditionalVarianceLower
#print axioms ConditionalVarianceLower.row_variance_lower
