import Std

namespace KeptGamma
open Std Lean.Grind

/-- The endpoint and the propagated endpoint can both be charged to one step. -/
theorem paired_payment (x y bound p loss : Rat)
    (hx : x ≤ bound) (hy : y ≤ p^2*bound)
    (identity : (1+p^2)*bound = loss) : x+y ≤ loss := by grind

/-- Adding a step turns its repeated endpoint into an interior weight two. -/
theorem splice (left interior right next total nextTotal : Rat)
    (old : left+interior+right ≤ total)
    (step : right+next ≤ nextTotal-total) :
    left+(interior+2*right)+next ≤ nextTotal := by grind

/-- Profit of a score at one exterior-measurable ruler. -/
theorem score_ruler (variance cross cost r error : Rat)
    (h : error = variance-2*r*cross+r^2*cost) (hpos : 0 ≤ error) :
    2*r*cross-r^2*cost ≤ variance := by grind

/-- Spatial averages at the two outer faces enter the first difference. -/
theorem two_outer_slices (e f a b c : Rat) :
    (e+(a+b)/2)-(f+(b+c)/2) = (e-f)+(a-c)/2 := by grind

end KeptGamma

#print axioms KeptGamma.paired_payment
#print axioms KeptGamma.splice
#print axioms KeptGamma.score_ruler
#print axioms KeptGamma.two_outer_slices
