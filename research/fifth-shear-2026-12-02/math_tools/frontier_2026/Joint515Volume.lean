import Std

namespace Joint515Volume
open Std Lean.Grind

/-- The finite conditional-update upper and lower trials differ by a square,
    component by component, after taking the exact expectations. -/
theorem replica_difference (a h : Rat) : a^2 - (2*a*h-h^2) = (a-h)^2 := by grind

theorem replica_lower (m h : Rat) : 2*m*h-h^2 ≤ m^2 := by
  have hs : 0 ≤ (m-h)^2 := OrderedRing.sq_nonneg
  grind

/-- An upper bound for all scores and a lower bound for the weighted block
    budget give a lower bound for the unpaid amount of this particular test. -/
theorem residual (B anchor J Jmax low : Rat)
    (hb : low ≤ B-anchor) (hj : J ≤ Jmax) : low-Jmax ≤ B-anchor-J := by grind

/-- For one vacuum and two equal weights s, even arbitrary spectator weights
    in [0,1] cannot lift the purity. R and S are their square sum and sum. -/
theorem doublet_purity (s R S : Rat) (hs : 0 ≤ s) (hS : 0 ≤ S) (hR : R ≤ S) :
    (1+2*s^2+R)*(1+2*s)^2 ≤ (1+2*s^2)*(1+2*s+S)^2 := by
  have hs2 : 0 ≤ s^2 := OrderedRing.sq_nonneg
  have hsquare : 0 ≤ (2*s-1/2)^2 := OrderedRing.sq_nonneg
  have hpos : 0 ≤ 1-2*s+4*s^2 := by grind
  have hm : 0 ≤ 1+2*s := by grind
  have hh : 0 ≤ 1+2*s^2 := by grind
  have e := Rat.mul_nonneg hS (Rat.mul_nonneg hm hpos)
  have e2 := Rat.mul_nonneg hh (Rat.mul_nonneg hS hS)
  have sq : 0 ≤ (1+2*s)^2 := OrderedRing.sq_nonneg
  have e3 := Rat.mul_le_mul_of_nonneg_right hR sq
  grind

end Joint515Volume

#print axioms Joint515Volume.replica_difference
#print axioms Joint515Volume.replica_lower
#print axioms Joint515Volume.residual
#print axioms Joint515Volume.doublet_purity
