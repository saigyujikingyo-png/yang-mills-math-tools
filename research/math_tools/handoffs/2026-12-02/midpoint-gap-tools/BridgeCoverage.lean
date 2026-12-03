import Std

namespace BridgeCoverage
open Std Lean.Grind

theorem filtered_floor (u v : Rat) (moment : u^2 ≤ v) :
    (1-u)*(1-v) ≤ (1+u)*(1-2*u+v) := by grind

theorem schur_payment (a b c s : Rat)
    (paid : 0 ≤ (a-s)*c-b^2) : s*c ≤ a*c-b^2 := by grind

theorem smallest_eigenvalue (l u s k d c : Rat)
    (hl : 0 ≤ l) (hu : u ≤ 1) (hs : 0 ≤ s) (hk : k ≤ c)
    (hdet : s*c ≤ d) (hprod : l*u = d) : s*k ≤ l := by
  have h₁ := Rat.mul_le_mul_of_nonneg_left hk hs
  have h₂ := Rat.mul_le_mul_of_nonneg_left hu hl
  grind

theorem projected_vector (m u v : Rat) : m*u*v-v*(m*u)=0 := by grind

end BridgeCoverage

#print axioms BridgeCoverage.filtered_floor
#print axioms BridgeCoverage.schur_payment
#print axioms BridgeCoverage.smallest_eigenvalue
#print axioms BridgeCoverage.projected_vector
