import Std

namespace FrontierWilson
open Std Lean.Grind

/-- A disjoint cross block with this weighted size makes every nonzero
admixture more expensive under independent coordinate bounds. -/
theorem disjoint_cross_strict (base other cross z bound : Rat)
    (ho : 0 < other) (hc : 0 < cross) (hz : 0 < z)
    (dominates : other*base < 4*cross^2)
    (crossPart : 2*cross*z ≤ bound)
    (reverseTriangle : base-other*z^2+2*cross*z ≤ bound) : base < bound := by
  by_cases worse : bound ≤ base
  · have hscale : 2*cross ≤ other*z := by
      by_cases small : other*z < 2*cross
      · have bad := Rat.mul_lt_mul_of_pos_right small hz
        grind
      · grind
    have hcross : 0 ≤ 2*cross := by grind
    have hleft := Rat.mul_le_mul_of_nonneg_left hscale hcross
    have hright := Rat.mul_le_mul_of_nonneg_left crossPart (Rat.le_of_lt ho)
    have hbase := Rat.mul_le_mul_of_nonneg_left worse (Rat.le_of_lt ho)
    grind
  · grind

end FrontierWilson

#print axioms FrontierWilson.disjoint_cross_strict
