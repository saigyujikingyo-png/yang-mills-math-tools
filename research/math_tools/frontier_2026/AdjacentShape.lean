import Std

namespace AdjacentShape
open Std Lean.Grind

/-- Homogeneous evaluation of nonnegative coefficients on an interval. -/
private def hom (u v : Rat) : List Rat → Rat
  | [] => 0
  | a :: tail => a*u^tail.length + v*hom u v tail

private theorem hom_pos (u v : Rat) (hU : 0 ≤ u) (hV : 0 ≤ v)
    (cs : List Rat) (h : ∀ x ∈ cs, 0 ≤ x) : 0 ≤ hom u v cs := by
  induction cs with
  | nil => simp [hom]
  | cons a tail ih =>
    have hA := h a (by simp)
    have hTail := ih (fun x hx => h x (by simp [hx]))
    exact Rat.add_nonneg (Rat.mul_nonneg hA (Rat.pow_nonneg (n:=tail.length) hU))
      (Rat.mul_nonneg hV hTail)

/-- 72000 times the cleared kernel for the residual minus 53/2000 of the
    adjacent amplitude and 13/6 of the signed target. -/
def polynomial (x : Rat) : Rat :=
  5697 - 85800*x + 462000*x^2 - 1079000*x^3 + 1144000*x^4 - 832000*x^5
    + 1144000*x^6 - 1079000*x^7 + 462000*x^8 - 85800*x^9 + 5697*x^10

private def b0 : List Rat := [6117107171328, 49655190650880, 179377966940160, 379226905640960, 518748666593280, 478822851936256, 301334474260480, 127323454197760, 34461051919360, 5377129369280, 366264916225]

private theorem cell0 (x : Rat) (lo : 0 ≤ 32*x) (hi : 32*x ≤ 4) :
    0 ≤ polynomial x := by
  have h := hom_pos (4-32*x) (32*x-0) (by grind) (by grind) b0
    (by decide)
  have eq : hom (4-32*x) (32*x-0) b0 = 1125899906842624*polynomial x := by
    simp only [b0, hom, List.length_cons, List.length_nil, polynomial]
    grind
  grind

private def b1 : List Rat := [375055274214400, 2872738876144640, 9629657605100800, 18464026213012480, 22180085455772800, 17145325136975488, 8393745197959200, 2439911557878080, 364482845627700, 23079064519740, 2054469861225]

private theorem cell1 (x : Rat) (lo : 4 ≤ 32*x) (hi : 32*x ≤ 6) :
    0 ≤ polynomial x := by
  have h := hom_pos (6-32*x) (32*x-4) (by grind) (by grind) b1
    (by decide)
  have eq : hom (6-32*x) (32*x-4) b1 = 1125899906842624*polynomial x := by
    simp only [b1, hom, List.length_cons, List.length_nil, polynomial]
    grind
  grind

private def b2 : List Rat := [2054469861225, 18010332704760, 318864259292880, 2040719748098560, 6450949474419200, 11955212107108352, 13954383652003840, 10449276791029760, 4892243782860800, 1308155652341760, 152878992850944]

private theorem cell2 (x : Rat) (lo : 6 ≤ 32*x) (hi : 32*x ≤ 8) :
    0 ≤ polynomial x := by
  have h := hom_pos (8-32*x) (32*x-6) (by grind) (by grind) b2
    (by decide)
  have eq : hom (8-32*x) (32*x-6) b2 = 1125899906842624*polynomial x := by
    simp only [b2, hom, List.length_cons, List.length_nil, polynomial]
    grind
  grind

private def b3 : List Rat := [149295891456, 1923885235200, 10590392587520, 32914319283200, 64307617221760, 82914478198400, 71689049929760, 41133546644800, 15008148100020, 3146065266300, 287790903081]

private theorem cell3 (x : Rat) (lo : 8 ≤ 32*x) (hi : 32*x ≤ 12) :
    0 ≤ polynomial x := by
  have h := hom_pos (12-32*x) (32*x-8) (by grind) (by grind) b3
    (by decide)
  have eq : hom (12-32*x) (32*x-8) b3 = 1125899906842624*polynomial x := by
    simp only [b3, hom, List.length_cons, List.length_nil, polynomial]
    grind
  grind

private def b4 : List Rat := [294697884754944, 2809682854978560, 11934643624377600, 29718961594485760, 47999048258138240, 52479669283540352, 39284693786202400, 19849820608698560, 6467618092464980, 1224743620103460, 102176315874225]

private theorem cell4 (x : Rat) (lo : 12 ≤ 32*x) (hi : 32*x ≤ 14) :
    0 ≤ polynomial x := by
  have h := hom_pos (14-32*x) (32*x-12) (by grind) (by grind) b4
    (by decide)
  have eq : hom (14-32*x) (32*x-12) b4 = 1125899906842624*polynomial x := by
    simp only [b4, hom, List.length_cons, List.length_nil, polynomial]
    grind
  grind

private def b5 : List Rat := [104628547455206400, 942359478335124480, 3783922759355567360, 8909740048566901760, 13605044667560164480, 14054488695336131456, 9928381056896341280, 4725532964104000960, 1446889833599436660, 256781435562787380, 20035757038235553]

private theorem cell5 (x : Rat) (lo : 14 ≤ 32*x) (hi : 32*x ≤ 15) :
    0 ≤ polynomial x := by
  have h := hom_pos (15-32*x) (32*x-14) (by grind) (by grind) b5
    (by decide)
  have eq : hom (15-32*x) (32*x-14) b5 = 1125899906842624*polynomial x := by
    simp only [b5, hom, List.length_cons, List.length_nil, polynomial]
    grind
  grind

private def b6 : List Rat := [20035757038235553, 143933705201923680, 431260260351663360, 682504409151733760, 585599872855572480, 244931116983648256, 68231214955233280, 112391015586856960, 130408457080668160, 63017821751214080, 11242506394009600]

private theorem cell6 (x : Rat) (lo : 15 ≤ 32*x) (hi : 32*x ≤ 16) :
    0 ≤ polynomial x := by
  have h := hom_pos (16-32*x) (32*x-15) (by grind) (by grind) b6
    (by decide)
  have eq : hom (16-32*x) (32*x-15) b6 = 1125899906842624*polynomial x := by
    simp only [b6, hom, List.length_cons, List.length_nil, polynomial]
    grind
  grind

private def b7 : List Rat := [10225, 821220, 23033620, 198161280, 830493600, 1995790464, 2942572160, 2709396480, 1519366400, 474577920, 63277056]

private theorem cell7 (x : Rat) (lo : 16 ≤ 32*x) (hi : 32*x ≤ 32) :
    0 ≤ polynomial x := by
  have h := hom_pos (32-32*x) (32*x-16) (by grind) (by grind) b7
    (by decide)
  have eq : hom (32-32*x) (32*x-16) b7 = 1125899906842624*polynomial x := by
    simp only [b7, hom, List.length_cons, List.length_nil, polynomial]
    grind
  grind

/-- The full paired thermal kernel is bounded on the rational unit interval. -/
theorem paired_polynomial_nonneg (x : Rat) (hx : 0 ≤ x) (hu : x ≤ 1) : 0 ≤ polynomial x := by
  by_cases h0 : 32*x ≤ 4
  · exact cell0 x (by grind) h0
  by_cases h1 : 32*x ≤ 6
  · exact cell1 x (by grind) h1
  by_cases h2 : 32*x ≤ 8
  · exact cell2 x (by grind) h2
  by_cases h3 : 32*x ≤ 12
  · exact cell3 x (by grind) h3
  by_cases h4 : 32*x ≤ 14
  · exact cell4 x (by grind) h4
  by_cases h5 : 32*x ≤ 15
  · exact cell5 x (by grind) h5
  by_cases h6 : 32*x ≤ 16
  · exact cell6 x (by grind) h6
  exact cell7 x (by grind) (by grind)

/-- The five-time numerator is paired around the center of the 12-slice circle. -/
def target (x : Rat) : Rat :=
  (3*(x+x^9)-30*(x^2+x^8)+83*(x^3+x^7)-88*(x^4+x^6)+64*x^5)/12

/-- Direct comparison of the two physical numerators, with the common
    positive denominator 1+x^10 cleared. -/
theorem three_time_comparison (x : Rat) (hx : 0 ≤ x) (hu : x ≤ 1) :
    (13/6)*target x + (53/2000)*(1+x^10)
      ≤ (x-13/40)^2 + x^8*(1-(13/40)*x)^2 := by
  have seen := paired_polynomial_nonneg x hx hu
  have eq : polynomial x = 72000*((x-13/40)^2+x^8*(1-(13/40)*x)^2
      -(53/2000)*(1+x^10)-(13/6)*target x) := by
    unfold polynomial target
    grind
  grind

/-- One of two consecutive dyadic choices loses at most one ninth of
    the squared trial optimum. The sharp transition is at 3a/2. -/
theorem dyadic_trial (a y : Rat) (ha : 0 ≤ a) (lo : a ≤ y) (hi : y ≤ 2*a) :
    9*(y-a)^2 ≤ y^2 ∨ 9*(2*a-y)^2 ≤ y^2 := by
  by_cases first : 2*y ≤ 3*a
  · left
    have h1 : 0 ≤ 3*a-2*y := by grind
    have h2 : 0 ≤ 4*y-3*a := by grind
    have := Rat.mul_nonneg h1 h2
    grind
  · right
    have h1 : 0 ≤ 4*y-6*a := by grind
    have h2 : 0 ≤ 6*a-2*y := by grind
    have := Rat.mul_nonneg h1 h2
    grind

/-- Transport a signed three-time inequality across simultaneous bounds. -/
theorem signed_row_of_bounds (u₀ l u₂ c₀ a b y η : Rat)
    (hy : 0 ≤ y) (hη : 0 ≤ η) (hz : c₀ ≤ u₀) (hm : l ≤ a) (he : b ≤ u₂)
    (row : η*u₀ ≤ 2*y*l-y^2*u₂) : η*c₀ ≤ 2*y*a-y^2*b := by
  have h₀ := Rat.mul_nonneg hη (show 0 ≤ u₀-c₀ by grind)
  have h₁ := Rat.mul_nonneg hy (show 0 ≤ a-l by grind)
  have h₂ := Rat.mul_nonneg (Rat.mul_nonneg hy hy) (show 0 ≤ u₂-b by grind)
  grind

end AdjacentShape

#print axioms AdjacentShape.paired_polynomial_nonneg
#print axioms AdjacentShape.three_time_comparison
#print axioms AdjacentShape.dyadic_trial
#print axioms AdjacentShape.signed_row_of_bounds
