import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.MeanInequalities
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

noncomputable section
namespace Wallcap289
open Finset
variable {ι : Type} {a b c d e f g h l m n p q r s t u v w x y z : ℝ}

/- Error estimates used for the wall variational problem. -/
theorem residualSplit : (a+b)^2 ≤ 2*(a^2+b^2) := by nlinarith [sq_nonneg (a-b)]
theorem weightedSquare (hu : 0 < u) : 2*a*b ≤ u*a^2+b^2/u := by
  rw [add_comm (u*a^2), ← sub_le_iff_le_add]
  rw [le_div_iff₀ hu]
  nlinarith [sq_nonneg (u*a-b)]
theorem twoEnds : 2*((a+b)^2 + (a-b)^2) = (2*a)^2+(2*b)^2 := by ring
theorem shellMove (ha : 0 ≤ a) (hb : 0 ≤ b) (hu : u ≤ 1/2)
    (hl : 0 ≤ u) : (u*a+b)^2 ≤ a^2/2+2*b^2 := by
  have h₁ : u*a+b ≤ a/2+b := by nlinarith
  have h₂ : 0 ≤ u*a+b := by positivity
  nlinarith [sq_le_sq' (show -(a/2+b) ≤ u*a+b by linarith) h₁, sq_nonneg (a/2-b)]
theorem shellTelescoping (h : y ≤ x - z/2 + e) : z ≤ 2*(x-y+e) := by linarith
theorem shellPair (h : a ≤ b+u) (h' : c ≤ d+v) :
    a-d+c-b ≤ u+v := by linarith
theorem fixedTail (h : x ≤ y+z) (hw : 0 ≤ w) : w*x ≤ w*y+w*z := by
  nlinarith
theorem squareRootTerm {x y e : ℝ}
    (h : x ≤ y + e * Real.sqrt x) (hx : 0 ≤ x) :
    x ≤ 2*y + e^2 := by
  nlinarith [Real.sq_sqrt hx, sq_nonneg (Real.sqrt x-e)]
theorem arcReplace (h : x ≤ a) (hu : 0 ≤ u) (hv : v ≤ b) :
    u*x+v ≤ u*a+b := by nlinarith
theorem arcSquare (h : x^2 ≤ a*b) (k : y^2 ≤ c*d) :
    (x+y)^2 ≤ 2*(a*b+c*d) := by nlinarith [sq_nonneg (x-y)]
theorem gradientPair : (a*x-b*y)^2+(a*y+b*x)^2=(a^2+b^2)*(x^2+y^2) := by ring
theorem angleTail (hu : u ≥ 0) (h : a > 2*u) (hl : b ≤ u) : a^2 ≤ 4*(a-b)^2 := by
  nlinarith
theorem crossCharge (hs : 0 ≤ s) (h : x ≤ y+z) (hd : z ≤ d) :
    s*x ≤ s*y+s*d := by nlinarith [mul_le_mul_of_nonneg_left (h.trans (by linarith : y+z ≤ y+d)) hs]

/- WC4--9. Keeping both mass and local face budget. -/
theorem chargeVolume (ha : 0 ≤ a) (hx : x ≤ y) (hz : x ≤ z) :
    a*x ≤ min (a*y) (a*z) := by
  exact le_min (mul_le_mul_of_nonneg_left hx ha) (mul_le_mul_of_nonneg_left hz ha)
theorem shallow (h : a^2 ≤ 4294967296) (hy : x ≤ y*a^2) (hp : 0 ≤ y) :
    x ≤ y*4294967296 := by nlinarith
theorem chargeSmall (h : 0 < a) (hx : x ≤ c/a)
    (hy : a*y ≤ l) (hc : 0 ≤ c) (hp : 0 ≤ y) :
    x*y ≤ c*l/a^2 := by
  have h₁ := mul_le_mul_of_nonneg_right hx hp
  have h₂ := mul_le_mul_of_nonneg_left hy hc
  apply h₁.trans
  field_simp
  nlinarith
theorem scalePair (ha : 0 < a) (hx : a ≤ x) (hy : y ≤ 1) (hz : 0 ≤ z) :
    a*y*z ≤ x*z := by nlinarith [mul_le_mul_of_nonneg_right (show a*y ≤ x by nlinarith) hz]
theorem sumSq (s : Finset ι) (f g : ι → ℝ) :
    (∑ i ∈ s, f i*g i)^2 ≤ (∑ i ∈ s, f i^2)*(∑ i ∈ s, g i^2) := by
  exact sum_mul_sq_le_sq_mul_sq s f g
theorem rootSum (s : Finset ι) (f g : ι → ℝ)
    (hf : ∀ i ∈ s, 0 ≤ f i) (hg : ∀ i ∈ s, 0 ≤ g i) :
    (∑ i ∈ s, Real.sqrt (f i*g i))^2 ≤ (∑ i ∈ s, f i)*(∑ i ∈ s, g i) := by
  have eq : (∑ i ∈ s, Real.sqrt (f i*g i)) =
      ∑ i ∈ s, Real.sqrt (f i)*Real.sqrt (g i) :=
    sum_congr rfl fun i hi => Real.sqrt_mul (hf i hi) _
  rw [eq]
  apply (sumSq s (fun i => Real.sqrt (f i)) (fun i => Real.sqrt (g i))).trans
  apply le_of_eq
  congr 1
  · exact sum_congr rfl fun i hi => Real.sq_sqrt (hf i hi)
  · exact sum_congr rfl fun i hi => Real.sq_sqrt (hg i hi)
theorem boxMax (s : Finset ι) (f g : ι → ℝ) (hg : ∀ i ∈ s, 0 ≤ g i)
    (hf : ∀ i ∈ s, f i ≤ x) : ∑ i ∈ s, f i*g i ≤ x*(∑ i ∈ s, g i) := by
  rw [Finset.mul_sum]
  exact sum_le_sum fun i hi => mul_le_mul_of_nonneg_right (hf i hi) (hg i hi)
theorem weightedCauchy (s : Finset ι) (f g w : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hb : ∀ i ∈ s, w i ≤ a) :
    (∑ i ∈ s, Real.sqrt (w i)*f i*g i)^2 ≤ a*(∑ i ∈ s, f i^2)*(∑ i ∈ s, g i^2) := by
  apply (sumSq s (fun i => Real.sqrt (w i)*f i) g).trans
  refine mul_le_mul_of_nonneg_right ?_ (by positivity)
  apply le_trans _ (boxMax s w (fun i => f i^2) (fun i _ => sq_nonneg _) hb)
  apply le_of_eq
  exact sum_congr rfl fun i hi => by rw [mul_pow,Real.sq_sqrt (hw i hi)]
theorem chargeJoin (s : Finset ι) (f g : ι → ℝ)
    (hf : ∀ i ∈ s, 0 ≤ f i) (hg : ∀ i ∈ s, 0 ≤ g i)
    (ha : 0 ≤ a) (h1 : ∑ i ∈ s, f i ≤ a*u) (h2 : ∑ i ∈ s, g i ≤ b/u)
    (hu : 0 < u) :
    (∑ i ∈ s, Real.sqrt (f i*g i))^2 ≤ a*b := by
  have h := mul_le_mul h1 h2 (sum_nonneg hg) (by positivity)
  exact (rootSum s f g hf hg).trans (h.trans_eq (by field_simp))
theorem combineScore (h : |x-2*y| ≤ y) : y ≤ x := by
  have := (abs_le.mp h).1
  linarith
theorem oneEnd (h : x-y ≥ z) : z/2 ≤ x ∨ y ≤ -z/2 := by
  by_contra! h'
  linarith
theorem scoreMoves {δ : ℝ} (h : δ ≤ -a*x+b*x^2/2) (h' : b*x ≤ a)
    (hx : 0 ≤ x) : δ ≤ -a*x/2 := by
  nlinarith [mul_le_mul_of_nonneg_right h' hx]
theorem scoreWeight (h : a ≤ -x*y/4) (h' : b ≤ x*y/8) :
    a+b ≤ -x*y/8 := by linarith
theorem cauchyPower :
    (a*b)^(2:ℕ) = a^2*b^2 := by ring
theorem smallFactor (h : z^2 ≤ x) (hx : x ≤ y^2) (hy : 0 ≤ y) : |z| ≤ y := by
  exact abs_le.mpr ⟨by nlinarith, by nlinarith⟩

/- WD2--5. Conditions on trace terms, not an assertion of unit Jacobian. -/
theorem traceZero (h : a = -a) : a = 0 := by linarith
theorem hatJensen (ha : a+b=1) (ha' : 0 ≤ a) (hb' : 0 ≤ b) :
    (a*x+b*y)^2 ≤ a*x^2+b*y^2 := by
  have h := mul_nonneg (mul_nonneg ha' hb') (sq_nonneg (x-y))
  nlinarith [congrArg (fun t : ℝ => t*(a*x^2+b*y^2)) ha]
theorem arcAveraging (s : Finset ι) (f : ι → ℝ) :
    (∑ i ∈ s, f i)^2 ≤ (s.card:ℝ)*(∑ i ∈ s, f i^2) := by
  simpa using sumSq s (fun _ => (1:ℝ)) f
theorem weightedLoop (p : ℕ) (ha : 0 < a) :
    (a*y)^p/a^p = y^p := by rw [mul_pow];field_simp
theorem shellCollapse (ha : 0 < a) :
    a^2*(x/a)^2 = x^2 := by field_simp
theorem tailFactor (k : ℕ) (h : 0 ≤ a) (hu : a ≤ 1/2) :
    a^k ≤ (1/2:ℝ)^k := by exact pow_le_pow_left₀ h hu k
theorem geometricBound (n : ℕ) (h : 0 ≤ x) (hx : x ≤ 1/2) :
    (∑ j ∈ range n, x^j) ≤ 2 := by
  have hg := geom_sum_mul x n
  have hp : 0 ≤ ∑ j ∈ range n, x^j := by positivity
  nlinarith [pow_nonneg h n]
theorem loopCharge (h : g ≤ a*b) (hy : 0 ≤ y) (k : b*y ≤ c) (ha : 0 ≤ a) :
    g*y ≤ a*c := by nlinarith [mul_le_mul_of_nonneg_left k ha, mul_le_mul_of_nonneg_right h hy]
theorem shiftedTaylor (h₁ : a ≤ b+x+c) (h₂ : a ≤ b-x+c) : a ≤ b+c := by linarith
theorem inverseDensity (hu : 0 < u) (hv : 0 < v) :
    (u/v)^2*v = u^2/v := by field_simp
theorem openTrace (hu : 0 < u) (hv : 0 < v) (hw : 0 < w) :
    (u/(v*w))^2*(v*w) = u^2/(v*w) := by field_simp
theorem noFreeDet (h : 0 < z) (hh : 0 < x) (hy : x ≠ 1) : z/x ≠ z := by
  intro hb
  have eq := (div_eq_iff (ne_of_gt hh)).mp hb
  apply hy
  nlinarith

/- Two conditional laws and the selection charge. -/
theorem infoPrice (hd : 0 < d) (h : p*d ≤ x+y) : p ≤ (x+y)/d := by
  rwa [le_div_iff₀ hd]
theorem weightedWitness (hq : 0 < q) : 2*c*p-c^2*q ≤ p^2/q := by
  rw [le_div_iff₀ hq]
  nlinarith [sq_nonneg (p-c*q)]
theorem witnessExact (hq : 0 < q) : 2*(p/q)*p-(p/q)^2*q=p^2/q := by
  field_simp
  ring
theorem shiftTriangle (h : |a-b| ≤ x) : a-x ≤ b := by
  have := (abs_le.mp h).2
  linarith
theorem witnessGap (h₁ : a*|d| ≤ x+y) (h₂ : 0 ≤ a)
    (h₃ : x^2+y^2 ≤ t) : a^2*d^2 ≤ 2*t := by
  have h : 0 ≤ a*|d| := by positivity
  have hx := sq_le_sq' (show -(x+y) ≤ a*|d| by linarith) h₁
  rw [mul_pow,sq_abs] at hx
  nlinarith [sq_nonneg (x-y)]
theorem medianCost (h : x ≤ (2*s)/((a/3)^2)) (ha : a ≠ 0) :
    x ≤ 18*s/a^2 := by
  apply h.trans
  apply le_of_eq
  field_simp
  ring
theorem projectionGap (h : a ≥ 4*r) (k : b ≥ a-r) :
    b ≥ 3*a/4 := by linarith

#print axioms residualSplit
#print axioms weightedSquare
#print axioms twoEnds
#print axioms shellMove
#print axioms shellTelescoping
#print axioms shellPair
#print axioms fixedTail
#print axioms squareRootTerm
#print axioms arcReplace
#print axioms arcSquare
#print axioms gradientPair
#print axioms angleTail
#print axioms crossCharge
#print axioms chargeVolume
#print axioms shallow
#print axioms chargeSmall
#print axioms scalePair
#print axioms sumSq
#print axioms rootSum
#print axioms boxMax
#print axioms weightedCauchy
#print axioms chargeJoin
#print axioms combineScore
#print axioms oneEnd
#print axioms scoreMoves
#print axioms scoreWeight
#print axioms cauchyPower
#print axioms smallFactor
#print axioms traceZero
#print axioms hatJensen
#print axioms arcAveraging
#print axioms weightedLoop
#print axioms shellCollapse
#print axioms tailFactor
#print axioms geometricBound
#print axioms loopCharge
#print axioms shiftedTaylor
#print axioms inverseDensity
#print axioms openTrace
#print axioms noFreeDet
#print axioms infoPrice
#print axioms weightedWitness
#print axioms witnessExact
#print axioms shiftTriangle
#print axioms witnessGap
#print axioms medianCost
#print axioms projectionGap

end Wallcap289
