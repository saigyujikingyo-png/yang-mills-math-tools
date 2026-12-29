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
namespace Slab282
open Finset
variable {ι : Type} {a b c d e f g l m n p q r t u v x y z : ℝ}

/- Conditional densities, posteriors and cutting. -/

theorem projectionBudget (h : a+b ≤ c) (hk : d ≤ a)
    (ht : x ≤ b) : d+x ≤ c := by linarith

theorem scopeOne (hu : x ≤ a) (hv : y ≤ b) (h : z = x+y) :
    z ≤ a+b := by linarith

theorem exchangeLower (h : x = a+b-c-d) (h1 : -b ≤ e) (h2 : c ≤ f) (h3 : d ≤ g) :
    a - x ≤ e+f+g := by linarith

theorem scoreDominates (hl : t ≤ l) (ha : t ≤ x) (hb : t ≤ y) :
    t ≤ min l (max 0 (min x y)) :=
  le_min hl (le_max_of_le_right (le_min ha hb))

theorem scoreSubadditive (hu : 0 ≤ u) (hv : 0 ≤ v)
    (hu' : x ≤ u ∨ l ≤ u) (hv' : y ≤ v ∨ l ≤ v) :
    min l (max 0 (x+y)) ≤ u+v := by
  rcases hu' with ha|ha
  · rcases hv' with hb|hb
    · exact le_trans (min_le_right _ _) (max_le (add_nonneg hu hv) (add_le_add ha hb))
    · exact le_trans (min_le_left _ _) (by linarith)
  · exact le_trans (min_le_left _ _) (by linarith)

theorem mutualExpansion (a b c d x y z t : ℝ) :
    (a+b-c-d) - (x+y-z-t) = (a-x)+(b-y)-(c-z)-(d-t) := by ring

theorem splitPosterior (a b c d x y : ℝ)
    (ha : x = a+b+c-d) (hb : -d ≤ y) :
    x ≤ a+b+c+y := by linarith

theorem leafCharge (hx : x = a-b) (ha : a ≤ l) (hb : -b ≤ e) :
    x ≤ l+e := by linarith

theorem sumPosterior (h : u ≥ a-b-c-d) (hg : v ≥ b-e-f-g) :
    a ≤ u+v+c+d+e+f+g := by linarith

theorem twoCuts (h : x-y-z = a+b+c+d-e) (ha : -a ≤ p)
    (hb : -b ≤ q) (hc : -c ≤ r) (hd : -d ≤ t) :
    y+z-x ≤ p+q+r+t+e := by linarith

theorem twoCutsMean (h : x-2*y = a+b+c+d-e) (ha : 0 ≤ a)
    (hb : 0 ≤ b) (hc : 0 ≤ c) (hd : 0 ≤ d) :
    2*y ≤ x+e := by linarith

theorem mergeTrials (hs : a+b+c+d ≥ l-e) (h : b+c ≤ x+y) :
    a+x+d ≥ l-e-y := by linarith

theorem tripleMax (h : l ≤ a+b+c) :
    l/3 ≤ a ∨ l/3 ≤ b ∨ l/3 ≤ c := by
  by_cases ha : l/3 ≤ a
  · exact Or.inl ha
  by_cases hb : l/3 ≤ b
  · exact Or.inr (Or.inl hb)
  exact Or.inr (Or.inr (by linarith))

theorem threeAxes (hx : a-b ≤ u+e) (hy : b-c ≤ v+f)
    (hz : c-d ≤ x+g) (hs : l ≤ a+y) (hd : d ≤ t) :
    l ≤ u+v+x+y+e+f+g+t := by linarith

theorem fourthMax (h : l ≤ a+b+c+d) :
    l/4 ≤ max (max a b) (max c d) := by
  have ha := le_max_left a b
  have hb := le_max_right a b
  have hc := le_max_left c d
  have hd := le_max_right c d
  have he := le_max_left (max a b) (max c d)
  have hf := le_max_right (max a b) (max c d)
  linarith

theorem centerGap (hu : e / 16 ≤ a) (hv : b < e / 32) :
    e / 32 < a-b := by linarith

theorem gridSeparate (he : 0 < e) (ha : a < e/16)
    (hb : b < e/16) (hc : e/4 ≤ a+b) : False := by linarith

theorem gridCover {κ τ : Type} [Fintype κ] [Fintype τ] (f : τ → κ)
    (hc : Fintype.card τ < Fintype.card κ) :
    ∃ j, ∀ b, f b ≠ j := by
  by_contra! hn
  exact (Nat.not_le.mpr hc) (Fintype.card_le_of_surjective f hn)

theorem hscost (a b : ℝ) : (a+b)^2 ≤ 2*a^2+2*b^2 := by
  nlinarith [sq_nonneg (a-b)]

theorem framePointwise (s : Finset ι) (w a b : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i)
    (h : ∀ i ∈ s, (b i)^2 ≤ (a i)^2) :
    ∑ i ∈ s, w i*(b i)^2 ≤ ∑ i ∈ s, w i*(a i)^2 :=
  sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (h i hi) (hw i hi)

theorem frameAggregate (s : Finset ι) (v e : ι → ℝ) :
    ∑ i ∈ s, (v i+e i)^2 ≤ 2*(∑ i ∈ s, (v i)^2)+2*(∑ i ∈ s, (e i)^2) := by
  rw [Finset.mul_sum,Finset.mul_sum,← Finset.sum_add_distrib]
  exact sum_le_sum fun i _ => hscost (v i) (e i)

theorem totalCost (h : x ≤ a+b+c)
    (hb : b ≤ l) (hc : c ≤ 3*d) :
    x ≤ a+l+3*d := by linarith

theorem rareSplit (ha : v ≤ 2*x) (hb : b ≤ d+e)
    (hx : 0 ≤ p) (h : u = v+p*b) :
    u ≤ 2*x+p*(d+e) := by nlinarith

theorem rareMass (ha : 2*b ≤ a) (hv : a-b ≤ v) :
    a ≤ 2*v := by linarith

theorem jointEntropy (h : x = a+b-c-d) (hc : 0 ≤ c) (hd : 0 ≤ d) :
    x ≤ a+b := by linarith

theorem holderCost (h : 2*b ≤ a)
    (hg : 0 ≤ x) : b*x ≤ a*x/2 := by nlinarith

theorem shiftFactor (a : ℝ) :
    1/2 + 1/32 + 1/16 + (13:ℝ)/32 = 1 ∧ (a/4)*4 = a := by
  constructor <;> ring


/- The local root-product bound used before each step of SG12. -/
theorem rootPoint (a b : ℝ) : 2*a*b ≤ a^2+b^2 := by
  nlinarith [sq_nonneg (a-b)]

theorem probabilityStep (s : Finset ι) (w u v : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i)
    (hu : ∑ i ∈ s, w i * u i ^ 2 ≤ 1) (hv : ∑ i ∈ s, w i * v i ^ 2 ≤ 1) :
    ∑ i ∈ s, w i * (u i * v i) ≤ 1 := by
  have h : 2 * ∑ i ∈ s, w i * (u i * v i) ≤
      (∑ i ∈ s, w i * u i ^ 2) + (∑ i ∈ s, w i * v i ^ 2) := by
    rw [Finset.mul_sum, ← Finset.sum_add_distrib]
    refine Finset.sum_le_sum fun i hi => ?_
    have ht := mul_le_mul_of_nonneg_left (rootPoint (u i) (v i)) (hw i hi)
    linarith
  linarith

theorem composeStep (s : Finset ι) (a b : ι → ℝ)
    (ha : ∀ i ∈ s, 0 ≤ a i) (hb : ∀ i ∈ s, b i ≤ x) (hx : 0 ≤ x)
    (h : ∑ i ∈ s, a i ≤ y) :
    ∑ i ∈ s, a i*b i ≤ y*x := by
  calc
    _ ≤ ∑ i ∈ s, a i*x := sum_le_sum (fun i hi => mul_le_mul_of_nonneg_left (hb i hi) (ha i hi))
    _ ≤ y*x := by rw [← Finset.sum_mul]; exact mul_le_mul_of_nonneg_right h hx

theorem commonCount (s : Finset ι) (a : ι → ℝ) :
    (∑ i ∈ s, a i)^2 ≤ (s.card:ℝ) * (∑ i ∈ s, (a i)^2) := by
  simpa using (Finset.sum_mul_sq_le_sq_mul_sq s (fun _ => (1:ℝ)) a)

theorem overlapRoot (ha : 0 ≤ a) (hb : 0 ≤ b) :
    (min a b)^2 ≤ a*b := by
  rcases le_total a b with h|h
  · rw [min_eq_left h]; nlinarith
  · rw [min_eq_right h]; nlinarith

theorem strongOverlap (ha : a ≤ b+c) (hc : c*x ≤ y) (hx : 0 < x) :
    a ≤ b+y/x := by
  linarith [(le_div_iff₀ hx).mpr hc]

theorem cascadeS (h : l ≤ x+y/m+e) (hm : 0 < m) :
    x+m*(l-x)-m*e ≤ x+y := by
  have h' : l-x-e ≤ y/m := by linarith
  have hh := (le_div_iff₀ hm).mp h'
  linarith

theorem cascadeWeak (h : x ≤ y) (hm : 1 ≤ m) (hp : 0 ≤ y) :
    x/m ≤ y := by
  apply (div_le_iff₀ (by linarith : 0 < m)).2
  nlinarith

theorem amortized (ha : m ≤ x+a) (hb : n ≤ y+b)
    (hs : l ≤ m+n+e) : l-(x+y) ≤ a+b+e := by linarith

theorem shrinkPosterior (hx : x ≤ y+r) (hr : r ≤ z)
    (hu : u ≤ x+e) : u ≤ y+z+e := by linarith

theorem unequalRepeats (hk : 0 < x) (hn : 0 < y) (ha : a*x ≤ l)
    (hb : b*y ≤ m*l) (he : 0 ≤ e) (hd : d ≤ e*a+b+c) :
    d ≤ e*(l/x)+(m*l)/y+c := by
  have h₁ := (le_div_iff₀ hk).mpr ha
  have h₂ := (le_div_iff₀ hn).mpr hb
  linarith [mul_le_mul_of_nonneg_left h₁ he]

theorem recurStep (hb : 0 < b) (hs : x ≤ u+b*(v-u)) :
    (1-1/b)*u+x/b ≤ v := by
  field_simp
  linarith

theorem recurInductive (hs : p ≤ q*u+(1-q)*p+e)
    (he : e ≤ y) : q*(p-u) ≤ y := by
  linarith

theorem recurseBound (q : ℝ) (hq : 0 ≤ q) (h : v ≥ q*u+(1-q)*x)
    (hi : u ≥ (1-z)*x) : v ≥ (1-q*z)*x := by
  nlinarith [mul_le_mul_of_nonneg_left hi hq]

theorem regret (h : (1-r)*b ≤ u) (hx : r*b ≤ d) :
    b ≤ u+d := by linarith

theorem checkerboardMass (hn : n*p-n*s*p^2/2=1) :
    n*(p-s*p^2)+(n*s/2)*p^2=1 := by linarith

theorem twoMissSquare (h : t^2 = 2) :
    ((1+2*t)/8)^2=(9+4*t)/64 := by linarith

theorem oneStepRank (ha : a ≤ x) (hb : b ≤ y) (hx : 0 ≤ x) (hb' : 0 ≤ b) :
    a*b ≤ x*y := mul_le_mul ha hb hb' hx

theorem threeCost (h : y ≤ z+c) (hb : 0 ≤ b) (hx : x ≤ a+b*y) :
    x ≤ a+b*z+b*c := by nlinarith

#print axioms projectionBudget
#print axioms scopeOne
#print axioms exchangeLower
#print axioms scoreDominates
#print axioms scoreSubadditive
#print axioms mutualExpansion
#print axioms splitPosterior
#print axioms leafCharge
#print axioms sumPosterior
#print axioms twoCuts
#print axioms twoCutsMean
#print axioms mergeTrials
#print axioms tripleMax
#print axioms threeAxes
#print axioms fourthMax
#print axioms centerGap
#print axioms gridSeparate
#print axioms gridCover
#print axioms hscost
#print axioms framePointwise
#print axioms frameAggregate
#print axioms totalCost
#print axioms rareSplit
#print axioms rareMass
#print axioms jointEntropy
#print axioms holderCost
#print axioms shiftFactor
#print axioms rootPoint
#print axioms probabilityStep
#print axioms composeStep
#print axioms commonCount
#print axioms overlapRoot
#print axioms strongOverlap
#print axioms cascadeS
#print axioms cascadeWeak
#print axioms amortized
#print axioms shrinkPosterior
#print axioms unequalRepeats
#print axioms recurStep
#print axioms recurInductive
#print axioms recurseBound
#print axioms regret
#print axioms checkerboardMass
#print axioms twoMissSquare
#print axioms oneStepRank
#print axioms threeCost

end Slab282
