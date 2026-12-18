import Mathlib.Data.Real.Basic
import Mathlib.Analysis.MeanInequalities
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite inequalities for the single-record estimator and the conditional
   likelihood test. The physical input and measure arguments are separate. -/
noncomputable section
namespace Perimeter190
open Finset

theorem samplePlacement (w d u : ℝ) (hd : d < (1/16-w)/4)
    (hu : u < d) : w + 2*d + 2*u < 1/16 := by linarith

theorem transverseGap (q d p : ℝ) (hp : 0 < p) (hd : 0 < d)
    (hq : q ≤ d/(4*p)) : 2*(d/(4*p)) < d/p-q := by
  have h : d/p = 4*(d/(4*p)) := by field_simp
  have hg : 0 < d/(4*p) := by positivity
  linarith

theorem rowWidth (n q a b : ℝ) (hn : 0 < n)
    (hq : 8*n*q ≤ a) (hb : b = a/(8*n)) :
    q ≤ b ∧ b/2 ≤ b-q/2 := by
  have h : q ≤ b := by
    rw [hb, le_div_iff₀ (by positivity : (0:ℝ) < 8*n)]
    nlinarith
  exact ⟨h, by linarith⟩

theorem stepLength (b q : ℝ) : (b-q/2)+q+(b-q/2) = 2*b := by ring

theorem blockLength (b n h v : ℝ) (hb : 8*n*h*b=v) :
    (2*h)*(4*n*b)=v := by linear_combination hb

theorem normalShift (t x u : ℝ) :
    t+u/2+(x+u/2) = t+x+u ∧ t+u/2-(x-u/2) = t-x+u := by
  constructor <;> ring

theorem obliquePeriods (t x : ℝ) :
    (t+1+x, x-(t+1)) = (t+x+1, x-t-1) ∧
    (t-1+(x+1), x+1-(t-1)) = (t+x, x-t+2) := by
  constructor <;> congr 1 <;> ring

theorem subtableExponent : -(2:ℝ)/3+61/96 = -1/32 := by norm_num

theorem heatExponents : (3:ℝ)*(7/24) = 7/8 ∧ 1-7/24 = (17:ℝ)/24 := by
  norm_num

theorem smallGapPrice (a s c : ℝ)
    (hc : c ≤ a*s/256) : c-a*s/32 ≤ -7*a*s/256 := by
  linarith

theorem powerBudget (n p u s θ : ℝ) (hn : 1 ≤ n) (hp : 0 ≤ p)
    (hθ : 0 ≤ θ) (hu : u = θ*p) (hs : n*p ≤ 2*s) :
    (2*n+2)*u ≤ 8*θ*s := by
  rw [hu]
  nlinarith [mul_le_mul_of_nonneg_right hs hθ,
    mul_le_mul_of_nonneg_right hn (mul_nonneg hθ hp)]

theorem tiltBudget (n p u s θ : ℝ) (hp : p ≤ s) (hθ : 0 ≤ θ)
    (hu : u = θ*p) (hs : n*p ≤ 2*s) : (2*n+2)*u ≤ 6*θ*s := by
  rw [hu]
  nlinarith [mul_le_mul_of_nonneg_right hs hθ, mul_le_mul_of_nonneg_left hp hθ]

theorem firstTerm (n p u s θ z : ℝ) (hs : s ≤ n*p) (hu : u = θ*p)
    (hθ : 0 ≤ θ) (hz : 0 ≤ z) : -n*u*z ≤ -θ*z*s := by
  rw [hu]
  nlinarith [mul_le_mul_of_nonneg_right hs (mul_nonneg hθ hz)]

theorem expenseMargin (θ κ z : ℝ) (hθ : 0 ≤ θ)
    (hz : z ≤ 1) (hk : θ ≤ κ/32) :
    6*θ-κ ≤ -θ*z := by nlinarith

theorem logMoment (p θ μ : ℝ) (hp : 0 ≤ p) (hm : μ ≤ 1) :
    -2*(θ*p)+p*μ*(2*θ+4*θ^2) ≤ 2*(θ*p)*(μ-1+2*θ) := by
  nlinarith [mul_le_mul_of_nonneg_right hm (mul_nonneg hp (sq_nonneg θ))]

theorem momentSlack (θ z : ℝ) (h : θ ≤ z/128) (hz : 0 ≤ z) :
    2*θ ≤ z/32 := by linarith

theorem pointwiseRoot (a b x e : ℝ) (ha : 0 < a)
    (he : 0 ≤ e) (h : x^2 ≤ a^2+e) (hb : a*b=1) :
    x ≤ a+b*e := by
  have hb' : 0 < b := by by_contra! h'; nlinarith
  have h' : a*x ≤ a*(a+b*e) := by
    have hh : a*x ≤ a^2+e := by nlinarith [sq_nonneg (x-a)]
    nlinarith [congrArg (fun t : ℝ => t*e) hb]
  exact (mul_le_mul_iff_right₀ ha).mp h'

theorem gapMargin (b u z r : ℝ) (hb : b ≤ u*z/8)
    (hr : r ≤ u*z/128) (hu : 0 ≤ u) (hz : 0 ≤ z) :
    b+u*z/8+r ≤ u*z/2 := by nlinarith

theorem oneStep (x y c m d : ℝ) (hx : x ≤ m) (hy : y ≤ c)
    (hm : 0 ≤ m) (h : 0 ≤ y) : y*x+d ≤ c*m+d := by
  nlinarith [mul_le_mul_of_nonneg_left hx h, mul_le_mul_of_nonneg_right hy hm]

theorem halfBridgeSquare (x e : ℝ) : (x+e)^2 ≤ 2*x^2+2*e^2 := by
  nlinarith [sq_nonneg (x-e)]

theorem middleExponent (n u z μ : ℝ) :
    2*n*u*(1-μ-z)+2*n*u*(μ-1+z/2)= -n*u*z := by ring

theorem errorExponent (n u : ℝ) :
    2*n*u+2*u = (2*n+2)*u := by ring

theorem oneBlock (p q : ℝ) (h : q < p/2) (hp : 0 ≤ p) :
    p^2 ≤ 4*(q-p)^2 := by nlinarith

theorem timeGrid (n b l j d : ℝ) :
    4*n*b*l+2*b*j+d = 2*b*(2*n*l+j)+d := by ring

theorem blockEndpoints (b n x : ℝ) :
    x+2*b*(2*n-1)+b = x-b+4*n*b := by ring

theorem interlace (step offset j m : ℝ) :
    step*(offset+m*j) = offset*step + j*(m*step) := by ring

theorem groupedErrors (z p : ℝ) (hp : p ≤ z) (hz : 0 ≤ z) :
    (1-p)*(2*z)+p ≤ 3*z ∨ p < 0 := by
  by_cases h : p < 0
  · exact Or.inr h
  · left
    nlinarith

theorem unionMargin (s r : ℝ) (hs : 0 ≤ s) (hr : 64*s ≤ r) :
    2*s+s-r ≤ -8*s := by linarith

theorem twoHellinger (a x y : ℝ) (h : a = x+y) :
    a^2 ≤ 2*x^2+2*y^2 := by rw [h]; exact halfBridgeSquare _ _

theorem squareError {ι : Type*} (s : Finset ι) (f : ι → ℝ) (u : ℝ)
    (hn : ∀ i ∈ s, 0 ≤ f i) (hb : ∀ i ∈ s, f i ≤ u) :
    ∑ i ∈ s, (f i)^2 ≤ u*∑ i ∈ s, f i := by
  rw [mul_sum]
  apply sum_le_sum
  intro i hi
  simpa only [sq] using mul_le_mul_of_nonneg_right (hb i hi) (hn i hi)

theorem prefixBound (s t : ℝ) (h : s ≤ 4*t) : s/16 ≤ t/4 := by linarith

theorem nomination (a b x z : ℝ) (ha : |a-x| ≤ 3*z) (hb : |b-x| ≤ 3*z) :
    |a-b| ≤ 6*z := by
  rw [abs_le] at *
  constructor <;> linarith

theorem simultaneousCheck (a b x z : ℝ) (ha : |a-x| ≤ 9*z)
    (hb : |b-x| ≤ 9*z) : |a-b| ≤ 18*z := by
  rw [abs_le] at *
  constructor <;> linarith

theorem finalist (u v z : ℝ) (h1 : u ≤ 24*z) (h2 : v ≤ 2*(u+3*z)) :
    u+v ≤ 78*z := by linarith

theorem majority (u v z : ℝ) (h1 : u ≤ 78*z) (h2 : v ≤ 156*z) :
    u+v ≤ 234*z := by linarith

theorem independentPair (x y : ℝ) : 2*x*y ≤ x^2+y^2 := by nlinarith [sq_nonneg (x-y)]

theorem compareTrueRows (p c b ε : ℝ)
    (h : 8*ε*p ≤ 4*ε*p+c*b) : 4*ε*p ≤ c*b := by linarith

theorem testLower (aa bb ab ba e f d : ℝ) (h1 : 1-2*e ≤ aa)
    (h2 : 1-2*f ≤ bb) (h3 : ab ≤ 1-d+e+f)
    (h4 : ba ≤ 1-d+e+f) : 2*d-4*(e+f) ≤ aa+bb-ab-ba := by linarith

theorem orientedSquare {ι : Type*} (s : Finset ι) (q f : ι → ℝ) :
    ∑ i ∈ s, ∑ j ∈ s, q i*q j*(f i*f j) = (∑ i ∈ s, q i*f i)^2 := by
  rw [sq, sum_mul]
  apply sum_congr rfl
  intro i _
  rw [mul_sum]
  apply sum_congr rfl
  intro j _
  ring

theorem weightedSquare {ι : Type*} (s : Finset ι) (a f : ι → ℝ)
    (ha : ∀ i ∈ s, 0 ≤ a i) :
    (∑ i ∈ s, a i*f i)^2 ≤ (∑ i ∈ s, a i)*(∑ i ∈ s, a i*(f i)^2) := by
  let v := fun i => Real.sqrt (a i)
  have hv (i : ι) (hi : i ∈ s) : (v i)^2=a i := Real.sq_sqrt (ha i hi)
  have h := sum_mul_sq_le_sq_mul_sq s v (fun i => v i * f i)
  have h1 : ∑ i ∈ s, v i * (v i * f i) = ∑ i ∈ s, a i*f i := by
    apply sum_congr rfl
    intro i hi
    rw [← mul_assoc, ← sq, hv i hi]
  have h2 : ∑ i ∈ s, (v i*f i)^2 = ∑ i ∈ s, a i*(f i)^2 := by
    apply sum_congr rfl
    intro i hi
    rw [mul_pow, hv i hi]
  have h3 : ∑ i ∈ s, (v i)^2 = ∑ i ∈ s, a i := sum_congr rfl hv
  rwa [h1, h2, h3] at h

theorem clippedIntegral {ι : Type*} (s : Finset ι) (a f : ι → ℝ)
    (ha : ∀ i ∈ s, 0 ≤ a i) (L : ℝ) (hv : ∑ i ∈ s, a i=2*L) :
    (∑ i ∈ s, a i*|f i|)^2 ≤ (2*L)*(∑ i ∈ s, a i*(f i)^2) := by
  simpa only [hv, sq_abs] using weightedSquare s a (fun i => |f i|) ha

theorem minimumSplit (a b l : ℝ) :
    min a b = min (min a l) (min b l) + max (min a b-l) 0 := by
  rcases le_total a b with h | h
  · rw [min_eq_left h, min_eq_left (min_le_min_right l h)]
    rcases le_total a l with k | k
    · rw [min_eq_left k, max_eq_right (sub_nonpos.mpr k), add_zero]
    · rw [min_eq_right k, max_eq_left (sub_nonneg.mpr k)]
      ring
  · rw [min_eq_right h, min_eq_right (min_le_min_right l h)]
    rcases le_total b l with k | k
    · rw [min_eq_left k, max_eq_right (sub_nonpos.mpr k), add_zero]
    · rw [min_eq_right k, max_eq_left (sub_nonneg.mpr k)]
      ring

theorem truncatedTail (k a b L : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) (hl : 0 ≤ L)
    (hk : 0 ≤ k) : max (k-L*(a+b)) 0 ≤ if k>L*a then k else 0 := by
  split
  · exact max_le (by nlinarith) hk
  · exact max_le (by nlinarith) le_rfl

theorem positiveClip (x h : ℝ) (hh : 0 ≤ h) (hx : 2*x ≤ h) :
    (max x 0)^2 ≤ h^2/4 := by
  rcases le_total x 0 with k | k
  · rw [max_eq_right k]
    nlinarith [sq_nonneg h]
  · rw [max_eq_left k]
    nlinarith

theorem layerCharge (x h l a : ℝ) (hh : 0 ≤ h) (hx : 2*x ≤ h)
    (hs : h^2 ≤ 2*l*a) : (max x 0)^2 ≤ l*a/2 := by
  linarith [positiveClip x h hh hx]

theorem chargeSum {ι : Type*} (s : Finset ι) (w x a : ι → ℝ) (l : ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hx : ∀ i ∈ s, (x i)^2 ≤ l*a i/2) :
    ∑ i ∈ s, w i*(x i)^2 ≤ (l/2)*(∑ i ∈ s, w i*a i) := by
  rw [mul_sum]
  apply sum_le_sum
  intro i hi
  linarith [mul_le_mul_of_nonneg_left (hx i hi) (hw i hi)]

theorem posteriorTail (d p u b : ℝ) (hd : d-p ≤ u) (hu : 0 ≤ u)
    (h : u^2 ≤ b^2) (hb : 0 ≤ b) : d-b ≤ p := by nlinarith

theorem ratioCancellation (a b x : ℝ) (hb : 0 < b) : (a*b)*(x/b)=a*x := by
  field_simp

theorem chainDensity (x y z : ℝ) (hx : 0 < x) (hz : 0 < z) :
    y/x = (z/x)*(y/z) := by field_simp

theorem ratioLoss (x y t r : ℝ) (hy : 0 < y) (hr : 0 < r)
    (hx : t < x) (h : x/y ≤ r) : t/r < y := by
  rw [div_lt_iff₀ hr]
  linarith [(div_le_iff₀ hy).mp h]

theorem splitLoss (a b t : ℝ) (ha : a ≤ 2) (hb : 0 ≤ b) (h : t < a*b) :
    t/2 < b := by nlinarith

theorem marginalCost (p q : ℝ) (h : 2*q < p) : p ≤ 2*(p-q) := by linarith

theorem pairedWindows (k : ℝ) (h : 1 ≤ k) : k*(k+1)/2 ≤ k^2 := by nlinarith

theorem doubleUnion (p e d c : ℝ) (h : d-e ≤ p) (h' : p-e-c ≤ 1) :
    d-2*e-c ≤ 1 := by linarith

theorem independentMass (p q l : ℝ) (hp : p ≤ 1) (hl : 0 < l)
    (h : l*q ≤ p) : q ≤ 1/l := by
  rw [le_div_iff₀ hl]
  nlinarith

theorem rankEvent (x q m l : ℝ) (hs : x^2 ≤ m*q)
    (hq : q ≤ 1/l) (hm : 0 ≤ m) : x^2 ≤ m/l := by
  have h := mul_le_mul_of_nonneg_left hq hm
  rw [← mul_div_assoc, mul_one] at h
  exact hs.trans h

theorem marginalRepair (u v e x : ℝ) (hu : u ≤ e) (hv : v ≤ e)
    (hx : x ≤ e+u+v) : x ≤ 3*e := by linarith

theorem residualRank (d x e m L : ℝ) (hd : 0 ≤ d) (he : e ≤ d/12)
    (hx : d/2 ≤ 3*e+x) (hl : 0 ≤ L) (hm : L*x^2 ≤ m) :
    L*(d/4)^2 ≤ m := by
  have h1 : d/4 ≤ x := by linarith
  have h2 : (d/4)^2 ≤ x^2 := by nlinarith
  exact (mul_le_mul_of_nonneg_left h2 hl).trans hm

theorem replicaMass (n : ℝ) (hn : 0 < n) :
    n^2*(1/n)^2 = 1 ∧ n^2*(1/n)=n := by
  constructor <;> field_simp

theorem centerParity (a b : ℝ) : (1+a*b)-(1-a*b) = 2*a*b := by ring

theorem strictShape (q : ℝ) :
    (1+3*q)*(1+3*q^3)-(1+3*q^2)^2=3*q*(1-q)^2 := by ring

theorem twoTerms (a b u v : ℝ) :
    (a+b)*(a*u^2+b*v^2)-(a*u+b*v)^2=a*b*(u-v)^2 := by ring

theorem fluxGrowth : ((4:ℝ)/3)^3 = 64/27 := by norm_num

theorem compactCheck (a b : ℝ) : (a+b)^2-4*a*b=(a-b)^2 := by ring

theorem firstExit {ι : Type*} (s : Finset ι) (p q : ι → ℝ)
    (r l : ℝ) (hr : 0 ≤ r) (h : ∀ i ∈ s, p i ≤ r*l*q i)
    (hq : l*∑ i ∈ s, q i ≤ 1) : ∑ i ∈ s, p i ≤ r := by
  have h1 := sum_le_sum h
  rw [← mul_sum, mul_assoc] at h1
  exact h1.trans (by simpa using mul_le_mul_of_nonneg_left hq hr)

theorem cumulativeControl {ι : Type*} (s : Finset ι) (p q : ι → ℝ)
    (e : ℝ) (h : ∀ i ∈ s, 2*q i ≤ p i)
    (he : (∑ i ∈ s, p i)-(∑ i ∈ s, q i) ≤ e) : ∑ i ∈ s, p i ≤ 2*e := by
  have h1 := sum_le_sum h
  rw [← mul_sum] at h1
  linarith

theorem empiricalTail (k q a l : ℝ) (hl : 0 ≤ l) (hq : q ≤ 2*a)
    (hk : 2*l*a < k) : l*q < k := by nlinarith

theorem positiveBeforeProjection (a b u v : ℝ) :
    max (a+b-(u+v)) 0 ≤ max (a-u) 0 + max (b-v) 0 := by
  apply max_le
  · linarith [le_max_left (a-u) (0:ℝ), le_max_left (b-v) (0:ℝ)]
  · exact add_nonneg (le_max_right _ _) (le_max_right _ _)

theorem mixedAbsorb (s w l d : ℝ) (hw : 0 < w) (h : s^2 ≤ l*w) :
    2*d*s ≤ d^2*w+l := by
  apply (mul_le_mul_iff_right₀ hw).mp
  nlinarith [sq_nonneg (d*w-s)]

end Perimeter190

#print axioms Perimeter190.samplePlacement
#print axioms Perimeter190.transverseGap
#print axioms Perimeter190.rowWidth
#print axioms Perimeter190.stepLength
#print axioms Perimeter190.blockLength
#print axioms Perimeter190.normalShift
#print axioms Perimeter190.obliquePeriods
#print axioms Perimeter190.subtableExponent
#print axioms Perimeter190.heatExponents
#print axioms Perimeter190.smallGapPrice
#print axioms Perimeter190.powerBudget
#print axioms Perimeter190.tiltBudget
#print axioms Perimeter190.firstTerm
#print axioms Perimeter190.expenseMargin
#print axioms Perimeter190.logMoment
#print axioms Perimeter190.momentSlack
#print axioms Perimeter190.pointwiseRoot
#print axioms Perimeter190.gapMargin
#print axioms Perimeter190.oneStep
#print axioms Perimeter190.halfBridgeSquare
#print axioms Perimeter190.middleExponent
#print axioms Perimeter190.errorExponent
#print axioms Perimeter190.oneBlock
#print axioms Perimeter190.timeGrid
#print axioms Perimeter190.blockEndpoints
#print axioms Perimeter190.interlace
#print axioms Perimeter190.groupedErrors
#print axioms Perimeter190.unionMargin
#print axioms Perimeter190.twoHellinger
#print axioms Perimeter190.squareError
#print axioms Perimeter190.prefixBound
#print axioms Perimeter190.nomination
#print axioms Perimeter190.simultaneousCheck
#print axioms Perimeter190.finalist
#print axioms Perimeter190.majority
#print axioms Perimeter190.independentPair
#print axioms Perimeter190.compareTrueRows
#print axioms Perimeter190.testLower
#print axioms Perimeter190.orientedSquare
#print axioms Perimeter190.weightedSquare
#print axioms Perimeter190.clippedIntegral
#print axioms Perimeter190.minimumSplit
#print axioms Perimeter190.truncatedTail
#print axioms Perimeter190.positiveClip
#print axioms Perimeter190.layerCharge
#print axioms Perimeter190.chargeSum
#print axioms Perimeter190.posteriorTail
#print axioms Perimeter190.ratioCancellation
#print axioms Perimeter190.chainDensity
#print axioms Perimeter190.ratioLoss
#print axioms Perimeter190.splitLoss
#print axioms Perimeter190.marginalCost
#print axioms Perimeter190.pairedWindows
#print axioms Perimeter190.doubleUnion
#print axioms Perimeter190.independentMass
#print axioms Perimeter190.rankEvent
#print axioms Perimeter190.marginalRepair
#print axioms Perimeter190.residualRank
#print axioms Perimeter190.replicaMass
#print axioms Perimeter190.centerParity
#print axioms Perimeter190.strictShape
#print axioms Perimeter190.twoTerms
#print axioms Perimeter190.fluxGrowth
#print axioms Perimeter190.compactCheck
#print axioms Perimeter190.firstExit
#print axioms Perimeter190.cumulativeControl
#print axioms Perimeter190.empiricalTail
#print axioms Perimeter190.positiveBeforeProjection
#print axioms Perimeter190.mixedAbsorb
