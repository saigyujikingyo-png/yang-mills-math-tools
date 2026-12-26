import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- NS218. Finite fibres, centre signs, swaps of weights, and probability bounds.
   Topology, Wilson moment inputs and the continuum limits are in the paper. -/
noncomputable section
namespace Polar218
open Real Finset

section Densities

def score (a b c d : ℝ) : ℝ := a + b - c - d

theorem scoreChange (a b c d x y z w u : ℝ) :
    score (a+x-u) (b+y-u) (c+z-u) (d+w-u) - score a b c d =
      x+y-z-w := by unfold score; ring

theorem fourPin (lo hi x y z w : ℝ)
    (hx : lo ≤ x) (hy : lo ≤ y) (hz : lo ≤ z) (hw : lo ≤ w)
    (ux : x ≤ hi) (uy : y ≤ hi) (uz : z ≤ hi) (uw : w ≤ hi) :
    |x + y - z - w| ≤ 2 * (hi - lo) := by
  rw [abs_le]
  constructor <;> linarith

theorem sameBase (a b x y : ℝ) (hx : x ≠ 0) (hy : y ≠ 0)
    (h : a*x = b*y) : a = b*(y/x) ∧ b = a*(x/y) := by
  constructor <;> field_simp <;> linarith

theorem halfLoss (p q : ℝ) (hq : 0 ≤ q) : p ≤ 2 * ((p+q)/2) := by
  linarith

theorem halfBudget (p q : ℝ) (hp : p ≠ 0) (hq : q ≠ 0) :
    p * ((p+q)/2/p) + q * ((q+p)/2/q) = p+q := by
  field_simp
  ring

theorem sharedTwist (x y u v : ℝ) :
    score ((x+y)/2) u v ((x+y)/2) = score ((y+x)/2) u v ((x+y)/2) := by
  unfold score
  ring

theorem uniformLift (p q a b u v w : ℝ)
    (ha : a ≠ 0) (hb : b ≠ 0) (hu : u ≠ 0) (hv : v ≠ 0) (hw : w ≠ 0) :
    ((p*u*v*w)*(q*u))/((a*u*v)*(b*u*w)) = p*q/(a*b) := by
  field_simp

theorem independentExpansion (p q a b l r : ℝ)
    (ha : a ≠ 0) (hb : b ≠ 0) (hl : l ≠ 0) (hr : r ≠ 0) :
    (p*l*r*q)/((a*l)*(b*r)) = (p*q)/(a*b) := by field_simp

theorem fourLogLoss (x y z w v : ℝ) (hx : |x| ≤ v) (hy : |y| ≤ v)
    (hz : |z| ≤ v) (hw : |w| ≤ v) : |x+y-z-w| ≤ 4*v := by
  rw [abs_le] at *
  constructor <;> linarith

theorem lossAtUpper (p q e : ℝ) (h : q ≤ e*p) :
    (1-e)*p ≤ p-q := by linarith

theorem lossAtLower (p q e : ℝ) (h : p ≤ e*q) :
    (1-e)*p ≤ e*(q-p) := by linarith

theorem unionFour (l u : ℝ) :
    l+u+(l+u)+(l+u)+(l+u) = 4*(l+u) := by ring

theorem scoreDomination (p q x y a b c d : ℝ)
    (hq : q ≠ 0) (ha : a ≠ 0) (hb : b ≠ 0) (hx : x ≠ 0)
    (hc : c ≠ 0) (hd : d ≠ 0) :
    (p*y/(a*b))/(q*x/(c*d)) = (p/q) * (c*y/(x*a)) * (d/b) := by
  field_simp

theorem meanRoot (p q : ℝ) (hp : 0 ≤ p) (hq : 0 ≤ q) :
    2 * √(p*q) ≤ p+q := by
  rw [Real.sqrt_mul hp]
  nlinarith [sq_nonneg (√p-√q), Real.sq_sqrt hp, Real.sq_sqrt hq]

theorem localReportLoss (a b c v : ℝ) (h : c = a - b)
    (hx : c ≤ 2*v) : a ≤ b+2*v := by linarith

end Densities

section Cells

variable {ι : Type*}

theorem sumExcess (s : Finset ι) (b : ι → ℝ) :
    ∑ i ∈ s, (1-b i) = (s.card : ℝ) - ∑ i ∈ s, b i := by
  rw [Finset.sum_sub_distrib]
  simp

theorem badCost (s : Finset ι) (b : ι → ℝ)
    (hb : ∑ i ∈ s, b i ≤ 0) :
    (s.card : ℝ) ≤ ∑ i ∈ s, (1-b i) := by
  rw [sumExcess]
  linarith

theorem optimumFlip (x y : ℝ) (h : x-y ≥ x+y) : y ≤ 0 := by
  linarith

theorem noLargeOverlap (n a b t : ℝ)
    (hn : 0 < n) (hu : n ≤ a+b) (ht : a+b ≤ 2*t) (h : t ≤ n/8) : False := by
  linarith

theorem enlargeGood (m n t d : ℝ) (h₁ : m ≤ n+t)
    (h₂ : t ≤ d) (h₃ : d ≤ m/8) : m ≤ 8*n/7 ∧ d ≤ n/7 := by
  constructor <;> linarith

theorem doubleLoss (n cost overlap : ℝ) (hn : cost ≤ n/4)
    (ho : overlap ≤ cost) : n/2 ≤ n-cost-overlap := by
  linarith

theorem twoCovered (a b n d : ℝ) (h : a+b ≥ n-2*d)
    (ht : d ≤ n/4) : n/2 ≤ a+b := by linarith

theorem strictSwap (a b a' b' : ℝ) (h : a+b = a'+b')
    (ha : a' ≤ a) (hb : b' ≤ b) : a' = a ∧ b' = b := by
  constructor <;> linarith

theorem recoveredSingleton (a b : ℝ) (h : -a+b ≤ a+b) :
    0 ≤ a := by linarith

theorem localTreeSize (s n r : ℕ) (hs : 1 ≤ s) (hn : n ≤ 1 + 20*(s-1))
    (hr : r < s) : n+r ≤ 21*s := by omega

theorem twoCuts (x y c d : ℕ) (a : 4 ≤ x) (b : 4 ≤ y)
    (hc : 1 ≤ c) (hd : 1 ≤ d) : 10 ≤ x+y+c+d := by omega

theorem oneLongCut (x c d : ℕ) (a : 6 ≤ x) (hc : 2 ≤ c)
    (hd : 2 ≤ d) : 10 ≤ x+c+d := by omega

theorem minimalCut (x c d : ℕ) (a : 4 ≤ x) (hc : 1 ≤ c)
    (hd : 1 ≤ d) : 6 ≤ x+c+d := by omega

theorem largerCap (c : ℕ) (hc : 6 ≤ c+1) : 5 ≤ c := by omega

theorem shortClosed (x c d : ℕ) (hx : x = 4 ∨ 6 ≤ x)
    (hc : 1 ≤ c) (hd : 1 ≤ d) (l : 6 ≤ x → 2 ≤ c ∧ 2 ≤ d)
    (s : x = 4 → (c = 1 ∨ 5 ≤ c) ∧ (d = 1 ∨ 5 ≤ d))
    (h : x+c+d < 10) : x = 4 ∧ c = 1 ∧ d = 1 := by
  rcases hx with rfl | hx
  · specialize s rfl
    omega
  · specialize l hx
    omega

theorem energySum [DecidableEq ι] (s t : Finset ι) (b : ι → ℝ) :
    ∑ i ∈ s, b i + ∑ i ∈ t, b i =
      ∑ i ∈ s ∪ t, b i + ∑ i ∈ s ∩ t, b i :=
  Finset.sum_union_inter.symm

theorem sixStar (s : Finset ι) (b : ι → ℝ) (hs : s.card = 6) :
    ∑ i ∈ s, b i = 6 - ∑ i ∈ s, (1-b i) := by
  rw [sumExcess, hs]
  norm_num

theorem twoStars [DecidableEq ι] (s t : Finset ι) (b : ι → ℝ)
    (hs : s.card = 6) (ht : t.card = 6) (h : (s ∩ t).card ≤ 1)
    (hb : ∀ i ∈ s ∩ t, -1 ≤ b i) :
    10 - ∑ i ∈ s ∪ t, (1-b i) ≤ ∑ i ∈ s, b i + ∑ i ∈ t, b i := by
  have he := energySum s t (fun i => 1 - b i)
  have hbound : ∑ i ∈ s ∩ t, (1-b i) ≤ ∑ _i ∈ s ∩ t, (2:ℝ) :=
    Finset.sum_le_sum (fun i hi => by linarith [hb i hi])
  have hc : ((s ∩ t).card : ℝ) ≤ 1 := by exact_mod_cast h
  simp only [Finset.sum_const, nsmul_eq_mul] at hbound
  rw [sixStar s b hs, sixStar t b ht]
  linarith

theorem inverseTemperature (β : ℝ) (h : β ≠ 0) :
    (1 - 1 / β) * β = β - 1 := by field_simp

theorem expThreshold (d n β : ℝ) (hb : 1 ≤ β) (hd : n ≤ d) :
    exp ((β-1)*n) ≤ exp ((β-1)*d) := by
  exact Real.exp_le_exp.mpr (mul_le_mul_of_nonneg_left hd (by linarith))

theorem contourExp (β n x : ℝ) (hβ : 0 ≤ β) (h : n/2 ≤ x) :
    exp (-2*β*x) ≤ exp (-β*n) := by
  rw [Real.exp_le_exp]
  nlinarith

theorem faceDegree : 4 * 5 = (20:ℕ) := by norm_num

theorem unionDegree : 3 * 20^2 = (1200:ℕ) := by norm_num

theorem anchorCount : 6 * (1+20) = (126:ℕ) := by norm_num

end Cells

section Product

def odds (β a : ℝ) := exp (-2*β*a)
def flip (β a : ℝ) := odds β a / (1+odds β a)

theorem oddsPos (β a : ℝ) : 0 < odds β a := Real.exp_pos _

theorem oddsAdd (β a b : ℝ) : odds β (a+b) = odds β a * odds β b := by
  unfold odds
  rw [← Real.exp_add]
  ring_nf

theorem flipPositive (β a : ℝ) : 0 < flip β a := by
  unfold flip
  exact div_pos (oddsPos _ _) (by linarith [oddsPos β a])

theorem flipSmall (β a : ℝ) : flip β a < 1 := by
  unfold flip
  rw [div_lt_iff₀ (by linarith [oddsPos β a] : 0 < 1 + odds β a)]
  linarith

theorem flippedOdds (β a : ℝ) : flip β a = odds β a * (1-flip β a) := by
  have h := oddsPos β a
  unfold flip
  field_simp
  ring

theorem flipCost (β a : ℝ) (hb : 1 ≤ β) (ha : 0 ≤ a) :
    flip β a ≤ exp (-(β-1)*a) := by
  have hp := oddsPos β a
  have hr : flip β a ≤ odds β a := by
    unfold flip
    rw [div_le_iff₀ (by linarith : 0 < 1+odds β a)]
    nlinarith
  apply hr.trans
  unfold odds
  rw [Real.exp_le_exp]
  nlinarith

theorem twoFlipCost (β a b d : ℝ) (hb : 1 ≤ β) (ha : 0 ≤ a)
    (hg : 0 ≤ b) (h : 10-d ≤ a+b) :
    flip β a * flip β b ≤ exp (-10*(β-1)) * exp ((β-1)*d) := by
  have hi := mul_le_mul (flipCost β a hb ha) (flipCost β b hb hg)
    (flipPositive β b).le (Real.exp_pos _).le
  apply hi.trans
  rw [← Real.exp_add, ← Real.exp_add, Real.exp_le_exp]
  nlinarith

theorem oneFlipCost (β a d : ℝ) (hb : 1 ≤ β) (ha : 0 ≤ a)
    (h : 6-d ≤ a) :
    flip β a ≤ exp (-6*(β-1)) * exp ((β-1)*d) := by
  apply (flipCost β a hb ha).trans
  rw [← Real.exp_add, Real.exp_le_exp]
  nlinarith

theorem removeStar (p β a : ℝ)
    (h : p ≤ odds β a * (1-p)) : p ≤ flip β a := by
  unfold flip
  rw [le_div_iff₀ (by linarith [oddsPos β a] : 0 < 1+odds β a)]
  linarith

theorem swapProduct (r a b z : ℝ) :
    (r*a)*(z*b) = (r*b)*(z*a) := by ring

theorem swapWithCommonPart (β r a b : ℝ) :
    odds β (r+a) * odds β b = odds β (r+b) * odds β a := by
  rw [oddsAdd, oddsAdd]
  ring

theorem swapExponent (β a b a' b' : ℝ) (h : a+b = a'+b') :
    odds β a * odds β b = odds β a' * odds β b' := by
  rw [← oddsAdd, ← oddsAdd, h]

theorem unflipped (β a : ℝ) : 1 - flip β a = 1/(1+odds β a) := by
  have h := oddsPos β a
  unfold flip
  field_simp
  ring

theorem acceptIndicator (n s : ℕ) (hn : 2 ≤ n) (hs : s ≤ 1) :
    s ≠ n := by omega

theorem nearCount (n m : ℕ) (h : m ≤ 1) (hn : 3 ≤ n) : m < n := by omega

theorem gateFailure (p x : ℝ) (hp : p ≤ 1) (hx : p ≤ x) :
    p ≤ min 1 x := le_min hp hx

theorem slopeThreshold (b : ℝ) (hb : 3/10 < b) : 3-10*b < 0 := by
  linarith

theorem countThreshold (b : ℝ) (hb : 1/3 < b) : 3-6*b < 1 := by
  linarith

theorem bulkDistinction (b : ℝ) (hb : b < 2/5) : 0 < 4-10*b := by
  linarith

end Product

section FiniteSwaps

variable {ι : Type*} [Fintype ι]

theorem exactSwapSum (T : Equiv.Perm ι) (w w' : ι → ℝ)
    (h : ∀ i, w i = w' (T i)) : ∑ i, w i = ∑ i, w' i := by
  calc
    _ = ∑ i, w' (T i) := Finset.sum_congr rfl (fun i _ => h i)
    _ = _ := Equiv.sum_comp T w'

theorem swapDisagreement (T : Equiv.Perm ι) (p f g b : ι → ℝ)
    (hp : ∀ i, 0 ≤ p i) (ht : ∀ i, p (T i) = p i)
    (h : ∀ i, f (T i) ≤ g i + b i) :
    ∑ i, p i * f i ≤ (∑ i, p i * g i) + ∑ i, p i * b i := by
  have he : ∑ i, p i * f i = ∑ i, p i * f (T i) := by
    symm
    apply exactSwapSum T _ (fun i => p i * f i)
    intro i
    simp only [ht]
  rw [he, ← Finset.sum_add_distrib]
  exact Finset.sum_le_sum (fun i _ => by
    rw [← mul_add]
    exact mul_le_mul_of_nonneg_left (h i) (hp i))

theorem finiteDensityLoss (p q f : ι → ℝ) (hf : ∀ i, 0 ≤ f i)
    (h : ∀ i, f i ≤ 1) :
    ∑ i, p i * f i ≤ (∑ i, q i * f i) + ∑ i, |p i - q i| := by
  rw [← Finset.sum_add_distrib]
  apply Finset.sum_le_sum
  intro i _
  have h' := mul_le_mul (le_abs_self (p i - q i)) (h i) (hf i) (abs_nonneg _)
  linarith

theorem probMarkov (p f g : ι → ℝ) (r : ℝ) (hp : ∀ i, 0 ≤ p i)
    (h : ∀ i, r*g i ≤ f i) :
    r*(∑ i, p i*g i) ≤ ∑ i, p i*f i := by
  rw [Finset.mul_sum]
  apply Finset.sum_le_sum
  intro i _
  rw [mul_left_comm]
  exact mul_le_mul_of_nonneg_left (h i) (hp i)

omit [Fintype ι] in
theorem productGates (s : Finset ι) (p q : ι → ℝ) (a : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (h : ∀ i ∈ s, p i ≤ a*q i) :
    ∏ i ∈ s, p i ≤ a^s.card * ∏ i ∈ s, q i := by
  have he := Finset.prod_le_prod hp h
  rwa [Finset.prod_mul_distrib, Finset.prod_const] at he

end FiniteSwaps

section LocalWeights

theorem twoGoodParts (u v g e : ℝ) (h₁ : (1-e)*u ≤ g)
    (h₂ : (1-e)*v ≤ g) (h₃ : g ≤ u) (h₄ : g ≤ v) :
    (1-e)*u ≤ v ∧ (1-e)*v ≤ u := ⟨h₁.trans h₄, h₂.trans h₃⟩

theorem ratioRearrange (a b c d : ℝ)
    (hb : b ≠ 0) (hc : c ≠ 0) (hd : d ≠ 0) :
    (a/b)/(c/d) = (a*d)/(b*c) := by field_simp

theorem gateCompare (a b c d e : ℝ) (hb : 0 < b) (hc : 0 < c)
    (hd : 0 < d) (he : e < 1) (h₁ : (1-e)*(a*d) ≤ b*c)
    (h₂ : (1-e)*(b*c) ≤ a*d) :
    1-e ≤ (a/b)/(c/d) ∧ (a/b)/(c/d) ≤ 1/(1-e) := by
  rw [ratioRearrange a b c d hb.ne' hc.ne' hd.ne']
  have hp := mul_pos hb hc
  constructor
  · exact (le_div_iff₀ hp).mpr h₂
  · rw [div_le_div_iff₀ hp (by linarith : 0 < 1-e)]
    linarith

theorem errorsAdd (a b x y : ℝ) (h : |a| ≤ x) (k : |b| ≤ y) :
    |a+b| ≤ x+y := (abs_add_le a b).trans (add_le_add h k)

theorem ratioLog (p q e : ℝ) (he : e < 1) (hp : 0 < p) (hq : 0 < q)
    (h₁ : (1-e)*q ≤ p) (h₂ : (1-e)*p ≤ q) :
    |log p - log q| ≤ -log (1-e) := by
  have he' : 0 < 1-e := by linarith
  have hu := Real.log_le_log (mul_pos he' hp) h₂
  have hv := Real.log_le_log (mul_pos he' hq) h₁
  rw [Real.log_mul he'.ne' hp.ne'] at hu
  rw [Real.log_mul he'.ne' hq.ne'] at hv
  rw [abs_le]
  constructor <;> linarith

theorem conditionalProduct {ι : Type*} (s : Finset ι) (p q : ι → ℝ)
    (e : ℝ) (h : ∀ i ∈ s, |p i - q i| ≤ e) :
    |∑ i ∈ s, p i - ∑ i ∈ s, q i| ≤ s.card * e := by
  rw [← Finset.sum_sub_distrib]
  apply (Finset.abs_sum_le_sum_abs _ _).trans
  simpa only [Finset.sum_const, nsmul_eq_mul] using Finset.sum_le_sum h

theorem referenceDensity (z w p q : ℝ)
    (hq : q ≠ 0) (hw : w ≠ 0) (h : z*p = w) : (w/q)/z = p/q := by
  have hz : z ≠ 0 := by
    intro he
    apply hw
    rw [← h, he, zero_mul]
  field_simp
  linarith

theorem conditionalTelescope (a b c : ℝ) (ha : a ≠ 0) (hb : b ≠ 0) :
    b/a * (c/b) = c/a := by field_simp

theorem normalizationUpper (x y a b t : ℝ) (ht : 0 ≤ t)
    (hy : 0 ≤ y) (ha : 0 < a) (hb : 0 < b)
    (hx : x ≤ t*y) (hc : b ≤ t*a) : x/a ≤ t^2*(y/b) := by
  rw [← mul_div_assoc, div_le_div_iff₀ ha hb]
  nlinarith [mul_le_mul hx hc hb.le (mul_nonneg ht hy)]

theorem sixPeriodCount : 2^6 = (64:ℕ) := by norm_num

theorem twistCost {ι : Type*} (s : Finset ι) (p a : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (ha : ∀ i ∈ s, |a i| ≤ 1) :
    |∑ i ∈ s, p i * a i| ≤ ∑ i ∈ s, p i := by
  apply (Finset.abs_sum_le_sum_abs _ _).trans
  apply Finset.sum_le_sum
  intro i hi
  rw [abs_mul, abs_of_nonneg (hp i hi)]
  exact mul_le_of_le_one_right (hp i hi) (ha i hi)

theorem sixBudget {ι : Type*} (s : Finset ι) (p : ι → ℝ) (z : ℝ)
    (hc : s.card = 64) (hp : ∀ i ∈ s, p i ≤ z) :
    ∑ i ∈ s, p i ≤ 64*z := by
  have h := Finset.sum_le_sum hp
  simpa only [Finset.sum_const, nsmul_eq_mul, hc, Nat.cast_ofNat] using h

theorem sectorMass (a b z t e : ℝ) (hb : 0 < b) (ht : 0 < t)
    (he : e ≤ 1) (h₁ : (1-e)*z ≤ a*t) (h₂ : b ≤ 64*t*z) :
    (1-e)/(64*t^2) ≤ a/b := by
  rw [div_le_div_iff₀ (by positivity : 0 < 64*t^2) hb]
  nlinarith [mul_le_mul_of_nonneg_left h₂ (show 0 ≤ 1-e by linarith),
    mul_le_mul_of_nonneg_left h₁ ht.le]

end LocalWeights

section PlaquetteCorrections

theorem evenCatalog (m : ℕ) (hs : m = 6 ∨ 10 ≤ m)
    (ht : m < 12) (he : 2 ∣ m) : m = 6 ∨ m = 10 := by omega

theorem adjacentFaces (a b : ℕ) (ha : a = 6) (hb : b = 6) :
    a+b-2 = 10 := by omega

theorem doubleFlip (β a b f : ℝ) :
    odds β (a+b-2*f) = odds β a * odds β b * exp (4*β*f) := by
  unfold odds
  rw [← Real.exp_add, ← Real.exp_add]
  ring_nf

theorem localFactor (u v t : ℝ) (hu : 0 ≤ u) (hv : 0 ≤ v) :
    (1+u+v+u*v*t)/((1+u)*(1+v)) =
    1+(u/(1+u))*(v/(1+v))*(t-1) := by
  have ha : 0 < 1+u := by linarith
  have hb : 0 < 1+v := by linarith
  field_simp
  ring

theorem belowHalf (β a : ℝ) (hb : 0 ≤ β) (ha : 0 ≤ a) :
    flip β a ≤ 1/2 := by
  have h : odds β a ≤ 1 := by
    unfold odds
    rw [Real.exp_le_one_iff]
    nlinarith
  unfold flip
  rw [div_le_div_iff₀ (by linarith [oddsPos β a] : 0 < 1+odds β a)
    (by norm_num : (0:ℝ) < 2)]
  linarith

theorem pairSuccess (p q : ℝ) (hp : p ≤ 1/2)
    (hq : q ≤ 1/2) (hq' : 0 ≤ q) : (1:ℝ)/2 ≤ 1-p*q := by
  have t : p*q ≤ (1/2)*(1/2) := mul_le_mul hp hq hq' (by norm_num)
  linarith

theorem tripleProduct (u v w : ℝ)
    (hu : 0 ≤ u) (hv : 0 ≤ v) (hw : 0 ≤ w) :
    (1+u+v+w)/((1+u)*(1+v)*(1+w)) =
      (1-u/(1+u))*(1-v/(1+v))*(1-w/(1+w)) +
      (u/(1+u))*(1-v/(1+v))*(1-w/(1+w)) +
      (1-u/(1+u))*(v/(1+v))*(1-w/(1+w)) +
      (1-u/(1+u))*(1-v/(1+v))*(w/(1+w)) := by
  have ha : 0 < 1+u := by linarith
  have hb : 0 < 1+v := by linarith
  have hc : 0 < 1+w := by linarith
  field_simp
  ring

theorem tripleSuccess (u v w : ℝ)
    (hu : 0 ≤ u) (hv : 0 ≤ v) (hw : 0 ≤ w)
    (hu' : u ≤ 1) (hv' : v ≤ 1) (hw' : w ≤ 1) :
    1/2 ≤ (1+u+v+w)/((1+u)*(1+v)*(1+w)) := by
  rw [div_le_div_iff₀ (by norm_num : (0:ℝ) < 2) (by positivity)]
  have h1 := mul_le_mul_of_nonneg_left hv' hu
  have h2 := mul_le_mul_of_nonneg_left hw' hv
  have h3 := mul_le_mul_of_nonneg_left hu' hw
  have h4 := mul_le_mul_of_nonneg_left hw' (mul_nonneg hu hv)
  nlinarith

theorem failPairBound (p q r : ℝ)
    (hp : 0 ≤ p) (hq : 0 ≤ q) (hr : 0 ≤ r) :
    1 - ((1-p)*(1-q)*(1-r)+p*(1-q)*(1-r)+(1-p)*q*(1-r)+(1-p)*(1-q)*r)
      ≤ p*q+p*r+q*r := by
  nlinarith [mul_nonneg (mul_nonneg hp hq) hr]

theorem conditionalGate (p q a : ℝ) (h : (1-q)*(1-a) ≤ 1-p) :
    p-q ≤ (1-q)*a := by linarith

theorem conditionalLog (p q a : ℝ) (hp : 0 < p) (hq : 1/2 ≤ q) (ha : 0 ≤ a)
    (h : p - q ≤ a) : log (p/q) ≤ 2*a := by
  have hq' : 0 < q := by linarith
  apply (Real.log_le_sub_one_of_pos (div_pos hp hq')).trans
  rw [sub_le_iff_le_add, div_le_iff₀ hq']
  nlinarith

theorem activePair (p A B C r : ℝ)
    (ha : 0 ≤ p) (he : 0 < B) (hf : B ≤ r)
    (hg : p*r ≤ A) (hh : C ≤ p) :
    C ≤ A/B := by
  rw [le_div_iff₀ he]
  nlinarith

theorem twoTens (union shared : ℝ) (hu : 15 ≤ union) (hs : -3 ≤ shared) :
    12 ≤ union + shared := by linarith

theorem sixTen (j : ℝ) (h : j ≤ 2) : 12 ≤ 6+10-j-j := by linarith

theorem disjointTen (j : ℝ) (h : j ≤ 4) : 12 ≤ 10+10-j-j := by linarith

theorem thirdCost (n a b c : ℝ) (h : 12 ≤ n+a+b) (hc : 0 ≤ c) :
    12 ≤ n+a+b+c := by linarith

theorem threeSingle (x y z d : ℝ) (h : x+y+z-d ≤ 6) :
    12 ≤ d+(6-x)+(6-y)+(6-z) := by linarith

theorem twelveExp (β a b c d : ℝ) (hb : 1 ≤ β) (ha : 0 ≤ a)
    (hg : 0 ≤ b) (hc : 0 ≤ c) (h : 12 ≤ d+a+b+c) :
    flip β a * flip β b * flip β c ≤ exp (-12*(β-1)) * exp ((β-1)*d) := by
  have hi := mul_le_mul (flipCost β a hb ha) (flipCost β b hb hg)
    (flipPositive β b).le (Real.exp_pos _).le
  apply (mul_le_mul hi (flipCost β c hb hc) (flipPositive β c).le
    (mul_nonneg (Real.exp_pos _).le (Real.exp_pos _).le)).trans
  rw [← Real.exp_add, ← Real.exp_add, ← Real.exp_add, Real.exp_le_exp]
  nlinarith

theorem dropBound (x : ℝ) : 1-exp (-x) ≤ x := by
  linarith [Real.add_one_le_exp (-x)]

theorem bulkCorrected (b : ℝ) (hb : 1/3 < b) : 4-12*b < 0 := by
  linarith

theorem liftTransport {G : Type*} [Group G] (a b x y u : G) :
    (x*a)⁻¹ * (x*u*y⁻¹) * (y*b) = a⁻¹*u*b := by
  simp [mul_assoc]

theorem danglingFrame {G : Type*} [Group G] (a b e : G) :
    e*b*(a⁻¹*e*b)⁻¹ = a := by
  simp [mul_assoc]

theorem tracePair (a b c x y z : ℝ) :
    -1/2 * ((-b*y-c*z) + (-a*x-c*z) + (-a*x-b*y)) = a*x+b*y+c*z := by
  ring

theorem traceOrientation (a b c x y z r s t : ℝ) :
    -((c*y-b*z)*r + (a*z-c*x)*s + (b*x-a*y)*t)
         = a*(y*t-z*s)-b*(x*t-z*r)+c*(x*s-y*r) := by ring

end PlaquetteCorrections

section RowEstimate

theorem blockCauchy (s x y z : ℝ) :
    (x+z*y)^2 ≤ (1+z^2)*(x^2+y^2)+s^2 := by
  nlinarith [sq_nonneg (z*x-y), sq_nonneg s]

theorem blockBound (m x y z : ℝ) (hm : z^2 ≤ m+3) :
    (x+z*y)^2 ≤ (m+4)*(x^2+y^2) := by
  have h := mul_le_mul_of_nonneg_right hm (add_nonneg (sq_nonneg x) (sq_nonneg y))
  nlinarith [sq_nonneg (z*x-y)]

theorem twoSidesCost (m a b c : ℝ) (hm : 0 ≤ m) (ha : m ≤ a)
    (hb : a ≤ (m+4)*b) (hc : a ≤ (m+4)*c) :
    m+2*m/(m+4) ≤ a+b+c := by
  rw [← le_sub_iff_add_le', div_le_iff₀ (by linarith : 0 < m+4)]
  nlinarith

theorem rowFirst : (4:ℝ)+2*4/(4+4) = 5 := by norm_num

theorem rowBoundary : (3:ℝ)+2*3/(3+4) = 27/7 := by norm_num

theorem rowNext : (7:ℝ)+2*7/(7+4) = 91/11 := by norm_num

theorem boundaryNext : (5:ℝ)+2*5/(5+4) = 55/9 := by norm_num

theorem alphaIncreases (x : ℝ) (hx : 0 ≤ x) :
    1 + (x + 2*x/(x+4)) ≤ x+1 + 2*(x+1)/(x+1+4) := by
  have h : 2*x/(x+4) ≤ 2*(x+1)/(x+1+4) := by
    rw [div_le_div_iff₀ (by linarith : 0 < x+4) (by linarith : 0 < x+1+4)]
    linarith
  linarith

end RowEstimate

section Replicas

theorem pointwiseBatches {ι : Type*} (s : Finset ι) (p q : ι → ℝ)
    (h : ∀ i ∈ s, p i ≤ q i + log 2) :
    ∑ i ∈ s, p i ≤ (∑ i ∈ s, q i) + s.card * log 2 := by
  have t := Finset.sum_le_sum h
  simpa only [Finset.sum_add_distrib, Finset.sum_const, nsmul_eq_mul] using t

theorem replicaVariation (m d x y : ℝ) (hx : x ≤ d + m*(2*d))
    (hy : y ≤ x+2*(2*x)) : y ≤ 5*(2*m+1)*d := by linarith

theorem replicaUpper (p q c d b w r : ℝ) (h : c ≤ d+b)
    (hp : d ≤ p+w) (hq : p ≤ q+r) : c ≤ q+r+w+b := by linarith

theorem replicaLower (p q c d b w : ℝ) (h : d-b ≤ c)
    (hp : p-w ≤ d) (hq : q ≤ p) : q-w-b ≤ c := by linarith

end Replicas

end Polar218

#print axioms Polar218.scoreChange
#print axioms Polar218.fourPin
#print axioms Polar218.sameBase
#print axioms Polar218.halfLoss
#print axioms Polar218.halfBudget
#print axioms Polar218.sharedTwist
#print axioms Polar218.uniformLift
#print axioms Polar218.independentExpansion
#print axioms Polar218.fourLogLoss
#print axioms Polar218.lossAtUpper
#print axioms Polar218.lossAtLower
#print axioms Polar218.unionFour
#print axioms Polar218.scoreDomination
#print axioms Polar218.meanRoot
#print axioms Polar218.localReportLoss
#print axioms Polar218.sumExcess
#print axioms Polar218.badCost
#print axioms Polar218.optimumFlip
#print axioms Polar218.noLargeOverlap
#print axioms Polar218.enlargeGood
#print axioms Polar218.doubleLoss
#print axioms Polar218.twoCovered
#print axioms Polar218.strictSwap
#print axioms Polar218.recoveredSingleton
#print axioms Polar218.localTreeSize
#print axioms Polar218.twoCuts
#print axioms Polar218.oneLongCut
#print axioms Polar218.minimalCut
#print axioms Polar218.largerCap
#print axioms Polar218.shortClosed
#print axioms Polar218.energySum
#print axioms Polar218.sixStar
#print axioms Polar218.twoStars
#print axioms Polar218.inverseTemperature
#print axioms Polar218.expThreshold
#print axioms Polar218.contourExp
#print axioms Polar218.faceDegree
#print axioms Polar218.unionDegree
#print axioms Polar218.anchorCount
#print axioms Polar218.oddsPos
#print axioms Polar218.oddsAdd
#print axioms Polar218.flipPositive
#print axioms Polar218.flipSmall
#print axioms Polar218.flippedOdds
#print axioms Polar218.flipCost
#print axioms Polar218.twoFlipCost
#print axioms Polar218.oneFlipCost
#print axioms Polar218.removeStar
#print axioms Polar218.swapProduct
#print axioms Polar218.swapWithCommonPart
#print axioms Polar218.swapExponent
#print axioms Polar218.unflipped
#print axioms Polar218.acceptIndicator
#print axioms Polar218.nearCount
#print axioms Polar218.gateFailure
#print axioms Polar218.slopeThreshold
#print axioms Polar218.countThreshold
#print axioms Polar218.bulkDistinction
#print axioms Polar218.exactSwapSum
#print axioms Polar218.swapDisagreement
#print axioms Polar218.finiteDensityLoss
#print axioms Polar218.probMarkov
#print axioms Polar218.productGates
#print axioms Polar218.twoGoodParts
#print axioms Polar218.ratioRearrange
#print axioms Polar218.gateCompare
#print axioms Polar218.errorsAdd
#print axioms Polar218.ratioLog
#print axioms Polar218.conditionalProduct
#print axioms Polar218.referenceDensity
#print axioms Polar218.conditionalTelescope
#print axioms Polar218.normalizationUpper
#print axioms Polar218.sixPeriodCount
#print axioms Polar218.twistCost
#print axioms Polar218.sixBudget
#print axioms Polar218.sectorMass
#print axioms Polar218.evenCatalog
#print axioms Polar218.adjacentFaces
#print axioms Polar218.doubleFlip
#print axioms Polar218.localFactor
#print axioms Polar218.belowHalf
#print axioms Polar218.pairSuccess
#print axioms Polar218.tripleProduct
#print axioms Polar218.tripleSuccess
#print axioms Polar218.failPairBound
#print axioms Polar218.conditionalGate
#print axioms Polar218.conditionalLog
#print axioms Polar218.activePair
#print axioms Polar218.twoTens
#print axioms Polar218.sixTen
#print axioms Polar218.disjointTen
#print axioms Polar218.thirdCost
#print axioms Polar218.threeSingle
#print axioms Polar218.twelveExp
#print axioms Polar218.dropBound
#print axioms Polar218.bulkCorrected
#print axioms Polar218.liftTransport
#print axioms Polar218.danglingFrame
#print axioms Polar218.tracePair
#print axioms Polar218.traceOrientation
#print axioms Polar218.blockCauchy
#print axioms Polar218.blockBound
#print axioms Polar218.twoSidesCost
#print axioms Polar218.rowFirst
#print axioms Polar218.rowBoundary
#print axioms Polar218.rowNext
#print axioms Polar218.boundaryNext
#print axioms Polar218.alphaIncreases
#print axioms Polar218.pointwiseBatches
#print axioms Polar218.replicaVariation
#print axioms Polar218.replicaUpper
#print axioms Polar218.replicaLower
