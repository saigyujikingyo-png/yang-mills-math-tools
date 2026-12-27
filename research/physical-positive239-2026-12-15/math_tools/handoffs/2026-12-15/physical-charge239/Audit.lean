import Mathlib.Analysis.MeanInequalities
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/- NCH 的有限和与标量部分。扭缝、正核和极限在正文。 -/
noncomputable section
namespace Charge239
open Finset
variable {ι : Type*}

theorem oneBudget [DecidableEq ι] (s : Finset ι) (i : ι) (hi : i ∈ s)
    (k p : ι → ℝ) (h : ∀ j ∈ s, p j ≤ k j) (b : ℝ)
    (hb : ∑ j ∈ s, k j ≤ (∑ j ∈ s, p j) + b) : k i - p i ≤ b := by
  calc
    k i - p i ≤ ∑ j ∈ s, (k j - p j) :=
      single_le_sum (f := fun j => k j - p j) (fun j hj => sub_nonneg.mpr (h j hj)) hi
    _ ≤ b := by rw [sum_sub_distrib]; linarith

theorem lowerTrace (u m f r e : ℝ) (hr : 0 < r)
    (hm : 0 ≤ m) (hf : 0 ≤ f) (hf' : f ≤ r)
    (h₁ : u*(r+m) ≥ f-m) (h₂ : u*(r+m) ≤ f+m+e)
    (he : 0 ≤ e) : |u-f/r| *(r+m) ≤ 2*m+e := by
  have hu : 0 ≤ f/r := div_nonneg hf hr.le
  have hv : f/r ≤ 1 := (div_le_iff₀ hr).2 (by linarith)
  have hw : f/r*r = f := div_mul_cancel₀ f hr.ne'
  have hpos := abs_of_pos (show 0 < r+m by positivity)
  rw [← hpos, ← abs_mul, abs_le]
  constructor <;> nlinarith [mul_le_mul_of_nonneg_right hv hm, mul_nonneg hu hm]

theorem splitMass (z w a b e : ℝ) (hz : |z-a| ≤ e) (hw : |w-b| ≤ e) :
    |(z+w)/2-(a+b)/2| ≤ e ∧ |(z-w)/2-(a-b)/2| ≤ e := by
  rw [abs_le] at hz hw
  constructor <;> rw [abs_le] <;> constructor <;> linarith

theorem residueError (z a b e q : ℝ) (hq : 0 < q)
    (h : |q*z-a| ≤ q*e) (h' : |a-b| ≤ e) :
    |z-b/q| ≤ e+e/q := by
  apply le_of_mul_le_mul_right _ hq
  rw [← abs_of_pos hq, ← abs_mul, abs_le]
  rw [abs_le] at h h'
  rw [abs_of_pos hq]
  have hb := div_mul_cancel₀ b hq.ne'
  have he := div_mul_cancel₀ e hq.ne'
  constructor <;> nlinarith

theorem neutralPresent (n f r q : ℝ) (hn : 1 ≤ n) (hf : 0 ≤ f)
    (hr : 0 < r) (hq : 0 < q) : 1/(2*r*q) ≤ (n+f)/(2*r*q) :=
  div_le_div_of_nonneg_right (by linarith) (by positivity)

theorem transposedPresent (n f d : ℕ) (h : n = f+2*d) (hn : f < n) :
    2 ≤ n-f := by omega

theorem ratioLoss (p k u e : ℝ) (hk : 0 ≤ k)
    (hu : u ≥ p*k-e*k) (he : 2*e ≤ p) : p*k/2 ≤ u := by
  nlinarith [mul_le_mul_of_nonneg_right he hk]

theorem lowEnergyDiscard (z a d k q e : ℝ) (hq : 0 < q)
    (hz : z*q ≤ 2*a) (hd : 0 ≤ d) (h : d*a ≤ k*e/2) :
    d*z ≤ k*e/q := by
  apply (le_div_iff₀ hq).2
  nlinarith [mul_le_mul_of_nonneg_left hz hd]

theorem oneHeatBin (a d k y l b e q : ℝ) (hl : 0 < l) (hq : 0 < q)
    (he : 0 < e) (ha : a ≥ 0)
    (h : l*q*d ≥ k*b) (hy : y ≤ a*k*b/e) :
    y/(l*q) ≤ a*d/e := by
  apply (div_le_div_iff₀ (by positivity) he).2
  have h' := (le_div_iff₀ he).mp hy
  nlinarith [mul_le_mul_of_nonneg_left h ha]

theorem physicalRankCost (c d t r : ℝ) 
    (h : t ≤ c) (h' : t ≤ d) (hr : c ≤ r) : t ≤ min r d :=
  le_min (h.trans hr) h'

theorem classAverage (s : Finset ι) (p t : ι → ℝ) (a r : ℝ)
    (ha : 0 < a) (hp : ∀ i ∈ s, a ≤ p i) (ht : ∀ i ∈ s, 0 ≤ t i)
    (hb : ∑ i ∈ s, p i * t i ≤ r) : ∑ i ∈ s, t i ≤ r/a := by
  apply (le_div_iff₀ ha).2
  rw [mul_comm, mul_sum]
  exact le_trans (sum_le_sum (fun i hi => mul_le_mul_of_nonneg_right (hp i hi) (ht i hi))) hb

theorem spectralCap (s : Finset ι) (w t : ι → ℝ) (l d : ℝ)
    (hl : 0 ≤ l) (ht : ∀ i ∈ s, 0 ≤ t i) (hu : ∀ i ∈ s, t i ≤ 1)
    (hd : ∑ i ∈ s, t i ≤ d) :
    ∑ i ∈ s, w i*t i ≤ l*d + ∑ i ∈ s, max (w i-l) 0 := by
  calc
    _ ≤ ∑ i ∈ s, (l*t i + max (w i-l) 0) := by
      apply sum_le_sum
      intro i hi
      rcases le_total (w i) l with h | h
      · rw [max_eq_right (sub_nonpos.mpr h)]
        linarith [mul_le_mul_of_nonneg_right h (ht i hi)]
      · rw [max_eq_left (sub_nonneg.mpr h)]
        nlinarith [mul_le_mul_of_nonneg_left (hu i hi) (sub_nonneg.mpr h)]
    _ ≤ _ := by rw [sum_add_distrib, ← mul_sum]; gcongr

theorem positivePartCost (x y d : ℝ) (hy : 0 ≤ y) (h : x ≤ y+d) :
    (max (x-d) 0)^2 ≤ y^2 := by
  have h' : max (x-d) 0 ≤ y := max_le (by linarith) hy
  exact pow_le_pow_left₀ (le_max_right _ _) h' 2

theorem twistCap (k t s e : ℝ)
    (ht' : t ≤ e) (hs' : s ≤ e) (h : |k| ≤ (t+s)/2) : |k| ≤ e := by linarith

theorem secantGain (f g a z c h : ℝ)
    (h₁ : (g-f)/h+c ≤ (a-g)/h)
    (h₂ : (a-f)/(2*h) ≤ (z-f)/4) :
    c/2 ≤ (z-f)/4-(g-f)/h := by
  have eq : (a-f)/(2*h) = ((a-g)/h+(g-f)/h)/2 := by
    rw [← add_div, ← div_mul_eq_div_div, mul_comm h]
    ring_nf
  linarith

theorem lostByRank (x y d u r : ℝ) (hd : 0 ≤ d)
    (h : x ≤ y+d) (h₁ : 2*d ≤ x) (h₂ : y^2 ≤ u*r) :
    x^2/4 ≤ u*r := by nlinarith

theorem disjointSum (s : Finset ι) (x : ι → ℝ) (e : ℝ)
    (hx : ∀ i ∈ s, x i ≤ e) : ∑ i ∈ s, x i ≤ s.card*e := by
  calc
    _ ≤ ∑ _i ∈ s, e := sum_le_sum hx
    _ = _ := by simp

theorem cutCoefficient (f r s : ℝ) :
    ((f+r)^2-(f-r)^2)*s/4 = f*r*s := by ring

theorem parityRanks (a b c d : ℝ) :
    ((a+b)*(c+d)+(a-b)*(c-d))/2 = a*c+b*d ∧
    ((a+b)*(c+d)-(a-b)*(c-d))/2 = a*d+b*c := by
  constructor <;> ring

theorem oddFold (m l k : ℕ) (h : l = 2*m+1) (hk : k+2 < l) :
    k < 2*m-1 := by omega

theorem excitedWeight (a z : ℝ) (hz : 0 < z) (h : z = 1+a) :
    1-1/z = a/z := by
  rw [sub_eq_iff_eq_add, ← add_div, eq_div_iff hz.ne']
  linarith

theorem finiteFastWeight (z u t c : ℝ) (hz : 0 < z) (hu : 0 < u)
    (ht : 0 < t) (hc : 0 < c) :
    ((z-1)*c)/(z*c*u*t) = (1-1/z)/(u*t) := by
  apply (div_eq_div_iff (by positivity) (by positivity)).2
  rw [show 1-1/z = (z-1)/z from excitedWeight _ _ hz (by ring)]
  rw [div_mul_eq_mul_div]
  apply (eq_div_iff hz.ne').2
  ring

theorem bitGrowth (a : ℝ) (ha : 0 < a) (hb : a < 1) :
    1+a < (1+a)^2/(1+a^2) := by
  apply (lt_div_iff₀ (by positivity)).2
  nlinarith [mul_pos (show 0 < a*(1-a) by positivity) (show 0 < 1+a by positivity)]

#print axioms oneBudget
#print axioms lowerTrace
#print axioms splitMass
#print axioms residueError
#print axioms neutralPresent
#print axioms transposedPresent
#print axioms ratioLoss
#print axioms lowEnergyDiscard
#print axioms oneHeatBin
#print axioms physicalRankCost
#print axioms classAverage
#print axioms spectralCap
#print axioms positivePartCost
#print axioms twistCap
#print axioms secantGain
#print axioms lostByRank
#print axioms disjointSum
#print axioms cutCoefficient
#print axioms parityRanks
#print axioms oddFold
#print axioms excitedWeight
#print axioms finiteFastWeight
#print axioms bitGrowth
end Charge239
