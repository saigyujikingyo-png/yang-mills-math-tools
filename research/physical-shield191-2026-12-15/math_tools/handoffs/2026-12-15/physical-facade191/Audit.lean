import Mathlib.Data.Real.Basic
import Mathlib.Analysis.MeanInequalities
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Scalar, finite sum and measure bookkeeping. No spectral assumptions here. -/
noncomputable section
namespace Facade191
open Finset

theorem rowGap (d n q : ℝ) (hd : 0 < d) (hn : 0 < n)
    (h : q ≤ d/(4*n)) : 2*(d/(4*n)) < d/n - q := by
  have ht : d/n = 4*(d/(4*n)) := by field_simp
  have h0 : 0 < d/(4*n) := by positivity
  linarith

theorem truePrefix (d a b c u : ℝ) (h : d ≤ a+b+c)
    (h₁ : a ≤ u) (h₂ : b ≤ u) (h₃ : c ≤ u) : d ≤ 3*u := by linarith

theorem oddTV (r t a b e : ℝ) (h : r ≤ a + t + b)
    (ha : a ≤ 3*e) (hb : b ≤ 3*e) : r ≤ t + 6*e := by linarith

theorem positiveTensor {ι : Type*} (s : Finset ι) (a b f : ι → ℝ)
    (h : ∀ i ∈ s, b i ≤ a i) :
    ∑ i ∈ s, b i * (f i)^2 ≤ ∑ i ∈ s, a i * (f i)^2 := by
  apply sum_le_sum
  intro i hi
  exact mul_le_mul_of_nonneg_right (h i hi) (sq_nonneg _)

theorem conditionalSquare {ι : Type*} (s : Finset ι) (a f : ι → ℝ) (r : ℝ)
    (ha : ∀ i ∈ s, 0 ≤ a i) (ht : ∑ i ∈ s, a i = 1)
    (hr : ∑ i ∈ s, a i*f i = r) : r^2 ≤ ∑ i ∈ s, a i*(f i)^2 := by
  have h : 0 ≤ ∑ i ∈ s, a i*(f i-r)^2 :=
    sum_nonneg fun i hi => mul_nonneg (ha i hi) (sq_nonneg _)
  have e : ∑ i ∈ s, a i*(f i-r)^2 =
      (∑ i ∈ s, a i*(f i)^2) - (∑ i ∈ s, a i*f i)*(2*r) +
      (∑ i ∈ s, a i)*r^2 := by
    rw [sum_mul, sum_mul, ← sum_sub_distrib, ← sum_add_distrib]
    apply sum_congr rfl
    intro i _
    ring
  rw [e, ht, hr] at h
  linarith

theorem signChain (d q r h t : ℝ) (a : d ≤ q + r)
    (b : q + t ≤ h) : d ≤ h - t + r := by linarith

theorem entropyGrid (b d r m k h z : ℝ)
    (hm : 0 < m) (hk : 0 < k) (hs : m*k*(d-r) ≤ b)
    (hb : b+z ≤ h) : d ≤ (h-z)/(k*m)+r := by
  rw [← sub_le_iff_le_add, le_div_iff₀ (by positivity : 0 < k*m)]
  linarith

theorem areaPower : (1:ℝ) - 2/3 = 1/3 := by norm_num

theorem massExponent (s : ℝ) : s/16-s/8 = -s/16 := by ring

theorem rankExponent (s a c : ℝ) (h : c ≤ a*s/32) :
    c - a*s/16 ≤ -a*s/32 := by linarith

theorem shellRank (a w r : ℝ) (hw : 0 ≤ w)
    (h : r^2*a^2 ≤ w^2) : r*a ≤ w := by
  have hh : (r*a)^2 ≤ w^2 := by rwa [mul_pow]
  nlinarith

theorem aspect (q t u : ℝ) (hu : 0 < u) : u^3*(t+1/u)*(q+1/u) =
    u^3*t*q + u^2*(t+q) + u := by field_simp; ring

theorem geometricCharge (p q t x y : ℝ) (hp : 0 ≤ p)
    (hq : 0 ≤ q) (ht : 0 ≤ t) (hx : 0 ≤ x) (hy : x ≤ y) :
    p*x + q*x^2 + t*x^3 ≤ p*y + q*y^2 + t*y^3 := by
  have hs : x^2 ≤ y^2 := by nlinarith
  have hc : x^3 ≤ y^3 := by
    rw [pow_succ, pow_succ y]
    exact mul_le_mul hs hy hx (sq_nonneg _)
  linarith [mul_le_mul_of_nonneg_left hy hp,
    mul_le_mul_of_nonneg_left hs hq, mul_le_mul_of_nonneg_left hc ht]

theorem overlapSquare {ι : Type*} (s : Finset ι) (w f : ι → ℝ) :
    ∑ i ∈ s, ∑ j ∈ s, w i*w j*(f i*f j) =
    (∑ i ∈ s, w i*f i)^2 := by
  rw [sq, sum_mul]
  apply sum_congr rfl
  intro i _
  rw [mul_sum]
  apply sum_congr rfl
  intro j _
  ring

theorem subTail (a b z L k r : ℝ) (h : a ≤ k) (hz' : 0 ≤ z) (hb : 0 ≤ b)
    (ha : 0 ≤ a) (hl : 0 ≤ L) (hr : r = L*(z+b)) :
    max (a-r) 0 ≤ if L*z < k then a else 0 := by
  have hz : L*z ≤ r := by nlinarith
  split
  · exact max_le (by nlinarith) ha
  · exact max_le (by linarith) le_rfl

theorem uniformSubset (x r p a b : ℝ)
    (h : r ≤ x + a + b) (hp : x^2 ≤ p^2) (hn : 0 ≤ p) :
    r ≤ p + a + b := by
  have : x ≤ p := by nlinarith
  linarith

theorem balancedHistory (a b c u : ℝ)
    (h : 2*a-4*b ≤ c+2*u) : a-2*b-c/2 ≤ u := by linarith

theorem tiltVariance (x m : ℝ) (h : x ≤ 1) : x-m^2 ≤ 1 := by nlinarith

theorem eventRestriction (d e p f b : ℝ)
    (hf : (d-e)*(p-b)-b ≤ f) (hd : d ≤ 1) (he : 0 ≤ e)
    (hb : 0 ≤ b) : (d-e)*p-2*b ≤ f := by nlinarith

theorem twoOrientations (a b f g d e u : ℝ)
    (h : (d-e)*a-2*u ≤ f) (h' : (d-e)*b-2*u ≤ -g) :
    (d-e)*(a+b)-4*u ≤ f-g := by linarith

theorem hitCount (x t : ℝ) (hx : x ≤ 1) (ht : 0 ≤ t) :
    x ≤ t + (if x ≥ t then 1 else 0) := by
  split <;> linarith

theorem subsetMargin (d e : ℝ) (hd : d ≤ 1) (he : 0 ≤ e) :
    e/2 ≤ (1-e)*(d-2*e) - (d-7*e/2) := by nlinarith

theorem directMargin (v e : ℝ) (hv : v ≤ 1) (he : 0 ≤ e) :
    e/2 ≤ (1-e)*v - (v-2*e) - e/2 := by nlinarith

theorem compareDensities (u k b s t : ℝ)
    (hk : 0 < k) (hu : s*(b*t) < u)
    (ht : 0 ≤ t) (hb : k ≤ s*b) : t < u/k := by
  rw [lt_div_iff₀ hk]
  nlinarith [mul_le_mul_of_nonneg_right hb ht]

theorem changeDensity (x y : ℝ) (hx : 0 < x) : x*(y/x) = y := by field_simp

theorem selectionCost (a b d e f x y z : ℝ)
    (h : (d-e)*(a+b)-4*x ≤ f)
    (h' : f ≤ z+(d-2*e)*(a+b)+2*y) :
    e*(a+b) ≤ 4*x+z+2*y := by linarith

theorem forecastChain (x y z b d e : ℝ)
    (h : x = y + z) (hy : y ≤ (d-5*e)*b) (hz : z ≤ e*b) :
    x ≤ (d-4*e)*b := by nlinarith

theorem logPositive (z w : ℝ) (h : -z ≤ w) (hw : 0 ≤ w) :
    max z 0 ≤ z+w := by exact max_le (by linarith) (by linarith)

theorem marginalTransfer (p q t : ℝ)
    (h : 2*q ≤ p) (ht : p-q ≤ 2*t) : p ≤ 4*t := by linarith

theorem positiveProbability (d t u p v : ℝ) (hv : v < 1)
    (h : d-t ≤ u) (h' : u ≤ p+(1-p)*v) :
    (d-v-t)/(1-v) ≤ p := by
  rw [div_le_iff₀ (by linarith : 0 < 1-v)]
  nlinarith

theorem blockFailure (x : ℝ) : (1-x/8-1/2)/(1-1/2) = 1-x/4 := by ring

theorem groupFloor (M m b : ℝ) (hb : 0 < b) (h : 2*b ≤ m)
    (hg : m < (M+1)*b) : m/(6*b) ≤ (1/2-2*(1/12))*M := by
  rw [div_le_iff₀ (by positivity : 0 < 6*b)]
  nlinarith

theorem approximateRank (r x p e w : ℝ)
    (h : p ≤ 3*e+x) (hx : 0 ≤ x) (hw : 0 ≤ w)
    (hr : w*x^2 ≤ r) : w*(max (p-3*e) 0)^2 ≤ r := by
  have hm : max (p-3*e) 0 ≤ x := max_le (by linarith) hx
  have hn := le_max_right (p-3*e) (0:ℝ)
  exact le_trans (mul_le_mul_of_nonneg_left (by nlinarith : (max (p-3*e) 0)^2 ≤ x^2) hw) hr

theorem collisionBudget (n m j : ℝ) (hn : 0 < n) (hm : 0 < m) :
    (n/m^2) * (4*((j+1)*m^2/n)) = 4*(j+1) := by field_simp

theorem endpointGap (d : ℝ) (h : 0 < d) (h' : d < 1) :
    d^2 < d := by nlinarith

theorem controls : (2:ℝ)-40*(1/20) = 0 ∧ (4/3:ℝ)^3 = 64/27 := by norm_num

#print axioms rowGap
#print axioms truePrefix
#print axioms oddTV
#print axioms positiveTensor
#print axioms conditionalSquare
#print axioms signChain
#print axioms entropyGrid
#print axioms areaPower
#print axioms massExponent
#print axioms rankExponent
#print axioms shellRank
#print axioms aspect
#print axioms geometricCharge
#print axioms overlapSquare
#print axioms subTail
#print axioms uniformSubset
#print axioms balancedHistory
#print axioms tiltVariance
#print axioms eventRestriction
#print axioms twoOrientations
#print axioms hitCount
#print axioms subsetMargin
#print axioms directMargin
#print axioms compareDensities
#print axioms changeDensity
#print axioms selectionCost
#print axioms forecastChain
#print axioms logPositive
#print axioms marginalTransfer
#print axioms positiveProbability
#print axioms blockFailure
#print axioms groupFloor
#print axioms approximateRank
#print axioms collisionBudget
#print axioms endpointGap
#print axioms controls

end Facade191

