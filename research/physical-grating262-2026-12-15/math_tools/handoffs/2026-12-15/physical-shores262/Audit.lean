import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! SHO. Finite sums and scalar consequences only. No physical limit is formalized. -/

noncomputable section
namespace Shores262
open Finset
variable {ι κ : Type*}
variable {a b c d e f g h k l m n p q r s t u v x y z δ : ℝ}

section Projection

theorem spectralRange (ha : 0 ≤ a) (hb : a ≤ 1) :
    0 ≤ a-a^2 ∧ a-a^2 ≤ 1/4 := by
  constructor
  · nlinarith
  · nlinarith [sq_nonneg (a-1/2)]

theorem spectralOutside
    (h : a ≤ d ∨ 1-d ≤ a) : a-a^2 ≤ d := by
  rcases h with h|h
  · nlinarith
  · nlinarith [sq_nonneg (1-a)]

theorem orthogonalLoss (h : a ≤ b) (h' : t ≤ s) :
    a - s ≤ b - t := by linarith

theorem conditionalSquare [Fintype ι] (w v : ι → ℝ)
    (hw : ∑ i, w i = 1) (hv : ∑ i, w i * v i = a) :
    ∑ i, w i * (v i-a)^2 = (∑ i, w i * (v i)^2) - a^2 := by
  have id (i : ι) : w i * (v i-a)^2 =
      w i * (v i)^2 - w i * v i * (2*a) + w i * a^2 := by ring
  simp_rw [id, sum_add_distrib, sum_sub_distrib, ← sum_mul, hv, hw]
  ring

theorem projectionRow [Fintype ι] (u v : ι → ℝ)
    (h : ∑ i, u i*v i = ∑ i, (v i)^2) :
    ∑ i, (u i-v i)^2 = (∑ i, (u i)^2) - ∑ i, (v i)^2 := by
  have id (i : ι) : (u i-v i)^2 =
      (u i)^2 - 2*(u i*v i) + (v i)^2 := by ring
  simp_rw [id, sum_add_distrib, sum_sub_distrib, ← mul_sum, h]
  ring

theorem rectangularSum [Fintype ι] [Fintype κ] (R : ι → κ → ℝ)
    (q : ι → ℝ) (h : ∀ i, ∑ j, R i j ^ 2 ≤ q i) (s : Finset ι) :
    (∑ i ∈ s, ∑ j, R i j ^ 2) ≤ ∑ i ∈ s, q i := by
  exact sum_le_sum (fun i _ => h i)

theorem crossPenalty (hx : 0 < x) (u t : ℝ) :
    4*t*u - x*u^2/4 ≤ 16*t^2/x := by
  rw [le_div_iff₀ hx]
  nlinarith [sq_nonneg (x*u-8*t)]

theorem twoPenalties (hx : 0 < x) (ht : 8*t ≤ x) (p q : ℝ) :
    4*t*(p+q) - (x-4*t)*(p^2+q^2)/2 ≤ 32*t^2/x := by
  have h := mul_le_mul_of_nonneg_right ht (add_nonneg (sq_nonneg p) (sq_nonneg q))
  have a := crossPenalty hx p t
  have b := crossPenalty hx q t
  rw [show 32*t^2/x = 2*(16*t^2/x) by ring]
  linarith

theorem tiltRemoval (ha : 0 ≤ a) (hx : a ≤ x) (hy : a ≤ y)
    (hc : 0 < c) (hb : b*c ≤ 1) : b*a^2 ≤ x*y/c := by
  rw [le_div_iff₀ hc]
  have hl := mul_le_mul hx hy ha (ha.trans hx)
  have hr := mul_le_mul_of_nonneg_right hb (sq_nonneg a)
  nlinarith

theorem commonPrediction (a b p : ℝ) :
    (a-b)^2/2 ≤ (a-p)^2+(b-p)^2 := by
  nlinarith [sq_nonneg (a+b-2*p)]

theorem lostAtClosure (h : c ≤ x+y) (hx : x ≤ a+b)
    (hy : y ≤ a+d) (hb : b+d ≤ c/2) :
    c/4 ≤ a := by linarith

theorem varianceTransfer (h : c ≤ x) (hx : x ≤ 2*y+2*z) (hy : y ≤ c/4) :
    c/4 ≤ z := by linarith

end Projection

section Middle

theorem eventComplement (hp : p+q = 1) (hr : r+s = 1)
    (h : |p-r| ≤ x) (hy : y ≤ q+s) :
    x+y ≤ 2*x+2*q := by
  have h' := (le_abs_self (p-r)).trans h
  linarith

theorem eventDefect (h : a ≤ 4*l+4*e) (he : e ≤ a/8) :
    a/8 ≤ l := by linarith

theorem rareEventTrace (ha : 0 ≤ a) (hd : 0 ≤ d)
    (hl : a/8 ≤ l) (hs : l^2 ≤ d*q) (hq : q ≤ e) :
    a^2 ≤ 64*d*e := by
  have a1 := pow_le_pow_left₀ (show 0 ≤ a/8 by positivity) hl 2
  have a2 := mul_le_mul_of_nonneg_left hq hd
  linarith

theorem discardRanks [Fintype ι] (v : ι → ℝ)
    (h : ∀ i, v i ≤ 1/4) :
    (∑ i, v i) ≤ (Fintype.card ι : ℝ)/4 := by
  have a := sum_le_sum (s := univ) (fun i _ => h i)
  simpa [div_eq_mul_inv] using a

theorem middleMass (ha : a ≤ c) (hb : c ≤ d+e)
    (hd : d ≤ a/2) : a/2 ≤ e := by linarith

theorem middleCount (ha : 0 ≤ a) (hr : 0 ≤ r) (hn : 0 < n)
    (hc : a/2 ≤ x) (hx : x^2 ≤ r*m) (hm : m ≤ c/n) :
    n*a^2 ≤ 4*r*c := by
  have h1 := pow_le_pow_left₀ (show 0 ≤ a/2 by positivity) hc 2
  have h2 := mul_le_mul_of_nonneg_left hm hr
  rw [← mul_div_assoc] at h2
  have h3 := (le_div_iff₀ hn).mp (h1.trans (hx.trans h2))
  linarith

theorem upperBand (ha : 0 < a) (hc : 0 < c)
    (hx : 4*c/a ≤ x) : x ≤ a*x^2/(4*c) := by
  rw [le_div_iff₀ (by positivity : 0 < 4*c)]
  have hx' := (div_le_iff₀ ha).mp hx
  have hx0 := (show 0 ≤ 4*c/a by positivity).trans hx
  nlinarith [mul_le_mul_of_nonneg_right hx' hx0]

theorem bandCount (ha : 0 < a) (hm : n*a/2 ≤ m)
    (hs : m ≤ k*(4*c/a)) :
    n*a^2 ≤ 8*k*c := by
  rw [← mul_div_assoc] at hs
  have hh := (le_div_iff₀ ha).mp (hm.trans hs)
  linarith

end Middle

section Mixtures

theorem weightedLipschitz (hx : x ≤ e)
    (hy : y ≤ 2*e) (hz : z ≤ e + x+y) :
    z ≤ 4*e := by linarith

theorem samePrediction (h : x = a-c) (h' : y = b-c) :
    x-y = a-b := by linarith

theorem residualDistance (h : δ ≤ 3*(x+y)) :
    δ/6 ≤ x ∨ δ/6 ≤ y := by
  by_cases h' : δ/6 ≤ x
  · exact Or.inl h'
  · exact Or.inr (by linarith)

theorem conditionalAverage [Fintype ι] (w k : ι → ℝ)
    (hw : ∀ i, 0 ≤ w i) (hm : ∑ i, w i = 1) (a : ℝ) :
    |(∑ i, w i * k i) - a| ≤ ∑ i, w i * |k i-a| := by
  have h : (∑ i, w i * k i) - a = ∑ i, w i * (k i-a) := by
    simp_rw [mul_sub, sum_sub_distrib, ← sum_mul, hm, one_mul]
  rw [h]
  apply le_trans (abs_sum_le_sum_abs _ _)
  apply sum_le_sum
  intro i _
  rw [abs_mul, abs_of_nonneg (hw i)]

theorem posteriorTransfer [Fintype ι] (w k : ι → ℝ)
    (hw : ∀ i, 0 ≤ w i) (hm : ∑ i, w i = 1) (a : ℝ) :
    (∑ i, w i * |k i - (∑ j, w j * k j)|) ≤ 2 * ∑ i, w i * |k i-a| := by
  let b := ∑ i, w i * k i
  have hi (i : ι) : w i * |k i-b| ≤ w i * |k i-a| + w i * |b-a| := by
    rw [← mul_add]
    apply mul_le_mul_of_nonneg_left _ (hw i)
    rw [show k i-b = (k i-a) + -(b-a) by ring]
    simpa only [abs_neg] using abs_add_le (k i-a) (-(b-a))
  have h := sum_le_sum (s := univ) (fun i _ => hi i)
  rw [sum_add_distrib, ← sum_mul, hm, one_mul] at h
  have hb : |b-a| ≤ ∑ i, w i * |k i-a| := conditionalAverage w k hw hm a
  apply h.trans
  linarith

theorem sectionLoss (he : 0 ≤ e) (hp : 0 ≤ p) (hp' : p ≤ 1)
    (hd : 0 ≤ d) (hd' : d ≤ 2) (hw : p*(1-e) ≤ w)
    (hc : w*d - 2*e - c ≤ x) :
    p*d - 4*e - c ≤ x := by
  have h1 := mul_le_mul_of_nonneg_right hw hd
  have h2 := mul_le_mul_of_nonneg_right hp' he
  have h3 := mul_le_mul_of_nonneg_left hd' (mul_nonneg hp he)
  linarith

theorem fixedTail (hr : 0 < r) (hd : 0 ≤ δ)
    (hx : δ/(6*r) - e ≤ x) (he : e ≤ δ/(12*r)) (hs : x^2 ≤ t) :
    δ^2 ≤ 144*r^2*t := by
  have h₁ : δ ≤ 6*r*(x+e) := by
    have hh : δ/(6*r) ≤ x+e := by linarith
    have hh' := (div_le_iff₀ (by positivity : 0 < 6*r)).mp hh
    linarith
  have h₂ := (le_div_iff₀ (by positivity : 0 < 12*r)).mp he
  have h₃ : δ ≤ 12*r*x := by linarith
  have h₄ := pow_le_pow_left₀ hd h₃ 2
  have h₅ := mul_le_mul_of_nonneg_left hs (show 0 ≤ 144*r^2 by positivity)
  linarith

theorem productSeparation (hh : δ/7 ≤ a) (ha : a ≤ 4*x) :
    δ/28 ≤ x := by linarith

theorem exponentialTail (hd : x ≤ d) (h : d ≤ y+n/4)
    (hn : n ≤ 2*x) : x/2 ≤ y := by linarith

theorem numberOfSeeds [Fintype ι] (p : ι → ℝ)
    (hp : ∑ i, p i = 1) (a : ℝ) :
    ∑ i, (p i-a)^2 = (∑ i, (p i)^2) - 2*a + (Fintype.card ι : ℝ)*a^2 := by
  have id (i : ι) : (p i-a)^2 = (p i)^2 - 2*a*p i + a^2 := by ring
  simp_rw [id, sum_add_distrib, sum_sub_distrib, ← mul_sum, hp]
  simp

end Mixtures

section SharedBounds

theorem weightedOptimum [Fintype ι] (w f : ι → ℝ)
    (h : ∑ i, w i*(f i-a) = 0) (b : ℝ) :
    ∑ i, w i*(f i-b)^2 =
       (∑ i, w i*(f i-a)^2) + (∑ i, w i)*(a-b)^2 := by
  have id (i : ι) : w i*(f i-b)^2 =
      w i*(f i-a)^2 + w i*(f i-a)*(2*(a-b)) + w i*(a-b)^2 := by ring
  simp_rw [id, sum_add_distrib, ← sum_mul, h, zero_mul, add_zero]

theorem eventDeleted [Fintype ι] (p q : ι → ℝ)
    (hp : ∀ i, 0 ≤ p i) (hq : ∀ i, 0 ≤ q i)
    (h : ∑ i, p i = ∑ i, q i) :
    (∑ i, |p i-q i|) ≤ 2*∑ i, p i := by
  have hs (i : ι) : |p i-q i| ≤ p i+q i := by
    rw [abs_le]
    constructor <;> linarith [hp i, hq i]
  have h' := sum_le_sum (s:=univ) (fun i _ => hs i)
  rw [sum_add_distrib, ← h] at h'
  linarith

theorem tailChance (h : a/6-e ≤ 2*p+x) (he : e ≤ a/12) (hx : x ≤ a/24) :
    a/48 ≤ p := by linarith

theorem subtractionBound (h : z ≤ a) (hp : 0 ≤ p) 
    (ht : t ≤ e) (hs : a^2 ≤ t*p) :
    z ≤ a ∧ a^2 ≤ e*p := by
  exact ⟨h, hs.trans (mul_le_mul_of_nonneg_right ht hp)⟩

theorem telescope (v : ℕ → ℝ) (n h : ℕ) :
    (∑ j ∈ range n, (v (j+h)-v j)) =
      (∑ j ∈ range h, (v (j+n)-v j)) := by
  have hh := sum_range_add v h n
  have hn := sum_range_add v n h
  simp_rw [Nat.add_comm h n] at hh
  have aux : (∑ j ∈ range n, v (h+j)) = (∑ j ∈ range n, v (j+h)) := by
    apply sum_congr rfl
    intro j _
    rw [Nat.add_comm h j]
  have aux' : (∑ j ∈ range h, v (n+j)) = (∑ j ∈ range h, v (j+n)) := by
    apply sum_congr rfl
    intro j _
    rw [Nat.add_comm n j]
  rw [aux] at hh
  rw [aux'] at hn
  rw [sum_sub_distrib, sum_sub_distrib]
  linarith

theorem telescopeBound (v : ℕ → ℝ) (n h : ℕ)
    (hv : ∀ i, 0 ≤ v i ∧ v i ≤ 2) :
    (∑ j ∈ range n, (v (j+h)-v j)) ≤ 2*(h:ℝ) := by
  rw [telescope]
  have hi (i : ℕ) : v (i+n)-v i ≤ 2 := by
    linarith [(hv (i+n)).2, (hv i).1]
  have h' := sum_le_sum (s:=range h) (fun i _ => hi i)
  simpa [mul_comm] using h'

theorem transferMode (hx : 0 ≤ x) :
    (1-a)*(a*x) ≤ x-a*x := by
  nlinarith [mul_nonneg (sq_nonneg (1-a)) hx]

theorem transferThreshold (ht : 0 < t)
    (hw : 32 ≤ a*t) (hx : x ≤ 8/t) :
    x ≤ a/4 := by
  apply hx.trans
  rw [div_le_iff₀ ht]
  linarith

theorem approximateRank (ha : 0 ≤ a) (hn : 0 < n)
    (hm : 3*a/4 ≤ m) (hc : m^2 ≤ k*(b/n)) :
    9*a^2*n ≤ 16*k*b := by
  rw [← mul_div_assoc] at hc
  have h₁ := pow_le_pow_left₀ (show 0 ≤ 3*a/4 by positivity) hm 2
  have h₂ := (le_div_iff₀ hn).mp (h₁.trans hc)
  linarith

theorem capPrediction (h : s-5*t/8 ≤ a) (hp : a ≤ s-t+p) :
    3*t/8 ≤ p := by linarith

theorem capAlignment (hx : s-t/4 ≤ x) (hd : d ≤ t/4) (hy : x-d ≤ y) :
    s-t/2 ≤ y := by linarith

theorem nontrivialNorm (hp : 0 ≤ p) (hm : (c-e)*p ≤ m)
    (hx : m ≤ d*p+x) (he : 2*e ≤ c-d) :
    e*p ≤ x := by
  linarith [mul_le_mul_of_nonneg_right he hp]

theorem gaussianDistance (a b z : ℝ) :
    a^2+b^2-2*a*b*z = (a-b)^2+2*a*b*(1-z) := by ring

theorem featureCost (ht : 0 < t) (hc : 2048 ≤ t*p*d^2)
    (hd : 0 < d) (h : 128*r = p*t) :
    (64/d^2+2*r)*8/t ≤ p/2 := by
  rw [div_le_iff₀ ht]
  have h' : 64/d^2 ≤ t*p/32 := by
    rw [div_le_iff₀ (by positivity : 0 < d^2)]
    linarith
  linarith [show 0 ≤ (64:ℝ)/d^2 by positivity]

theorem featureRank (hp : 0 ≤ p) (h : p/2 ≤ x) (hx : x^2 ≤ r*m) :
    p^2 ≤ 4*r*m := by
  have h' := pow_le_pow_left₀ (show 0 ≤ p/2 by positivity) h 2
  linarith

theorem intermediateCut (hb : b ≤ x) (hx : x-y ≤ e/4)
    (hy : y-z ≤ e/4) (hz : z ≤ t) :
    b-e/2 ≤ t := by linarith

theorem retainedLoss (hb : 0 ≤ b)
    (h : e^2 ≤ b^2) (ht : b-e/2 ≤ t) : b/2 ≤ t := by
  have h' : e ≤ b := by
    by_contra! bad
    nlinarith
  linarith

end SharedBounds

#print axioms spectralRange
#print axioms spectralOutside
#print axioms orthogonalLoss
#print axioms conditionalSquare
#print axioms projectionRow
#print axioms rectangularSum
#print axioms crossPenalty
#print axioms twoPenalties
#print axioms tiltRemoval
#print axioms commonPrediction
#print axioms lostAtClosure
#print axioms varianceTransfer
#print axioms eventComplement
#print axioms eventDefect
#print axioms rareEventTrace
#print axioms discardRanks
#print axioms middleMass
#print axioms middleCount
#print axioms upperBand
#print axioms bandCount
#print axioms weightedLipschitz
#print axioms samePrediction
#print axioms residualDistance
#print axioms conditionalAverage
#print axioms posteriorTransfer
#print axioms sectionLoss
#print axioms fixedTail
#print axioms productSeparation
#print axioms exponentialTail
#print axioms numberOfSeeds
#print axioms weightedOptimum
#print axioms eventDeleted
#print axioms tailChance
#print axioms subtractionBound
#print axioms telescope
#print axioms telescopeBound
#print axioms transferMode
#print axioms transferThreshold
#print axioms approximateRank
#print axioms capPrediction
#print axioms capAlignment
#print axioms nontrivialNorm
#print axioms gaussianDistance
#print axioms featureCost
#print axioms featureRank

#print axioms intermediateCut
#print axioms retainedLoss

end Shores262
