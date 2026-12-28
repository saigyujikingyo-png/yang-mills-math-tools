import Mathlib.Analysis.MeanInequalities
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite algebra for HLO. Operator order and disintegration are in README.md. -/
noncomputable section
namespace Hollow254

variable {a b c d e f g h i j k l m n p q r s t u v w x y z : ℝ}

theorem layout (hd : d > 0) (h : d ≤ 2-g) :
    g ≤ 2-d ∧ 2-d < 2 ∧ 2*d+2*(2-d)=4 := by
  constructor
  · linarith
  constructor <;> linarith

theorem heatMass {ι κ : Type*} [Fintype ι] [Fintype κ] (p : ι → ℝ)
    (f : ι → κ → ℝ) (hu : ∀ i, ∑ j, f i j ^ 2 = 1) :
    ∑ j, ∑ i, p i * f i j ^ 2 = ∑ i, p i := by
  rw [Finset.sum_comm]
  simp only [← Finset.mul_sum, hu, mul_one]

theorem blockGram {ι : Type*} [Fintype ι] (A B : ι → ℝ) :
    0 ≤ (∑ k, A k ^ 2) + 2 * (∑ k, A k * B k) + ∑ k, B k ^ 2 := by
  rw [Finset.mul_sum, ← Finset.sum_add_distrib, ← Finset.sum_add_distrib]
  apply Finset.sum_nonneg
  intro i _
  nlinarith [sq_nonneg (A i + B i)]

theorem blockPairing {ι : Type*} [Fintype ι] (A B : ι → ℝ) :
    (∑ k, A k * B k)^2 ≤ (∑ k, A k^2) * ∑ k, B k^2 :=
  Finset.sum_mul_sq_le_sq_mul_sq Finset.univ A B

theorem schurWitness (ha : 0 < a)
    (hp : ∀ x y : ℝ, 0 ≤ a*x^2 + 2*b*x*y + c*y^2) : b^2 ≤ a*c := by
  apply le_of_mul_le_mul_left _ ha
  nlinarith [hp (-b) a]

theorem positiveContraction (ha : 0 ≤ a) (hb : 0 ≤ b) (h : a ≤ b) :
    a^2 ≤ b^2 := by nlinarith

theorem productSpectra {ι κ : Type*} [Fintype ι] [Fintype κ] (f : ι → ℝ)
    (g : κ → ℝ) :
    (∑ i, ∑ j, (f i*g j)^2) = (∑ i, f i^2)*(∑ j, g j^2) := by
  simp only [mul_pow, Finset.sum_mul, Finset.mul_sum]
  rw [Finset.sum_comm]

theorem twoSides (hc : 0 ≤ c) (hb : 0 ≤ b) (hbc : b ≤ c) :
    0 ≤ c^2-b^2 ∧ c^2-b^2 ≤ 2*c*(c-b) := by
  constructor <;> nlinarith [sq_nonneg (c-b)]

theorem squareRank (n : ℕ) :
    n^2 + n = n*(n+1) := by ring

theorem envelope (ha : 0 ≤ a) (hb : 0 ≤ b) (hp : x^2 ≤ a*b) :
    x^4 ≤ a^2*b^2 := by
  rw [show x^4 = (x^2)^2 by ring, ← mul_pow]
  exact positiveContraction (sq_nonneg _) (mul_nonneg ha hb) hp

theorem sampleWeight (hp : 0 ≤ p) (hr : 0 < r) (hd : p ≤ l*a*r) :
    p^2/r ≤ l*a*p := by
  apply (div_le_iff₀ hr).mpr
  nlinarith [mul_le_mul_of_nonneg_right hd hp]

theorem squareError (a b : ℝ) :
    a^2-b^2 = (a-b)*(a+b) := by ring

theorem conditionalTV (hp : p ≤ a+b) (hb : b ≤ a) (ha : a ≤ c) :
    p/2 ≤ c := by linarith


theorem highMassSharp (h : p ≤ x+y) (hcs : y^2 ≤ p*e) (hp : 0 ≤ p) (he0 : 0 ≤ e) :
    p ≤ e+2*x := by
  by_cases hz : p = 0
  · have he : y = 0 := by nlinarith
    nlinarith
  apply le_of_mul_le_mul_left _ (lt_of_le_of_ne hp (Ne.symm hz))
  nlinarith [sq_nonneg (p-y), mul_le_mul_of_nonneg_left h hp]

theorem infoChain (hi : i = j-a-b+c+d) (ha : -t ≤ a)
    (hb : -t ≤ b) (hc : c ≤ t) (hd : d ≤ t) (h : m+4*t < i) :
    m < j := by linarith

theorem projectionBound (h : p ≤ q+e) (hq : q ≤ f+2*b*x) :
    p ≤ f+2*b*x+e := by linarith

theorem rankTail {ι : Type*} [Fintype ι] (v : ι → ℝ)
    (hp : ∀ i, 0 ≤ v i)
    (hv : ∀ i, n*v i ≤ t) (hs : ∑ i, v i ≤ t) (ht : 0 ≤ t) :
    n*(∑ i, (v i)^2) ≤ t^2 := by
  rw [Finset.mul_sum]
  calc
    _ ≤ ∑ i, t*v i := by
      apply Finset.sum_le_sum
      intro i _
      rw [sq, ← mul_assoc]
      exact mul_le_mul_of_nonneg_right (hv i) (hp i)
    _ ≤ t^2 := by rw [← Finset.mul_sum, sq]; exact mul_le_mul_of_nonneg_left hs ht

theorem rankCount {ι : Type*} [Fintype ι] (u : ι → ℝ)
    (hs : ∑ i, u i ≤ c)
    (hb : ∀ i, t ≤ u i) : (Fintype.card ι : ℝ)*t ≤ c := by
  simpa using (Finset.sum_le_sum (s := Finset.univ) (f := fun _ => t)
    (g := u) (fun i _ => hb i)).trans hs

theorem squareRootLoss (hu : 0 ≤ u) (h : u ≤ v) :
    (v-u)^2 ≤ v^2-u^2 := by nlinarith

theorem energyTail {ι : Type*} [Fintype ι] (u : ι → ℝ)
    (hp : ∀ i, 0 ≤ u i) (hv : ∀ i, u i ≤ t) :
    (∑ i, (u i)^2) ≤ t * ∑ i, u i := by
  rw [Finset.mul_sum]
  exact Finset.sum_le_sum (fun i _ => by nlinarith [hp i, hv i])

theorem energyCost (hc : 0 ≤ c) (hz : c ≤ z) (hl : 0 ≤ l)
    (hd : 0 ≤ d) (hu : d ≤ c) (h : c-d ≤ 2*l) (hbb : 0 ≤ b) (hb : b ≤ a) :
    c^2-a^2 ≤ d^2-b^2 + 4*z*l := by
  have h1 : (c-d)*(c+d) ≤ 2*l*(2*z) :=
    mul_le_mul h (by linarith) (by linarith) (by linarith)
  nlinarith

theorem momentTail (n : ℕ) (hb : x ≤ 1) :
    1-(1-x)^n ≤ n*x := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [pow_succ, Nat.cast_succ]
    nlinarith [mul_le_mul_of_nonneg_right ih (sub_nonneg.mpr hb),
      mul_nonneg (Nat.cast_nonneg (α := ℝ) n) (sq_nonneg x)]

theorem momentFront (n : ℕ) (hx : 0 ≤ x) (hb : x ≤ 1) :
    ((n:ℝ)+1)*x*(1-x)^n ≤ 1 := by
  have hs : ((n:ℝ)+1)*x*(1-x)^n ≤
      ∑ i ∈ Finset.range (n+1), x*(1-x)^i := by
    have h0 : 0 ≤ 1-x := by linarith
    have h1 : 1-x ≤ 1 := by linarith
    have h2 := Finset.sum_le_sum (s := Finset.range (n+1))
      (f := fun _ => x*(1-x)^n) (g := fun i => x*(1-x)^i)
      (fun i hi => mul_le_mul_of_nonneg_left
        (pow_le_pow_of_le_one h0 h1 (Nat.le_of_lt_succ (Finset.mem_range.mp hi))) hx)
    simpa only [Finset.sum_const, Finset.card_range, nsmul_eq_mul,
      Nat.cast_add, Nat.cast_one, mul_assoc] using h2
  have he : ∀ k : ℕ, (∑ i ∈ Finset.range k, x*(1-x)^i) = 1-(1-x)^k := by
    intro k
    induction k with
    | zero => simp
    | succ k ih =>
      rw [Finset.sum_range_succ, ih, pow_succ]
      ring
  rw [he] at hs
  linarith [pow_nonneg (show 0 ≤ 1-x by linarith) (n+1)]

theorem residualIdentity (c b : ℝ) :
    c^2-b^2 = 2*c*(c-b)-(c-b)^2 := by ring

theorem residualCost (hq : 0 ≤ q) (hu : q ≤ c) (hv : u ≤ c)
    (h : u ≤ q+e) (he : 0 ≤ e) :
    2*c*u-u^2 ≤ 2*c*q-q^2+2*c*e := by
  by_cases h0 : u ≤ q
  · nlinarith [mul_nonneg (le_trans hq hu) he]
  · nlinarith [mul_le_mul_of_nonneg_left h (le_trans hq hu)]

theorem swapCancel (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
     :
    (a*b*u)*(c*d*v)/((a*d)*(c*b)) = u*v := by field_simp

theorem fourSwaps (ha : a ≤ t) (hb : b ≤ t) (hc : c ≤ t) (hd : d ≤ t) :
    a+b+c+d ≤ 4*t := by linarith

theorem entropyIdentity {ι : Type*} [Fintype ι] (u v l : ι → ℝ) :
    (∑ i, (u i-v i)*l i) = (∑ i, u i*l i) + ∑ i, v i*(-l i) := by
  simp only [sub_mul, mul_neg, Finset.sum_sub_distrib, Finset.sum_neg_distrib]
  ring

theorem swapMean (h : 4*j = 2*(i+d)) (hd : 0 ≤ d) : 2*i ≤ 4*j := by linarith

theorem swapLower (h : p ≤ 4*q+e) (hp : m ≤ p) : (m-e)/4 ≤ q := by linarith

theorem schurProbability {ι : Type*} [Fintype ι] (p f g : ι → ℝ)
    (hp : ∀ i, 0 ≤ p i) :
    (∑ i, p i*f i*g i)^2 ≤ (∑ i, p i*(f i)^2) * ∑ i, p i*(g i)^2 := by
  have H := blockPairing (fun i => Real.sqrt (p i)*f i)
    (fun i => Real.sqrt (p i)*g i)
  simp only [mul_pow, Real.sq_sqrt (hp _), mul_mul_mul_comm (Real.sqrt (p _))
    (f _) (Real.sqrt (p _)), Real.mul_self_sqrt (hp _)] at H
  simpa only [mul_assoc] using H

theorem replaceDensity (hf : 0 < f) (hg : 0 < g)
    (hu : 0 < u) (hv : 0 < v) (hw : 0 < w) (hz : 0 < z) (hr : 0 < r) :
    k / (u*v/(w*f*g)) = ((k*r/z)*w/(u*v))*(z*f*g/r) := by field_simp

theorem cutCost (h : p ≤ j+e+q) (he : e ≤ 0) : p ≤ j+q := by linarith

theorem minRoot (ha : 0 ≤ a) (hb : 0 ≤ b) : min a b ≤ Real.sqrt (a*b) := by
  apply (Real.le_sqrt (le_min ha hb) (mul_nonneg ha hb)).mpr
  rw [sq]
  exact mul_le_mul (min_le_left _ _) (min_le_right _ _) (le_min ha hb) ha

theorem highRatio (ha : 0 ≤ a)
    (hp : a ≤ b) (hq : a ≤ c/t) :
    a^2 ≤ b*c/t := by
  rw [sq, mul_div_assoc]
  exact mul_le_mul hp hq ha (ha.trans hp)

theorem reflectedPair (ha : 0 ≤ a) (hr : a^2 ≤ b)
    (hb : b ≤ 1-c+e) : 1-Real.sqrt (1-c+e) ≤ 1-a := by
  have hs : a ≤ Real.sqrt (1-c+e) :=
    (Real.le_sqrt ha (le_trans (sq_nonneg a) (hr.trans hb))).mpr (hr.trans hb)
  linarith

theorem simultaneous (h : a^2 ≤ b) (hi : b ≤ 1-p+e)
    (hp : p ≥ m) : a^2 ≤ 1-m+e := by linarith

theorem remoteThreshold (h : i > 2*m+6*a+t) (h₁ : -a ≤ x) (h₂ : -a ≤ y)
    (h₃ : z ≤ a) (h₄ : w ≤ a) (hi : i = j-x-y+z+w) :
    j > 2*m+2*a+t := by linarith

theorem remoteCharge (hi : i ≤ j+r) (hr : r ≤ 2*k)
    (hj : j ≤ a+b+q) : i ≤ a+b+q+2*k := by linarith

theorem openScore (hi : i-j = a+b-c-d) (ha : a ≤ h) (hb : b ≤ h)
    (hc : -t ≤ c) (hd : -t ≤ d) (hj : j ≤ m) :
    i ≤ m+2*h+2*t := by linarith

theorem openTail (hp : p ≤ 2*e+h*q) (hq : q ≤ w+2*g*u)
    (hh : 0 ≤ h) : p ≤ 2*e+h*(w+2*g*u) := by
  exact hp.trans (add_le_add_right (mul_le_mul_of_nonneg_left hq hh) _)

theorem compactExample (h : 1 ≤ c) (hc : c ≤ 1)
    (hb : 1 ≤ c^2-b^2) : b = 0 := by
  have hd : c = 1 := by linarith
  rw [hd] at hb
  nlinarith

end Hollow254
#print axioms Hollow254.layout
#print axioms Hollow254.heatMass
#print axioms Hollow254.blockGram
#print axioms Hollow254.blockPairing
#print axioms Hollow254.schurWitness
#print axioms Hollow254.positiveContraction
#print axioms Hollow254.productSpectra
#print axioms Hollow254.twoSides
#print axioms Hollow254.squareRank
#print axioms Hollow254.envelope
#print axioms Hollow254.sampleWeight
#print axioms Hollow254.squareError
#print axioms Hollow254.conditionalTV
#print axioms Hollow254.highMassSharp
#print axioms Hollow254.infoChain
#print axioms Hollow254.projectionBound
#print axioms Hollow254.rankTail
#print axioms Hollow254.rankCount
#print axioms Hollow254.squareRootLoss
#print axioms Hollow254.energyTail
#print axioms Hollow254.energyCost
#print axioms Hollow254.momentTail
#print axioms Hollow254.momentFront
#print axioms Hollow254.residualIdentity
#print axioms Hollow254.residualCost
#print axioms Hollow254.swapCancel
#print axioms Hollow254.fourSwaps
#print axioms Hollow254.entropyIdentity
#print axioms Hollow254.swapMean
#print axioms Hollow254.swapLower
#print axioms Hollow254.schurProbability
#print axioms Hollow254.replaceDensity
#print axioms Hollow254.cutCost
#print axioms Hollow254.minRoot
#print axioms Hollow254.highRatio
#print axioms Hollow254.reflectedPair
#print axioms Hollow254.simultaneous
#print axioms Hollow254.remoteThreshold
#print axioms Hollow254.remoteCharge
#print axioms Hollow254.openScore
#print axioms Hollow254.openTail
#print axioms Hollow254.compactExample
