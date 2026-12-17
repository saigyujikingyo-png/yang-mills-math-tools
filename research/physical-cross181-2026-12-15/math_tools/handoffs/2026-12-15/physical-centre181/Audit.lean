import Mathlib.Analysis.MeanInequalities
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Scalar and finite identities for the two annuli, the local masses and the
   support graph. The Wilson disintegrations are proved in the accompanying text. -/
noncomputable section
namespace Centre181
open Finset

theorem liftCounts :
    (2:ℕ)^3*2^3 = 64 ∧ (2:ℕ)^(2*(4-1))*(2*2^3)*(2*2^3) = 16384 ∧
    2*64 = (128:ℕ) ∧ 16*4*16 = (2:ℕ)^10 ∧ 16*16*256 = (2:ℕ)^16 ∧
    16*4*64 = (2:ℕ)^12 ∧ 16*16*16384 = (2:ℕ)^22 := by norm_num

theorem centreFlip {G : Type*} [AddCommGroup G] (a b c d : G) :
    ((a+d)-(b+d), (b+d)-(c+d)) = (a-b,b-c) := by simp

theorem finiteEnvelope {ι : Type*} (s : Finset ι) (p q w : ι → ℝ) (r : ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i)
    (h : ∀ i ∈ s, p i ≤ r*q i)
    (hq : 0 < ∑ i ∈ s, w i*q i) :
    (∑ i ∈ s, w i*p i)/(∑ i ∈ s, w i*q i) ≤ r := by
  rw [div_le_iff₀ hq, mul_sum]
  apply sum_le_sum
  intro i hi
  nlinarith [mul_le_mul_of_nonneg_left (h i hi) (hw i hi)]

theorem commonSideFactors (a b c d l r u v : ℝ)
    (hc : 0 < c) (hd : 0 < d) (hl : 0 < l) (hr : 0 < r)
    (hu : 0 < u) (hv : 0 < v) :
    ((l*a*r)*(u*b*v))/((l*c*v)*(u*d*r)) = a*b/(c*d) := by field_simp

-- The law after revealing U,V, expressed as a likelihood ratio.
theorem conditioning (j s t a b u v z : ℝ)
    (hs : 0 < s) (ht : 0 < t) (ha : 0 < a) (hb : 0 < b)
    (hu : 0 < u) (hv : 0 < v) (hz : 0 < z) :
    (j*a*b/z) / ((s*a*v/z)*(t*b*u/z)) = j/(s*t) * (z/(v*u)) := by
  field_simp

theorem liftFactor (j s t c h l r : ℝ)
    (hs : 0 < s) (ht : 0 < t) (hc : 0 < c) (hl : 0 < l) (hr : 0 < r) :
    (j*h/c)/((s*l/c)*(t*r/c)) = j/(s*t)*(h*c/(l*r)) := by
  field_simp

theorem splitFactor (c l r u v p q : ℝ)
    (hl : 0 < l) (hr : 0 < r) (hu : 0 < u) (hv : 0 < v) :
    c/(l*r) * ((p*q)/(v*u)) = (c/l * (p/v)) * (1/r * (q/u)) := by
  field_simp

theorem liftPenalty (x y z w : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (hz : 0 ≤ z) (hw : w ≤ 1) :
    x*(y*z*w) ≤ (x*y)*z := by
  have h := mul_le_mul_of_nonneg_left hw (mul_nonneg (mul_nonneg hx hy) hz)
  linarith

theorem marginalTilt {ι : Type*} (s : Finset ι) (p q : ι → ℝ)
    (hq : ∀ i ∈ s, 0 < q i) (hp : ∑ i ∈ s, p i = 1) :
    ∑ i ∈ s, q i * (p i / q i) = 1 := by
  refine Eq.trans (sum_congr rfl fun i hi => ?_) hp
  exact mul_div_cancel₀ _ (hq i hi).ne'

theorem halfMoment {ι : Type*} (s : Finset ι) (p a b z : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (ha : ∀ i ∈ s, 0 ≤ a i)
    (hb : ∀ i ∈ s, 0 ≤ b i) (hz : ∀ i ∈ s, 0 ≤ z i)
    (h : ∀ i ∈ s, z i ^ 2 ≤ a i * b i) :
    (∑ i ∈ s, p i * z i)^2 ≤ (∑ i ∈ s, p i*a i)*(∑ i ∈ s, p i*b i) := by
  have h₁ : ∀ i ∈ s, (Real.sqrt (p i*a i))^2 = p i*a i :=
    fun i hi => Real.sq_sqrt (mul_nonneg (hp i hi) (ha i hi))
  have h₂ : ∀ i ∈ s, (Real.sqrt (p i*b i))^2 = p i*b i :=
    fun i hi => Real.sq_sqrt (mul_nonneg (hp i hi) (hb i hi))
  have h₃ : ∑ i ∈ s, p i*z i ≤ ∑ i ∈ s, Real.sqrt (p i*a i)*Real.sqrt (p i*b i) := by
    apply sum_le_sum
    intro i hi
    apply le_of_sq_le_sq _ (by positivity)
    rw [mul_pow, mul_pow, h₁ i hi, h₂ i hi]
    nlinarith [mul_le_mul_of_nonneg_left (h i hi) (sq_nonneg (p i))]
  have h₄ := sum_mul_sq_le_sq_mul_sq s (fun i => Real.sqrt (p i*a i))
                                      (fun i => Real.sqrt (p i*b i))
  rw [sum_congr rfl h₁, sum_congr rfl h₂] at h₄
  exact (pow_le_pow_left₀ (sum_nonneg fun i hi => mul_nonneg (hp i hi) (hz i hi))
    h₃ 2).trans h₄

theorem quotientTail (z t k a : ℝ) (ht : 0 < t)
    (hz : 0 ≤ z) (h : t*z ≤ a) (hk : a^2 ≤ k) :
    t^2*z^2 ≤ k := by
  rw [← mul_pow]
  exact (pow_le_pow_left₀ (mul_nonneg ht.le hz) h 2).trans hk

theorem swapFactor (p q r s u v w x : ℝ)
    (hr : 0 < r) (hs : 0 < s) (hu : 0 < u) (hv : 0 < v)
    (hw : 0 < w) (hx : 0 < x) :
    ((p/(u*v))*(q/(w*x))) / ((r/(u*x))*(s/(w*v))) = p*q/(r*s) := by
  field_simp

theorem shellProduct (d a b v w c t l k : ℝ)
    (hw : 0 ≤ w) (ha : 0 ≤ a)
    (hc : 0 ≤ c) (ht : 0 ≤ t) (hd : 0 ≤ d)
    (hx : v ≤ t) (hy : w ≤ t) (he : d*(v*w) = a*b)
    (hl : l ≤ a*c*t^3) (hk : k ≤ b*c*t^3) (h0 : 0 ≤ k) :
    l*k ≤ d*c^2*t^8 := by
  calc
    _ ≤ a*c*t^3*(b*c*t^3) := mul_le_mul hl hk h0 (by positivity)
    _ = (a*b)*c^2*t^6 := by ring
    _ ≤ (d*(t*t))*c^2*t^6 := by
      rw [← he]
      exact mul_le_mul_of_nonneg_right
        (mul_le_mul_of_nonneg_right
          (mul_le_mul_of_nonneg_left (mul_le_mul hx hy hw ht) hd) (sq_nonneg c))
        (by positivity)
    _ = _ := by ring

theorem hellingerLoss (a b : ℝ) (hb : 2*b^2 ≤ a^2) :
    a^2 ≤ 12*(a-b)^2 := by
  nlinarith [sq_nonneg (3*a-4*b)]

theorem hiddenPosterior (p q y w x t b n : ℝ)
    (hx : 0 < x) (hw : 0 < w) (ht : 0 < t) (hn : 0 < n)
    (hp : 0 ≤ p) (hq : q*w ≤ 8/x) (hy : p*b ≤ q)
    (hz : 1 ≤ b*n*t) (h : 1/2 ≤ y) :
    x*w*p ≤ 16*n*t*y := by
  have g : x*(w*(p*b)) ≤ 8 := by
    have j := (mul_le_mul_of_nonneg_left hy hw.le).trans ((mul_comm w q).le.trans hq)
    nlinarith [(le_div_iff₀ hx).mp j]
  have k := mul_le_mul_of_nonneg_left hz (show 0 ≤ x*w*p by positivity)
  have e := (mul_pos hn ht).le
  nlinarith [mul_le_mul_of_nonneg_right g e, mul_le_mul_of_nonneg_left h e]

theorem massTest (m w r t : ℝ) (hm : m ≤ 2*w) (hr : 0 ≤ r)
    (ht : 0 < t) (h : 2*t*w*r ≤ 1) : t*r*m ≤ 1 := by
  nlinarith [mul_le_mul_of_nonneg_left hm (mul_nonneg ht.le hr)]

theorem doubleSampling {ι : Type*} (s : Finset ι) (p f : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (h : ∑ i ∈ s, p i = 1) :
    (∑ i ∈ s, p i*f i)^2 ≤ ∑ i ∈ s, p i*(f i)^2 := by
  let m := ∑ i ∈ s, p i*f i
  have v : 0 ≤ ∑ i ∈ s, p i*(f i-m)^2 :=
    sum_nonneg fun i hi => mul_nonneg (hp i hi) (sq_nonneg _)
  have e : (∑ i ∈ s, p i*(f i-m)^2) =
      (∑ i ∈ s, p i*(f i)^2) - 2*m*(∑ i ∈ s, p i*f i) + m^2*(∑ i ∈ s, p i) := by
    rw [mul_sum, mul_sum _ _ (m^2), ← sum_sub_distrib, ← sum_add_distrib]
    exact sum_congr rfl fun i _ => by ring
  rw [e, h] at v
  dsimp [m] at v
  linarith

theorem productTail (x ε r : ℝ) (hx : 0 ≤ x) (he : 0 < ε) (hr : 0 < r) :
    (if ε < x then (1:ℝ) else 0) ≤ (if x ≤ r then x/ε else 0) + x/r := by
  by_cases h : x ≤ r
  · rw [if_pos h]
    split_ifs with ht
    · exact (one_le_div he |>.2 ht.le).trans (le_add_of_nonneg_right (by positivity))
    · positivity
  · rw [if_neg h, zero_add]
    split_ifs
    · exact (one_le_div hr).2 (le_of_not_ge h)
    · positivity

theorem cliqueCollision {ι : Type*} (s : Finset ι) (p : ι → ℝ)
    (h : ∑ i ∈ s, p i = 1) :
    1 ≤ (s.card : ℝ) * ∑ i ∈ s, p i^2 := by
  have e := sum_mul_sq_le_sq_mul_sq s (fun _ => (1 : ℝ)) p
  simpa [h] using e

theorem mergeNonedge (x y a b c : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) :
    c+x*a+y*b ≤ max (c+(x+y)*a) (c+(x+y)*b) := by
  rcases le_total a b with h|h
  · apply le_max_of_le_right
    nlinarith [mul_le_mul_of_nonneg_left h hx]
  · apply le_max_of_le_left
    nlinarith [mul_le_mul_of_nonneg_left h hy]

theorem degreePacking {ι : Type*} (s : Finset ι) (p : ι → ℝ) (q w : ℝ)
    (hp : ∀ i ∈ s, q ≤ p i) (h : ∑ i ∈ s, p i ≤ w) :
    s.card*q ≤ w := by
  have e : (∑ _i ∈ s, q) ≤ ∑ i ∈ s, p i := sum_le_sum hp
  simpa using e.trans h

theorem supportLoss (q u d : ℝ) (hd : 1 ≤ d)
    (h : u*d ≥ q^2) (hq : q ≤ 1) : q/d ≤ u+(1-q) := by
  rw [div_le_iff₀ (by linarith : 0 < d)]
  nlinarith [mul_nonneg (sub_nonneg.mpr hd) (sub_nonneg.mpr hq), sq_nonneg (1-q)]

theorem tripleThreshold (b p g : ℝ) (hb : b ≤ 1/3) (h : 1/4+g ≤ p) :
    2*g/3 ≤ 2*p/3-b/2 := by linarith

theorem fourthThreshold (b p g : ℝ) (hb : b ≤ 1/6) (h : 1/4+g ≤ p) :
    g ≤ p-3*b/2 := by linarith

theorem countThreshold (k s x w : ℝ) (hs : 0 < s) (h : k*s ≤ x*w)
    (h' : x*w < 2*s) : k < 2 := by
  exact lt_of_mul_lt_mul_right (h.trans_lt h') hs.le

theorem labelPair (a b x : ℝ) : (x*a)*(x*b) = x^2*(a*b) := by ring

theorem thresholdCross (a b c d : ℝ) (h : b < a) (k : d < c) :
    d < a ∨ b < c := by
  by_contra! e
  linarith

theorem ownCap (x y : ℝ) (hx : 0 ≤ x) (h : x ≤ 1) :
    min (x*(1-y)) (y*(1-x)) ≤ x*(1-x) := by
  rcases le_total x y with h'|h'
  · exact min_le_of_left_le (mul_le_mul_of_nonneg_left (by linarith) hx)
  · exact min_le_of_right_le (mul_le_mul_of_nonneg_right h' (sub_nonneg.mpr h))

theorem minWeight (x y : ℝ) :
    2 * min (x*(1-y)) (y*(1-x)) = x+y-2*x*y-|x-y| := by
  rcases le_total x y with h|h
  · rw [min_eq_left (by linarith), abs_of_nonpos (sub_nonpos.mpr h)]
    ring
  · rw [min_eq_right (by linarith), abs_of_nonneg (sub_nonneg.mpr h)]
    ring

theorem crossCost (a b x y l r : ℝ)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (h : l+r-1 ≤ x+y) :
    min a b * (l+r-1) ≤ a*x+b*y := by
  have h₁ := mul_le_mul_of_nonneg_left h (le_min ha hb)
  have h₂ := mul_le_mul_of_nonneg_right (min_le_left a b) hx
  have h₃ := mul_le_mul_of_nonneg_right (min_le_right a b) hy
  nlinarith

theorem cdfGap (g t : ℝ) :
    (1-2*t)*(1-g) + g*(1-g) = (1-t)^2-(g-t)^2 := by ring

theorem gapCancellation (a b c d k : ℝ)
    (h : a ≥ b-2*c) (h' : d ≤ k-2*c) : d-a ≤ k-b := by linarith

theorem clippedLedger (x y a b c d l t : ℝ)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c) (hd : 0 ≤ d)
    (ht : x+y-a-b-c-d ≤ t) :
    min l x + min l y - a - b - c - d ≤ min (2*l) (max 0 t) := by
  apply le_min
  · linarith [min_le_left l x, min_le_left l y]
  · linarith [min_le_right l x, min_le_right l y, le_max_right (0:ℝ) t]

theorem orbitCauchy {ι : Type*} (s : Finset ι) (q d : ι → ℝ)
    (hd : ∀ i ∈ s, 0 < d i) :
    (∑ i ∈ s, q i)^2 ≤ (∑ i ∈ s, d i)*(∑ i ∈ s, (q i)^2/d i) := by
  have h := sum_mul_sq_le_sq_mul_sq s (fun i => Real.sqrt (d i))
                                         (fun i => q i / Real.sqrt (d i))
  have a : ∀ i ∈ s, Real.sqrt (d i) * (q i / Real.sqrt (d i)) = q i :=
    fun i hi => mul_div_cancel₀ _ (Real.sqrt_pos.2 (hd i hi)).ne'
  have b : ∀ i ∈ s, Real.sqrt (d i)^2 = d i :=
    fun i hi => Real.sq_sqrt (hd i hi).le
  have c : ∀ i ∈ s, (q i/Real.sqrt (d i))^2 = (q i)^2/d i := by
    intro i hi
    rw [div_pow, b i hi]
  rw [sum_congr rfl a, sum_congr rfl b, sum_congr rfl c] at h
  exact h

theorem orbitBudget (q d D : ℝ) (hq : 0 ≤ q) (h : q ≤ 1)
    (hd : 0 < d) (hD : d ≤ D) :
    q*(1-q) ≤ D * (q/d-q^2/d) := by
  rw [← sub_div, ← mul_div_assoc, le_div_iff₀ hd]
  nlinarith [mul_le_mul_of_nonneg_left hD (mul_nonneg hq (sub_nonneg.mpr h))]

theorem posteriorEvent {ι : Type*} (s : Finset ι) (p q : ι → ℝ) (z : ℝ)
    (h : ∀ i ∈ s, z*q i ≤ p i) (hp : ∑ i ∈ s, p i ≤ 1) :
    z*(∑ i ∈ s, q i) ≤ 1 := by
  rw [mul_sum]
  exact (sum_le_sum h).trans hp

theorem overlapRatio (r p q c : ℝ) (hr : 0 ≤ r) (hp : 0 < p) (hq : 0 < q)
    (h : p ≤ c*q) : r/q ≤ c*(r/p) := by
  rw [← mul_div_assoc, div_le_div_iff₀ hq hp]
  nlinarith [mul_le_mul_of_nonneg_left h hr]

theorem gapOfTwoWeights (a b u v : ℝ) :
    (a+b)*(a*u^2+b*v^2)-(a*u+b*v)^2 = a*b*(u-v)^2 := by ring

theorem conformalHeat (t : ℝ) :
    (1+3*t)*(1+3*t^3)-(1+3*t^2)^2 = 3*t*(1-t)^2 := by ring

theorem criticalCheck : (2:ℝ)-40*(1/20) = 0 ∧ (4/3:ℝ)^3 = 64/27 := by norm_num

end Centre181

#print axioms Centre181.liftCounts
#print axioms Centre181.centreFlip
#print axioms Centre181.finiteEnvelope
#print axioms Centre181.commonSideFactors
#print axioms Centre181.conditioning
#print axioms Centre181.liftFactor
#print axioms Centre181.splitFactor
#print axioms Centre181.liftPenalty
#print axioms Centre181.marginalTilt
#print axioms Centre181.halfMoment
#print axioms Centre181.quotientTail
#print axioms Centre181.swapFactor
#print axioms Centre181.shellProduct
#print axioms Centre181.hellingerLoss
#print axioms Centre181.hiddenPosterior
#print axioms Centre181.massTest
#print axioms Centre181.doubleSampling
#print axioms Centre181.productTail
#print axioms Centre181.cliqueCollision
#print axioms Centre181.mergeNonedge
#print axioms Centre181.degreePacking
#print axioms Centre181.supportLoss
#print axioms Centre181.tripleThreshold
#print axioms Centre181.fourthThreshold
#print axioms Centre181.countThreshold
#print axioms Centre181.labelPair
#print axioms Centre181.thresholdCross
#print axioms Centre181.ownCap
#print axioms Centre181.minWeight
#print axioms Centre181.crossCost
#print axioms Centre181.cdfGap
#print axioms Centre181.gapCancellation
#print axioms Centre181.clippedLedger
#print axioms Centre181.orbitCauchy
#print axioms Centre181.orbitBudget
#print axioms Centre181.posteriorEvent
#print axioms Centre181.overlapRatio
#print axioms Centre181.gapOfTwoWeights
#print axioms Centre181.conformalHeat
#print axioms Centre181.criticalCheck
