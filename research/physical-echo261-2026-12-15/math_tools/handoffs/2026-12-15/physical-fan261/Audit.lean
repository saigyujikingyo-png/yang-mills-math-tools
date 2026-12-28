import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! FAN. Finite inequalities used in the paper. No assertions about the
    continuum limit or about the unconditional validity of B = C. -/

noncomputable section
namespace Fan261
open Finset
variable {ι κ τ : Type*}
variable {s t a b c d x y z u w p h r f g m n e δ : ℝ}

section Cap

theorem classify (hu : 2*u ≤ |a-b|) (x : ℝ) :
    u ≤ a-x ∨ u ≤ x-a ∨ u ≤ b-x ∨ u ≤ x-b := by
  rcases le_abs.mp hu with ha | hb
  · by_cases h : u ≤ a-x
    · exact Or.inl h
    · exact Or.inr (Or.inr (Or.inr (by linarith)))
  · by_cases h : u ≤ b-x
    · exact Or.inr (Or.inr (Or.inl h))
    · exact Or.inr (Or.inl (by linarith))

theorem residualCost (hs : 0 ≤ s) (h₁ : s-t ≤ x) (h₂ : s-t ≤ y)
    (h₃ : z ≤ s^2+e) :
    z-s*x-s*y+s^2 ≤ e+2*s*t := by
  nlinarith [mul_le_mul_of_nonneg_left h₁ hs, mul_le_mul_of_nonneg_left h₂ hs]

theorem residualCross (h₁ : u ≤ m-x) (h₂ : m-e ≤ y) :
    u-e ≤ y-x := by linarith

theorem capContradiction (hu : 0 < u) (hv : u ≤ 1) (hb : 0 < b)
    (hs : s ≤ 1) (hw : 128*w < u^2*b)
    (ha : a ≤ (u^2/128 + 2*s*(u^2/256))*b + 2*w)
    (hx : (u-u^2/128)*b - 2*w ≤ x) (hc : x^2 ≤ a*b) :
    False := by
  have hu2 : u^2*b ≤ u*b := mul_le_mul_of_nonneg_right (by nlinarith) hb.le
  have hs2 : s*(u^2*b) ≤ u^2*b := mul_le_of_le_one_left (by positivity) hs
  have ha' : a ≤ u^2*b/32 := by linarith
  have hx' : u*b/2 ≤ x := by linarith [mul_pos hu hb]
  have he : (u*b/2)^2 ≤ x^2 := by
    exact pow_le_pow_left₀ (by positivity) hx' 2
  have ht := mul_le_mul_of_nonneg_right ha' hb.le
  nlinarith [show 0 < u^2*b^2 by positivity]

/-- The event probability, not only the simultaneous hit, is small. -/
theorem capBound (hu : 0 < u) (hv : u ≤ 1) (hs : s ≤ 1)
    (hp : p^2 ≤ b) (hw : 0 ≤ w)
    (ha : a ≤ (u^2/128 + 2*s*(u^2/256))*b + 2*w)
    (hx : (u-u^2/128)*b - 2*w ≤ x) (hc : x^2 ≤ a*b) :
    u^2 * p^2 ≤ 128*w := by
  apply le_trans (mul_le_mul_of_nonneg_left hp (sq_nonneg u))
  by_contra! hf
  have hb : 0 < b := by
    by_contra! h
    have := mul_nonpos_of_nonneg_of_nonpos (sq_nonneg u) h
    linarith
  exact capContradiction hu hv hb hs hf ha hx hc

theorem antiProjection (hs : 0 < s) (ht : 0 < t) (hts : t < s)
    (hm : 0 < m) (hl : 0 ≤ n) (hl' : n ≤ m*s)
    (he : m*(s^2-s*t/2) ≤ n*x) :
    s-t ≤ x := by
  by_contra! h
  have h₁ := mul_le_mul_of_nonneg_left h.le hl
  have h₂ := mul_le_mul_of_nonneg_right hl' (sub_nonneg.mpr hts.le)
  linarith [show 0 < m*s*t by positivity]

theorem meanDirection (hs : 0 < s) (hm : 0 < m) (hn : m*s < n)
    (hx : n^2 ≤ m*x) : s*n < x := by
  have hn' : 0 < n := lt_trans (mul_pos hm hs) hn
  apply lt_of_mul_lt_mul_left _ hm.le
  nlinarith [mul_lt_mul_of_pos_right hn hn']

theorem leaveOneOut (ht : 0 < t) (hs : s ≤ 1) (hst : t ≤ s)
    (hl : 2 < m*s*t) (hm : m*s < n) (hk : z ≤ n+1)
    (hy : y ≤ 1) (hx : s*n < x) :
    (s-t)*z < x-y := by
  have h₁ := mul_le_mul_of_nonneg_left hk (sub_nonneg.mpr hst)
  have h₂ := mul_lt_mul_of_pos_right hm ht
  linarith

theorem thresholdHigh (hx : c-r/4 ≤ x) (hy : x-r/4 ≤ y) :
    c-r/2 ≤ y := by linarith

theorem thresholdLow (hr : 0 < r) (hx : x < c-r) (hy : y ≤ x+r/4) :
    y < c-r/2 := by linarith

end Cap

section FiniteTransfer
variable [Fintype ι] [Fintype κ] [Fintype τ]

theorem squareDomination (A K : ι → κ → ℝ)
    (hk : ∀ i j, 0 ≤ K i j) (ha : ∀ i j, K i j ≤ A i j) :
    (∑ i, ∑ j, (K i j)^2) ≤ ∑ i, ∑ j, A i j * K i j := by
  apply sum_le_sum
  intro i _
  apply sum_le_sum
  intro j _
  rw [sq]
  exact mul_le_mul_of_nonneg_right (ha i j) (hk i j)

theorem splitKernel (A K P : ι → κ → ℝ) :
    (∑ i, ∑ j, A i j * K i j) =
    (∑ i, ∑ j, P i j * K i j) +
    (∑ i, ∑ j, (A i j-P i j) * K i j) := by
  rw [← sum_add_distrib]
  apply sum_congr rfl
  intro i _
  rw [← sum_add_distrib]
  apply sum_congr rfl
  intro j _
  ring

theorem sumDistance (f g : ι → ℝ) (a : ℝ)
    (h : ∀ i, |f i - g i| ≤ a) :
    |∑ i, f i - ∑ i, g i| ≤ Fintype.card ι * a := by
  rw [← sum_sub_distrib]
  apply le_trans (abs_sum_le_sum_abs _ _)
  simpa using (sum_le_sum (s := univ) (g := fun _ : ι => a) (fun i _ => h i))

/-- For a finite conditional channel the exponential likelihood ratio
    in FAN16 has mean at most one, including null atoms. -/
theorem likelihoodBound (p q : ι → ℝ)
    (hq : ∀ i, 0 ≤ q i) (h : ∑ i, q i = 1) :
    ∑ i, p i * (q i / p i) ≤ 1 := by
  apply le_trans _ h.le
  apply sum_le_sum
  intro i _
  by_cases hi : p i = 0
  · simpa [hi] using hq i
  · rw [mul_div_cancel₀ _ hi]

theorem likelihoodLoss (h : x ≤ a+d) (h₁ : a ≤ b+c)
    (h₂ : b ≤ g) (h₃ : c ≤ g) (h₄ : d ≤ 2*w) :
    x ≤ 2*g + 2*w := by linarith

/-- Finite Cauchy inequality from the identity for the Gram determinant. -/
theorem finiteCS (f g : ι → ℝ) :
    (∑ i, f i * g i)^2 ≤ (∑ i, f i ^ 2) * (∑ i, g i ^ 2) := by
  have h : 0 ≤ ∑ i, ∑ j, (f i * g j - f j * g i)^2 :=
    sum_nonneg (fun i _ => sum_nonneg (fun j _ => sq_nonneg _))
  have he : (∑ i, ∑ j, (f i * g j - f j * g i)^2) =
      2 * ((∑ i, f i ^ 2) * (∑ i, g i ^ 2) - (∑ i, f i*g i)^2) := by
    have hsub (i j : ι) :
        (f i * g j - f j * g i)^2 =
        f i^2*g j^2 + f j^2*g i^2 - 2*(f i*g i)*(f j*g j) := by ring
    simp_rw [hsub, sum_sub_distrib, sum_add_distrib]
    simp_rw [← mul_sum, ← sum_mul, ← mul_sum]
    ring
  rw [he] at h
  linarith

omit [Fintype ι] in
theorem tensorChannelTail (A : ι → κ → ℝ) (D : κ → τ → ℝ)
    (hc : ∀ v : κ → ℝ, (∑ j, (∑ z, v z * D z j)^2) ≤ ∑ z, (v z)^2)
    (s : Finset ι) :
    (∑ i ∈ s, ∑ j, (∑ z, A i z * D z j)^2) ≤ ∑ i ∈ s, ∑ z, (A i z)^2 := by
  exact sum_le_sum (fun i _ => hc (A i))

theorem signedRankMass (M : ι → κ → ℝ) (u : ι → ℝ) (v : κ → ℝ)
    (k : ℝ) (h : ∀ i j, |M i j| ≤ k*u i*v j) :
    (∑ i, ∑ j, |M i j|) ≤ k * (∑ i, u i) * (∑ j, v j) := by
  apply le_trans (sum_le_sum (fun i _ => sum_le_sum (fun j _ => h i j)))
  simp_rw [← mul_sum, ← sum_mul, ← mul_sum]
  exact le_rfl

theorem massDefect (h : p ≤ x + 3*e) (h₁ : x-y ≤ d) (h₂ : y ≤ e) :
    p-4*e ≤ d := by linarith

end FiniteTransfer

section TraceTail
theorem meshRecovery (h : x ≤ a + 2*b) (h₁ : b ≤ a + c) (h₂ : c ≤ d) :
    x ≤ 3*a+2*d := by linarith

theorem supportEnvelope (h : x^2 ≤ 4*a^2*y) (ha : 0 < a) :
    x ≤ a + a*y := by
  have hg : 0 ≤ (x-2*a)^2 := sq_nonneg _
  apply le_of_mul_le_mul_left _ (show 0 < 4*a by positivity)
  linarith

theorem squareTerm (hd : 0 ≤ δ) (hx : δ ≤ 6*x) (ha : x^2 ≤ r*(y+z)) :
    δ^2 ≤ 36*r*(y+z) := by
  have h := pow_le_pow_left₀ hd hx 2
  linarith

theorem traceTailLower (hr : 0 < r)
    (h : δ^2 ≤ 36*r*(y+z)) (hg : 72*r*z ≤ δ^2) (hy : y^2 ≤ t) :
    δ^4 ≤ 4*6^4*r^2*t := by
  have h₁ : δ^2 ≤ 72*r*y := by linarith
  have h₂ := pow_le_pow_left₀ (sq_nonneg δ) h₁ 2
  have h₃ := mul_le_mul_of_nonneg_left hy (show 0 ≤ 5184*r^2 by positivity)
  linarith

theorem fourthMomentLoss (hδ : 0 ≤ δ) (hx : δ ≤ 6*x) (ha : x^2 ≤ r*(y+z))
    (hr : 0 < r) (hg : 72*r*z ≤ δ^2) (hy : y^2 ≤ t) :
    δ^4 ≤ 4*6^4*r^2*t :=
  traceTailLower hr (squareTerm hδ hx ha) hg hy

theorem diffuseTrace (hn : 0 < n) :
    n * (1/n) = 1 ∧ n * (1/n)^2 = 1/n := by
  constructor
  · exact mul_one_div_cancel hn.ne'
  · rw [sq, ← mul_assoc, mul_one_div_cancel hn.ne', one_mul]

end TraceTail
section Growth

theorem wallMaximum (h : a ≤ b + e) :
    max a b ≤ b + |e| := by
  exact max_le (h.trans (by linarith [le_abs_self e])) (by linarith [abs_nonneg e])

theorem heatEntry (hx : 0 ≤ x) (hy : 0 ≤ y) (hu : u ≤ x^2)
    (hv : w ≤ y^2) (hw : 0 ≤ w) (hz : z^2 ≤ u*w) :
    z ≤ x*y := by
  have h := mul_le_mul hu hv hw (sq_nonneg x)
  by_contra! hg
  have ht := mul_self_lt_mul_self (mul_nonneg hx hy) hg
  nlinarith

theorem dominationPower (hA : 0 ≤ a) (hB : a ≤ b) (n : ℕ) :
    a^n ≤ b^n := pow_le_pow_left₀ hA hB n

theorem conditionedProduct (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hP : 0 < p) (hQ : 0 < r) (hf : a ≤ c*f) (hg : b ≤ c*g)
    (hy : r ≤ d*p) :
    a*b/p ≤ (c^2*d)*(f*g/r) := by
  have h₁ := mul_le_mul hf hg hb (ha.trans hf)
  have h₂ := mul_le_mul_of_nonneg_right hy (mul_nonneg ha hb)
  have h₃ := mul_le_mul_of_nonneg_left h₁ ((hQ.le.trans hy))
  rw [← mul_div_assoc, div_le_div_iff₀ hP hQ]
  linarith

theorem entryComparison (h : |a-b| ≤ x) (h' : |b-c| ≤ y) :
    |a-c| ≤ x+y := by
  rw [show a-c = a-b+(b-c) by ring]
  exact (abs_add_le _ _).trans (add_le_add h h')

theorem posteriorMixture [Fintype ι] (f g p q : ι → ℝ)
    (hf : ∀ i, 0 ≤ f i) (hg : ∀ i, 0 ≤ g i)
    (hq : ∀ i, 0 ≤ q i)
    (hp' : ∀ i, p i ≤ 1) (hq' : ∀ i, q i ≤ 1) :
    (∑ i, p i*f i) * (∑ i, q i*g i) ≤ ∑ i, ∑ j, f i*g j := by
  simp_rw [← mul_sum, ← sum_mul]
  apply mul_le_mul
  · exact sum_le_sum (fun i _ => mul_le_of_le_one_left (hf i) (hp' i))
  · exact sum_le_sum (fun i _ => mul_le_of_le_one_left (hg i) (hq' i))
  · exact sum_nonneg (fun i _ => mul_nonneg (hq i) (hg i))
  · exact sum_nonneg (fun i _ => hf i)

theorem selectColumn (h : δ ≤ 3*(a+b)) :
    δ/6 ≤ a ∨ δ/6 ≤ b := by
  by_cases h' : δ/6 ≤ a
  · exact Or.inl h'
  · exact Or.inr (by linarith)

theorem traceGrowth (ha : 0 ≤ a) (ht : 0 ≤ t) (hb : a/2 ≤ b)
    (h : b^2 ≤ t*p) (hp : p ≤ c*x) : a^2 ≤ 4*t*c*x := by
  have h₁ := pow_le_pow_left₀ (show 0 ≤ a/2 by positivity) hb 2
  have h₂ := mul_le_mul_of_nonneg_left hp ht
  linarith

end Growth

#print axioms classify
#print axioms residualCost
#print axioms residualCross
#print axioms capContradiction
#print axioms capBound
#print axioms antiProjection
#print axioms meanDirection
#print axioms leaveOneOut
#print axioms thresholdHigh
#print axioms thresholdLow
#print axioms squareDomination
#print axioms splitKernel
#print axioms sumDistance
#print axioms likelihoodBound
#print axioms likelihoodLoss
#print axioms finiteCS
#print axioms tensorChannelTail
#print axioms signedRankMass
#print axioms massDefect
#print axioms meshRecovery
#print axioms supportEnvelope
#print axioms squareTerm
#print axioms traceTailLower
#print axioms fourthMomentLoss
#print axioms diffuseTrace
#print axioms wallMaximum
#print axioms heatEntry
#print axioms dominationPower
#print axioms conditionedProduct
#print axioms entryComparison
#print axioms posteriorMixture
#print axioms selectColumn
#print axioms traceGrowth

end Fan261
