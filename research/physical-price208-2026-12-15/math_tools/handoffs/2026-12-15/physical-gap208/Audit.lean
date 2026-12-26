import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/- Finite scalar and kernel identities. The physical limits are not formalized. -/
noncomputable section
namespace Gap208
open Finset
variable {ι κ : Type*}

theorem twoPoint (u v a b : ℝ) (hu : 0 < u) (hv : 0 < v) :
    2 * (a*b) ≤ a^2/u * v + b^2/v * u := by
  field_simp
  nlinarith [sq_nonneg (a*v-b*u)]

theorem rowIdentity (u v a p : ℝ) (hu : 0 < u) (h : a*v = p*u) :
    a^2/u * v = p*a := by
  calc
    _ = a*(a*v)/u := by ring
    _ = p*a := by rw [h]; field_simp

theorem rowQuadratic (s : Finset ι) (p : ι → ι → ℝ) (v w μ : ι → ℝ)
    (hp : ∀ i ∈ s, ∀ j ∈ s, 0 ≤ p i j)
    (hs : ∀ i ∈ s, ∀ j ∈ s, p i j = p j i)
    (hv : ∀ i ∈ s, 0 < v i)
    (hr : ∀ i ∈ s, w i * (∑ j ∈ s, p i j * v j) = μ i * v i) :
    ∑ i ∈ s, ∑ j ∈ s, p i j * (w i*w j) ≤ ∑ i ∈ s, μ i * w i := by
  let F := fun (i j : ι) => (w i)^2 / v i * (p i j * v j)
  have hsum : (∑ i ∈ s, ∑ j ∈ s, F i j) = ∑ i ∈ s, μ i * w i := by
    apply sum_congr rfl
    intro i hi
    unfold F
    rw [← mul_sum]
    exact rowIdentity _ _ _ _ (hv i hi) (hr i hi)
  have ht : (∑ i ∈ s, ∑ j ∈ s, F j i) = ∑ i ∈ s, μ i * w i := by
    rw [sum_comm]
    exact hsum
  have h : (∑ i ∈ s, ∑ j ∈ s, 2 * (p i j * (w i*w j))) ≤
      ∑ i ∈ s, ∑ j ∈ s, (F i j + F j i) := by
    apply sum_le_sum
    intro i hi
    apply sum_le_sum
    intro j hj
    have h₁ := mul_le_mul_of_nonneg_left
      (twoPoint _ _ (w i) (w j) (hv i hi) (hv j hj)) (hp i hi j hj)
    unfold F
    rw [← hs i hi j hj]
    linarith
  simp_rw [← mul_sum, sum_add_distrib] at h
  linarith

theorem inverseMoment (s : Finset ι) (p : ι → ι → ℝ) (v w μ : ι → ℝ)
    (hp : ∀ i ∈ s, ∀ j ∈ s, 0 ≤ p i j)
    (hs : ∀ i ∈ s, ∀ j ∈ s, p i j = p j i)
    (hv : ∀ i ∈ s, 0 < v i)
    (hr : ∀ i ∈ s, w i * (∑ j ∈ s, p i j * v j) = μ i * v i)
    (hPSD : (∑ i ∈ s, μ i * w i)^2 ≤
      ∑ i ∈ s, ∑ j ∈ s, p i j * (w i*w j)) :
    ∑ i ∈ s, μ i * w i ≤ 1 := by
  have h := hPSD.trans (rowQuadratic s p v w μ hp hs hv hr)
  nlinarith

theorem inversePathStep (s : Finset ι) (w f : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hr : ∑ i ∈ s, w i ≤ 1)
    (hf : ∀ i ∈ s, f i ≤ 1) : ∑ i ∈ s, w i * f i ≤ 1 :=
  (sum_le_sum fun i hi => mul_le_of_le_one_right (hw i hi) (hf i hi)).trans hr

theorem reversibleStep (s : Finset ι) (p : ι → ι → ℝ) (w : ι → ℝ)
    (a : ℝ) (hm : ∀ i ∈ s, ∑ j ∈ s, p i j = w i)
    (hs : ∀ i ∈ s, ∀ j ∈ s, p i j = p j i)
    (hn : ∑ i ∈ s, w i = 1)
    (u : ι → ℝ) (hu : ∑ i ∈ s, w i*u i = a) :
    ∑ i ∈ s, ∑ j ∈ s, p i j*((u i-a)*(u j-a)) =
      (∑ i ∈ s, ∑ j ∈ s, p i j*(u i*u j)) - a^2 := by
  have h₀ : ∑ i ∈ s, ∑ j ∈ s, p i j = 1 := (sum_congr rfl hm).trans hn
  have h₁ : ∑ i ∈ s, ∑ j ∈ s, p i j * u i = a := by
    simp_rw [← sum_mul]
    exact (sum_congr rfl fun i hi => by rw [hm i hi]).trans hu
  have h₂ : ∑ i ∈ s, ∑ j ∈ s, p i j * u j = a := by
    rw [sum_comm]
    refine Eq.trans ?_ h₁
    apply sum_congr rfl
    intro i hi
    apply sum_congr rfl
    intro j hj
    rw [hs j hj i hi]
  have h₃ (i j : ι) : p i j*((u i-a)*(u j-a)) =
      p i j*(u i*u j) - p i j*u i*a - p i j*u j*a + p i j*a^2 := by ring
  have pull (f : ι → ι → ℝ) (c : ℝ) : (∑ i ∈ s, ∑ j ∈ s, f i j*c) =
      (∑ i ∈ s, ∑ j ∈ s, f i j)*c := by simp_rw [sum_mul]
  simp_rw [h₃, sum_add_distrib, sum_sub_distrib]
  rw [pull (fun i j => p i j*u i), pull (fun i j => p i j*u j), pull p, h₀, h₁, h₂]
  ring

theorem diagonalCap (s : Finset ι) (x y : ι → ℝ) :
    (∑ i ∈ s, x i*y i)^2 ≤ (∑ i ∈ s, x i^2)*(∑ i ∈ s, y i^2) :=
  sum_mul_sq_le_sq_mul_sq s x y

theorem twoGaps (a b c d : ℝ) :
    (a*b)*(c*d) = (a*d)*(b*c) := by ring

theorem conditionalFactor (h f q u v w x y : ℝ)
    (h₁ : f ≠ 0) (h₂ : q ≠ 0) (h₃ : x ≠ 0) (h₄ : y ≠ 0) :
    (h*q/(u*f))*(f/(q*x*y))*(x/v)*(y/w) = h/(u*v*w) := by field_simp

theorem conditionalOne (s : Finset ι) (p q : ι → ℝ)
    (hp : ∀ i ∈ s, 0 < p i) (hq : ∑ i ∈ s, q i = 1) :
    ∑ i ∈ s, p i*(q i / p i) = 1 := by
  refine Eq.trans (sum_congr rfl ?_) hq
  intro i hi
  have h := hp i hi
  field_simp

theorem anchorQuotient (p u r f a v : ℝ)
    (hp : 0 < p) (hf : 0 < f) (ha : 0 < a) (hv : 0 < v) :
    (p*u*r/f)/(p*a/v) = (r*(u/a))/(f/v) := by field_simp

theorem mixedRow (s : Finset ι) (t : Finset κ)
    (p : ι → ℝ) (r : ι → κ → ℝ)
    (hp : ∑ i ∈ s, p i = 1) (hr : ∀ i ∈ s, ∑ j ∈ t, r i j = 1) :
    ∑ j ∈ t, ∑ i ∈ s, p i * r i j = 1 := by
  rw [sum_comm]
  refine Eq.trans (sum_congr rfl ?_) hp
  intro i hi
  rw [← mul_sum, hr i hi, mul_one]

theorem normalizedPrediction (s : Finset ι) (v : ι → ℝ)
    (hp : 0 < ∑ i ∈ s, v i) : ∑ i ∈ s, v i / (∑ j ∈ s, v j) = 1 := by
  simp_rw [div_eq_mul_inv, ← sum_mul]
  exact mul_inv_cancel₀ hp.ne'

theorem predictorRegret (u v p q : ℝ) (hv : 0 < v) (hq : 0 < q) (hp : 0 < p) :
    (u/p)/((v/p)*(q/v)) = (u/v)/(q/v) := by field_simp

theorem backwardConditional (u v r : ℝ) (hu : 0 < u) (hv : 0 < v) :
    (u * v * r / u) / v = r := by field_simp

theorem skipMarkov (a b c d e : ℝ) (hc : 0 < c) (hd : 0 < d)
    (he : 0 < e) :
    (a/b)/(c/d) = (a/e)/(c/d) * (e/b) := by field_simp

theorem informationSplit (s : Finset ι) (a b : ι → ℝ) (c d : ℝ) :
    ∑ i ∈ s, (a i-b i) - (c-d) =
    (∑ i ∈ s, a i - c) - (∑ i ∈ s, b i - d) := by
  rw [sum_sub_distrib]
  ring

theorem productDifference (a b c d e f u : ℝ)
    (h : u = a+b+c-d+e-f) : a-u = d+f-b-c-e := by linarith

theorem klConditional (u v a b : ℝ) :
    (u-v)-((u-a)-(v-b)) = a-b := by ring

theorem averageBound (s : Finset ι) (x : ι → ℝ) (a : ℝ)
    (hx : ∀ i ∈ s, a ≤ x i) :
    (s.card : ℝ)*a ≤ ∑ i ∈ s, x i := by
  simpa using (sum_le_sum hx)

theorem selectedCount (e b k : ℕ) (he : e = b + k) (hb : b ≤ k) :
    e ≤ 2*k := by omega

theorem coefficient (k b : ℝ) (hk : 1 ≤ k) (hb : b ≤ k) :
    2*k + 2*b + k + (k+1) + 1 ≤ 8*k := by linarith

theorem totalBudget (k b : ℝ) :
    2*k+2*b+k+(k+1)+1 = 4*k+2*b+2 := by ring

theorem costLower (a b c d e f g : ℝ)
    (h : a + b + c = d + e + f + g) (hb : b ≤ 0) (hc : c ≤ 0)
    (hf : 0 ≤ f) (hg : 0 ≤ g) : d + e ≤ a := by linarith

theorem euclideanLoss (x w y : ℝ) (hw : 0 < w) (hy : 0 < y) :
    (x/w) / y = x/(w*y) := by field_simp

theorem reportProbability (s : Finset ι) (p r : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hr : ∀ i ∈ s, r i ≤ 1)
    (hm : ∑ i ∈ s, p i = 1) :
    ∑ i ∈ s, p i * r i ≤ 1 :=
  (sum_le_sum fun i hi => mul_le_of_le_one_right (hp i hi) (hr i hi)).trans hm.le

theorem lowReport (t i h z : ℝ) (ht : 0 < t)
    (h₁ : t*z ≤ i + h) :
    z ≤ (i+h)/t := (le_div_iff₀ ht).mpr (by linarith)

theorem mixedFloor (r s e : ℝ) (hr : 0 ≤ r)
    (he : e ≤ 1) : e*s ≤ (1-e)*r + e*s := by
  nlinarith [mul_nonneg (sub_nonneg.mpr he) hr]

theorem markerTail (x y w e : ℝ)
    (h₁ : x^2 ≤ e*w) (h₂ : y ≤ 1) :
    x^2*y ≤ e*w := (mul_le_of_le_one_right (sq_nonneg x) h₂).trans h₁

theorem supportCost (x y z : ℝ) (hy : 0 < y) (h : x ≤ y*z) :
    x/y ≤ z := (div_le_iff₀ hy).mpr (by linarith)

theorem fourLikelihoods (a b c d s : ℝ)
    (ha : -s ≤ a) (hb : -s ≤ b) (hc : c ≤ s) (hd : d ≤ s) :
    -4*s ≤ a+b-c-d := by linarith

theorem posteriorTail (u v s t : ℝ) (ht : t ≤ u)
    (hv : v ≥ s) : u+v ≥ t+s := by linarith

theorem binaryCenter (a : ℝ) : a/3+2*(-a/2)/3 = 0 := by ring

theorem binaryThird (a : ℝ) :
    a^3/3+2*(-a/2)^3/3 = a^3/4 := by ring

theorem binaryPenalty (b : ℝ) (hb : 0 < b) :
    (1+b)*(1-b) < 1 := by nlinarith

theorem xorCount (n a k : ℕ) (ha : 1 ≤ a) (hk : k+a = n+1) :
    k + (a-1) = n := by omega

/- Arc powers, lower cutoff for the path and strong convexity of the edge potential. -/
theorem spectralRight (s : Finset ι) (c r : ι → ℝ)
    (hc : ∑ i ∈ s, (c i)^2 = 1) (hr : ∑ i ∈ s, (r i)^2 = 1) :
    (∑ i ∈ s, c i*r i)^2 ≤ 1 := by
  have h := diagonalCap s c r
  rwa [hc, hr, one_mul] at h

theorem arcGood (s : Finset ι) (a : ι → ℝ) (b : ℝ)
    (hb : 0 ≤ b) (ha : ∀ i ∈ s, b ≤ a i) :
    b^s.card ≤ ∏ i ∈ s, a i := by
  have h := prod_le_prod (fun i (_ : i ∈ s) => hb) ha
  simpa using h

theorem arcTail (a b c : ℝ) (ha : 0 < a)
    (hc : c ≤ a*b) (hh : a < c/2) : 2 < b := by
  apply lt_of_mul_lt_mul_left _ ha.le
  linarith

theorem spectralCut (a b c m : ℝ) (ha : 0 < a) (hb : a ≤ b)
    (hc : 0 ≤ c) (hm : m*b ≤ c) : m ≤ c/a := by
  by_cases h : m ≤ 0
  · exact h.trans (div_nonneg hc ha.le)
  · have u : 0 ≤ m := le_of_not_ge h
    exact (le_div_iff₀ ha).mpr ((mul_le_mul_of_nonneg_left hb u).trans hm)

theorem sharedSquare (s : Finset ι) (p f : ι → ℝ) :
    0 ≤ ∑ i ∈ s, ∑ j ∈ s, (p i*f i)*(p j*f j) := by
  have h := sq_nonneg (∑ i ∈ s, p i*f i)
  rw [sq, sum_mul] at h
  simp_rw [mul_sum] at h
  exact h

theorem strongEdge (a b c d : ℝ) (hc : 0 < c)
    (hd : 0 < d) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (h : d*c*a^2 ≤ d*a*b) : a ≤ b/c := by
  apply (le_div_iff₀ hc).mpr
  rcases ha.eq_or_lt with h₁ | h₁
  · rw [← h₁, zero_mul]
    exact hb
  apply le_of_mul_le_mul_left _ (mul_pos hd h₁)
  linarith

theorem jointReport (u a b c d e : ℝ) (h : u = a+b-c)
    (h₁ : b+d = e) : u-e = a-c-d := by linarith

theorem twoTailCost (k : ℝ) :
    (k+1)+k+1 = 2*(k+1) := by ring


/- The two orientations, sampled with a common reflection boundary. -/
theorem mirrorSquare (s : Finset ι) (p f : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hn : ∑ i ∈ s, p i = 1) :
    (∑ i ∈ s, p i*f i)^2 ≤ ∑ i ∈ s, p i*(f i)^2 := by
  let a := ∑ i ∈ s, p i*f i
  have h := sum_nonneg (s:=s) fun i hi =>
    mul_nonneg (hp i hi) (sq_nonneg (f i-a))
  have hex (i : ι) : p i*(f i-a)^2 =
      p i*(f i)^2-(p i*f i)*(2*a)+p i*a^2 := by ring
  simp_rw [hex, sum_add_distrib, sum_sub_distrib, ← sum_mul, hn] at h
  change a^2 ≤ _
  change 0 ≤ _ - a * (2*a) + 1*a^2 at h
  linarith

theorem splitSides (a b c d u v x y : ℝ) :
    (a+u)+(b+v)-(c+x)-(d+y) = (a+b-c-d)+(u+v-x-y) := by ring

theorem clampRatio (x a b u v : ℝ)
    (ha : 0 < a) (hb : 0 < b) (hu : 0 < u) (hv : 0 < v) :
    (x/(u*v))^2*((a*u^2)*(b*v^2)) = x^2*(a*b) := by field_simp

theorem externalBound (x y z b : ℝ) (hx : x ≤ b)
    (hy : y ≤ z) : x+y-z ≤ b := by linarith

theorem chargedCircle (a b c d k m : ℝ) (hk : 0 ≤ k)
    (h₁ : b-c ≤ d) (h₂ : k*d ≤ a+2*m*k*c) :
    k*b-k*(2*m+1)*c ≤ a := by
  linarith [mul_le_mul_of_nonneg_left h₁ hk]

theorem relativeSkip (a b c d e f : ℝ) (h : a-b = c-d-e) :
    f-a = (f-b)-c+d+e := by linarith

theorem shoulderChain (i j p q : ℝ) (h₁ : i-p = j)
    (w : ℝ) (h₂ : j-q = w) : i-w = p+q := by linarith

#print axioms twoPoint
#print axioms rowIdentity
#print axioms rowQuadratic
#print axioms inverseMoment
#print axioms inversePathStep
#print axioms reversibleStep
#print axioms diagonalCap
#print axioms twoGaps
#print axioms conditionalFactor
#print axioms conditionalOne
#print axioms anchorQuotient
#print axioms mixedRow
#print axioms normalizedPrediction
#print axioms predictorRegret
#print axioms backwardConditional
#print axioms skipMarkov
#print axioms informationSplit
#print axioms productDifference
#print axioms klConditional
#print axioms averageBound
#print axioms selectedCount
#print axioms coefficient
#print axioms totalBudget
#print axioms costLower
#print axioms euclideanLoss
#print axioms reportProbability
#print axioms lowReport
#print axioms mixedFloor
#print axioms markerTail
#print axioms supportCost
#print axioms fourLikelihoods
#print axioms posteriorTail
#print axioms binaryCenter
#print axioms binaryThird
#print axioms binaryPenalty
#print axioms xorCount
#print axioms spectralRight
#print axioms arcGood
#print axioms arcTail
#print axioms spectralCut
#print axioms sharedSquare
#print axioms strongEdge
#print axioms jointReport
#print axioms twoTailCost
#print axioms mirrorSquare
#print axioms splitSides
#print axioms clampRatio
#print axioms externalBound
#print axioms chargedCircle
#print axioms relativeSkip
#print axioms shoulderChain

end Gap208
