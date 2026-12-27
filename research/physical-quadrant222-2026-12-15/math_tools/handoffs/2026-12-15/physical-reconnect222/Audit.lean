import Mathlib.Analysis.MeanInequalities
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite identities for the hidden path, first-hit estimate, two-copy law,
   disjoint subtrees and the Wilson terminal proposal. -/
noncomputable section
namespace Reconnect222
open Finset
variable {ι κ : Type*}

section Tree

theorem posteriorTilt (s : Finset ι) (p f : ι → ℝ)
    (h : 0 < ∑ i ∈ s, p i * f i) :
    (∑ i ∈ s, (p i * f i) / (∑ j ∈ s, p j * f j)) = 1 := by
  rw [← Finset.sum_div, div_self h.ne']

theorem weightedIncrement (w m : ℝ) (hm : 0 < m) :
    (w / m) * (m - 1) = w - w / m := by
  field_simp

theorem telescopes (n : ℕ) (w : ℕ → ℝ) :
    (∑ j ∈ range n, (w j - w (j+1))) + w n = w 0 := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [sum_range_succ]
    linarith

theorem branchMass (w m : ℝ) (hw : 0 ≤ w) (hm : 1 ≤ m) :
    0 ≤ w - w / m := by
  exact sub_nonneg.mpr (div_le_self hw hm)

theorem splitCost (w z l v : ℝ) :
    (w-z)*l + v = w*l + (v-z*l) := by ring

theorem subtreeIncrement (w r z : ℝ) (hw : 0 < w) :
    w * (r / w + z / w) = r + z := by field_simp

theorem lexTriangle (s : Finset ι) [LinearOrder ι] (b : ι → ι → ℝ)
    (hs : ∀ i j, b i j = b j i) (hp : ∀ i, 0 ≤ b i i) :
    (∑ i ∈ s, ∑ j ∈ s, b i j) ≤
      2 * ∑ i ∈ s, ∑ j ∈ s, if i ≤ j then b i j else 0 := by
  have he : (∑ i ∈ s, ∑ j ∈ s, if j ≤ i then b j i else 0) =
      ∑ i ∈ s, ∑ j ∈ s, if i ≤ j then b i j else 0 := by
    rw [sum_comm]
  rw [two_mul, ← he, he]
  nth_rw 2 [← he]
  rw [← sum_add_distrib]
  apply sum_le_sum
  intro i _
  rw [← sum_add_distrib]
  apply sum_le_sum
  intro j _
  rcases lt_trichotomy i j with hij | hij | hij
  · simp [hij.le, not_le.mpr hij]
  · subst j
    simpa using hp i
  · simp [hij.le, not_le.mpr hij, hs j i]

theorem lexPrefix (s : Finset ι) (X Y : ι → ℝ) [LinearOrder ι]
    (hn : ∀ j ∈ s, 0 ≤ Y j)
    (hs : ∀ j ∈ s, (∑ i ∈ s, if i ≤ j then X i else 0) ≤ 1) :
    (∑ i ∈ s, ∑ j ∈ s, if i ≤ j then X i * Y j else 0) ≤
      ∑ j ∈ s, Y j := by
  rw [sum_comm]
  apply sum_le_sum
  intro j hj
  have h := mul_le_mul_of_nonneg_right (hs j hj) (hn j hj)
  simpa only [sum_mul, ite_mul, zero_mul, one_mul] using h

theorem lexEnergy (q p triangle : ℝ)
    (h : q ≤ 2 * triangle) (hp : triangle ≤ p) : q ≤ 2*p := by linarith

theorem priorityJensen (s : Finset ι) (q v : ι → ℝ)
    (h : ∀ i ∈ s, 0 ≤ q i) (hu : ∑ i ∈ s, q i = 1) :
    (∑ i ∈ s, q i * v i)^2 ≤ ∑ i ∈ s, q i * (v i)^2 := by
  let a := ∑ i ∈ s, q i * v i
  have he : (∑ i ∈ s, q i * (v i - a)^2) =
      (∑ i ∈ s, q i * (v i)^2) - a^2 := by
    have h1 : ∀ i, q i * (v i - a)^2 =
        q i * (v i)^2 - 2*a*(q i*v i) + a^2*q i := by intro i; ring
    simp_rw [h1]
    rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, ← mul_sum, hu]
    change _ - 2*a*a + _ = _
    ring
  have h0 : 0 ≤ ∑ i ∈ s, q i * (v i - a)^2 :=
    sum_nonneg (fun i hi => mul_nonneg (h i hi) (sq_nonneg _))
  rw [he] at h0
  exact sub_nonneg.mp h0

theorem capStep (a b T : ℝ) :
    min (a + b) T - min a T + min a T = min (a+b) T := by ring

theorem capBudget (w z r : ℝ) (hw : 0 ≤ w) (hr : 0 ≤ r) (h : r ≤ 1) :
    w*(z*r)^2 ≤ w*z*(z*r) := by
  have h0 := mul_nonneg (mul_nonneg (mul_nonneg hw (sq_nonneg z)) hr) (sub_nonneg.mpr h)
  linarith

theorem chargeDual (x y t : ℝ) : 2*t*(x*y) ≤ t^2*x^2+y^2 := by
  nlinarith [sq_nonneg (t*x-y)]

theorem energyCauchy (x y z : ℝ) (hx : 0 ≤ x)
    (h : ∀ t : ℝ, 2*t*y ≤ t^2*x+z) : y^2 ≤ x*z := by
  rcases hx.eq_or_lt with hx|hx
  · subst x
    by_cases hy : y = 0
    · simp [hy]
    have h1 := h ((z+1)/(2*y))
    rw [mul_comm 2, mul_assoc, mul_comm 2 y, div_mul_cancel₀ _ (mul_ne_zero hy two_ne_zero)] at h1
    linarith
  · have h1 := h (y/x)
    field_simp at h1
    nlinarith

theorem hittingBound (p T q z : ℝ) (hp : 0 ≤ p) (ht : 0 < T)
    (hq : q ≤ 2*p) (hz : 0 ≤ z) (hz' : z ≤ T)
    (hc : (T*p)^2 ≤ q*z) : T*p ≤ 2 := by
  have hk := mul_le_mul hq hz' hz (by positivity)
  have hs : 0 ≤ T*p := mul_nonneg ht.le hp
  by_contra! h
  nlinarith [mul_pos (sub_pos.mpr h) (show 0 < T*p by linarith)]

theorem weightedCauchy (s : Finset ι) (p a b : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) :
    (∑ i ∈ s, p i * (a i * b i))^2 ≤
       (∑ i ∈ s, p i * (a i)^2) * ∑ i ∈ s, p i * (b i)^2 := by
  apply energyCauchy
  · exact sum_nonneg (fun i hi => mul_nonneg (hp i hi) (sq_nonneg _))
  intro t
  rw [mul_sum, mul_sum, ← sum_add_distrib]
  apply sum_le_sum
  intro i hi
  have hu := mul_le_mul_of_nonneg_left (chargeDual (a i) (b i) t) (hp i hi)
  linarith

theorem pathCapacity (s : Finset ι) (q a b : ι → ℝ) (p T : ℝ)
    (hq : ∀ i ∈ s, 0 ≤ q i) (hp : 0 ≤ p) (hT : 0 < T)
    (hpair : (∑ i ∈ s, q i * (a i * b i)) = T*p)
    (ha : (∑ i ∈ s, q i * (a i)^2) ≤ 2*p)
    (hb : (∑ i ∈ s, q i * (b i)^2) ≤ T) :
    T*p ≤ 2 := by
  have hw := weightedCauchy s q a b hq
  rw [hpair] at hw
  exact hittingBound _ _ _ _ hp hT ha
    (sum_nonneg (fun i hi => mul_nonneg (hq i hi) (sq_nonneg _))) hb hw

theorem conditionedPair (s : Finset ι) (q f g : ι → ℝ) (b : ℝ)
    (h : (∑ i ∈ s, q i * g i) = b)
    (c : ℝ) (hf : ∀ i ∈ s, f i = c) :
    (∑ i ∈ s, q i * (f i * g i)) = c * b := by
  rw [← h, mul_sum]
  apply sum_congr rfl
  intro i hi
  rw [hf i hi]
  ring

theorem capPrefix (s : Finset ι) (c g l : ι → ℝ) (T : ℝ)
    (hc : ∀ i ∈ s, 0 ≤ c i) (hg : ∀ i ∈ s, g i ≤ l i)
    (ht : (∑ i ∈ s, c i * l i) ≤ T) : (∑ i ∈ s, c i * g i) ≤ T := by
  exact (sum_le_sum (fun i hi => mul_le_mul_of_nonneg_left (hg i hi) (hc i hi))).trans ht

theorem maxAtFirst (x T y : ℝ) (hx : T ≤ x) (hy : 0 ≤ y) :
    T*y ≤ x*y := mul_le_mul_of_nonneg_right hx hy

theorem densityTail (q r T t : ℝ) (ht : 0 ≤ t) (hq : T*q ≤ 2)
    (h : r ≤ t*q) (hT : 0 ≤ T) : T*r ≤ 2*t := by
  nlinarith [mul_le_mul_of_nonneg_left h hT, mul_le_mul_of_nonneg_left hq ht]

theorem costMean (s : Finset ι) (p x : ι → ℝ) (T m : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hx : ∀ i ∈ s, 0 ≤ x i)
    (hm : ∑ i ∈ s, p i * x i = m) :
    T * (∑ i ∈ s, if T < x i then p i else 0) ≤ m := by
  rw [← hm, mul_sum]
  apply sum_le_sum
  intro i hi
  split
  · rw [mul_comm]
    exact mul_le_mul_of_nonneg_left (by assumption : T < x i).le (hp i hi)
  · rw [mul_zero]
    exact mul_nonneg (hp i hi) (hx i hi)
end Tree

section Parity
theorem twoSigns (a b : ℝ) (h : a+b=1) :
    (a-b)^2 = 1-2*(a*b+b*a) := by nlinarith [congrArg (fun y : ℝ => y^2) h]

theorem conditionalSquare (s : Finset ι) (p a : ι → ℝ) (z : ℝ)
    (hp : ∑ i ∈ s, p i = 1) (hm : ∑ i ∈ s, p i * a i = z) :
    (∑ i ∈ s, p i * (a i - z)^2) + z^2 = ∑ i ∈ s, p i * (a i)^2 := by
  have he : ∀ i, p i * (a i - z)^2 =
      p i * (a i)^2 - (2*z)*(p i * a i) + z^2 * p i := by intro i; ring
  simp_rw [he]
  rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, ← mul_sum, hp, hm]
  ring

theorem signPayoff (s f g : ℝ) (h : s = 1 ∨ s = -1)
    (hf : |f| ≤ 1) (hg : |g| ≤ 1) :
    |(2*s*f-f^2) - (2*s*g-g^2)| ≤ 4 := by
  have hh : ∀ x : ℝ, |x| ≤ 1 → -3 ≤ 2*s*x-x^2 ∧ 2*s*x-x^2 ≤ 1 := by
    intro x hx
    rcases abs_le.mp hx with ⟨hl,hu⟩
    rcases h with h|h <;> subst s <;>
      constructor <;> nlinarith [sq_nonneg (x-1), sq_nonneg (x+1)]
  have hf' := hh f hf
  have hg' := hh g hg
  rw [abs_le]
  constructor <;> linarith

theorem bayesScore (z f : ℝ) : 2*z*f-f^2 = z^2-(z-f)^2 := by ring

theorem varianceAfterReading (t u v : ℝ) (h : u = t + v) (hv : 0 ≤ v) : t ≤ u := by
  linarith

theorem lowRowVariance (g h z t : ℝ) (hg : g ≤ h) (hh : h ≤ t)
    (h0 : 0 ≤ z) : z*g ≤ z*t := mul_le_mul_of_nonneg_left (hg.trans hh) h0

theorem collisionProjection (a b z : ℝ) (h' : a ≤ b) :
    a*z^2 ≤ b*z^2 := by
  exact mul_le_mul_of_nonneg_right h' (sq_nonneg z)

theorem smallSupport (p z e t n : ℝ) (he : 0 ≤ e)
    (ht : 0 < t) (h : p^2 ≤ z*e) (hz : z ≤ 1+2*n/t) :
    p^2 * t ≤ (t+2*n)*e := by
  have hg := mul_le_mul_of_nonneg_right (h.trans (mul_le_mul_of_nonneg_right hz he)) ht.le
  field_simp at hg
  nlinarith

theorem twoSubtrees (x y w : ℝ) :
    (1 - 2*w) + x+y = 1 + ((x-w)+(y-w)) := by ring

theorem reciprocalTangent (x t : ℝ) (hx : 0 < x) :
    2*t - t^2*x ≤ 1/x := by
  rw [le_div_iff₀ hx]
  nlinarith [sq_nonneg (t*x-1)]

theorem reciprocalAverage (s : Finset ι) (p x : ι → ℝ) (m : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (h1 : ∑ i ∈ s, p i = 1)
    (hx : ∀ i ∈ s, 0 < x i) (hm : ∑ i ∈ s, p i * x i = m)
    (h : 0 < m) : 1/m ≤ ∑ i ∈ s, p i * (1/x i) := by
  have he : 1/m = ∑ i ∈ s, p i * (2*(1/m) - (1/m)^2*x i) := by
    simp_rw [mul_sub, ← mul_assoc, mul_comm (p _) ((1/m)^2), mul_assoc ((1/m)^2)]
    rw [sum_sub_distrib, ← sum_mul, ← sum_mul, h1, ← mul_sum, hm]
    field_simp
    ring
  rw [he]
  exact sum_le_sum (fun i hi => mul_le_mul_of_nonneg_left (reciprocalTangent _ _ (hx i hi)) (hp i hi))

theorem overlapLower (x c : ℝ) (hx : 1 ≤ x) (hc' : c ≤ 1) :
    1 - min 1 (c/x) ≤ (1-c) + (x-1) := by
  have hp : 0 < x := by linarith
  rw [min_eq_right ((div_le_iff₀ hp).mpr (by linarith))]
  rw [sub_le_iff_le_add, ← sub_le_iff_le_add']
  have h : c - (x-1) ≤ c/x := by
    rw [le_div_iff₀ hp]
    nlinarith [mul_nonneg (sub_nonneg.mpr hx) (sub_nonneg.mpr hc')]
  linarith

theorem unionProduct (s : Finset ι) (w : ι → ℝ)
    (h : ∀ i ∈ s, 0 ≤ w i) (h' : ∀ i ∈ s, w i ≤ 1) :
    1 - ∏ i ∈ s, (1-w i) ≤ ∑ i ∈ s, w i := by
  classical
  induction s using Finset.induction_on with
  | empty => simp
  | @insert i s hi ih =>
    rw [prod_insert hi, sum_insert hi]
    have hs := ih (fun j hj => h j (mem_insert_of_mem hj)) (fun j hj => h' j (mem_insert_of_mem hj))
    have hv := h i (mem_insert_self i s)
    have hprod : (∏ j ∈ s, (1-w j)) ≤ 1 := prod_le_one
      (fun j hj => sub_nonneg.mpr (h' j (mem_insert_of_mem hj)))
      (fun j hj => sub_le_self _ (h j (mem_insert_of_mem hj)))
    nlinarith [mul_le_mul_of_nonneg_left hprod hv]

theorem capCancellation (W Q R D Z P : ℝ) (hR : 0 < R) (hD : 0 < D)
    (hZ : 0 < Z) (hP : 0 < P) :
    (W/Z)/P * Q / ((D/Z)*R) = (W/R)*(Q/D)/P := by field_simp

theorem logDecomposition (W Q R D Z P K : ℝ) (hR : 0 < R) (hD : 0 < D)
    (hZ : 0 < Z) (hP : 0 < P) (hK : 0 < K) :
    ((K/Z)/P) * (W/(R*K)) * (Q*Z/D) = (W/R)*(Q/D)/P := by field_simp

theorem capDimension (b g r : ℕ) (h : r ≤ g) :
    (b + g - r) + r = b + g := by omega

theorem cappedWork (k n r : ℝ) (hr : 0 ≤ r)
    (hk : n ≤ k) : n*r ≤ k*r := mul_le_mul_of_nonneg_right hk hr

theorem criticalRecurrence (p : ℝ) :
    1-(1-p/2)^2 = p-p^2/4 := by ring

theorem criticalReciprocal (p : ℝ) (hp : 0 < p) (h : p ≤ 1) :
    1/(p-p^2/4)-1/p = 1/(4-p) := by
  have hq : 0 < 4-p := by linarith
  have hr : 0 < p - p^2/4 := by nlinarith [mul_pos hp hq]
  field_simp
  ring

theorem affectedRows (R bad pay D n L θ : ℝ)
    (h : θ*(R-bad) ≤ pay) (hg : pay ≤ D + n*L) (hθ : 0 < θ) :
    R ≤ bad + (D+n*L)/θ := by
  have hk : R-bad ≤ (D+n*L)/θ := by
    rw [le_div_iff₀ hθ, mul_comm]
    exact h.trans hg
  linarith

theorem entropyTailChoice (K n L : ℝ) (hk : 0 < K) (hn : 0 < n)
    (hl : L ≤ K/n) :
    (K+n*L)/(K/(K+n)) ≤ K + n*(2+L) := by
  have h := (le_div_iff₀ hn).mp hl
  field_simp
  nlinarith [mul_le_mul_of_nonneg_right h hn.le]

theorem forgottenSlot (p x n : ℝ) (hp : 0 < p)
    (h : x ≤ 1) (hn : 0 ≤ n) :
    n*(p*x) ≤ n*p := by
  exact mul_le_mul_of_nonneg_left (mul_le_of_le_one_right hp.le h) hn

end Parity
end Reconnect222
#print axioms Reconnect222.posteriorTilt
#print axioms Reconnect222.weightedIncrement
#print axioms Reconnect222.telescopes
#print axioms Reconnect222.branchMass
#print axioms Reconnect222.splitCost
#print axioms Reconnect222.subtreeIncrement
#print axioms Reconnect222.lexTriangle
#print axioms Reconnect222.lexPrefix
#print axioms Reconnect222.lexEnergy
#print axioms Reconnect222.priorityJensen
#print axioms Reconnect222.capStep
#print axioms Reconnect222.capBudget
#print axioms Reconnect222.chargeDual
#print axioms Reconnect222.energyCauchy
#print axioms Reconnect222.hittingBound
#print axioms Reconnect222.weightedCauchy
#print axioms Reconnect222.pathCapacity
#print axioms Reconnect222.conditionedPair
#print axioms Reconnect222.capPrefix
#print axioms Reconnect222.maxAtFirst
#print axioms Reconnect222.densityTail
#print axioms Reconnect222.costMean
#print axioms Reconnect222.twoSigns
#print axioms Reconnect222.conditionalSquare
#print axioms Reconnect222.signPayoff
#print axioms Reconnect222.bayesScore
#print axioms Reconnect222.varianceAfterReading
#print axioms Reconnect222.lowRowVariance
#print axioms Reconnect222.collisionProjection
#print axioms Reconnect222.smallSupport
#print axioms Reconnect222.twoSubtrees
#print axioms Reconnect222.reciprocalTangent
#print axioms Reconnect222.reciprocalAverage
#print axioms Reconnect222.overlapLower
#print axioms Reconnect222.unionProduct
#print axioms Reconnect222.capCancellation
#print axioms Reconnect222.logDecomposition
#print axioms Reconnect222.capDimension
#print axioms Reconnect222.cappedWork
#print axioms Reconnect222.criticalRecurrence
#print axioms Reconnect222.criticalReciprocal
#print axioms Reconnect222.affectedRows
#print axioms Reconnect222.entropyTailChoice
#print axioms Reconnect222.forgottenSlot
