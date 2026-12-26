import Mathlib.Analysis.MeanInequalities
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/- Scalar checks only. The positive-operator and conditioning arguments are in the text. -/
noncomputable section
namespace Inside216

open Finset


/- IN14--16.  A nonnegative table on any finite set, followed by
   an arbitrary reindexing of the right table. -/
def keep (x s : ℝ) : ℝ := max (2*x-s) 0

theorem keep_pos (x s : ℝ) : 0 ≤ keep x s := le_max_right _ _

theorem keep_le (x s : ℝ) (hx : 0 ≤ x) (h : x ≤ s) : keep x s ≤ x :=
  max_le (by linarith) hx

theorem residual {ι : Type*} [Fintype ι] (p : ι → ℝ)
    (hp : ∀ i, 0 ≤ p i) (i : ι) :
    2 * (p i - keep (p i) (∑ j, p j)) ≤
      (∑ j, p j) - ∑ j, keep (p j) (∑ k, p k) := by
  classical
  let t := ∑ j, p j
  have pair (a b : ι) (h : a ≠ b) : p a + p b ≤ t := by
    have H : ∑ j ∈ ({a, b} : Finset ι), p j ≤ t :=
      sum_le_sum_of_subset_of_nonneg (subset_univ _) (fun j _ _ => hp j)
    simpa [h] using H
  change 2 * (p i - keep (p i) t) ≤ t - ∑ j, keep (p j) t
  by_cases ex : ∃ j, t < 2 * p j
  · obtain ⟨j,hj⟩ := ex
    have hh {l : ι} (hn : l ≠ j) : 2 * p l - t ≤ 0 := by
      linarith [pair l j hn]
    have hcut : keep (p j) t = 2 * p j - t :=
      max_eq_left (by linarith)
    rw [sum_eq_single j, hcut]
    · by_cases e : i = j
      · rw [e, hcut]
        linarith
      · linarith [pair i j e, keep_pos (p i) t]
    · exact fun l _ h => max_eq_right (hh h)
    · simp
  · push Not at ex
    have hcut (l : ι) : keep (p l) t = 0 := max_eq_right (by linarith [ex l])
    simp only [hcut, sum_const_zero]
    linarith [ex i]

theorem dot_le {ι : Type*} [Fintype ι] (p q : ι → ℝ)
    (hp : ∀ i, 0 ≤ p i) (hq : ∀ i, 0 ≤ q i) :
    ∑ i, p i * q i ≤ (∑ i, p i) * ∑ i, q i := by
  rw [mul_sum]
  exact sum_le_sum (fun i _ => mul_le_mul_of_nonneg_right
    (single_le_sum (fun j _ => hp j) (mem_univ i)) (hq i))

theorem convolution {ι : Type*} [Fintype ι] (p q : ι → ℝ)
    (hp : ∀ i, 0 ≤ p i) (hq : ∀ i, 0 ≤ q i) :
    keep (∑ i, p i * q i) ((∑ i, p i) * ∑ i, q i) ≤
      ∑ i, keep (p i) (∑ j, p j) * keep (q i) (∑ j, q j) := by
  let a := fun i => keep (p i) (∑ j, p j)
  let b := fun i => keep (q i) (∑ j, q j)
  have ha : ∀ i, 0 ≤ a i := fun _ => keep_pos _ _
  have hb : ∀ i, 0 ≤ b i := fun _ => keep_pos _ _
  have h (i : ι) :
      2 * (p i * q i - a i * b i) ≤
        ((∑ j, p j) - ∑ j, a j) * q i + a i * ((∑ j, q j) - ∑ j, b j) := by
    have e : 2*(p i - a i) ≤ ((∑ j, p j) - ∑ j, a j) := residual p hp i
    have f : 2*(q i - b i) ≤ ((∑ j, q j) - ∑ j, b j) := residual q hq i
    linarith only [mul_le_mul_of_nonneg_right e (hq i), mul_le_mul_of_nonneg_left f (ha i)]
  have H := sum_le_sum (s := univ) (fun i _ => h i)
  rw [← mul_sum, sum_sub_distrib, sum_add_distrib, ← mul_sum, ← sum_mul] at H
  change max _ _ ≤ ∑ i, a i * b i
  exact max_le (by linarith only [H, dot_le a b ha hb])
    (sum_nonneg (fun i _ => mul_nonneg (ha i) (hb i)))


theorem convexSum {ι : Type*} (I : Finset ι) (x s : ι → ℝ) :
    keep (∑ i ∈ I, x i) (∑ i ∈ I, s i) ≤ ∑ i ∈ I, keep (x i) (s i) := by
  refine max_le ?_ (sum_nonneg (fun i _ => keep_pos _ _))
  rw [mul_sum, ← sum_sub_distrib]
  exact sum_le_sum (fun _ _ => le_max_left _ _)

theorem integrate {ι : Type*} (I : Finset ι) (x s r : ι → ℝ)
    (h : ∀ i ∈ I, keep (x i) (s i) ≤ r i) :
    keep (∑ i ∈ I, x i) (∑ i ∈ I, s i) ≤ ∑ i ∈ I, r i :=
  (convexSum I x s).trans (sum_le_sum h)

theorem foldedNorm (x y : ℝ) (hs : 0 < x+y) :
    x^2/(x+y) - y^2/(y+x) = x-y := by
  rw [add_comm y x, ← sub_div, div_eq_iff hs.ne']
  ring

theorem minimalPair (x y a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hd : a-b = x-y) : keep x (x+y) ≤ a :=
  max_le (by linarith) ha

theorem foldedBound (x y : ℝ) (hs : 0 < x+y) :
    keep x (x+y) ≤ x^2/(x+y) := by
  apply minimalPair x y _ (y^2/(y+x))
  · exact div_nonneg (sq_nonneg _) hs.le
  · exact div_nonneg (sq_nonneg _) (by linarith)
  · rw [add_comm y x, ← sub_div, div_eq_iff hs.ne']
    ring

theorem intervalSplit (x y a b : ℝ) :
    (x*a+y*b)-(x*b+y*a) = (x-y)*(a-b) := by ring

theorem signedKeep (x y : ℝ) :
    keep x (x+y) - keep y (y+x) = x-y := by
  by_cases h : x ≤ y
  · unfold keep
    rw [max_eq_right (by linarith : 2*x-(x+y) ≤ 0), max_eq_left (by linarith : 0 ≤ 2*y-(y+x))]
    ring
  · unfold keep
    rw [max_eq_left (by linarith : 0 ≤ 2*x-(x+y)), max_eq_right (by linarith : 2*y-(y+x) ≤ 0)]
    ring

theorem normalized (x s : ℝ) (hx : 0 < x) :
    keep x s /x = max (1 - (s/x - 1)) 0 := by
  unfold keep
  rw [div_eq_iff hx.ne', max_mul_of_nonneg _ _ hx.le, zero_mul]
  congr 1
  field_simp
  ring

theorem refineBudget (w old new : ℝ) (hw : 0 ≤ w) (h : old ≤ new) :
    1-w*new ≤ 1-w*old := by linarith [mul_le_mul_of_nonneg_left h hw]

theorem firstHit {ι : Type*} (I : Finset ι) (pay prob : ι → ℝ) (a h : ℝ)
    (hp : ∀ i ∈ I, a*prob i ≤ pay i) (ht : ∑ i ∈ I, pay i ≤ h) :
    a * ∑ i ∈ I, prob i ≤ h := by
  rw [mul_sum]
  exact (sum_le_sum hp).trans ht

theorem foldedFailure (x a b : ℝ) (hx : 0 < x) (hd : x-a ≤ b) :
    1-a/x ≤ b/x := by
  rw [← sub_nonpos, sub_sub, ← neg_nonneg]
  field_simp
  linarith

theorem productGate {ι : Type*} (I : Finset ι) (r : ι → ℝ)
    (hr : ∀ i, 0 ≤ r i) :
    1+∑ i ∈ I, r i ≤ ∏ i ∈ I, (1+r i) := by
  classical
  induction I using Finset.induction_on with
  | empty => simp
  | @insert i s hi ih =>
    rw [prod_insert hi, sum_insert hi]
    have a := sum_nonneg (s := s) (fun j _ => hr j)
    nlinarith only [mul_nonneg (hr i) a, mul_le_mul_of_nonneg_left ih
       (show 0 ≤ 1+r i by linarith [hr i])]

theorem meanTail (s u f : ℝ) (hu : 0 < u)
    (h : s/(1+s) ≤ f) (hle : u ≤ s) : u/(1+u) ≤ f := by
  refine le_trans ?_ h
  rw [div_le_div_iff₀ (by linarith) (by linarith)]
  linarith

theorem dyadicCap (s : ℝ) (hs : 0 ≤ s) :
    min 1 s ≤ 2*(s/(1+s)) := by
  rw [← mul_div_assoc, le_div_iff₀ (by linarith)]
  rcases le_total s 1 with a|a
  · rw [min_eq_right a]
    nlinarith
  · rw [min_eq_left a]
    linarith


/- Weighted residuals for IN27.  W has zero diagonal. -/
def lost {ι : Type*} [Fintype ι] (W : ι → ι → ℝ) (p : ι → ℝ) (i : ι) : ℝ :=
  min (p i) (∑ j, W i j * p j)

theorem lost_le {ι : Type*} [Fintype ι] (W : ι → ι → ℝ) (p : ι → ℝ) (i : ι) :
    lost W p i ≤ p i := min_le_left _ _

theorem weighted_residual {ι : Type*} [Fintype ι] (W : ι → ι → ℝ)
    (p : ι → ℝ) (hp : ∀ i, 0 ≤ p i) (hn : ∀ i j, 0 ≤ W i j)
    (hw : ∀ i j, i ≠ j → 1 ≤ W i j) (hd : ∀ i, W i i = 0) (i : ι) :
    lost W p i ≤ ∑ j, W i j * lost W p j := by
  classical
  have dom (l j : ι) (h : l ≠ j) : p j ≤ ∑ k, W l k * p k := by
    exact le_trans (le_mul_of_one_le_left (hp j) (hw l j h))
      (single_le_sum (f := fun k => W l k * p k)
        (fun k _ => mul_nonneg (hn l k) (hp k)) (mem_univ j))
  have hn' (j : ι) : 0 ≤ lost W p j := le_min (hp j)
    (sum_nonneg (fun k _ => mul_nonneg (hn j k) (hp k)))
  by_cases h : ∃ j, j ≠ i ∧ (∑ k, W j k * p k) < p j
  · obtain ⟨j,hj,hlt⟩ := h
    have hj' : p i ≤ lost W p j :=
      le_min (le_trans (dom j i hj) hlt.le) (dom j i hj)
    exact le_trans ((lost_le W p i).trans hj')
      (le_trans (le_mul_of_one_le_left (hn' j) (hw i j hj.symm))
       (single_le_sum (f := fun k => W i k * lost W p k)
        (fun k _ => mul_nonneg (hn i k) (hn' k)) (mem_univ j)))
  · apply le_trans (show lost W p i ≤ ∑ k, W i k * p k from min_le_right _ _)
    apply sum_le_sum
    intro j _
    by_cases he : j = i
    · simp [he,hd]
    · have ht : p j ≤ ∑ k, W j k * p k :=
        le_of_not_gt (fun e => h ⟨j,he,e⟩)
      simp only [lost, min_eq_left ht, le_refl]

theorem weighted_composition (s t m n : ℝ)
    (hm : 0 ≤ m) (hn : 0 ≤ n) (hs : s-t ≤ m*n) :
    max (s-t) 0 ≤ m*n := max_le hs (mul_nonneg hm hn)

theorem product_decomposition (p q r s : ℝ) :
    p*q - (p-r)*(q-s) = r*q+(p-r)*s := by ring

theorem weighted_integral {ι : Type*} (I : Finset ι) (v w u : ι → ℝ)
    (hb : ∀ i ∈ I, 0 ≤ u i) (hw : ∀ i ∈ I, v i-w i ≤ u i) :
    max ((∑ i ∈ I, v i) - ∑ i ∈ I, w i) 0 ≤ ∑ i ∈ I, u i := by
  rw [← sum_sub_distrib]
  exact max_le (sum_le_sum hw) (sum_nonneg hb)

theorem scaledSums {ι : Type*} (I : Finset ι) (x y : ι → ℝ) (z : ℝ)
    (h : ∀ i ∈ I, x i ≤ z*y i) :
    (∑ i ∈ I, x i) ≤ z * ∑ i ∈ I, y i := by
  rw [mul_sum]
  exact sum_le_sum h

theorem traceTest (val diag cost : ℝ) (hdiag : diag ≤ 1)
    (hc : val^2 ≤ cost*diag) (hp : 0 ≤ cost) :
    val ≤ Real.sqrt cost := by
  apply Real.le_sqrt_of_sq_le
  exact hc.trans (mul_le_of_le_one_right hp hdiag)

theorem offDiagonal (x y z : ℝ) (hy : x ≤ y) (hz : 0 < z) :
    z*x ≤ z*y := mul_le_mul_of_nonneg_left hy hz.le

theorem badCount (a n b : ℝ) (ha : 0 < a)
    (h : a^2 ≥ 4*b^2*n) :
    b^2*n/a^2 ≤ 1/4 := by
  rw [div_le_iff₀ (sq_pos_of_pos ha)]
  linarith

theorem uniformObstruction :
    ((1:ℝ)/2)^2 > 2 * (((1:ℝ)/2)^2)^2 := by norm_num

#print axioms keep_pos
#print axioms keep_le
#print axioms residual
#print axioms dot_le
#print axioms convolution
#print axioms convexSum
#print axioms integrate
#print axioms foldedNorm
#print axioms minimalPair
#print axioms foldedBound
#print axioms intervalSplit
#print axioms signedKeep
#print axioms normalized
#print axioms refineBudget
#print axioms firstHit
#print axioms foldedFailure
#print axioms productGate
#print axioms meanTail
#print axioms dyadicCap
#print axioms lost_le
#print axioms weighted_residual
#print axioms weighted_composition
#print axioms product_decomposition
#print axioms weighted_integral
#print axioms scaledSums
#print axioms traceTest
#print axioms offDiagonal
#print axioms badCount
#print axioms uniformObstruction

end Inside216
