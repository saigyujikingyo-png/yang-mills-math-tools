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
namespace Factorline218

open Finset


theorem ll_cancel (a b x y c d : ℝ) :
    (a+x+c) + (b+y+d) - ((a+y+c) + (b+x+d)) = 0 := by ring

theorem two_posterior (a b : ℝ) (hp : 0 < a+b) :
    a / (a+b) + b / (a+b) = 1 := by
  rw [← add_div, div_self hp.ne']

theorem post_invariant (a b c : ℝ) (hc : 0 < c) :
    c*a/(c*a+c*b) = a/(a+b) := by
  rw [← mul_add, mul_div_mul_left _ _ hc.ne']

theorem list_count_bound (joint prior upper b : ℝ)
    (h : joint ≤ b * prior) (p : prior ≤ upper) (hb : 0 ≤ b) :
    joint ≤ b * upper := h.trans (mul_le_mul_of_nonneg_left p hb)

theorem subset_nonnegative (ι : Type*) (s : Finset ι) (a : ι → ℝ)
    (h : ∀ i ∈ s, 0 ≤ a i) : 0 ≤ ∑ i ∈ s, a i :=
  Finset.sum_nonneg h

theorem series_square (ι : Type*) (s : Finset ι) (a : ι → ℝ)
    (h : ∀ i ∈ s, 0 ≤ a i) :
    ∑ i ∈ s, (a i)^2 ≤ (∑ i ∈ s, a i)^2 := by
  rw [pow_two, Finset.mul_sum]
  apply Finset.sum_le_sum
  intro i hi
  rw [pow_two]
  exact mul_le_mul_of_nonneg_right (Finset.single_le_sum h hi) (h i hi)


theorem change_ledger (c leak off n logt : ℝ)
    (hn : 0 < n) (hl : 0 < logt)
    (h : c * logt ≤ leak + 2 * off) :
    c/n ≤ (leak/n+2*off/n)/logt := by
  rw [le_div_iff₀ hl, ← add_div, div_mul_eq_mul_div]
  exact div_le_div_of_nonneg_right h hn.le

theorem leakage_scale (x n a g : ℝ) (hn : 0 < n) (ha : 0 < a)
    (h : x ≤ g*n*a) : x/(n*a) ≤ g := by
  rw [div_le_iff₀ (mul_pos hn ha), ← mul_assoc]
  exact h

theorem min_guess (hit high low : ℝ) (h : hit ≤ high + low) :
    hit - low ≤ high := by linarith

theorem joint_weight (a u v e : ℝ) (h : u ≤ v + e)
    (ha : 0 ≤ a) (ha' : a ≤ 1) (he : 0 ≤ e) : a*u ≤ a*v+e := by
  calc
    _ ≤ a*(v+e) := mul_le_mul_of_nonneg_left h ha
    _ ≤ _ := by nlinarith

theorem threshold_cost (n hit y d : ℝ)
    (h : y ≤ hit + d) (h' : d ≤ (n-1)*hit) :
    y ≤ n*hit := by linarith

theorem rearranged (x d b n t : ℝ)
    (h : x ≤ d + (n-1)*t) (h' : d ≤ b) : x-(n-1)*t ≤ b := by linarith

theorem row_probability (ι : Type*) (s : Finset ι) (p : ι → ℝ)
    (h : ∀ i ∈ s, 0 ≤ p i) (h1 : ∑ i ∈ s, p i = 1) :
    ∑ i ∈ s, p i * p i ≤ 1 := by
  have he := series_square ι s p h
  simpa [h1, pow_two] using he

theorem post_collision (ι : Type*) (s : Finset ι) (p q : ι → ℝ) :
    ∑ i ∈ s, (p i - q i)^2 =
      ∑ i ∈ s, p i ^ 2 - 2 * ∑ i ∈ s, (p i * q i) + ∑ i ∈ s, q i ^ 2 := by
  rw [Finset.mul_sum, ← Finset.sum_sub_distrib, ← Finset.sum_add_distrib]
  apply Finset.sum_congr rfl
  intro i _
  ring

theorem post_avg (a b c d : ℝ) (h : d = a-2*b+c) (h2 : b = c) :
    d = a-c := by linarith

theorem scale_rare (b n a : ℝ) (hn : 0 < n) (ha : 0 ≤ a)
    (h : b = n*a^2) : Real.sqrt (b/n) = a := by
  rw [h, mul_div_cancel_left₀ _ hn.ne', Real.sqrt_sq ha]

theorem loss_delete (x a b y v : ℝ) (h : y ≤ x + a) (h' : v ≤ y + b) :
    v ≤ x + a + b := by linarith

theorem affine_sum (x y b : ℝ) :
    b*(x+y) - (b*x + b*y) = 0 := by ring

theorem field_gaussian (z a s t : ℝ) :
    2*t*a*s - (z-s-t*a)^2 = 2*z*s-s^2 - (z-t*a)^2 := by ring

theorem field_inv (z a s t : ℝ) (ht : 0 < t) :
    a*s - (z-s-t*a)^2/(2*t) =
      z*s/t - s^2/(2*t) - (z-t*a)^2/(2*t) := by field_simp; ring

theorem gauss_strength (n d t : ℝ) (ht : 0 < t) (hn : 0 ≤ n)
    (h : t ≥ d) : (n*d/4)/(2*t) ≤ n/8 := by
  rw [div_le_iff₀ (by positivity : 0 < 2*t)]
  nlinarith

theorem mean_orthogonal (x y z : ℝ) :
    (x-z)^2 - (x-y)^2 - (y-z)^2 = 2*(x-y)*(y-z) := by ring

theorem radius_thinning (T t c w : ℝ) (h : t ≤ T) (hw : 0 ≤ w)
    (h2 : c ≤ w*t) : c ≤ w*T := h2.trans (mul_le_mul_of_nonneg_left h hw)

theorem field_fold (x y z u v : ℝ) :
    (x+u)*y+(z+v)*y=(x+z)*y+(u+v)*y := by ring

theorem energy_cover (a b c d e : ℝ) :
    5*(a^2+b^2+c^2+d^2+e^2)-(a+b+c+d+e)^2 =
      (a-b)^2+(a-c)^2+(a-d)^2+(a-e)^2+(b-c)^2+(b-d)^2+
      (b-e)^2+(c-d)^2+(c-e)^2+(d-e)^2 := by ring

theorem energy_five (a b c d e : ℝ) :
    (a+b+c+d+e)^2 ≤ 5*(a^2+b^2+c^2+d^2+e^2) := by
  apply sub_nonneg.mp
  rw [energy_cover]
  positivity

theorem deletion_mean (x a b c d e : ℝ) (h : x ≤ 5*(a+b+c+d+e))
    (ha : a ≤ 3/2) (hb : b ≤ 3/2) (hc : c ≤ 3/2)
    (hd : d ≤ 3/2) (he : e ≤ 3/2) : x ≤ 75/2 := by linarith

theorem exponent_choice (x : ℝ) (h : x ≤ 75/2) : x/25 ≤ 3/2 := by linarith

theorem ratio_square (p q : ℝ) (hq : 0 < q) :
    (p/q - 1)^2*q = p^2/q - 2*p + q := by field_simp; ring

theorem density_bound (p c z a : ℝ)
    (hz : 0 ≤ z) (h : p*c ≤ a) : p*(c*z) ≤ a*z := by
  rw [← mul_assoc]; exact mul_le_mul_of_nonneg_right h hz

theorem hidden_one (a b : ℝ) :
    ((a+b)/2-1)^2 =
      ((a-1)^2+(b-1)^2)/4+(a-1)*(b-1)/2 := by ring

theorem variance_mix (a b t : ℝ) (ht : 0 ≤ t) (ht1 : t ≤ 1) :
    (t*a+(1-t)*b)^2 ≤ t*a^2+(1-t)*b^2 := by
  nlinarith [mul_nonneg (mul_nonneg ht (sub_nonneg.mpr ht1)) (sq_nonneg (a-b))]

theorem budget_class (c d k : ℝ) (hk : 0 < k) (hd : 0 ≤ d)
    (h : c*d ≤ k) : d*((c-1)/k) ≤ 1 := by
  rw [← mul_div_assoc, div_le_iff₀ hk]
  nlinarith

theorem insertion_cost (x y n : ℝ) (hn : 0 ≤ n)
    (hx : x ≤ 1) (hy : y ≤ 1) :
    n*(x+y) ≤ 2*n := by nlinarith

theorem smooth_lower (a b u : ℝ) (ha : 0 < a) (hb : 0 < b) (hu : 0 ≤ u)
    (h : b ≤ u*a) : 1-u ≤ a/(a+b) := by
  rw [le_div_iff₀ (by positivity : 0 < a+b)]
  nlinarith [mul_nonneg hu hb.le]

theorem smooth_upper (a b u : ℝ) (ha : 0 < a) (hb : 0 < b)
    (hu : 0 ≤ u) (h : a ≤ u*b) : a/(a+b) ≤ u := by
  rw [div_le_iff₀ (by positivity : 0 < a+b)]
  nlinarith [mul_nonneg ha.le hu]

theorem smooth_split (a b : ℝ) (ha : 0 < a) (hb : 0 < b) :
    a/(a+b)+b/(a+b)=1 := by
  rw [← add_div, div_self (by positivity : a+b ≠ 0)]

theorem smooth_scale (a b c : ℝ) (ha : 0 < a) (hb : 0 < b) (hc : 1 ≤ c) :
    c*a/(c*a+b) ≤ c*(a/(a+b)) := by
  have hp : 0 < c := by linarith
  rw [← mul_div_assoc, div_le_div_iff₀ (by positivity : 0 < c*a+b)
      (by positivity : 0 < a+b)]
  nlinarith [mul_nonneg (by positivity : 0 ≤ c*a)
    (show 0 ≤ c*a-a by nlinarith)]

theorem disk_pair : (1+1/32:ℝ)^2-1 < 1/8 := by norm_num
theorem disk_ratio : ((1+1/8)/(1-1/8):ℝ) < 2 := by norm_num

theorem sphere_count (d : ℝ) :
    (d+3)*(d+2)*(d+1)/6+(d+2)*(d+1)*d/6 =
      (d+2)*(d+1)*(2*d+3)/6 := by ring

theorem trim_one (a b c d : ℝ) (h : a ≤ b + c) (h' : b ≤ d) :
    a ≤ d+c := by linarith

theorem tag_true (x y e : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (hx' : x ≤ 1) (he' : 0 ≤ e) :
    e*(1-x)*(1-y) ≤ e := by
  nlinarith [mul_le_of_le_one_right (mul_nonneg he' (sub_nonneg.mpr hx'))
             (sub_le_self 1 hy)]

theorem miss_either (x y : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y)
    : 1 - (1-x)*(1-y) ≤ x+y := by
  nlinarith [mul_nonneg hx hy]

theorem ribbon_linear (d s t b : ℝ) (h : d ≤ 2*b+s+t) :
    d - s - t ≤ 2*b := by linarith

theorem opposite_mark (u v y b c : ℝ) (h : u ≤ v+b+c) (h2 : v ≤ y+b+c) :
    u ≤ y+2*b+2*c := by linarith

theorem barrier (e d q u p g : ℝ) (h : e ≤ d + 2*q)
    (h1 : d ≤ 1-p+g) (h2 : q ≤ u) :
    e ≤ 1-p+g + 2*u := by linarith


/- FL7. A row carrying the true high pair must be preserved unless another
   column exceeds the threshold in the crossed comparison. -/
theorem fixed_point_row {ι : Type*} [DecidableEq ι]
    (J : Finset ι) (score : ι → ℝ) (hb : ∀ j ∈ J, 0 ≤ score j)
    (hb1 : ∀ j ∈ J, score j ≤ 1)
    (i j : ι) (hi : i ∈ J) :
    score i ≤ (if i = j then 1 else 0) + ∑ k ∈ J.erase j, score k := by
  by_cases he : i = j
  · rw [if_pos he]
    exact (hb1 _ hi).trans (le_add_of_nonneg_right (Finset.sum_nonneg
      (fun l hl => hb l (Finset.mem_of_mem_erase hl))))
  · rw [if_neg he, zero_add]
    exact Finset.single_le_sum (fun l hl => hb l (Finset.mem_of_mem_erase hl))
      (Finset.mem_erase.mpr ⟨he, hi⟩)

theorem keep_low {ι : Type*} [DecidableEq ι] (p : ι → ℝ)
    (i j : ι) (h : 0 ≤ p i) :
    (if i = j then (1:ℝ) else 0) ≤ p i + (if i = j then (1-p i) else 0) := by
  split <;> linarith

/- The finite posterior identity (FL16) with all weights explicit. -/
theorem conditional_collision {ι κ : Type*}
    (rows : Finset ι) (states : Finset κ) (p : ι → ℝ)
    (q : κ → ι → ℝ) (w : κ → ℝ) (n : ∑ k ∈ states, w k = 1)
    (h : ∀ i ∈ rows, ∑ k ∈ states, w k * q k i = p i) :
    (∑ k ∈ states, w k * (∑ i ∈ rows, (q k i - p i)^2)) =
     (∑ k ∈ states, w k * (∑ i ∈ rows, q k i ^ 2)) - ∑ i ∈ rows, p i ^ 2 := by
  simp only [Finset.mul_sum]
  rw [Finset.sum_comm, Finset.sum_comm (s := states) (t := rows), ← Finset.sum_sub_distrib]
  apply Finset.sum_congr rfl
  intro i hi
  calc
    _ = ∑ k ∈ states,
        (w k * q k i ^ 2 - w k * q k i * (2*p i) + w k * p i ^ 2) := by
      apply Finset.sum_congr rfl
      intro k _
      ring
    _ = _ := by
      rw [Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.sum_mul,
        ← Finset.sum_mul, n, h i hi]
      ring

/- FL13. Site permutations do not change the explicit factors. -/
theorem invariant_prod {ι κ : Type*} [Fintype ι]
    (atoms : Finset κ) (a : κ → ι → ℝ) (σ : κ → Equiv.Perm ι) :
    (∏ i : ι, ∏ j ∈ atoms, a j (σ j i)) =
      ∏ i : ι, ∏ j ∈ atoms, a j i := by
  rw [Finset.prod_comm, Finset.prod_comm (s := Finset.univ) (t := atoms)]
  apply Finset.prod_congr rfl
  intro j _
  exact Equiv.prod_comp (σ j) (a j)

theorem perm_sum_field {ι κ : Type*} [Fintype ι]
    (atoms : Finset κ) (a : κ → ι → ℝ) (σ : κ → Equiv.Perm ι) :
    (∑ i : ι, ∑ j ∈ atoms, a j (σ j i)) =
      ∑ i : ι, ∑ j ∈ atoms, a j i := by
  rw [Finset.sum_comm, Finset.sum_comm (s := Finset.univ) (t := atoms)]
  apply Finset.sum_congr rfl
  intro j _
  exact Equiv.sum_comp (σ j) (a j)

/- A single hidden heavy candidate among k identical unmarked ones. -/
theorem choose_mark {ι : Type*} [DecidableEq ι]
    (s : Finset ι) (i : ι) (hi : i ∈ s) (p : ι → ℝ) (w : ℝ) :
    (p i*w)*(∏ j ∈ s.erase i, p j) = w*(∏ j ∈ s, p j) := by
  rw [← Finset.mul_prod_erase s p hi]
  ring

theorem sum_variance {ι κ : Type*}
    (I : Finset ι) (J : Finset κ) (a : ι → κ → ℝ) (w : ι → ℝ)
    (h : ∀ j ∈ J, ∀ k ∈ J, j ≠ k → ∑ i ∈ I, w i*a i j*a i k = 0) :
    (∑ i ∈ I, w i*(∑ j ∈ J, a i j)^2) =
      ∑ j ∈ J, ∑ i ∈ I, w i*(a i j)^2 := by
  classical
  have aux (i : ι) :
      w i*(∑ j ∈ J, a i j)^2 = ∑ j ∈ J, ∑ k ∈ J, w i*a i j*a i k := by
    simp only [pow_two, ← Finset.mul_sum, ← Finset.sum_mul]
    ring
  simp_rw [aux]
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro j hj
  rw [Finset.sum_comm, Finset.sum_eq_single_of_mem j hj]
  · apply Finset.sum_congr rfl
    intro i _
    ring
  · intro k hk hne
    exact h j hj k hk (Ne.symm hne)

theorem positive_rational (a b a' b' t : ℝ)
    (hb : 0 < b) (hb' : 0 < b') (ht : 0 < t)
    (ha : 0 ≤ a) (hi : a' ≤ t*a) (hj : b ≤ t*b') :
    a'/b' ≤ t^2 * (a/b) := by
  rw [← mul_div_assoc, div_le_div_iff₀ hb' hb]
  calc
    _ ≤ t*a*b := mul_le_mul_of_nonneg_right hi hb.le
    _ ≤ t*a*(t*b') := mul_le_mul_of_nonneg_left hj (by positivity)
    _ = _ := by ring

#print axioms ll_cancel
#print axioms two_posterior
#print axioms post_invariant
#print axioms list_count_bound
#print axioms subset_nonnegative
#print axioms series_square
#print axioms change_ledger
#print axioms leakage_scale
#print axioms min_guess
#print axioms joint_weight
#print axioms threshold_cost
#print axioms rearranged
#print axioms row_probability
#print axioms post_collision
#print axioms post_avg
#print axioms scale_rare
#print axioms loss_delete
#print axioms affine_sum
#print axioms field_gaussian
#print axioms field_inv
#print axioms gauss_strength
#print axioms mean_orthogonal
#print axioms radius_thinning
#print axioms field_fold
#print axioms energy_cover
#print axioms energy_five
#print axioms deletion_mean
#print axioms exponent_choice
#print axioms ratio_square
#print axioms density_bound
#print axioms hidden_one
#print axioms variance_mix
#print axioms budget_class
#print axioms insertion_cost
#print axioms smooth_lower
#print axioms smooth_upper
#print axioms smooth_split
#print axioms smooth_scale
#print axioms disk_pair
#print axioms disk_ratio
#print axioms sphere_count
#print axioms trim_one
#print axioms tag_true
#print axioms miss_either
#print axioms ribbon_linear
#print axioms opposite_mark
#print axioms barrier
#print axioms fixed_point_row
#print axioms keep_low
#print axioms conditional_collision
#print axioms invariant_prod
#print axioms perm_sum_field
#print axioms choose_mark
#print axioms sum_variance
#print axioms positive_rational

end Factorline218
