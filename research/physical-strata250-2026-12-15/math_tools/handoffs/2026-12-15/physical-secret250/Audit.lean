import Mathlib.LinearAlgebra.Matrix.ToLinearEquiv
import Mathlib.Data.Finset.Max
import Mathlib.LinearAlgebra.Matrix.Rank
import Mathlib.Analysis.MeanInequalities
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite algebra of the shear test. Probability kernels and limits are in the text. -/
noncomputable section
namespace Secret250
open Finset

variable {a b c d e g h m n p q r t u v w x y z : ℝ}

theorem privacy_swap (h₁ : |x-y| ≤ a) (h₂ : |y-z| ≤ b) :
    |x-z| ≤ a+b :=
  (abs_sub_le x y z).trans (add_le_add h₁ h₂)

theorem inverse_count (hn : 1 ≤ n) (ha : 0 ≤ a)
    (h : (1-a)^2 ≤ b*n) : 1/n ≤ b+2*a := by
  rw [div_le_iff₀ (by linarith : 0 < n)]
  nlinarith [sq_nonneg a]

theorem spectral_count (hd : d < 1) (hd₀ : 0 < d)
    (hm : 0 ≤ m) (he : e ≤ d^2)
    (hv : 1-e ≤ 1-d+d*v) (hr : v^2 ≤ b*m) (hb : b ≤ c) :
    (1-d)^2 ≤ c*m := by
  have h : 1-d ≤ v := by
    apply (mul_le_mul_iff_right₀ hd₀).mp
    linarith
  nlinarith [mul_le_mul_of_nonneg_right hb hm]

theorem shear_mismatch {α : Type*} [DecidableEq α] (x y z : α) (u : ℝ)
    (h' : u ≤ 1) :
    u ≤ (if x = y then (1:ℝ) else 0) + (if y = z then (0:ℝ) else 1) +
        (if x = z then (0:ℝ) else u) := by
  by_cases he : x = y
  · subst y
    rw [if_pos rfl]
    split_ifs <;> linarith
  by_cases he' : y = z
  · subst z
    simp [he]
  rw [if_neg he, if_neg he']
  split_ifs <;> linarith

theorem exchange_min (hx : 0 < x) : x*min 1 (y/x) = min x y := by
  rw [mul_min_of_nonneg _ _ hx.le, mul_one, mul_div_cancel₀ _ hx.ne']

theorem exchange_cost (ha : 0 < a) (hb : 0 < b) (hv : 0 < v) (hw : 0 < w)
    (hx : 0 < x) (hy : 0 < y) :
    (a*v*t)*(b*w*u)/((a*w*x)*(b*v*y)) = t*u/(x*y) := by
  field_simp

theorem mismatch_bound (he : e ≤ u) (hp : p ≤ v)
    (hm : m ≤ e + p + q) : m ≤ u + v + q := by linarith

theorem exchange_tail (hu : 0 < u) (hm : u*p ≤ m) (he : m ≤ e) :
    p ≤ e/u := by
  rw [le_div_iff₀ hu]
  linarith

theorem crossed_majorant (hx : |x| ≤ u) (hy : |y| ≤ v) :
    min 1 |x*y| ≤ min 1 (u*v) := by
  rw [abs_mul]
  exact min_le_min le_rfl
    (mul_le_mul hx hy (abs_nonneg _) ((abs_nonneg _).trans hx))

theorem unclipped_entry (hx : min 1 |x| ≤ e) (he : e < 1) : |x| ≤ e := by
  exact (min_le_iff.mp hx).resolve_left he.not_ge

section Tables
variable {ι κ : Type*} [Fintype ι] [DecidableEq ι]

theorem dominant_det (M : Matrix ι ι ℝ)
    (h : ∀ i, ∑ j ∈ univ.erase i, |M i j| < |M i i|) : M.det ≠ 0 := by
  intro hdet
  obtain ⟨v,hv,hzero⟩ := Matrix.exists_mulVec_eq_zero_iff.mpr hdet
  have hn : ∃ i, v i ≠ 0 := by
    by_contra! h'
    exact hv (funext h')
  obtain ⟨k,hk⟩ := hn
  obtain ⟨i,_,hi⟩ := exists_max_image univ (fun j => |v j|) ⟨k,mem_univ _⟩
  have hp : 0 < |v i| := (abs_pos.mpr hk).trans_le (hi k (mem_univ _))
  have hz : ∑ j, M i j * v j = 0 := congrFun hzero i
  have he : (∑ j ∈ univ.erase i, M i j * v j) = -(M i i * v i) := by
    rw [sum_erase_eq_sub (mem_univ i), hz, zero_sub]
  have ht : |M i i| * |v i| < |M i i| * |v i| := by
    calc
      _ = |∑ j ∈ univ.erase i, M i j * v j| := by rw [he, abs_neg, abs_mul]
      _ ≤ ∑ j ∈ univ.erase i, |M i j * v j| := abs_sum_le_sum_abs _ _
      _ ≤ (∑ j ∈ univ.erase i, |M i j|) * |v i| := by
        rw [sum_mul]
        apply sum_le_sum
        intro j _
        rw [abs_mul]
        exact mul_le_mul_of_nonneg_left (hi j (mem_univ _)) (abs_nonneg _)
      _ < _ := mul_lt_mul_of_pos_right (h i) hp
  exact lt_irrefl _ ht

theorem dominant_minor (A : Matrix ι ι ℝ) (S : Finset ι)
    (h : ∀ i ∈ S, ∑ j ∈ univ.erase i, |A i j| < |A i i|) :
    S.card ≤ A.rank := by
  let M := A.submatrix (fun i : S => (i : ι)) (fun i : S => (i : ι))
  have hM : IsUnit M := by
    rw [Matrix.isUnit_iff_isUnit_det, isUnit_iff_ne_zero]
    apply dominant_det
    intro i
    let emb : S ↪ ι := ⟨Subtype.val, Subtype.val_injective⟩
    change ∑ j ∈ univ.erase i, |A (i : ι) (j : ι)| < |A (i : ι) (i : ι)|
    have hs : (univ.erase i).map emb ⊆ univ.erase (i : ι) := by
      intro j hj
      obtain ⟨x,hx,rfl⟩ := mem_map.mp hj
      exact mem_erase.mpr ⟨fun hxi => (mem_erase.mp hx).1 (Subtype.ext hxi), mem_univ _⟩
    apply lt_of_le_of_lt _ (h i i.property)
    have hsum := sum_le_sum_of_subset_of_nonneg
      (f := fun j => |A i.val j|) hs (by intro; intros; exact abs_nonneg _)
    rw [sum_map] at hsum
    exact hsum
  have hr : M.rank ≤ A.rank := Matrix.rank_submatrix_le A _ _
  rw [Matrix.rank_of_isUnit M hM, Fintype.card_coe] at hr
  exact hr

theorem clipped_budget (A : Matrix ι ι ℝ) (acc : ι → ι → ℝ)
    (hd : ∀ i, |A i i| ≤ 1)
    (he : ∀ i j, min 1 |A i j| ≤ acc i j) :
    ∑ i, |A i i| ≤ (A.rank : ℝ) + ∑ i, ∑ j ∈ univ.erase i, acc i j := by
  let row (i : ι) := ∑ j ∈ univ.erase i, acc i j
  let S := univ.filter (fun i => row i < |A i i|)
  have hn (i j : ι) : 0 ≤ acc i j :=
    (le_min zero_le_one (abs_nonneg _)).trans (he i j)
  have hr (i : ι) : 0 ≤ row i := sum_nonneg (fun j _ => hn i j)
  have hS : S.card ≤ A.rank := by
    apply dominant_minor
    intro i hi
    have h := (mem_filter.mp hi).2
    apply lt_of_le_of_lt _ h
    apply sum_le_sum
    intro j hj
    have ht : acc i j ≤ row i := single_le_sum (fun j _ => hn i j) hj
    exact unclipped_entry (he i j) (lt_of_le_of_lt ht (h.trans_le (hd i)))
  calc
    _ ≤ ∑ i, ((if i ∈ S then (1:ℝ) else 0) + row i) := by
      apply sum_le_sum
      intro i _
      by_cases hi : i ∈ S
      · rw [if_pos hi]
        exact (hd i).trans (le_add_of_nonneg_right (hr i))
      rw [if_neg hi, zero_add]
      exact le_of_not_gt (fun ht => hi (mem_filter.mpr ⟨mem_univ i, ht⟩))
    _ = (S.card : ℝ) + ∑ i, row i := by
      rw [sum_add_distrib, ← sum_filter]
      simp
    _ ≤ _ := add_le_add (by exact_mod_cast hS) le_rfl

variable [Fintype κ]

omit [DecidableEq ι] in
theorem crossed_rank (X Y : ι → κ → ℝ) (M : Matrix ι ι ℝ)
    (h : ∀ i j, M i j = (∑ a, X i a * Y j a) * (∑ a, X j a * Y i a)) :
    M.rank ≤ Fintype.card κ ^ 2 := by
  let L : Matrix ι (κ × κ) ℝ := Matrix.of (fun i z => X i z.1 * Y i z.2)
  let R : Matrix (κ × κ) ι ℝ := Matrix.of (fun z j => Y j z.1 * X j z.2)
  have hLR : M = L*R := by
    ext i j
    rw [h, Matrix.mul_apply, Fintype.sum_prod_type, sum_mul]
    apply sum_congr rfl
    intro a _
    rw [mul_sum]
    apply sum_congr rfl
    intro b _
    simp only [L, R, Matrix.of_apply]
    ring
  rw [hLR]
  have ht := (Matrix.rank_mul_le_left L R).trans L.rank_le_card_width
  simpa [sq] using ht

theorem sample_budget (X Y : ι → κ → ℝ) (acc : ι → ι → ℝ)
    (hd : ∀ i, |∑ a, X i a * Y i a| ≤ 1)
    (he : ∀ i j, min 1 |(∑ a, X i a * Y j a)*(∑ a, X j a * Y i a)| ≤ acc i j) :
    ∑ i, (∑ a, X i a * Y i a)^2 ≤ (Fintype.card κ : ℝ)^2 +
        ∑ i, ∑ j ∈ univ.erase i, acc i j := by
  let M : Matrix ι ι ℝ := Matrix.of
    (fun i j => (∑ a, X i a * Y j a) * (∑ a, X j a * Y i a))
  have hdiag (i : ι) : |M i i| = (∑ a, X i a * Y i a)^2 := by
    simp only [M, Matrix.of_apply, ← sq]
    exact abs_of_nonneg (sq_nonneg _)
  have hb : ∀ i, |M i i| ≤ 1 := by
    intro i
    rw [hdiag, ← sq_abs]
    nlinarith [hd i, abs_nonneg (∑ a, X i a * Y i a)]
  have h := clipped_budget M acc hb he
  simp_rw [hdiag] at h
  have hr := crossed_rank X Y M (fun _ _ => rfl)
  exact h.trans (add_le_add (by exact_mod_cast hr) le_rfl)

end Tables

theorem sample_average (hn : 0 < n) (hb : n*d ≤ r^2+n*(n-1)*e) :
    d ≤ r^2/n+(n-1)*e := by
  rw [← sub_le_iff_le_add, le_div_iff₀ hn]
  linarith

theorem sample_rounding (hn : 0 < n) (hu : 0 ≤ u) (hr : 0 ≤ r)
    (h₁ : r ≤ n*u) (h₂ : (n-1)*u ≤ r)
    (h : d ≤ r^2/n+(n-1)*u^2) : d ≤ 2*r*u := by
  have h₃ : r^2/n ≤ r*u := by
    rw [div_le_iff₀ hn]
    nlinarith [mul_le_mul_of_nonneg_left h₁ hr]
  linarith [mul_le_mul_of_nonneg_right h₂ hu]

theorem sector_square (h : p*x^2 ≤ p*y) (hp : 0 < p) : x^2 ≤ y :=
  (mul_le_mul_iff_right₀ hp).mp h

theorem two_arm_square {ι : Type*} [Fintype ι] (w f : ι → ℝ)
    (h : ∀ i, 0 ≤ w i) (hn : ∑ i, w i = 1) :
    (∑ i, w i * f i)^2 ≤ ∑ i, w i * (f i)^2 := by
  let μ := ∑ i, w i * f i
  have he : 0 ≤ ∑ i, w i * (f i - μ)^2 :=
    sum_nonneg (fun i _ => mul_nonneg (h i) (sq_nonneg _))
  have eq : (∑ i, w i * (f i - μ)^2) =
      (∑ i, w i * (f i)^2) - 2*μ*μ + μ^2 := by
    calc
      _ = ∑ i, (w i * (f i)^2 - 2*μ*(w i * f i) + μ^2 * w i) :=
        sum_congr rfl (by intro i _; ring)
      _ = _ := by
        rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, ← mul_sum, hn, mul_one]
  rw [eq] at he
  change μ^2 ≤ _
  linarith

theorem doubling {m' : ℕ} (hx : 0 ≤ x) (h : x^m' ≤ y) (hy : y^2 ≤ z) :
    x^(2*m') ≤ z := by
  rw [mul_comm, pow_mul]
  exact (pow_le_pow_left₀ (pow_nonneg hx m') h 2).trans hy

theorem two_hits (hx : a+b ≤ 1+w) (h : x ≤ a) (h' : x ≤ b) :
    2*x-1 ≤ w := by linarith

theorem hits_in_both {ι : Type*} [Fintype ι] (f g : ι → ℝ)
    (hf : ∀ i, f i ≤ 1) (hg : ∀ i, g i ≤ 1)
    (hp : p < (∑ i, f i)+(∑ i, g i) - (Fintype.card ι:ℝ))
    (hp' : (Fintype.card ι : ℝ)*x < p) :
    ∃ i, x < f i * g i := by
  by_contra! h
  have ht : (∑ i, f i) + (∑ i, g i) ≤ ∑ _i : ι, (1+x) := by
    rw [← sum_add_distrib]
    exact sum_le_sum (fun i _ => by nlinarith [h i, hf i, hg i])
  rw [sum_const, card_univ, nsmul_eq_mul] at ht
  linarith

theorem rejected_pair (hd : 0 < d) (h : d^2 ≤ t)
    (hm : t ≤ a) (hp : p*a ≤ e) (hp' : 0 ≤ p) :
    p ≤ e/d^2 := by
  rw [le_div_iff₀ (sq_pos_of_pos hd)]
  exact (mul_le_mul_of_nonneg_left (h.trans hm) hp').trans hp

theorem rank_one_cost (ha : 0 ≤ a) (ha' : a ≤ 1) (hb' : b ≤ 1)
    (h : a*b ≤ d) : a*b ≤ min 1 d :=
  le_min ((mul_le_of_le_one_right ha hb').trans ha') h

theorem dyadic_loss {n' : ℕ} (h : x^n' ≤ 1/2) (m' : ℕ) (hx : 0 ≤ x) :
    x^(n'*2^m') ≤ (1/2:ℝ)^(2^m') := by
  rw [pow_mul]
  exact pow_le_pow_left₀ (pow_nonneg hx _) h _

theorem pivot_below (hu : 0 < u) (hw : w ≤ v/u) : u*w ≤ v := by
  rw [le_div_iff₀ hu] at hw
  rwa [mul_comm]

theorem pivot_cross (hu : 0 < u) (hw : 0 < w) (hx : 0 < x) :
    v/(u*(w/x)) = v*x/(u*w) := by
  field_simp

#print axioms pivot_below
#print axioms pivot_cross
#print axioms privacy_swap
#print axioms inverse_count
#print axioms spectral_count
#print axioms shear_mismatch
#print axioms exchange_min
#print axioms exchange_cost
#print axioms mismatch_bound
#print axioms exchange_tail
#print axioms crossed_majorant
#print axioms unclipped_entry
#print axioms dominant_det
#print axioms dominant_minor
#print axioms clipped_budget
#print axioms crossed_rank
#print axioms sample_budget
#print axioms sample_average
#print axioms sample_rounding
#print axioms sector_square
#print axioms two_arm_square
#print axioms doubling
#print axioms two_hits
#print axioms hits_in_both
#print axioms rejected_pair
#print axioms rank_one_cost
#print axioms dyadic_loss
end Secret250
