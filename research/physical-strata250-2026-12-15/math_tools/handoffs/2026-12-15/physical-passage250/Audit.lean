import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Analysis.MeanInequalities
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite comparisons for PSG. Integral kernels, probabilities and limits are in README. -/
noncomputable section
namespace Passage250
variable {a b c d e f g h i j k l m p q r s t u v w x y z : ℝ}

/- Ordinary three-slice shift and a swap on the same base. -/
theorem mesh_count (n : ℕ) : n*(n-1) = 2*((n-1)*n/2) := by
  rcases Nat.even_or_odd n with ⟨k,hk⟩ | ⟨k,hk⟩
  · rw [Nat.mul_comm n, hk, ← two_mul, ← Nat.mul_assoc, Nat.mul_comm (2*k-1),
        Nat.mul_assoc, Nat.mul_div_cancel_left _ (by decide : 0 < 2)]
  · rw [Nat.mul_comm n, hk, Nat.add_sub_cancel, Nat.mul_assoc,
        Nat.mul_div_cancel_left _ (by decide : 0 < 2)]

theorem support_margin (h₁ : 0 < h) (h₂ : 4*h < 4-l) :
    l < 4-3*h := by linarith

theorem three_slice_ratio (hc : 0 < c) (hd : 0 < d) (hr : 0 < r) (hz : 0 < z) :
    (a*b*r/z)/(c*d*r/z)=(a*b)/(c*d) := by field_simp

theorem matched_swap (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (hz : 0 < z) :
    ((a/z)*(d/z))/((b/z)*(c/z))=(a/b)/(c/d) := by field_simp

theorem drift_tail (hb : 0 ≤ b) (he : e ≤ y+b*(x+c)+c)
    (hx : x ≤ s) : e ≤ b*s+y+(1+b)*c := by
  linarith [mul_le_mul_of_nonneg_left hx hb]

theorem linear_recursion (E : ℕ → ℝ) (N : ℕ) (ht : 0 ≤ t)
    (hs : E 0 ≤ a) (hb : ∀ j < N, E (j+1) ≤ t*E j+b) :
    E N ≤ t^N*a+(∑ j ∈ Finset.range N, t^j)*b := by
  induction N with
  | zero => simpa using hs
  | succ n ih =>
    have hi := ih fun j hj => hb j (by omega)
    have hr := (hb n (by omega)).trans
      (add_le_add_left (mul_le_mul_of_nonneg_left hi ht) _)
    rw [Finset.sum_range_succ', pow_succ]
    simp only [pow_succ, pow_zero, ← Finset.sum_mul]
    linarith

theorem sign_square (h₂ : |b| ≤ 1) (h₃ : |c| ≤ 1)
    (h₄ : |a-c| ≤ 2*x) (h₅ : |b-c| ≤ 2*y) :
    c^2-a*b ≤ 2*(x+y) := by
  have hr : |(c-a)*b| ≤ 2*x := by
    rw [abs_mul, abs_sub_comm]
    exact (mul_le_of_le_one_right (abs_nonneg _) h₂).trans h₄
  have hs : |c*(c-b)| ≤ 2*y := by
    rw [abs_mul, abs_sub_comm]
    exact (mul_le_of_le_one_left (abs_nonneg _) h₃).trans h₅
  linarith [(le_abs_self _).trans hr, (le_abs_self _).trans hs]

theorem reflection_loss (h₁ : a-c ≤ m) (h₂ : m-u ≤ 2*(e+f)) (h₃ : u ≤ 0)
    (h₄ : f ≤ e+c) : a ≤ 4*e+3*c := by linarith

theorem count_budget (F : ℝ → ℝ) (hm : Monotone F)
    (hs : ∀ x y, 0 ≤ x → 1 ≤ y → F (y*x) ≤ y*F x)
    (hx : 0 ≤ x) (hc : 1 ≤ c) (he : e ≤ c*x) (hu : u ≤ x)
    (hf : f ≤ F (e+u)+u) (ht : x ≤ F x) : f ≤ (c+2)*F x := by
  have h₁ : e+u ≤ (c+1)*x := by linarith
  have h₂ := (hm h₁).trans (hs x (c+1) hx (by linarith))
  linarith

theorem cap_bad (hf : 0 ≤ f) (hu : f ≤ 1) :
    f*p ≤ t*(f*q)+max (p-t*q) 0 := by
  rcases le_total (p-t*q) 0 with h | h
  · rw [max_eq_right h]
    linarith [mul_nonpos_of_nonneg_of_nonpos hf h]
  rw [max_eq_left h]
  linarith [mul_le_of_le_one_left h hu]

theorem cap_recursion (hb : b ≤ d)
    (he : e ≤ f+b) (hf : f ≤ c*d) : e ≤ (c+1)*d := by linarith

theorem cap_rate (hp : p < 1) (hu : v ≤ (1-p)*x-p*c) :
    (v+p*c)/(1-p) ≤ x := by
  rw [div_le_iff₀ (by linarith : 0 < 1-p)]
  linarith

theorem capped_pair (hb : 0 ≤ b) (hv : v ≤ b) :
    min c (max 0 u)-b ≤ min c (max 0 (u-v)) := by
  apply le_min
  · linarith [min_le_left c (max 0 u)]
  have hd := min_le_right c (max 0 u)
  rcases le_total u 0 with h | h
  · rw [max_eq_left h] at hd ⊢
    linarith [le_max_left (0 : ℝ) (u-v)]
  rw [max_eq_right h] at hd ⊢
  linarith [le_max_right (0 : ℝ) (u-v)]

theorem swap_fraction (hb : 0 ≤ b) (ha : 1/2 ≤ a) : b/2 ≤ b*a := by
  linarith [mul_le_mul_of_nonneg_left ha hb]

theorem swap_threshold (ht : v ≤ t) (hw : b < u) : b-t < u-v := by linarith

/- Arithmetic for the quotient heat model. -/
theorem pair_short (hx : x < y/2) (hz : z < y/2)
    (hw : w ≤ x+z) : w < y := by linarith

theorem heat_zero : (1+2*x)/3+2*((1-x)/3)=1 := by ring

theorem heat_product_zero :
    ((1+2*x)/3)*((1+2*y)/3)+2*((1-x)/3)*((1-y)/3)=(1+2*x*y)/3 := by ring

theorem heat_product_nonzero :
    ((1+2*x)/3)*((1-y)/3)+((1-x)/3)*((1+2*y)/3)+
      ((1-x)/3)*((1-y)/3)=(1-x*y)/3 := by ring

theorem subspace_bound : 2*(17/16:ℝ)^32*32^2 < 3^16 := by norm_num

theorem short_tick : 3*(125/128:ℝ)^64 < 1 := by norm_num

theorem short_increment (hx : 125/128 < x) : 2*(1-x)/3 < 1/64 := by linarith

theorem rare_tick : (65/64:ℝ)^32 < 2 := by norm_num

theorem small_atom : (1+2/(3:ℝ)^12)^2 < 3 := by norm_num

theorem char_tail (hm : 32 ≤ m) (hh : 3/2 ≤ h) :
    m/2-8*h*(m/16-1) ≤ 12-m/4 := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hh) (show 0 ≤ m/16-1 by linarith)]

theorem bridge_cost (ha : a ≤ 1+e) (hb : 1-e ≤ b) (he : e ≤ 1/3) :
    a ≤ 2*b := by linarith

theorem positive_sign (he : e ≤ 1/81) (hd : 0 < d) (hw : d ≤ 1+e)
    (ha : (1-1/(3:ℝ)^12)/3*(1-e) ≤ a) : 1/4 ≤ a/d := by
  rw [le_div_iff₀ hd]
  linarith

theorem collision {ι : Type*} (s : Finset ι) (f : ι → ℝ)
    (h : ∀ i ∈ s, 0 ≤ f i ∧ f i ≤ b) (hu : ∑ i ∈ s, f i=1) :
    ∑ i ∈ s, f i^2 ≤ b := by
  calc
    _ ≤ ∑ i ∈ s, b*f i := by
      refine Finset.sum_le_sum fun i hi => ?_
      rw [pow_two]
      exact mul_le_mul_of_nonneg_right (h i hi).2 (h i hi).1
    _ = b := by rw [← Finset.mul_sum, hu, mul_one]

theorem rank_cost (h₁ : 0 < d) (h₂ : 0 < b) (he : e ≤ d)
    (ha : 1-e ≤ 1-d+d*a) (hb : a^2 ≤ b*m) : (1-e/d)^2/b ≤ m := by
  have hl : 1-e/d ≤ a := by
    rw [sub_le_comm, le_div_iff₀ h₁]
    linarith
  have hx : 0 ≤ 1-e/d := sub_nonneg.mpr (by rw [div_le_iff₀ h₁]; linarith)
  rw [div_le_iff₀ h₂]
  nlinarith

theorem grid_separation (hu : 0 < u) (hw : 0 < w) :
    u/2 < u ∧ 0 < u/2+w/2048 := by constructor <;> linarith

theorem fine_side (hh : h ≤ 21/10) (hu : u ≤ h/2048) (hw : w ≤ h) :
    u < 1/512 ∧ u/2+w/2048 < 1/512 := by constructor <;> linarith

theorem squeezed_side (hh : 19/10 ≤ h) (hu : u = h/(8*2048)) :
    3/2 < h-2047*u := by linarith

theorem wrong_side (he : 1/4 ≤ x) (ha : x ≤ y+e) : 1/4-e ≤ y := by linarith

#print axioms mesh_count
#print axioms support_margin
#print axioms three_slice_ratio
#print axioms matched_swap
#print axioms drift_tail
#print axioms linear_recursion
#print axioms sign_square
#print axioms reflection_loss
#print axioms count_budget
#print axioms cap_bad
#print axioms cap_recursion
#print axioms cap_rate
#print axioms capped_pair
#print axioms swap_fraction
#print axioms swap_threshold
#print axioms pair_short
#print axioms heat_zero
#print axioms heat_product_zero
#print axioms heat_product_nonzero
#print axioms subspace_bound
#print axioms short_tick
#print axioms short_increment
#print axioms rare_tick
#print axioms small_atom
#print axioms char_tail
#print axioms bridge_cost
#print axioms positive_sign
#print axioms collision
#print axioms rank_cost
#print axioms grid_separation
#print axioms fine_side
#print axioms squeezed_side
#print axioms wrong_side

end Passage250
