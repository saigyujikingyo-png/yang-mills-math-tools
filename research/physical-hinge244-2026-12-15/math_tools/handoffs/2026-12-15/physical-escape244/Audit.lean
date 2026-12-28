import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset

/- ESC only. Finite inequalities, no model of the lattice integrals. -/
noncomputable section
namespace Escape244
open Finset
variable {ι κ : Type*}

theorem score_split (s : Finset ι) (p v : ι → ℝ) {b : ℝ}
    (hp : ∀ i ∈ s, 0 ≤ p i) (hv : ∀ i ∈ s, b ≤ v i) :
    b * (∑ i ∈ s, p i) ≤ ∑ i ∈ s, p i * v i := by
  rw [mul_comm, sum_mul]
  exact sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (hv i hi) (hp i hi)

theorem normalized_piece {r d a : ℝ} (hd : 0 < d) (ha : 0 ≤ a)
    (h : r ≤ d) : r*(a/d) ≤ a := by
  rw [← mul_div_assoc, div_le_iff₀ hd]
  nlinarith

theorem through_all (s : Finset ι) (t : Finset κ)
    (z w b : ι → ℝ) (v : ι → κ → ℝ)
    (hw : ∀ j ∈ s, 0 ≤ w j)
    (hb : ∀ j ∈ s, ∑ i ∈ t, v j i ≤ b j)
    (hz : ∀ j ∈ s, z j = w j * b j) :
    ∑ i ∈ t, ∑ j ∈ s, w j * v j i ≤ ∑ j ∈ s, z j := by
  rw [sum_comm]
  apply sum_le_sum
  intro j hj
  rw [← mul_sum, hz j hj]
  exact mul_le_mul_of_nonneg_left (hb j hj) (hw j hj)

theorem trace_test (s : Finset ι) (v d : ι → ℝ) {c B : ℝ}
    (hh : ∀ i ∈ s, c * d i ≤ v i) (hb : ∑ i ∈ s, v i ≤ B) :
    c*(∑ i ∈ s, d i) ≤ B := by
  rw [mul_sum]
  exact (sum_le_sum hh).trans hb

theorem variance_chain (u : ℕ → ℝ) (n : ℕ) :
    ∑ i ∈ range n, (u (i+1) - u i) = u n - u 0 := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [sum_range_succ, ih]
    ring

theorem residual_rank (s : Finset ι) (v : ι → ℝ) {c e C B : ℝ}
    (hC : 0 ≤ C) (h : ∀ i ∈ s, c ≤ e+C*v i) (hv : ∑ i ∈ s, v i ≤ B) :
    s.card * (c-e) ≤ C*B := by
  calc
    _ = ∑ _i ∈ s, (c-e) := by simp [mul_sub]
    _ ≤ ∑ i ∈ s, C*v i := by
      apply sum_le_sum
      intro i hi
      linarith [h i hi]
    _ ≤ C*B := by rw [← mul_sum]; exact mul_le_mul_of_nonneg_left hv hC

theorem score_cut {a b x y : ℝ} (ha : 0 ≤ a) (hb : b ≤ y)
    (h : x^2 ≤ a*b) : x^2 ≤ a*y := h.trans (mul_le_mul_of_nonneg_left hb ha)

theorem replica {a B : ℝ} (hB : 0 ≤ B)
    (h : a^2 ≤ B*a) : a ≤ B := by
  by_contra! hn
  nlinarith

theorem sphere_trace {z s : ℝ} (hs : 0 < s) (hz : 1-z ≤ 3/(2*s)) :
    1-z^2 ≤ 3/s := by
  have he : 2*(3/(2*s)) = 3/s := by field_simp
  nlinarith [sq_nonneg (1-z)]

theorem row_factor {β : ℝ} (hβ : 0 < β) :
    54*β/(114*β-6*β) = 1/2 := by
  apply (div_eq_iff (by linarith : 114*β-6*β ≠ 0)).2
  ring

theorem weights (s : Finset ι) (u c : ι → ℝ) {w r : ℝ} (hw : 0 ≤ w)
    (hr : 0 < r) (hc : ∀ i ∈ s, 0 ≤ c i) (h : ∑ i ∈ s, c i ≤ r)
    (hu : ∀ i ∈ s, u i ≤ w/r) : ∑ i ∈ s, c i * u i ≤ w := by
  calc
    _ ≤ ∑ i ∈ s, c i * (w/r) :=
      sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (hu i hi) (hc i hi)
    _ = (∑ i ∈ s, c i) * (w/r) := by rw [sum_mul]
    _ ≤ w := normalized_piece hr hw h

theorem weight_step {d p e u v : ℝ} (h : d ≤ p + e)
    (k : v + e ≤ u) : d+v ≤ p+u := by linarith

theorem cross_ratio {b m r x : ℝ} (hm : 0 ≤ m)
    (h : x ≤ 18*b*(2*r)) : m*2*x ≤ 72*b*m*r := by
  nlinarith [mul_le_mul_of_nonneg_left h hm]

theorem positive_comparison (s : Finset ι) (p q : ι → ℝ) {c : ℝ}
    (h : ∀ i ∈ s, p i ≤ c*q i) : ∑ i ∈ s, p i ≤ c * ∑ i ∈ s, q i := by
  rw [mul_sum]
  exact sum_le_sum h

theorem dense_transfer {p q c : ℝ} (hp : 0 ≤ p) (h : p ≤ c*q) :
    p^2 ≤ c^2*q^2 := by nlinarith

theorem count_cut {a b t : ℝ} (h : a ≤ t*b) (ht : 0 ≤ t)
    (hb : b ≤ 1) : a ≤ t := by nlinarith

theorem cap_telescope (s : Finset ι) (a b : ι → ℝ)
    (h : ∀ i ∈ s, a i ≤ b i) :
    ∑ i ∈ s, a i ≤ ∑ i ∈ s, b i := sum_le_sum h

theorem denominator {z : ℝ} (h : z^2 < 1) :
    1/(1-z^2) ≤ (1+z^2)/(1-z^2)^2 := by
  have hg : 0 < 1-z^2 := by linarith
  field_simp
  nlinarith

theorem variance_inverse {u v d : ℝ} (hd : 0 ≤ d) (h : v ≤ d*u) :
    (1+d)⁻¹ * (u+v) ≤ u := by
  rw [inv_mul_le_iff₀ (by linarith : 0 < 1+d)]
  nlinarith

theorem contraction_weight {c t u r : ℝ} (h : c*t ≤ u-r) : r ≤ u-c*t := by linarith

theorem square_error {e x y z : ℝ} (he : 0 ≤ e) (hx : 0 ≤ x)
    (hz : 0 ≤ z) (h : x ≤ y+e*z) (hy : y ≤ z) :
    x^2 ≤ y^2 + ((1+e)^2-1)*z^2 := by
  calc
    _ ≤ (y+e*z)^2 := by nlinarith
    _ ≤ _ := by nlinarith [mul_nonneg (mul_nonneg he hz) (sub_nonneg.mpr hy)]

theorem relative_error {x y z w a : ℝ} (hz : 0 < z) (hw : 0 < w)
    (hy : 0 ≤ y) (h : x ≤ y + a*z) (k : w ≤ z) :
    1-y/w ≤ 1-x/z+a := by
  have hb : y/z ≤ y/w := div_le_div_of_nonneg_left hy hw k
  have ha : x/z ≤ y/z + a := by
    rw [div_le_iff₀ hz, add_mul, div_mul_cancel₀ _ hz.ne']
    exact h
  linarith

theorem bath_sum (s : Finset ι) (e f : ι → ℝ) {c : ℝ}
    (h : ∀ j ∈ s, c*e j ≤ f j) :
    c * (∑ j ∈ s, e j) ≤ ∑ j ∈ s, f j := by
  rw [mul_sum]
  exact sum_le_sum h

theorem signed_pair {e : ℝ} : 1-2*e ≤ |1-2*e| := le_abs_self _

theorem signs_product (e : ℕ → ℝ) (he : ∀ i, 0 ≤ e i) (n : ℕ) :
    1 - 2 * ∑ i ∈ range n, e i ≤ ∏ i ∈ range n, |1 - 2*e i| := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [sum_range_succ, prod_range_succ]
    have h := sum_nonneg (s := range n) (fun i _ => he i)
    have k := abs_nonneg (1 - 2*e n)
    have hp := prod_nonneg (s := range n) (fun i _ => abs_nonneg (1-2*e i))
    have hq := signed_pair (e := e n)
    by_cases ht : 1 - 2*e n < 0
    · nlinarith [mul_nonneg hp k]
    · nlinarith [mul_le_mul_of_nonneg_right ih (le_of_not_gt ht),
        mul_le_mul_of_nonneg_left hq hp, mul_nonneg h (he n)]

theorem sparse_max {a t : ℝ} (ht : 1 < t) (ha : 0 < a) :
    (t^2*a-1)*(1-a)/(t^2*a-a) ≤ (t-1)/(t+1) := by
  have hh : 0 < t^2*a-a := by nlinarith [mul_pos (by nlinarith : 0 < t^2-1) ha]
  rw [div_le_div_iff₀ hh (by linarith : 0 < t+1)]
  nlinarith [mul_nonneg (show 0 ≤ t+1 by linarith) (sq_nonneg (t*a-1))]

#print axioms score_split
#print axioms normalized_piece
#print axioms through_all
#print axioms trace_test
#print axioms variance_chain
#print axioms residual_rank
#print axioms score_cut
#print axioms replica
#print axioms sphere_trace
#print axioms row_factor
#print axioms weights
#print axioms weight_step
#print axioms cross_ratio
#print axioms positive_comparison
#print axioms dense_transfer
#print axioms count_cut
#print axioms cap_telescope
#print axioms denominator
#print axioms variance_inverse
#print axioms contraction_weight
#print axioms square_error
#print axioms relative_error
#print axioms bath_sum
#print axioms signed_pair
#print axioms signs_product
#print axioms sparse_max
end Escape244
