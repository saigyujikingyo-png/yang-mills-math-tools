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
namespace Loom263

/- No model of the Wilson integrals in this file. -/


variable {a b c d e f g h i j k l m n p q r s t u v w x y z : ℝ}



/- LMM8–16 -/
theorem sign_split : a + b - 2*b = a - b := by ring

theorem sign_dom (ha : 0 ≤ a) (hb : 0 ≤ b) :
    |a - b| ≤ a+b := by rw [abs_le]; constructor <;> linarith

theorem compression_interval (h : |2*y-t| ≤ x) :
    (t-x)/2 ≤ y ∧ y ≤ (t+x)/2 := by
  rw [abs_le] at h
  constructor <;> linarith

theorem between_zero_one (h : |2*y-1| ≤ 1) :
    0 ≤ y ∧ y ≤ 1 := by
  rw [abs_le] at h
  constructor <;> linarith

theorem sandwich (h : a ≤ b) (j : b ≤ c) (k : c ≤ a) :
    b = a ∧ c = a := by constructor <;> linarith

theorem pin (ha : 0 ≤ a) (hb : a ≤ 1) (hf : 0 < t)
    (ht : a*t ≤ a^2*t) : a = 0 ∨ a = 1 := by
  have hx := (mul_le_mul_iff_left₀ hf).mp ht
  have hv : a * (a-1) = 0 := by nlinarith
  rcases mul_eq_zero.mp hv with h|h
  · exact Or.inl h
  · exact Or.inr (by linarith)

theorem trace_separate {ι : Type*} (s : Finset ι) (w g : ι → ℝ)
    (hw : ∀ j ∈ s, 0 < w j) (hg : ∀ j ∈ s, 0 ≤ g j)
    (hz : ∑ j ∈ s, w j * g j ≤ 0) (i : ι) (hi : i ∈ s) : g i = 0 := by
  have h := Finset.single_le_sum
    (f := fun j => w j * g j)
    (fun j hj => mul_nonneg (hw j hj).le (hg j hj)) hi
  have k : w i * g i ≤ 0 := le_trans h hz
  exact le_antisymm (nonpos_of_mul_nonpos_right k (hw i hi)) (hg i hi)

theorem two_limits (h : a ≤ b) (k : 0 ≤ 2*a-2*b) :
    2*a-2*b = 0 := by linarith

theorem strong_from_weak (h : a ≤ c) (k : c-b ≤ t) :
    a+c-2*b ≤ 2*t := by linarith

theorem square_gap : a*c+b*d-a*d-b*c = (a-b)*(c-d) := by ring

theorem heat_gap (h : a ≤ b) (k : c ≤ d) :
    0 ≤ (a-b)*(c-d) := mul_nonneg_of_nonpos_of_nonpos (by linarith) (by linarith)

/- LMM19–35 -/
theorem orthogonal_loss (h : a+b ≤ c) (h₁ : 0 ≤ b) (h₂ : c ≤ a) :
    b = 0 := by linarith

theorem normalized_cut (h : 0 < z) (hi : 0 ≤ a) (hj : a ≤ z*(m-j)) :
    0 ≤ a/z ∧ a/z ≤ m-j :=
  ⟨div_nonneg hi h.le, (div_le_iff₀ h).mpr (by linarith)⟩

theorem mismatch (ha : a ≤ b) (hb : c ≤ b) :
    b+b-a-c = (b-a)+(b-c) ∧ 0 ≤ b+b-a-c := by
  constructor <;> linarith

theorem claim_tail (h : (1-m)^2 ≤ 1-d) (hd : d ≤ 1) :
    1-Real.sqrt (1-d) ≤ m := by
  have hsq := Real.sq_sqrt (show 0 ≤ 1-d by linarith)
  have hn := Real.sqrt_nonneg (1-d)
  nlinarith

theorem slant_coords : (x+z)-(y+z) = x-y ∧ (x+z)+(y+z) = x+y+2*z := by
  constructor <;> ring

theorem diagonal_covector : (u+v)*(u-v) = u^2-v^2 := by ring

theorem mirror_cs (ha : a^2 ≤ z) (hb : b^2 ≤ z) (h : x ≤ a*b) :
    x ≤ z := by nlinarith [sq_nonneg (a-b)]

theorem fourier_strip (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : a ≤ b)
    (hd : x ≤ a^2) : x ≤ b^2 := by nlinarith

/- LMM37–49 -/
theorem predict_identity : 2*y*z-z^2 = y^2-(y-z)^2 := by ring

theorem norm_clip :
    2*y*z-z^2 ≤ y^2 := by nlinarith [sq_nonneg (y-z)]

theorem angular_error (h : a ≤ b+c) (k : b ≤ d+e)
    (l : c ≤ d+e) : a ≤ 2*d+2*e := by linarith

theorem angular_clip (h : |v| ≤ k) (hb : 0 ≤ b) :
    |v*b| ≤ k*b := by rw [abs_mul, abs_of_nonneg hb]; exact mul_le_mul_of_nonneg_right h hb

theorem cauchy_cost (hu : 0 < u) (hx : 0 < x) (hc : u ≤ x) :
    u*(u/x) ≤ x := by
  rw [← mul_div_assoc, div_le_iff₀ hx]
  exact mul_self_le_mul_self hu.le hc

theorem multigroup_price :
    (m*r-g) + ((m-1)*p-a) + ((a+g)-(m-1)*(p+r)) = r := by ring

theorem probability_cut (ha : a ≤ n) (ht : 0 < t)
    (he : t*x ≤ a) : x ≤ n/t := by
  rw [le_div_iff₀ ht]
  linarith

theorem rank_likelihood (hm : 0 < m)
    (he : x*m*w ≤ n*w) : x*w ≤ (n/m)*w := by
  rw [div_mul_eq_mul_div, le_div_iff₀ hm]
  linarith

theorem first_moment_tail {ι : Type*} (s : Finset ι) (w g : ι → ℝ)
    (hw : ∀ j ∈ s, 0 ≤ w j) (hg : ∀ j ∈ s, t ≤ g j)
    (hh : ∑ j ∈ s, w j * g j ≤ 1) : t * ∑ j ∈ s, w j ≤ 1 := by
  rw [Finset.mul_sum]
  refine le_trans (Finset.sum_le_sum ?_) hh
  intro j hj
  rw [mul_comm]
  exact mul_le_mul_of_nonneg_left (hg j hj) (hw j hj)

theorem force_info (he : e < d/8) (hb : b ≤ d/4) (ha : d ≤ b+2*e+s) :
    d/2 ≤ s := by linarith

/- LMM50–52 -/
theorem truncated_geometric_low (h : 0 < t) : t*u*(u/t) = u^2 := by
  field_simp

theorem truncated_geometric_high (h : 0 < u) : t*u*(t/u) = t^2 := by
  field_simp

theorem next_sv {ι : Type*} (s : Finset ι) (f : ι → ℝ)
    (h : ∀ j ∈ s, t^2 ≤ (f j)^2) :
    (s.card : ℝ) * t^2 ≤ ∑ j ∈ s, (f j)^2 := by
  simpa only [Finset.sum_const, nsmul_eq_mul] using
    (Finset.sum_le_sum h)

theorem head_penalty (hh : (1+r)*l^2 ≤ 1)
    (hk : d^2*(1+r) = 16*x^2) : (x*l)^2 ≤ (d/4)^2 := by
  have ha := mul_le_mul_of_nonneg_left hh (sq_nonneg d)
  nlinarith [congrArg (fun z : ℝ => z*l^2) hk]

theorem price_lower (h₁ : a+b ≤ d/2) (h₂ : c^2 ≤ (d/4)^2)
    (hd : 0 < d) (h : d ≤ a+b+c+p) : d/4 ≤ p := by nlinarith

theorem inner_product_scale (hn : 0 < n) :
    n * (1/n^2) = 1/n := by field_simp

#print axioms sign_split
#print axioms sign_dom
#print axioms compression_interval
#print axioms between_zero_one
#print axioms sandwich
#print axioms pin
#print axioms trace_separate
#print axioms two_limits
#print axioms strong_from_weak
#print axioms square_gap
#print axioms heat_gap
#print axioms orthogonal_loss
#print axioms normalized_cut
#print axioms mismatch
#print axioms claim_tail
#print axioms slant_coords
#print axioms diagonal_covector
#print axioms mirror_cs
#print axioms fourier_strip
#print axioms predict_identity
#print axioms norm_clip
#print axioms angular_error
#print axioms angular_clip
#print axioms cauchy_cost
#print axioms multigroup_price
#print axioms probability_cut
#print axioms rank_likelihood
#print axioms first_moment_tail
#print axioms force_info
#print axioms truncated_geometric_low
#print axioms truncated_geometric_high
#print axioms next_sv
#print axioms head_penalty
#print axioms price_lower
#print axioms inner_product_scale

end Loom263
