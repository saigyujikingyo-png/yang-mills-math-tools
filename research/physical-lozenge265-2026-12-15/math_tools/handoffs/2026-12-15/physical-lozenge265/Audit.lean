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
namespace Lozenge265

/- No model of the Wilson integrals in this file. -/


variable {a b c d e f g h i j k l m n p q r s t u v w x y z : ℝ}



/- LZG4–10. Ordered scalar and Gram steps. -/
theorem support_convex (hb : b ≤ a)
    (hx : 0 ≤ x) (hu : u ≤ b*x) (hv : -b*x ≤ u) :
    |u| ≤ a*x := by
  have h := mul_le_mul_of_nonneg_right hb hx
  exact abs_le.mpr ⟨by linarith, by linarith⟩

theorem mesh_control (hw : 0 ≤ w)
    (h₁ : |u-a*w*x| ≤ |v-a*x|) (h₂ : |v-a*x| ≤ e) :
    |u-w*v| ≤ (1+w)*e := by
  obtain ⟨h₃,h₄⟩ := abs_le.mp (h₁.trans h₂)
  obtain ⟨h₅,h₆⟩ := abs_le.mp h₂
  have h₇ := mul_le_mul_of_nonneg_left h₅ hw
  have h₈ := mul_le_mul_of_nonneg_left h₆ hw
  exact abs_le.mpr ⟨by linarith, by linarith⟩

theorem vanishing_mesh (ha : 0 ≤ a) (hb : 0 ≤ b)
    (h : ∀ e : ℝ, 0 < e → a ≤ b*e) : a = 0 := by
  by_contra ne
  have ap := lt_of_le_of_ne ha (Ne.symm ne)
  have pos : 0 < b+1 := by positivity
  have v := h (a/(b+1)) (by positivity)
  rw [← mul_div_assoc, le_div_iff₀ pos] at v
  nlinarith

theorem normalized_compression (hw : 0 < w) (h : x = w^2*y) :
    (1/w)*x*(1/w) = y := by
  rw [h]; field_simp

theorem weighted_identity {ι : Type*} (s : Finset ι) (p : ι → ℝ)
    (h : ∑ i ∈ s, p i ^ 2 = 1) :
    ∑ i ∈ s, p i * (p i * x) = x := by
  simp_rw [← mul_assoc, ← pow_two]
  rw [← Finset.sum_mul,h,one_mul]

theorem charge_increment (hp : 0 < p)
    (h : x*y=p*z) : x*y/p=z := by
  rw [div_eq_iff hp.ne',h,mul_comm]

theorem orthogonal_excess (h : x = r + m*y + u) :
    x - y = r + (m-1)*y + u := by linarith

theorem repeated_lower (hy : 0 ≤ y) (hu : 0 ≤ u)
    (h : x = r + m*y + u) (hb : b ≤ m) :
    r + (b-1)*y ≤ x - y := by nlinarith

theorem count_center_plus :
    (m+j)/2*x + (m-j)/2*y - x = ((m+j)/2-1)*x+(m-j)/2*y := by ring

theorem count_center_difference :
    ((m+j)/2-1)*x+(m-j)/2*y - (((m+j)/2-1)*y+(m-j)/2*x)
       = (j-1)*(x-y) := by ring

theorem center_excess (h : v = j*(x-y)+w) :
    v-(x-y)=(j-1)*(x-y)+w := by linarith

theorem merged_counts (hj : 0 ≤ j) (h : j ≤ m)
    (hm : 2 ≤ m) : 0 ≤ (m+j)/2-1 ∧ 0 ≤ (m-j)/2 := by
  constructor <;> linarith

theorem swap_center (h : x=y) : x-y-(v-w)=w-v := by linarith

theorem forced_dark (hx : x ≥ a) (ha : a ≥ d) :
    r-x+d ≤ r ∧ d ≤ x := by constructor <;> linarith

/- LZG18–27. -/
theorem projector_pair (h : x^2=1) :
    ((1+x)/2)^2 = (1+x)/2 ∧ ((1-x)/2)^2 = (1-x)/2 ∧
       ((1+x)/2)*((1-x)/2) = 0 := by
  constructor
  · linarith
  constructor <;> linarith

theorem seam_sign : -(x*y)=(-x)*y ∧ (-x)*(-y)=x*y := by
  constructor <;> ring

theorem translate_basis (h : m*a-n*b=1) :
    m*(a*(d+z)+b*l) - 2*m*a*d = -(m*a)*(d-z)+m*b*l ∧
    (2*m*a-1)^2-1 = 4*m*n*a*b := by
  constructor
  · ring
  · linear_combination 4*m*a*h

theorem two_cones (h₁ : 0 ≤ x + y) (h₂ : 0 ≤ x-y) :
    |y| ≤ x := abs_le.mpr ⟨by linarith, by linarith⟩

theorem strict_cones (h₁ : 0 < x + y) (h₂ : 0 < x-y) :
    |y| < x := abs_lt.mpr ⟨by linarith, by linarith⟩

theorem negative_complement (h : a+b=c+d)
    (h₂ : 0 < c-a) : a-c=-(b-d) ∧ 0 < b-d := by constructor <;> linarith

theorem two_sides (hu : u^2 ≤ a*b) (hy : 0 ≤ b)
    (hc : a ≤ x) : u^2 ≤ x*b := hu.trans (mul_le_mul_of_nonneg_right hc hy)

theorem paired_geometric (hu : u^2=x*y) (hv : v^2=z*t) :
    (x*t+z*y)^2 - (2*u*v)^2 = (x*t-z*y)^2 := by
  linear_combination (-4*v^2)*hu + (-4*x*y)*hv

theorem harnack_scalar (hb : 0 ≤ b)
    (ha : x ≤ z) (h : 2*a^2 ≤ (x+z)*b) : a^2 ≤ z*b := by nlinarith

theorem harnack_zero (h : 2*x^2 ≤ (a+b)*0) : x=0 := by nlinarith [sq_nonneg x]


/- LZG28–35. Absolute tail and finite filters. -/
theorem bracket_time (hv : 3*s/4 ≤ v) : s/2 ≤ 2*v-s := by linarith

theorem bracket_right (hv : v ≤ s) : 2*v-s ≤ v := by linarith

theorem filter_grid (hn : 0 < n) (hj : 0 ≤ j) (hk : j ≤ n)
    (hs : 0 ≤ s) : 3*s/4 ≤ (3*n+j)*s/(4*n) ∧ (3*n+j)*s/(4*n) ≤ s := by
  have hp : 0 < 4*n := by positivity
  rw [le_div_iff₀ hp,div_le_iff₀ hp]
  constructor <;> nlinarith

theorem coefficient_test {ι : Type*} (S : Finset ι) (b f : ι → ℝ)
    (h : ∀ i ∈ S, |f i| ≤ u) :
    ∑ i ∈ S, b i*f i ≤ (∑ i ∈ S, |b i|)*u := by
  rw [Finset.sum_mul]
  apply Finset.sum_le_sum
  intro i hi
  apply (le_abs_self _).trans
  rw [abs_mul]
  exact mul_le_mul_of_nonneg_left (h i hi) (abs_nonneg _)

theorem finite_filter (hm : 0 < m) (hb : 0 < b)
    (hu : 0 ≤ u) (hg : h-(m-h)*a ≤ b*u)
    (ht : u^2 ≤ m*x) :
    (max (h-(m-h)*a) 0)^2/(m*b^2) ≤ x := by
  have hh := max_le hg (mul_nonneg hb.le hu)
  have hc : (max (h-(m-h)*a) 0)^2 ≤ (b*u)^2 :=
    pow_le_pow_left₀ (le_max_right _ _) hh 2
  rw [div_le_iff₀ (by positivity : 0 < m*b^2)]
  nlinarith [mul_le_mul_of_nonneg_left ht (sq_nonneg b)]

theorem interval_filter (hm : 0 < m) (hb : 0 < b)
    (hu : 0 ≤ u) (hx : h*d-(m-h) ≤ b*u)
    (ht : u^2 ≤ m*x) :
    (max (h*d-(m-h)) 0)^2/(m*b^2) ≤ x := by
  have hh := max_le hx (mul_nonneg hb.le hu)
  have hc : (max (h*d-(m-h)) 0)^2 ≤ (b*u)^2 :=
    pow_le_pow_left₀ (le_max_right _ _) hh 2
  rw [div_le_iff₀ (by positivity : 0 < m*b^2)]
  nlinarith [mul_le_mul_of_nonneg_left ht (sq_nonneg b)]

theorem filter_relax (hd : 0 ≤ d) (hh : a ≤ h) (hm : m ≤ n) :
    a*d-(n-a) ≤ h*d-(m-h) := by nlinarith

theorem cut_tail
    (hcut : m < h*(d+1)) :
    0 < max (h*d-(m-h)) 0 := by
  apply lt_max_of_lt_left
  linarith

theorem cheb_initial (hr : 0 < r) (hs : r < 1) : 1 < 2/r - 1 := by
  have ha : (2:ℝ) < 2/r := (lt_div_iff₀ hr).mpr (by linarith)
  linarith

theorem cheb_increase (hu : 1 < u) (hy : 0 < y) (hx : x ≤ y) :
    y < 2*u*y-x := by nlinarith

theorem signed_tail (hb : |y| ≤ z) :
    -(z + b) ≤ y - b := by linarith [(abs_le.mp hb).1]

theorem block_trace (h : c=m*v+w) : c-v=(m-1)*v+w := by linarith

theorem negative_modes (hb : 1 ≤ b) (ha : a ≤ v)
    (hy : w-2*d ≤ u) (h : f=(b-1)*v+u) :
    2*d ≥ -f+(b-1)*a+w := by nlinarith

theorem two_choices (h : f=x-y) (ht : f=(b-1)*y+z)
    (hx : u ≤ x) (hy : y ≤ p) (hb : 1 ≤ b) (hr : r ≤ y) (hw : -w ≤ z) :
    max (u-p) ((b-1)*r-w) ≤ f := by
  apply max_le
  · linarith
  · nlinarith

theorem no_extra (h : f=(b-1)*y+d) (hb : 1 ≤ b)
    (hy : 0 ≤ y) (hd : 0 ≤ d) : 0 ≤ f := by nlinarith

#print axioms support_convex
#print axioms mesh_control
#print axioms vanishing_mesh
#print axioms normalized_compression
#print axioms weighted_identity
#print axioms charge_increment
#print axioms orthogonal_excess
#print axioms repeated_lower
#print axioms count_center_plus
#print axioms count_center_difference
#print axioms center_excess
#print axioms merged_counts
#print axioms swap_center
#print axioms forced_dark
#print axioms projector_pair
#print axioms seam_sign
#print axioms translate_basis
#print axioms two_cones
#print axioms strict_cones
#print axioms negative_complement
#print axioms two_sides
#print axioms paired_geometric
#print axioms harnack_scalar
#print axioms harnack_zero
#print axioms bracket_time
#print axioms bracket_right
#print axioms filter_grid
#print axioms coefficient_test
#print axioms finite_filter
#print axioms interval_filter
#print axioms filter_relax
#print axioms cut_tail
#print axioms cheb_initial
#print axioms cheb_increase
#print axioms signed_tail
#print axioms block_trace
#print axioms negative_modes
#print axioms two_choices
#print axioms no_extra

end Lozenge265
