import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite square, threshold and multiplicity checks. No continuum assumptions. -/
noncomputable section
namespace Crosscap249

variable {a b c d e f g h k l p q r s t u v w x y z : ℝ}

/- A nonnegative sum of squares proves log convexity of the folded moments. -/
theorem folded_squares {ι : Type*} (I : Finset ι) (w x : ι → ℝ) :
    (∑ i ∈ I, ∑ j ∈ I, w i * w j * (x i - x j)^2) =
      2*((∑ i ∈ I, w i)*(∑ i ∈ I, w i * x i ^ 2) -
         (∑ i ∈ I, w i * x i)^2) := by
  calc
    _ = ∑ i ∈ I, ∑ j ∈ I,
        ((w i * x i ^ 2) * w j + w i * (w j * x j ^ 2) -
          2 * (w i * x i) * (w j * x j)) := by
        apply Finset.sum_congr rfl
        intro i _
        apply Finset.sum_congr rfl
        intro j _
        ring
    _ = _ := by
        simp only [Finset.sum_sub_distrib, Finset.sum_add_distrib, ← Finset.mul_sum,
                   ← Finset.sum_mul]
        ring

theorem folded_convex {ι : Type*} (I : Finset ι) (w x : ι → ℝ)
    (hw : ∀ i ∈ I, 0 ≤ w i) :
    (∑ i ∈ I, w i * x i)^2 ≤ (∑ i ∈ I, w i)*(∑ i ∈ I, w i * x i ^ 2) := by
  have h : 0 ≤ ∑ i ∈ I, ∑ j ∈ I, w i * w j * (x i - x j)^2 := by
    apply Finset.sum_nonneg
    intro i hi
    apply Finset.sum_nonneg
    intro j hj
    exact mul_nonneg (mul_nonneg (hw i hi) (hw j hj)) (sq_nonneg _)
  rw [folded_squares] at h
  linarith

theorem center_odd (x y : ℝ) :
    (x^2+y^2 - (x*y+y*x))/2 = ((x-y)/2)^2 + ((y-x)/2)^2 := by ring

theorem center_even (x y : ℝ) :
    (x^2+y^2 + (x*y+y*x))/2 = ((x+y)/2)^2 + ((y+x)/2)^2 := by ring

theorem center_dominance (h : 0 ≤ (a-b)/2) : b ≤ a := by linarith

theorem diagonal_filter (ha : -1 ≤ a) (hb : a ≤ 1) :
    0 ≤ (1+a)/2 ∧ (1+a)/2 ≤ 1 := ⟨by linarith, by linarith⟩

theorem product_filter (ha : |a| ≤ 1) (hb : |b| ≤ 1) :
    |a*b| ≤ 1 := by
  rw [abs_mul]
  exact (mul_le_mul ha hb (abs_nonneg _) (by norm_num)).trans (by norm_num)

theorem good_classifier (h : 1-a ≤ b+c) (hb : b ≤ 1/16) (hc : c ≤ 1/16) :
    15/16 ≤ (1+a)/2 := by linarith

theorem bad_classifier (ha : a ≤ 1/16) :
    (1+a)/2 ≤ 17/32 := by linarith

theorem classifier_gap : (17:ℝ)/32 ≤ 15/16 - 6*(1/16) := by norm_num

theorem tail_cost (hd : 0 < d) (hu : u ≤ d/2) (ho : 0 ≤ u)
    (hg : 2*u ≤ g*d) :
    -(d-u)*y^2 + 2*u*y ≤ g*u := by
  apply (mul_le_mul_iff_right₀ hd).mp
  have hy : 0 ≤ (d-2*u)*d*y^2 :=
    mul_nonneg (mul_nonneg (by linarith) hd.le) (sq_nonneg _)
  have hx := mul_le_mul_of_nonneg_right hg ho
  nlinarith only [hx, hy, sq_nonneg (d*y - 2*u)]

theorem upper_root (hw : w ≤ b-6*g) (hu : 0 ≤ u) (hc : x ≤ g*u) :
    1+w*u+x ≤ 1+(b-5*g)*u := by nlinarith

theorem root_gap (hg : 0 < g) (hu : 0 < u) :
    1+(b-5*g)*u < 1+(b-g)*u ∧ 1+(b-g)*u < 1+b*u := by
  constructor <;> nlinarith

theorem gap_ratio (hg : 0 < g) (hu : 0 < u) (hv : u ≤ v) (hb : 6*g ≤ b) :
    (1+(b-g)*u)/(1+(b-5*g)*u) ≤ (1+(b-g)*v)/(1+(b-5*g)*v) := by
  have ha : 0 ≤ b-5*g := by linarith
  have hv' : 0 < v := by linarith
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  nlinarith [mul_nonneg hg.le (sub_nonneg.mpr hv)]

theorem interpolate (ht : 0 ≤ t) (hq : 0 ≤ q) (hh : t*h < (p-q)/2)
    (hp : q < p) : (1-t)*q+t*h < p := by nlinarith

theorem high_weight (hu : 0 < u) (hg : 0 < g)
    (hx : 1+b*u ≤ (1+u)*x + (1+(b-5*g)*u)*(1-x)) (hb : b ≤ 1) :
    0 < x := by
  by_contra! hn
  have ht : 0 ≤ 1-b+5*g := by linarith
  nlinarith only [hx, mul_nonpos_of_nonneg_of_nonpos (mul_nonneg ht hu.le) hn, mul_pos hg hu]

theorem stay_inside (ha : 1 ≤ 2*y^2+1-d/2+2*u)
    (hu : 12*u ≤ d) : d/6 ≤ y^2 := by linarith

theorem reflected_product (x y : ℝ) :
    x^2+y^2-(x+y)^2/2=(x-y)^2/2 := by ring

theorem traceless_test (x y z w : ℝ) :
    x^2+y^2+z^2+w^2-(x+w)^2/2=(x-w)^2/2+y^2+z^2 := by ring

theorem zero_variance (h : x^2+y^2-(x+y)^2/2=0) :
    x=y := by nlinarith

theorem two_arcs (hs : a+b < 4) (ha : a < 2+e) (hb : b < 2+e)
    (he : e < 1-c) (hc : c < 1) :
    max a (2*c) + max b (2*c) < 4 := by
  rcases le_total a (2*c) with hl | hl <;>
    rcases le_total b (2*c) with hr | hr
  · rw [max_eq_right hl, max_eq_right hr]
    linarith
  · rw [max_eq_right hl, max_eq_left hr]
    linarith
  · rw [max_eq_left hl, max_eq_right hr]
    linarith
  rw [max_eq_left hl, max_eq_left hr]
  linarith

theorem arc_room (he : 0 < e) (hd : 4*e < d) (ha : a < 2+e) :
    2*a < 4+2*e ∧ 4+2*e < 4+3*e ∧ 4+3*e < 4+d :=
  ⟨by linarith, by linarith, by linarith⟩

theorem mixed_cauchy (hh : x^2 ≤ a*b) (ha : 0 ≤ a) (hb : b ≤ c)
    (hc : 0 ≤ c) (hd : a ≤ c) : |x| ≤ c := by
  have hm := mul_le_mul_of_nonneg_left hb ha
  have hn := mul_le_mul_of_nonneg_right hd hc
  nlinarith [sq_abs x, abs_nonneg x]

theorem phase_second (hx : x^2+y^2=1) (hy : x^2-y^2 ≥ 0) :
    1/2 ≤ x^2 := by linarith

theorem pair_count {ι : Type*} (I : Finset ι) (f h k : ι → ℝ)
    (hf : ∀ i ∈ I, k i ≤ f i) (hh : ∀ i ∈ I, k i ≤ h i) :
    ∑ i ∈ I, k i ≤ ∑ i ∈ I, min (f i) (h i) :=
  Finset.sum_le_sum (fun i hi => le_min (hf i hi) (hh i hi))

theorem weighted_test {ι : Type*} (I : Finset ι) (w f h : ι → ℝ)
    (hw : ∀ i ∈ I, 0 ≤ w i) (hf : ∀ i ∈ I, f i ≤ h i) :
    ∑ i ∈ I, w i * f i ≤ ∑ i ∈ I, w i * h i :=
  Finset.sum_le_sum (fun i hi => mul_le_mul_of_nonneg_left (hf i hi) (hw i hi))

theorem tensor_pair (x y z w : ℝ) :
    (x*y+z*w)+(x*w+z*y)=(x+z)*(y+w) := by ring

theorem odd_sector (x y : ℝ) :
    ((x+y)-(x-y))/2=y := by ring

theorem split_root (x : ℝ) : 1+4*x^2-4*x=(1-2*x)^2 := by ring

theorem split_gap (hx : x ≠ 1/2) : 4*x < 1+4*x^2 := by
  have ha : 1-2*x ≠ 0 := by intro h; apply hx; linarith
  nlinarith [sq_pos_of_ne_zero ha]

theorem positive_entry (hw : 0 ≤ w) (ha : 0 ≤ a) :
    0 ≤ a*(1+4*x^2+w-4*x) := by
  have ht : 0 ≤ (1-2*x)^2+w := by positivity
  rw [show 1+4*x^2+w-4*x=(1-2*x)^2+w by ring]
  exact mul_nonneg ha ht

theorem three_column (a b : ℝ) : a + 2*b - b - b = a := by ring

theorem four_column (a b : ℝ) : a + 3*b - 2*b = a+b := by ring

theorem unequal_arms (hs : 2*s = a+b) :
    s/2 = a/4 + b/4 := by linarith

theorem unequal_rate (hk : 0 < k) (hr : 2*r ≤ -k + k/4) : r < -k/4 := by linarith

theorem positive_path_bound {ι : Type*} (I : Finset ι) (w f g : ι → ℝ)
    (hw : ∀ i ∈ I, 0 ≤ w i) (hf : ∀ i ∈ I, |f i| ≤ g i) :
    |∑ i ∈ I, w i * f i| ≤ ∑ i ∈ I, w i * g i := by
  apply (Finset.abs_sum_le_sum_abs _ _).trans
  apply Finset.sum_le_sum
  intro i hi
  rw [abs_mul, abs_of_nonneg (hw i hi)]
  exact mul_le_mul_of_nonneg_left (hf i hi) (hw i hi)

theorem disjoint_overlap (x y : ℝ) : min (x^2) (y^2) ≤ |x*y| := by
  rw [abs_mul]
  rcases le_total |x| |y| with h | h
  · apply (min_le_left _ _).trans
    nlinarith [sq_abs x, mul_le_mul_of_nonneg_left h (abs_nonneg x)]
  apply (min_le_right _ _).trans
  nlinarith [sq_abs y, mul_le_mul_of_nonneg_right h (abs_nonneg y)]

theorem reject_multiplicity (he : 1-a ≤ e) (hf : b ≤ e) (ha : a = b)
    (hs : e < 1/2) : False := by linarith

theorem saturation (hg : 0 < g) (h : a ≤ a-g*w) (hw : 0 ≤ w) : w = 0 := by
  by_contra hn
  exact (not_lt_of_ge h) (sub_lt_self a (mul_pos hg (lt_of_le_of_ne hw (Ne.symm hn))))

theorem label_partition (ha : 0 ≤ a) (hb : 0 ≤ b) :
    min a b * min a b ≤ a*b := by
  exact mul_le_mul (min_le_left _ _) (min_le_right _ _) (le_min ha hb) ha

#print axioms unequal_arms
#print axioms unequal_rate
#print axioms positive_path_bound
#print axioms disjoint_overlap
#print axioms reject_multiplicity
#print axioms saturation
#print axioms label_partition
#print axioms folded_squares
#print axioms folded_convex
#print axioms center_odd
#print axioms center_even
#print axioms center_dominance
#print axioms diagonal_filter
#print axioms product_filter
#print axioms good_classifier
#print axioms bad_classifier
#print axioms classifier_gap
#print axioms tail_cost
#print axioms upper_root
#print axioms root_gap
#print axioms gap_ratio
#print axioms interpolate
#print axioms high_weight
#print axioms stay_inside
#print axioms reflected_product
#print axioms traceless_test
#print axioms zero_variance
#print axioms two_arcs
#print axioms arc_room
#print axioms mixed_cauchy
#print axioms phase_second
#print axioms pair_count
#print axioms weighted_test
#print axioms tensor_pair
#print axioms odd_sector
#print axioms split_root
#print axioms split_gap
#print axioms positive_entry
#print axioms three_column
#print axioms four_column

end Crosscap249
