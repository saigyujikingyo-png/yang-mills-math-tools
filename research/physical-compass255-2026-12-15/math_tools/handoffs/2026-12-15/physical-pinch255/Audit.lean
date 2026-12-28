import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite identities and scalar inequalities for PCH. -/
noncomputable section
namespace Pinch255

variable {a b c d e f g h k m n p q r s t u v w x y z : ℝ}

theorem polar_diagonal (ha : 0 ≤ a) (hb : 0 ≤ b) :
    (a-b)^2 ≤ |a-b| * (a+b) := by
  rcases le_total b a with h|h
  · rw [abs_of_nonneg (sub_nonneg.mpr h)]
    nlinarith [mul_nonneg hb (sub_nonneg.mpr h)]
  · rw [abs_of_nonpos (sub_nonpos.mpr h)]
    nlinarith [mul_nonneg ha (sub_nonneg.mpr h)]

theorem symmetric_square (x y : ℝ) :
    ((x+y)/2)^2 ≤ (x^2+y^2)/2 := by nlinarith [sq_nonneg (x-y)]

theorem positive_corner (ha : 0 ≤ a) (hc : 0 ≤ c)
    (hd : 0 ≤ d) : a*b/4 ≤ a*((b+c+d)/4) := by
  nlinarith

theorem coupon_loss (hh : 0 < h) (hx : 0 ≤ x) (hy : h*y ≤ x) :
    x*y ≤ x^2/h := by
  rw [le_div_iff₀ hh]
  nlinarith [mul_le_mul_of_nonneg_left hy hx]

theorem coupon_mass (hp : 0 ≤ p) (hl : p ≤ x+y) (hy : y ≤ p/2)
    (hx : x^2 ≤ z) : p^2/4 ≤ z := by
  nlinarith

theorem double_coupon (hz : p^2/4 ≤ z) (h : z^2 ≤ x) :
    p^4/16 ≤ x := by
  nlinarith [pow_le_pow_left₀ (show 0 ≤ p^2/4 by positivity) hz 2]

theorem failed_event (h1 : x ≥ p^4/16) (h2 : x ≤ y+z)
    (h3 : z ≤ p^4/32) : p^4/32 ≤ y := by linarith

theorem centered_pair (ha : |a-c| ≤ t) (hb : |b-c| ≤ t)
    (hd : |d-c| ≤ t) : x-a-b+d ≤ x-c+3*t := by
  rw [abs_le] at ha hb hd
  linarith

theorem gram_pair (hb : 0 ≤ b) (he : 0 ≤ e) (ht : 0 ≤ t)
    (hc : c^2 ≤ x*y) (hx : x ≤ e+3*t*b) (hy : y ≤ b)
    (hy0 : 0 ≤ y) : |c| ≤ Real.sqrt ((e+3*t*b)*b) := by
  apply (Real.le_sqrt (abs_nonneg c) (by positivity)).mpr
  rw [sq_abs]
  exact hc.trans (mul_le_mul hx hy hy0 (by positivity))

theorem positive_mass (hd : 0 < d) (hb : d^2 ≤ b) : 0 < b := by
  exact lt_of_lt_of_le (by positivity) hb

theorem centered_difference (hb : 0 ≤ b) (ha : |c - m*b| ≤ e+t*b)
    (hc : |c| ≤ x) : |m| * b ≤ e+t*b+x := by
  rw [show |m| * b = |m*b| by rw [abs_mul, abs_of_nonneg hb]]
  rw [abs_le] at ha hc ⊢
  constructor <;> linarith

theorem divide_mass (hb : 0 < b) (hd : 0 < d) (hdb : d^2 ≤ b)
    (he : 0 ≤ e) (ht : 0 ≤ t)
    (hm : m*b ≤ e+t*b+Real.sqrt ((e+3*t*b)*b)) :
    m ≤ t + e/d^2 + Real.sqrt (3*t+e/d^2) := by
  have le : e ≤ (e/d^2)*b := by
    calc
      _ = (e/d^2)*d^2 := (div_mul_cancel₀ e (by positivity : d^2 ≠ 0)).symm
      _ ≤ _ := mul_le_mul_of_nonneg_left hdb (by positivity)
  have sq : Real.sqrt ((e+3*t*b)*b) ≤ Real.sqrt (3*t+e/d^2)*b := by
    apply (Real.sqrt_le_iff).mpr
    refine ⟨by positivity, ?_⟩
    rw [mul_pow, Real.sq_sqrt (by positivity)]
    nlinarith [mul_le_mul_of_nonneg_right le hb.le]
  apply le_of_mul_le_mul_right _ hb
  linarith

theorem four_factors
    (h : x^2 ≤ a*b*c*d) : x^4 ≤ (a^2)*(b^2)*(c^2)*(d^2) := by
  have hm := pow_le_pow_left₀ (sq_nonneg x) h 2
  nlinarith

theorem active_sum {ι : Type*} [Fintype ι] (p q : ι → ℝ)
    (h : 0 < ∑ i, p i * q i) : ∃ i, p i ≠ 0 ∧ q i ≠ 0 := by
  by_contra! H
  have hz (i : ι) : p i * q i = 0 := by
    by_cases hi : p i = 0
    · rw [hi, zero_mul]
    · rw [H i hi, mul_zero]
  simp [hz] at h

theorem atom_tail
    (hl : b^2 ≤ a * v) (hz : v = 0) : b = 0 := by
  subst v
  nlinarith

theorem orthogonal_weight (h : x ≤ y) (hh : x ≤ t)
    (hx : 0 ≤ x) (hy : 0 ≤ y) : x^2 ≤ y*t := by
  rw [sq]
  exact mul_le_mul h hh hx hy

theorem route_positive (hp : 0 < p) (hh : 0 < h)
    (ha : p*h ≤ w*x) (hw : 0 ≤ w) : 0 < x := by
  by_contra! hx
  exact (not_lt_of_ge (le_trans ha (mul_nonpos_of_nonneg_of_nonpos hw hx)))
    (mul_pos hp hh)

theorem row_weight {ι : Type*} [Fintype ι] (s : ι → ℝ)
    (hs : ∀ i, 0 ≤ s i) (h : ∑ i, s i = 1) (i : ι) : s i ≤ 1 := by
  simpa [h] using Finset.single_le_sum (f := s) (fun j _ => hs j)
    (Finset.mem_univ i)

theorem fourier_atom {ι : Type*} [Fintype ι] (s : ι → ℝ)
    (hs : ∀ i, 0 ≤ s i) (h : ∑ i, s i = 1)
    (h2 : ∑ i, (s i)^2 = 1) (i : ι) : s i = 0 ∨ s i = 1 := by
  have h0 (j : ι) : 0 ≤ s j - (s j)^2 := by
    nlinarith [row_weight s hs h j, hs j]
  have hi : s i - (s i)^2 ≤ ∑ j, (s j - (s j)^2) :=
    Finset.single_le_sum (f := fun j => s j - (s j)^2)
      (fun j _ => h0 j) (Finset.mem_univ i)
  rw [Finset.sum_sub_distrib, h, h2] at hi
  have hz : s i * (s i - 1) = 0 := by nlinarith [h0 i]
  exact (mul_eq_zero.mp hz).imp_right sub_eq_zero.mp

theorem unique_fourier_atom {ι : Type*} [Fintype ι] (s : ι → ℝ)
    (hs : ∀ i, 0 ≤ s i) (h : ∑ i, s i = 1)
    (h2 : ∑ i, (s i)^2 = 1) : ∃! i, s i = 1 := by
  classical
  have hex : ∃ i, s i = 1 := by
    by_contra! he
    have hz (i : ι) : s i = 0 := (fourier_atom s hs h h2 i).resolve_right (he i)
    simp [hz] at h
  obtain ⟨i, hi⟩ := hex
  refine ⟨i, hi, ?_⟩
  intro j hj
  by_contra hji
  have hsub : ({j,i} : Finset ι) ⊆ Finset.univ := Finset.subset_univ _
  have H := Finset.sum_le_sum_of_subset_of_nonneg (f := s) hsub (fun k _ _ => hs k)
  rw [Finset.sum_pair hji, hi, hj, h] at H
  linarith

theorem group_coefficient (hn : 0 < n) (hw : 0 ≤ w) :
    (n * Real.sqrt w * (Real.sqrt n)^3) * (1/n)^3 = Real.sqrt (w/n) := by
  rw [Real.sqrt_div hw]
  have hs := Real.sq_sqrt hn.le
  field_simp
  rw [show Real.sqrt n ^ 4 = n^2 by rw [show (4 : ℕ) = 2*2 by decide,
    pow_mul, hs]]
  ring

theorem purity_loss (h : a ≤ b) (hb : b ≤ c+e) (hc : c ≤ 1-t)
    (he : e ≤ 0) : a ≤ 1-t := by linarith

theorem phase_coset {Γ : Type*} [CommGroup Γ] (S : Γ → Prop)
    (a : Γ) (ha : S a)
    (h : ∀ x y z, S x → S y → S z → ∃ u, S u ∧ x*y = u*z) :
    S (1*a) ∧ (∀ x y, S (x*a) → S (y*a) → S ((x*y)*a)) ∧
      (∀ x, S (x*a) → S (x⁻¹*a)) := by
  refine ⟨by simpa, ?_, ?_⟩
  · intro x y hx hy
    obtain ⟨u, hu, hxy⟩ := h _ _ _ hx hy ha
    have eq : (x*y)*a = u := mul_right_cancel
      (calc ((x*y)*a)*a = (x*a)*(y*a) := by ac_rfl
            _ = u*a := hxy)
    rwa [eq]
  · intro x hx
    obtain ⟨u, hu, he⟩ := h _ _ _ ha ha hx
    have eq : x⁻¹*a = u := mul_right_cancel
      (calc (x⁻¹*a)*(x*a) = (x⁻¹*x)*(a*a) := by ac_rfl
            _ = a*a := by simp
            _ = u*(x*a) := he)
    rwa [eq]

theorem sign_consistent (hq : q ≠ 0) (ha : 0 ≤ a*q) (hb : 0 ≤ b*q)
    (h : a^2 = 1) (k : b^2 = 1) : a = b := by
  have A : a = 1 ∨ a = -1 := by
    have hz : (a-1)*(a+1) = 0 := by nlinarith
    rcases mul_eq_zero.mp hz with hc|hc
    · left; linarith
    · right; linarith
  have B : b = 1 ∨ b = -1 := by
    have hz : (b-1)*(b+1) = 0 := by nlinarith
    rcases mul_eq_zero.mp hz with hc|hc
    · left; linarith
    · right; linarith
  rcases A with ha'|ha' <;> rcases B with hb'|hb' <;>
    rcases lt_or_gt_of_ne hq with hq'|hq' <;> nlinarith

theorem crossed_mass (hz : 0 ≤ z) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hc : a ≤ x) (hd : b ≤ x) (h : t^4 ≤ z^2*(a*b)) :
    t^2 ≤ z*x := by
  have hh := mul_le_mul hc hd hb (ha.trans hc)
  have hn := mul_nonneg hz (ha.trans hc)
  have hm := mul_le_mul_of_nonneg_left hh (sq_nonneg z)
  nlinarith [sq_nonneg (t^2), show 0 ≤ t^2 by positivity]

theorem density_cut (hx : 0 ≤ x) (hc : 0 < c)
    (h : x ≤ c*y) : x / Real.sqrt c ≤ Real.sqrt (x*y) := by
  have hy : 0 ≤ y := nonneg_of_mul_nonneg_right (hx.trans h) hc
  apply (Real.le_sqrt (by positivity) (mul_nonneg hx hy)).mpr
  rw [div_pow, Real.sq_sqrt hc.le, div_le_iff₀ hc]
  nlinarith [mul_le_mul_of_nonneg_left h hx]

theorem sign_defect (h : a ≤ x+y) (hx : x ≤ e) (hy : y ≤ e) :
    a ≤ 2*e := by linarith

theorem orbit_count (hm : m = (p-1)/2) :
    m*n+(p-1)*n = 3*m*n := by rw [hm]; ring

#print axioms polar_diagonal
#print axioms symmetric_square
#print axioms positive_corner
#print axioms coupon_loss
#print axioms coupon_mass
#print axioms double_coupon
#print axioms failed_event
#print axioms centered_pair
#print axioms gram_pair
#print axioms positive_mass
#print axioms centered_difference
#print axioms divide_mass
#print axioms four_factors
#print axioms active_sum
#print axioms atom_tail
#print axioms orthogonal_weight
#print axioms route_positive
#print axioms row_weight
#print axioms fourier_atom
#print axioms unique_fourier_atom
#print axioms group_coefficient
#print axioms purity_loss
#print axioms phase_coset
#print axioms sign_consistent
#print axioms crossed_mass
#print axioms density_cut
#print axioms sign_defect
#print axioms orbit_count

end Pinch255

