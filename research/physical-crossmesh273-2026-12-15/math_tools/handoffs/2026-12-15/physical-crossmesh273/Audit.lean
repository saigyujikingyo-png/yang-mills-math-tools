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
namespace Crossmesh273

/- No model of the Wilson integrals in this file. -/


variable {a b c d e f g h i j k l m n p q r s t u v w x y z : ℝ}



/- Finite intersections and trace differences. -/
theorem width_choice {ι : Type} [Fintype ι] [Nonempty ι]
    (n : ι → ℕ) : ∃ m, ∀ i, n i ≤ m := by
  refine ⟨Finset.univ.sup n, ?_⟩
  intro i
  exact Finset.le_sup (f := n) (Finset.mem_univ i)

theorem paired_grid {ι κ : Type} (z : ι → κ → Prop) :
    (∀ i, ∀ j, z i j) ↔ ∀ j, ∀ i, z i j :=
  ⟨fun h j i => h i j, fun h i j => h j i⟩

theorem compare_grid {ι : Type} (P Q : ι → Prop)
    (h : ∀ i, P i → Q i) (hp : ∀ i, P i) : ∀ i, Q i := fun i => h i (hp i)

theorem lattice_defect (a b : ℝ) :
    a - min a b = max (a-b) 0 := by
  rcases le_total a b with h|h
  · rw [min_eq_left h, max_eq_right (sub_nonpos.mpr h), sub_self]
  · rw [min_eq_right h, max_eq_left (sub_nonneg.mpr h)]

theorem trace_difference (hab : a = b) (hcd : c = d) :
    a-c = b-d := by rw [hab,hcd]

theorem faithful_positive (ha : 0 ≤ a) (hp : 0 < p) (hz : p*a ≤ 0) :
    a = 0 := by nlinarith

theorem arc_pair (ha : a ∈ Set.Icc (0:ℝ) 1) :
    0 ≤ a*(1-a) := mul_nonneg ha.1 (sub_nonneg.mpr ha.2)

theorem nonsplit (h : a*(1-a) = 0) : a = 0 ∨ a = 1 := by
  rcases mul_eq_zero.mp h with h|h
  · exact Or.inl h
  · exact Or.inr (by linarith)

theorem kernel_order (ha : 0 ≤ a) (hb : b ≤ c) (hd : 0 ≤ d) :
    a*b*d ≤ a*c*d := mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left hb ha) hd

theorem complement_gap (a b c : ℝ) :
    (a-c)-(a-b) = b-c := by ring

theorem mixed_width (he : e < 2*u) (hg : u+e/2 < 4) :
    0 < u-e/2 ∧ 0 < 4-u-e/2 := by constructor <;> linarith

theorem two_gaps (h : p+b+r = 4) :
    a+(p-a/2)+b+(r-a/2) = 4 := by linarith

theorem outer_clock (e u : ℝ) : u-e/2+e+(4-u-e/2) = 4 := by ring

/- Motion of marks and logarithmic bounds. -/
theorem event_loss (hb : b ≤ c) :
    (c-a) = (c-b)+(b-a) ∧ b-a ≤ c-a := by constructor <;> linarith

theorem inside_miss (ha : 0 ≤ a) (ha' : a ≤ 1) (hv : 0 ≤ v)
    (ht : t ≤ v) (h : l ≤ a*t) : l ≤ v :=
  h.trans ((mul_le_mul_of_nonneg_left ht ha).trans (mul_le_of_le_one_left hv ha'))

theorem phase_correction (n p q : ℤ) : -n+p-q = -(n-p+q) := by ring

theorem moving_phase (ha : |p-q| ≤ |n|/2) :
    |n|/2 ≤ |n-p+q| := by
  have h := abs_add_le (n-p+q) (p-q)
  rw [show n-p+q+(p-q)=n by ring] at h
  linarith

theorem two_lipschitz (a b : ℝ) : (a+b)^2 ≤ 2*a^2+2*b^2 := by
  nlinarith [sq_nonneg (a-b)]

theorem harmonic_bound (hm : m^2 ≤ c*r*(1+p)) (hc : 0 ≤ c)
    (hr : 0 ≤ r) (hp : p ≤ l) : m^2 ≤ c*r*(1+l) := by
  exact hm.trans (mul_le_mul_of_nonneg_left (by linarith) (mul_nonneg hc hr))

theorem equal_marks (hk : 0 < k) : k*(1/k)^2 = 1/k := by
  field_simp

theorem energy_cut (hl : 0 < l) (h : m^2 ≤ l*p) :
    m^2 / l ≤ p := by
  rw [div_le_iff₀ hl, mul_comm p l]
  exact h

theorem normalized_product (hl : 0 < l) (hm : m^2 ≤ c*r*(1+p)) :
    m^2 ≤ c*(r*l)*((1+p)/l) := by
  rw [show c*(r*l)*((1+p)/l) = c*r*(1+p) by field_simp]
  exact hm

theorem unbounded_cost (hk : 0 < k) (hc : 0 < c)
    (hm : m^2 ≤ c*r*(2/k)) :
    k*m^2/(2*c) ≤ r := by
  rw [div_le_iff₀ (by positivity : (0:ℝ) < 2*c)]
  rw [← mul_div_assoc, le_div_iff₀ hk] at hm
  linarith

theorem capacity_cut (hr : r < m^2) (h : m^2 ≤ r) : False := by linarith

/- Fixed-domain tests. -/
theorem overlap_entry (a b c : ℝ) :
    a*(1-b) - (a-b*c) = b*(c-a) := by ring

theorem tail_cost (hb : b ∈ Set.Icc (0:ℝ) 1)
    (h : a ≤ c) : 0 ≤ b*(c-a) ∧ b*(c-a) ≤ c-a :=
  ⟨mul_nonneg hb.1 (sub_nonneg.mpr h),
    mul_le_of_le_one_left (sub_nonneg.mpr h) hb.2⟩

theorem heat_error (hp : 0 ≤ p) (hp' : p ≤ 1) (hk : 0 ≤ k)
    (h : d ≤ k) : p*d ≤ k :=
  (mul_le_mul_of_nonneg_left h hp).trans (mul_le_of_le_one_left hk hp')

theorem integrated_cut (hs : a-s ≤ c*d) (hu : x ≤ a) : x-c*d ≤ s := by linarith

theorem high_tail (hs : a-s ≤ c*d) (hx : p*x ≤ a) (hp : 0 < p) :
    x ≤ (s+c*d)/p := by rw [le_div_iff₀ hp]; linarith

theorem middle_cut (ha : a ≤ d*t) (he : s ≤ a+b) (h : d*t = r) :
    s ≤ r+b := by linarith

theorem middle_scale (ht : 0 < t) :
    (1/t^2)*t = 1/t := by field_simp

theorem link_tail (hl : 0 ≤ l) (h : s ≤ 1/t+x) :
    2*l*s ≤ 2*(l/t)+2*(l*x) := by
  have hp := mul_le_mul_of_nonneg_left h hl
  rw [mul_add, ← mul_div_assoc, mul_one] at hp
  linarith

theorem total_restriction {ι : Type} (F : Finset ι) (w f : ι → ℝ)
    (hw : ∀ i ∈ F, 0 ≤ w i) (hf : ∀ i ∈ F, f i ≤ 1) :
    ∑ i ∈ F, w i*f i ≤ ∑ i ∈ F, w i :=
  Finset.sum_le_sum fun i hi => mul_le_of_le_one_right (hw i hi) (hf i hi)

theorem split_remainder {ι : Type} (F : Finset ι) (a b c : ι → ℝ) :
    ∑ i ∈ F, a i*(1-b i) - ∑ i ∈ F, (a i-b i*c i)
      = ∑ i ∈ F, b i*(c i-a i) := by
  rw [← Finset.sum_sub_distrib]
  exact Finset.sum_congr rfl fun i _ => overlap_entry _ _ _

/- Least visible excited slope. -/
theorem heat_label (hn : 0 < w) (hs : (e-a)/w < t) :
    0 < t*w-e+a := by rw [div_lt_iff₀ hn] at hs; linarith

theorem gap_dominates (h : e-a < b*d) : b*a+e < b*(a+d)+a := by linarith

theorem marked_gap (h : e-a < b*d) :
    2*b*a+e < b*(a+d)+b*a+a := by linarith

theorem return_bound (h : 0 ≤ a) (hb : a ≤ c) (hk : 0 ≤ k)
    (hl : k ≤ c) : a*k ≤ c^2 := by
  rw [sq]; exact mul_le_mul hb hl hk (h.trans hb)

theorem half_square (hy : 0 ≤ y) (hy' : y ≤ 1) :
    0 ≤ 2*y+x^2-y^2 := by nlinarith [sq_nonneg x]

theorem ratio_barrier (hq : 0 < q) (hd : q ≤ r) :
    0 ≤ (r-q)/q := div_nonneg (sub_nonneg.mpr hd) hq.le

theorem residue_count (n r m q : ℤ) : n*q+r-(m*q+r) = (n-m)*q := by ring

theorem interval_budget (hd : 2*d < 4/q) :
    4-4/q+2*d < 4 := by linarith

theorem energy_inverse (hn : 1 ≤ n) (ha : 0 ≤ a)
    (h : 0 ≤ x) (he : x ≤ a+s*n) :
    1/((1+a+s)*n) ≤ 1/(1+x) := by
  apply one_div_le_one_div_of_le (by linarith)
  nlinarith [mul_nonneg ha (sub_nonneg.mpr hn)]

#print axioms width_choice
#print axioms paired_grid
#print axioms compare_grid
#print axioms lattice_defect
#print axioms trace_difference
#print axioms faithful_positive
#print axioms arc_pair
#print axioms nonsplit
#print axioms kernel_order
#print axioms complement_gap
#print axioms mixed_width
#print axioms two_gaps
#print axioms outer_clock
#print axioms event_loss
#print axioms inside_miss
#print axioms phase_correction
#print axioms moving_phase
#print axioms two_lipschitz
#print axioms harmonic_bound
#print axioms equal_marks
#print axioms energy_cut
#print axioms normalized_product
#print axioms unbounded_cost
#print axioms capacity_cut
#print axioms overlap_entry
#print axioms tail_cost
#print axioms heat_error
#print axioms integrated_cut
#print axioms high_tail
#print axioms middle_cut
#print axioms middle_scale
#print axioms link_tail
#print axioms total_restriction
#print axioms split_remainder
#print axioms heat_label
#print axioms gap_dominates
#print axioms marked_gap
#print axioms return_bound
#print axioms half_square
#print axioms ratio_barrier
#print axioms residue_count
#print axioms interval_budget
#print axioms energy_inverse

end Crossmesh273
