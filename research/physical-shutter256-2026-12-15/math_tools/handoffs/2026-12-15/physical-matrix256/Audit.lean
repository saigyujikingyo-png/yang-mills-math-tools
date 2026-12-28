import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite consequences and scalar steps. No representation of the continuum gauge measure. -/
noncomputable section
namespace Matrix256

open Finset
variable {ι κ : Type*}
variable {x y z a b c d u v w t : ℝ}

/- MTX4 -/
theorem sandwich_defect (hx : x ≤ 1) (hy : y ≤ 1) (hu : 1-d ≤ u) :
    x + y - 2 * u ≤ 2*d := by linarith

theorem left_loss (hx : x ≤ 1) (h : u^2 ≤ x*y) (hy : 0 ≤ y) :
    u^2 ≤ y := by nlinarith [mul_le_mul_of_nonneg_right hx hy]

/- MTX6 and MTX8 -/
theorem squared_difference (hs : 0 ≤ x) (ht : 0 ≤ y) :
    |(x-y)^2| ≤ |x^2-y^2| := by
  rw [abs_of_nonneg (sq_nonneg _)]
  rcases le_total x y with h|h
  · nlinarith [neg_le_abs (x^2-y^2), mul_le_mul_of_nonneg_right h hs]
  · nlinarith [le_abs_self (x^2-y^2), mul_le_mul_of_nonneg_right h ht]

theorem exact_terms (s : Finset ι) (F G : ι → ℝ)
    (h : ∀ i ∈ s, F i ≤ G i)
    (h' : ∑ i ∈ s, G i ≤ ∑ i ∈ s, F i) :
    ∀ i ∈ s, F i = G i := by
  have hz : ∑ i ∈ s, (G i - F i) = 0 := by
    rw [sum_sub_distrib]
    linarith [sum_le_sum h]
  intro i hi
  exact (sub_eq_zero.mp ((sum_eq_zero_iff_of_nonneg
    (fun j hj => sub_nonneg.mpr (h j hj))).mp hz i hi)).symm

theorem complementary_chain (s : Finset ι) (r : Finset κ)
    (F G : ι → ℝ) (P Q : κ → ℝ)
    (hf : ∀ i ∈ s, F i ≤ G i) (hp : ∀ i ∈ r, P i ≤ Q i)
    (h₁ : ∑ i ∈ r, Q i ≤ ∑ i ∈ s, F i)
    (h₂ : ∑ i ∈ s, G i ≤ ∑ i ∈ r, P i) :
    (∀ i ∈ s, F i = G i) ∧ (∀ i ∈ r, P i = Q i) := by
  exact ⟨exact_terms s F G hf (h₂.trans ((sum_le_sum hp).trans h₁)),
    exact_terms r P Q hp (h₁.trans ((sum_le_sum hf).trans h₂))⟩

theorem no_second_eigenvalue (ha : 0 < a) (hb : 0 < b)
    (h : Real.sqrt (a*b) = 0) : False :=
  (Real.sqrt_pos.2 (mul_pos ha hb)).ne' h

theorem trace_saturation (s : Finset ι) (a : ι → ℝ)
    (h : ∀ i ∈ s, a i ≤ 1) (h' : ∑ i ∈ s, a i = (s.card : ℝ)) :
    ∀ i ∈ s, a i = 1 := by
  apply exact_terms s a (fun _ => 1) h
  simp [h']

/- MTX9-11. Zero affinity between columns forces disjoint supports. -/
theorem zero_affinity (s : Finset ι) (a b : ι → ℝ)
    (ha : ∀ i ∈ s, 0 ≤ a i) (hb : ∀ i ∈ s, 0 ≤ b i)
    (h : ∑ i ∈ s, Real.sqrt (a i * b i) = 0) :
    ∀ i ∈ s, a i = 0 ∨ b i = 0 := by
  intro i hi
  have hz := (sum_eq_zero_iff_of_nonneg
    (fun j _ => Real.sqrt_nonneg (a j * b j))).mp h i hi
  have hsq := Real.sq_sqrt (mul_nonneg (ha i hi) (hb i hi))
  rw [hz, zero_pow (by decide : (2:ℕ) ≠ 0)] at hsq
  exact mul_eq_zero.mp hsq.symm

theorem unit_row (s : Finset ι) (a : ι → ℝ)
    (ha : ∑ j ∈ s, a j = 1)
    (hd : ∀ i ∈ s, ∀ j ∈ s, i ≠ j → a i = 0 ∨ a j = 0)
    {i : ι} (hi : i ∈ s) (hne : a i ≠ 0) : a i = 1 := by
  have hu : ∑ j ∈ s, a j = a i := by
    apply sum_eq_single_of_mem i hi
    intro j hj hji
    exact (hd i hi j hj (Ne.symm hji)).resolve_left hne
  exact hu.symm.trans ha

theorem unique_row (s : Finset ι) (a : ι → ℝ)
    (ha : ∑ j ∈ s, a j = 1)
    (hd : ∀ i ∈ s, ∀ j ∈ s, i ≠ j → a i = 0 ∨ a j = 0) :
    ∃! i, i ∈ s ∧ a i = 1 := by
  obtain ⟨i, hi, hn⟩ := exists_ne_zero_of_sum_ne_zero (by rw [ha]; exact one_ne_zero :
    ∑ j ∈ s, a j ≠ 0)
  refine ⟨i, ⟨hi, unit_row s a ha hd hi hn⟩, ?_⟩
  intro j hj
  by_contra h
  exact one_ne_zero (hj.2.symm.trans ((hd j hj.1 i hi h).resolve_right hn))

theorem nesting (hd : 0 ≤ x) (h : x ≤ y) (ht : y = 0) : x = 0 := by linarith

theorem readable (hx : a+b-2*x ≤ u) (he : x ≤ d) : a+b-2*d ≤ u := by linarith

/- MTX12-16. Scalar costs for singular-value tables and the Gaussian split. -/
theorem spectral_factor : |a^2-b^2| = |a-b| * |a+b| := by
  rw [← abs_mul]
  congr 1
  ring

theorem two_tables (h : |a-b| ≤ x) (h' : |b-c| ≤ y) :
    |a-c| ≤ x+y := (abs_sub_le a b c).trans (add_le_add h h')

theorem root_on_diagonal (ha : |a| ≤ b) : (a^2)^2 ≤ (a*b)^2 := by
  have hab : a^2 ≤ b^2 := by
    simpa using pow_le_pow_left₀ (abs_nonneg a) ha 2
  rw [mul_pow]
  nlinarith [mul_le_mul_of_nonneg_left hab (sq_nonneg a)]

theorem gaussian_exponent : -2*a + a*(1+b) = -a+a*b := by ring

/- MTX18-22 -/
theorem sign_only (h : x^2 = 1) : x = 1 ∨ x = -1 := by
  have ht : (x-1)*(x+1) = 0 := by nlinarith
  rcases mul_eq_zero.mp ht with hx|hx
  · left; linarith
  · right; linarith

theorem perron_anchor (h : x^2 = 1) (ha : 0 < a) (hp : 0 ≤ x*a) :
    x = 1 := by
  rcases sign_only h with h'|h'
  · exact h'
  · rw [h'] at hp; linarith

theorem mixed_edge (h : x^2+y^2 ≤ a*b) (ht : a = 0 ∨ b = 0) :
    x = 0 ∧ y = 0 := by
  have hz := mul_eq_zero.mpr ht
  rw [hz] at h
  constructor <;> nlinarith [sq_nonneg x, sq_nonneg y]

theorem along_edge (h : x*a = a*y) (ha : a ≠ 0) : x = y := by
  exact mul_right_cancel₀ ha (h.trans (mul_comm a y))

theorem equal_pairs (s : Finset ι) (a b : ι → ℕ) (h : ∀ i ∈ s, a i = b i) :
    ∑ i ∈ s, (a i + b i) = 2 * ∑ i ∈ s, a i := by
  rw [sum_add_distrib, ← sum_congr rfl h, two_mul]

/- MTX25-30. Extra-band error and repetition. -/
theorem separated_tail (hg : 0 < a) (h : a*x^2 ≤ 1-b^2) :
    x^2 ≤ (1-b^2)/a := (le_div_iff₀ hg).mpr (by nlinarith)

theorem projection_loss (s : Finset ι) (p : ι → ℝ) (d : ℝ)
    (h : ∀ i ∈ s, 1-d^2 ≤ p i) :
    2*(s.card : ℝ) - 2*∑ i ∈ s, p i ≤ 2*(s.card : ℝ)*d^2 := by
  have hs : ∑ _i ∈ s, (1-d^2) ≤ ∑ i ∈ s, p i := sum_le_sum h
  rw [sum_const, nsmul_eq_mul] at hs
  linarith

theorem off_block_bound (h : x/2 ≤ 2*y) (h' : y ≤ a*b) :
    x ≤ 4*a*b := by linarith

theorem complement_cost (h : x ≤ a + b*c) (h' : b*c ≤ 1-d^2) (ha : a ≤ u) :
    x ≤ u+1-d^2 := by linarith

theorem midpoint_test (h : 0 < x) (h' : 1-8*a/x ≤ 1/2) : x ≤ 16*a := by
  have hs : 1/2 ≤ 8*a/x := by linarith
  have ht := (le_div_iff₀ h).mp hs
  linarith

theorem slots_budget (h : 0 < x) (hc : 0 < c) (ha : 0 ≤ a)
    (hs : c ≤ 2*x*b) (ht : x*y ≤ 16*a) :
    y ≤ 32*a*b/c := by
  apply (le_div_iff₀ hc).mpr
  have step₁ := mul_le_mul_of_nonneg_right ht hc.le
  have step₂ := mul_le_mul_of_nonneg_left hs ha
  apply le_of_mul_le_mul_left _ h
  nlinarith [step₁, step₂]

/- MTX31-37. Odd diagonal coefficient, integer changes and dyadic masses. -/
theorem odd_step_bound (hc : |c| ≤ x) (hx : 0 < x) :
    |c/x| ≤ 1 := by
  rw [abs_div, abs_of_pos hx]
  exact (div_le_iff₀ hx).mpr (by simpa)

theorem switch_lengths (s L w B : ℤ) :
    (s+L)*w - s*(w-B*L) = L*(w+B*s) := by ring

theorem switch_displacement (s L w B : ℤ) :
    w+B*s = (w-B*L)+B*(s+L) := by ring

theorem double_mass (h : a-b = 0) : a+b = 2*a := by linarith

theorem iterated_mass (f : ℕ → ℝ) (h : ∀ j, f (j+1) = 2*f j) (j : ℕ) :
    f j = 2^j * f 0 := by
  induction j with
  | zero => simp
  | succ j ih => rw [h j, ih, pow_succ]; ring

theorem mass_budget (f : ℕ → ℝ) (h : ∀ j, f (j+1) = 2*f j)
    (hb : ∀ j, f j ≤ 1) (j : ℕ) : f 0 ≤ 1/(2^j) := by
  apply (le_div_iff₀ (by positivity : 0 < (2:ℝ)^j)).mpr
  rw [mul_comm, ← iterated_mass f h j]
  exact hb j

#print axioms odd_step_bound
#print axioms switch_lengths
#print axioms switch_displacement
#print axioms double_mass
#print axioms iterated_mass
#print axioms mass_budget
#print axioms separated_tail
#print axioms projection_loss
#print axioms off_block_bound
#print axioms complement_cost
#print axioms midpoint_test
#print axioms slots_budget
#print axioms sandwich_defect
#print axioms left_loss
#print axioms squared_difference
#print axioms exact_terms
#print axioms complementary_chain
#print axioms no_second_eigenvalue
#print axioms trace_saturation
#print axioms zero_affinity
#print axioms unit_row
#print axioms unique_row
#print axioms nesting
#print axioms readable
#print axioms spectral_factor
#print axioms two_tables
#print axioms root_on_diagonal
#print axioms gaussian_exponent
#print axioms sign_only
#print axioms perron_anchor
#print axioms mixed_edge
#print axioms along_edge
#print axioms equal_pairs

end Matrix256
