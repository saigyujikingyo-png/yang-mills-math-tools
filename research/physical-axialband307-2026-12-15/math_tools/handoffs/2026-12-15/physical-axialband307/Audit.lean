import Mathlib.Order.Interval.Finset.Nat
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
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

noncomputable section
namespace Axialband307
open Real

-- C1–C12.  Columns are ordered by decreasing exponent.
theorem crossing_length (lo hi : ℕ) (ord : lo ≤ hi) :
    (Finset.Ico lo hi).card + lo = hi := by
  rw [Nat.card_Ico, Nat.sub_add_cancel ord]

theorem deficit_from_max (x y c f : ℝ) (hx : x - c ≤ f) (hy : c - y ≤ f) :
    x - y ≤ 2*f := by linarith

theorem cut_discrepancy (a b c d p q : ℝ) (ha : a - b ≤ p)
    (hb : d - c ≤ q) : (a-c)-(b-d) ≤ p+q := by linarith

theorem range_averages (x y m q d : ℝ) (hx : x ≤ m) (hy : m ≤ y)
    (hq : 0 ≤ q) (hd : q*(y-x) ≤ d) : q*(y-m) ≤ d ∧ q*(m-x) ≤ d := by
  constructor
  · exact (mul_le_mul_of_nonneg_left (sub_le_sub_left hx _) hq).trans hd
  · exact (mul_le_mul_of_nonneg_left (sub_le_sub_right hy _) hq).trans hd

theorem incomplete_loss (q m s a : ℝ)
    (he : s - q*m ≤ a) : s ≤ q*m + a := by
  linarith

theorem shared_error (x t b l h : ℝ) (ht : 0 < t) (hl : b*t ≤ l)
    (hh : x+h ≤ b) : x ≤ l/t-h := by
  have hb := (le_div_iff₀ ht).2 hl
  linarith

theorem support_cut (a b x h : ℝ) (hw : h < b-a) :
    a < x-h/2 ∨ x+h/2 < b := by
  by_cases e : a < x-h/2
  · exact Or.inl e
  · right
    linarith

theorem band_width (a b x y h : ℝ) (ha : a ≤ x) (hb : x ≤ b)
    (hc : a ≤ y) (hd : y ≤ b) (hh : b-a ≤ h) : |x-y| ≤ h := by
  rw [abs_le]
  constructor <;> linarith

theorem flatten (a b x h : ℝ) (ha : a ≤ x) (hb : x ≤ b)
    (hh : b-a ≤ h) : |x-(a+b)/2| ≤ h/2 := by
  rw [abs_le]
  constructor <;> linarith

theorem test_sandwich (a b g f d e : ℝ)
    (upper : a ≤ b+g) (smooth : b ≤ f+d) (budget : g ≤ e) :
    a ≤ f+d+e := by linarith

theorem product_sandwich (x y b : ℝ) (h : |x-y| ≤ b) :
    y-b ≤ x ∧ x ≤ y+b := by
  rw [abs_le] at h
  constructor <;> linarith

theorem endpoint_count {ι : Type} (s : Finset ι) (w e : ι → ℝ)
    (h : ∀ i ∈ s, w i ≤ e i) : ∑ i ∈ s, w i ≤ ∑ i ∈ s, e i :=
  Finset.sum_le_sum h

theorem grid_universal {ι : Type} (s : Finset ι) (w f e : ι → ℝ)
    (h : ∀ i ∈ s, w i - f i ≤ e i) :
    (∑ i ∈ s, w i) - (∑ i ∈ s, e i) ≤ ∑ i ∈ s, f i := by
  rw [← Finset.sum_sub_distrib]
  exact Finset.sum_le_sum fun i hi ↦ by linarith [h i hi]

theorem cycle_weight (x y h t : ℝ) (ht : 0 ≤ t) (h1 : x-y ≤ h) :
    exp (t*x) ≤ exp (t*h)*exp (t*y) := by
  rw [← Real.exp_add, Real.exp_le_exp]
  nlinarith [mul_le_mul_of_nonneg_left h1 ht]

theorem reweight_count (x y z : ℝ) :
    exp (x*y)*exp (-x*(y-z)) = exp (x*z) := by
  rw [← Real.exp_add]; congr 1; ring

theorem anchor_tail (x y b h : ℝ) (hx : 0 ≤ x) (hb : y ≥ b+h) :
    exp (-x*(y-b)) ≤ exp (-x*h) := by
  rw [Real.exp_le_exp]
  nlinarith [mul_le_mul_of_nonneg_left hb hx]

theorem quadratic_floor (a b h : ℝ) (h1 : 0 < h)
    (h3 : a*h ≤ b) : a ≤ b/h :=
  (le_div_iff₀ h1).2 h3

theorem rate_example (t : ℝ) (ht : 0 < t) :
    Real.sqrt t / t = 1 / Real.sqrt t := by
  have hs : 0 < Real.sqrt t := by positivity
  rw [div_eq_div_iff ht.ne' hs.ne']
  rw [← sq, Real.sq_sqrt ht.le, one_mul]

theorem max_window (n L x y a b : ℝ) (h : 0 < n)
    (hi : L ≤ n*x) (hy : y ≤ L-a) (hb : b ≤ y) : (a+b)/n ≤ x := by
  rw [div_le_iff₀ h]
  nlinarith

theorem common_middle (A T v r B y d : ℝ) (ha : A*T ≥ y)
    (hb : -T*v ≥ B*y+2*r) (hd : d ≤ r) :
    A*T-T*v-d ≥ (1+B)*y+r := by linarith

theorem adjacent_spacings (p q M : ℝ) (hp : 0 < p) (hq : 0 < q)
    (hM : 0 < M) (h : p ≤ M) (h' : q ≤ M) (h1 : 1 ≤ q-p) :
    1/M^2 ≤ 1/p - 1/q := by
  rw [div_sub_div _ _ hp.ne' hq.ne', div_le_div_iff₀ (by positivity) (by positivity)]
  have h2 := mul_le_mul h h' hq.le hM.le
  nlinarith [mul_le_mul_of_nonneg_right h1 (sq_nonneg M)]

#print axioms crossing_length
#print axioms deficit_from_max
#print axioms cut_discrepancy
#print axioms range_averages
#print axioms incomplete_loss
#print axioms shared_error
#print axioms support_cut
#print axioms band_width
#print axioms flatten
#print axioms test_sandwich
#print axioms product_sandwich
#print axioms endpoint_count
#print axioms grid_universal
#print axioms cycle_weight
#print axioms reweight_count
#print axioms anchor_tail
#print axioms quadratic_floor
#print axioms rate_example
#print axioms max_window
#print axioms common_middle
#print axioms adjacent_spacings

end Axialband307
