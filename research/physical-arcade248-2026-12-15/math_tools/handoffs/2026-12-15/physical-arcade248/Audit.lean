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
namespace Arcade248

/- No model of the Wilson integrals in this file. -/


variable {a b c d e f g h i j k l m n p q r s t u v w x y z : ℝ}


/- Thresholds, attenuation, rank, folding and the crossing example. -/

theorem spectral_moment (hx : 0 ≤ x) (hy : x ≤ y) : x^4 ≤ y^4 :=
  pow_le_pow_left₀ hx hy 4

theorem threshold_left (hd : d < e) (hu : 0 < u) :
    d / u < (d+e)/(2*u) := by
  rw [div_lt_div_iff₀ hu (by positivity : 0 < 2*u)]
  nlinarith

theorem threshold_right (hd : d < e) (hu : 0 < u) :
    (d+e)/(2*u) < e/u := by
  rw [div_lt_div_iff₀ (by positivity : 0 < 2*u) hu]
  nlinarith

theorem small_arc (h : (c + a)*e ≤ a/2) :
    a/2 ≤ (1-e)*a-e*c := by linarith

theorem marked_four (hi : i ≤ n) (hl : 4 ≤ i) :
    (i-4) ≤ n-4 ∧ 0 ≤ i-4 := by constructor <;> linarith

theorem positive_mix (he : d ≤ 1)
    (ha : a ≤ b-2*k) (hu : d*(c-b+2*k) ≤ k/2) :
    (1-d)*a+d*c ≤ b-3*k/2 := by
  nlinarith [mul_le_mul_of_nonneg_left ha (show 0 ≤ 1-d by linarith)]

theorem nearby_pressure (hu : a ≤ b-3*k/2) (hl : b-k/2 ≤ c) :
    a ≤ c-k := by linarith

theorem order_cover {r m a b : ℕ} (ha : a ≤ r-m) (hb : b ≤ r-m) :
    a+b ≤ 2*(r-m) := by omega

theorem order_reverse {r m j : ℕ} (hm : m ≤ r) (hj : 2*j ≤ 2*(r-m)) :
    m+j ≤ r := by omega

theorem sign_pair {p q r : ℕ} (hm : p+q ≤ 2) (hs : p=q)
    (ht : p+q = r) (hr : 0 < r) : r=2 := by omega

theorem newton_two :
    (x+y)^2-(x^2+y^2) = 2*x*y := by ring

theorem newton_three :
    (x+y+z)^3-3*(x+y+z)*(x^2+y^2+z^2)+2*(x^3+y^3+z^3)=6*x*y*z := by ring

theorem newton_sign (ha : 0 ≤ x) (hb : 0 ≤ y) (hc : 0 ≤ z) :
    0 ≤ (x+y+z)^3-3*(x+y+z)*(x^2+y^2+z^2)+2*(x^3+y^3+z^3) := by
  rw [newton_three]
  positivity

theorem twisted_two_powers :
    (a+b)*(a*x^2+b*y^2)-(a*x+b*y)^2 = a*b*(x-y)^2 := by ring

theorem twisted_midpoint (ha : 0 ≤ a) (hb : 0 ≤ b) :
    (a*x+b*y)^2 ≤ (a+b)*(a*x^2+b*y^2) := by
  rw [← sub_nonneg, twisted_two_powers]
  positivity

theorem weighted_witness {α : Type*} (S : Finset α) (f g : α → ℝ)
    (hf : ∀ z ∈ S, f z ≤ g z) : ∑ z ∈ S, f z ≤ ∑ z ∈ S, g z :=
  Finset.sum_le_sum hf

theorem same_decision (hx : 0 ≤ x) (hx' : x ≤ 1) (hy' : y ≤ 1)
    (h : 0 ≤ x+y-1) : (x+y-1)^2 ≤ x*y := by
  nlinarith [mul_le_mul (show x+y-1 ≤ x by linarith)
    (show x+y-1 ≤ y by linarith) h hx]

theorem split_extra (hx : x ≤ 1) (hy : y ≤ 1) (hs : x+y-1 ≤ z)
    (hz : 0 ≤ z) : max (2*x-1) 0 + max (2*y-1) 0 ≤ 1+2*z := by
  rcases max_choice (2*x-1) 0 with h | h <;>
    rcases max_choice (2*y-1) 0 with j | j <;> rw [h,j] <;> linarith

theorem folded_cost (hr : 0 < r) (ht : t ≤ r*z+(r-m)) :
    t/r ≤ z+(r-m)/r := by
  rw [div_le_iff₀ hr]
  rw [add_mul, div_mul_cancel₀ _ hr.ne']
  linarith

theorem paired_diag : 1+4*x^2 - 4*x = (1-2*x)^2 := by ring

theorem paired_nonneg : 4*x ≤ 1+4*x^2 := by
  rw [← sub_nonneg, paired_diag]
  positivity

theorem paired_strict (h : 2*x ≠ 1) : 4*x < 1+4*x^2 := by
  rw [← sub_pos, paired_diag]
  exact sq_pos_of_ne_zero (sub_ne_zero.mpr (Ne.symm h))

theorem paired_trap (hu : 0 < x) : ¬ (x^2 ≤ 0*y) := by
  nlinarith [sq_pos_of_pos hu]

#print axioms spectral_moment
#print axioms threshold_left
#print axioms threshold_right
#print axioms small_arc
#print axioms marked_four
#print axioms positive_mix
#print axioms nearby_pressure
#print axioms order_cover
#print axioms order_reverse
#print axioms sign_pair
#print axioms newton_two
#print axioms newton_three
#print axioms newton_sign
#print axioms twisted_two_powers
#print axioms twisted_midpoint
#print axioms weighted_witness
#print axioms same_decision
#print axioms split_extra
#print axioms folded_cost
#print axioms paired_diag
#print axioms paired_nonneg
#print axioms paired_strict
#print axioms paired_trap

end Arcade248
