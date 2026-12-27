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
namespace Circuits221

open Finset


def mass {α : Type*} [Fintype α] (μ f : α → ℝ) : ℝ := ∑ x, μ x * f x



/- Finite scalar and finite sum checks. No measure limits in this file. -/
theorem sign_probability (p : ℝ) (h : 1/2 ≤ p) : (1+|p-(1-p)|)/2 = p := by
  rw [abs_of_nonneg (by linarith : 0 ≤ p-(1-p))]
  ring

theorem odd_even (a b : ℝ) (h : 0 < a+b) :
    (a+b) * ((a-b)/(a+b))^2 = (a-b)^2/(a+b) := by
  field_simp

theorem slot_score (a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    |a-b| ≤ a+b := by
  rw [abs_le]
  constructor <;> linarith

theorem circle_score (a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    (a-b)^2 ≤ (a+b)^2 := by nlinarith

theorem concentration_step (q η d : ℝ) (hq : q ≤ 1) (hp : 0 ≤ η) (he : η ≤ 1)
    (h : d ≤ (q+η)*(1+η)) : d ≤ q+3*η := by
  nlinarith

theorem whole_step (q η d : ℝ) (hq : q ≤ 1) (hp : 0 ≤ η) (he : η ≤ 1)
    (h : d ≤ (q+η)*(1+2*η)) : d ≤ q+5*η := by
  nlinarith

theorem row_excess (x : ℝ) (h : 3/2 < x) : 1 ≤ 2*(x-1) ∧ x ≤ 3*(x-1) := by
  constructor <;> linarith

theorem small_pivot (x y : ℝ) (h : |x| < 2*y/3) :
    |x| ≤ 2*|x-y| := by linarith [le_abs_self x, neg_le_abs (x-y)]

theorem remaining_mass (q dx dy z m δ : ℝ) (hx : dx ≤ 2*δ) (hy : dy ≤ 2*δ)
    (hz : z ≤ 2*δ) (hm : q-dx-dy-δ-z ≤ m) : q-7*δ ≤ m := by
  linarith

theorem pivot_product (g h u k : ℝ) (hg : 0 ≤ g) (hu : 0 < u) (hk : 2*u/3 ≤ k)
    (hx : g ≤ 3/2) (hy : h ≤ 3/2) : g*h/k ≤ 27/(8*u) := by
  have hk' : 0 < k := by linarith
  apply (div_le_div_iff₀ hk' (by positivity : 0 < 8*u)).2
  have hh : g*h ≤ 9/4 := by nlinarith
  linarith [mul_le_mul_of_nonneg_right hh hu.le]

theorem masked_error (δ x y z t : ℝ) (h : z ≤ δ+x+y)
    (hx : x ≤ t) (hy : y ≤ 27*t/8) : z ≤ δ+35*t/8 := by linarith

theorem schur_minor (h a b c : ℝ) (hp : h ≠ 0) :
    h * (c-b*a/h) = h*c-a*b := by field_simp

theorem iterate_error (q δ t j : ℝ) (h : δ ≤ j*(35*t/8)) :
    q-245*j*t/8 ≤ q-7*δ := by linarith

theorem diag_drop (u n : ℝ) (hu : 0 < u) (hn : 0 < n) :
    (n-1)/u = (1-1/n)*(n/u) := by field_simp

theorem cycle_price (q x r s : ℝ) (h : r = q*s) :
    q*(r+x*s) = (q+x)*r := by rw [h]; ring

theorem weighted_square (a d b : ℝ) (ha : 0 < a) :
    b-2*d ≤ (b-d)^2/a + (a-b) := by
  have g : b-2*d-(a-b) ≤ (b-d)^2/a := by
    apply (le_div_iff₀ ha).2
    nlinarith [sq_nonneg (b-d-a)]
  linarith

theorem collision_lower (q r x : ℝ) (hx : 0 < q+x) (h : q^2 ≤ r*(q+x)) :
    q-x ≤ r := by
  apply (mul_le_mul_iff_left₀ hx).mp
  nlinarith [sq_nonneg x]

theorem restricted_lower (q r x : ℝ) (hq : 0 ≤ q) (hx : 0 < x)
    (hr : 0 ≤ r) (h : (max 0 (q-245/8*x))^2 ≤ r*(q+x)) :
    q-249/4*x ≤ r := by
  have hp : 0 < q+x := by linarith
  by_cases ht : 0 ≤ q-245/8*x
  · rw [max_eq_right ht] at h
    apply (mul_le_mul_iff_left₀ hp).mp
    nlinarith [sq_nonneg (245/8*x+x)]
  · nlinarith

theorem perm_product (a b c d : ℝ) :
    (a-b)*(c-d) = (a*c+b*d)-(a*d+b*c) := by ring

theorem probability_product (a b c d : ℝ) :
    (a+b)*(c+d) = (a*c+b*d)+(a*d+b*c) := by ring

theorem sign_square (s : ℝ) (h : |s| ≤ 1) : s^2 ≤ |s| := by
  nlinarith [abs_nonneg s, sq_abs s]

theorem square_split (x y : ℝ) :
    x^2-y^2 = (x-y)^2 + 2*y*(x-y) := by ring

theorem conditional_gain {α : Type*} [Fintype α] (μ f : α → ℝ) (y : ℝ)
    (h : mass μ (fun a => f a-y) = 0) :
    mass μ (fun a => (f a)^2-y^2) = mass μ (fun a => (f a-y)^2) := by
  have hm : mass μ (fun a => (f a)^2-y^2) =
      mass μ (fun a => (f a-y)^2) + 2*y*mass μ (fun a => f a-y) := by
    unfold mass
    rw [Finset.mul_sum, ← Finset.sum_add_distrib]
    apply Finset.sum_congr rfl
    intro i _
    ring
  rw [hm,h]
  ring

theorem branch_control (s g k : ℝ) :
    s - (g-k) = s-g+k := by ring

theorem two_tickets (a b : ℝ) (hp : 0 < a+b) :
    a/(a+b)-b/(a+b) = (a-b)/(a+b) := by
  field_simp

theorem tangent_two (x a : ℝ) (h : 0 < a) :
    x ≤ (x^2/a+a)/2 := by
  have hh : 2*x-a ≤ x^2/a := by
    apply (le_div_iff₀ h).2
    nlinarith [sq_nonneg (x-a)]
  linarith

theorem tangent_three (x a : ℝ) (h : 0 < a) (hx : 0 ≤ x) :
    x ≤ (x^3/a^2+2*a)/3 := by
  have hh : 3*x-2*a ≤ x^3/a^2 := by
    apply (le_div_iff₀ (by positivity : 0 < a^2)).2
    nlinarith [mul_nonneg (sq_nonneg (x-a)) (show 0 ≤ x+2*a by linarith)]
  linarith


theorem tangent_successor (x a : ℝ) (n : ℕ) (h : 0 < a) (hx : 0 ≤ x) :
    (n+1 : ℝ)*x*a^n ≤ x^(n+1) + n*a^(n+1) := by
  induction n with
  | zero => simp
  | succ n ih =>
    have hp : 0 ≤ (x-a)*(x^(n+1)-a^(n+1)) := by
      rcases le_total a x with ha|ha
      · exact mul_nonneg (by linarith)
          (sub_nonneg.mpr (pow_le_pow_left₀ h.le ha (n+1)))
      · exact mul_nonneg_of_nonpos_of_nonpos (by linarith)
          (sub_nonpos.mpr (pow_le_pow_left₀ hx ha (n+1)))
    push_cast
    simp only [pow_succ] at ih hp ⊢
    linarith [mul_le_mul_of_nonneg_left ih h.le]

theorem rare_price (d v p : ℝ) (hp : d ≤ v*p) (hv : 0 < v) :
    d/v ≤ p := by
  rw [div_le_iff₀ hv]
  nlinarith

theorem relative_rank (x : ℝ) (hx : 0 < x) (h : x < 1) :
    1-3*x ≤ 1/(1/(1-x)+2*x) := by
  have hh : 0 < 1-x := by linarith
  rw [le_div_iff₀ (by positivity : 0 < 1/(1-x)+2*x)]
  field_simp
  nlinarith [mul_le_mul_of_nonneg_right h.le (sq_nonneg x)]

theorem rank_loss (x : ℝ) (hx : 0 < x) (h : x ≤ 1) :
    x^4*(1+(1+1/x)^2/x) ≤ 5*x := by
  have h₁ : 1+1/x ≤ 2/x := by
    field_simp
    linarith
  have h₂ : (1+1/x)^2 ≤ (2/x)^2 := by
    exact pow_le_pow_left₀ (by positivity) h₁ _
  have h₃ := mul_le_mul_of_nonneg_left
    (add_le_add (le_refl (1:ℝ)) (div_le_div_of_nonneg_right h₂ hx.le)) (show 0 ≤ x^4 by positivity)
  apply h₃.trans
  have h₄ : x^4 ≤ x := by
    calc
      x^4 ≤ (1:ℝ)^3 * x := by
        rw [show x^4=x^3*x by ring]
        exact mul_le_mul_of_nonneg_right (pow_le_pow_left₀ hx.le h 3) hx.le
      _ = x := by ring
  have h₅ : x^4*(1+(2/x)^2/x) = x^4+4*x := by field_simp; ring
  linarith

theorem rank_tail (q δ x : ℝ) (hq : q ≤ 1) (hx : 0 ≤ x)
    (h : q*(1-3*x)-5*x ≤ δ) : q ≤ δ+8*x := by nlinarith

theorem signed_pivot (k f g : ℝ) (hg : |g| ≤ f/4)
    (hk : |k| < f/2) : f ≤ 4*|k-f-g| := by
  linarith [le_abs_self k, neg_le_abs g, neg_le_abs (k-f-g)]

theorem changed_budget (B d δ H : ℝ) (hd : 1 ≤ d) (hb : H = d+B)
    (hB : 0 ≤ B) (he : 0 ≤ δ) :
    (5+2*d/H)*δ ≤ 3*(1+2*d)*δ := by
  have hh : d/H ≤ 1 := (div_le_iff₀ (by linarith : 0 < H)).mpr (by linarith)
  exact mul_le_mul_of_nonneg_right (by rw [mul_div_assoc]; linarith) he

theorem signed_cost (k u H : ℝ) (hu : 0 < u) (hk : u/2 ≤ |k|) :
    (2*H)^2/|k| ≤ 8*H^2/u := by
  have hp : 0 < |k| := by linarith
  rw [div_le_div_iff₀ hp hu]
  nlinarith [mul_le_mul_of_nonneg_left hk (sq_nonneg H)]

theorem removal_square (x y : ℝ) :
    x^2+2*x*y+y^2 = (x+y)^2 := by ring

theorem column_reveal (a b c : ℝ) :
    (a-b)^2 * c^2 = (a*c-b*c)^2 := by ring

theorem atomic_cost (a b c d : ℝ) :
    ((a+b)*(c+d)+(a-b)*(c-d))/2 = a*c+b*d := by ring

theorem closure_equality (x y z : ℝ) (h : y*z = 1) :
    (x*y)^2*z^2 = x^2 := by
  rw [← mul_pow, mul_assoc, h, mul_one]

#print axioms sign_probability
#print axioms odd_even
#print axioms slot_score
#print axioms circle_score
#print axioms concentration_step
#print axioms whole_step
#print axioms row_excess
#print axioms small_pivot
#print axioms remaining_mass
#print axioms pivot_product
#print axioms masked_error
#print axioms schur_minor
#print axioms iterate_error
#print axioms diag_drop
#print axioms cycle_price
#print axioms weighted_square
#print axioms collision_lower
#print axioms restricted_lower
#print axioms perm_product
#print axioms probability_product
#print axioms sign_square
#print axioms square_split
#print axioms conditional_gain
#print axioms branch_control
#print axioms two_tickets
#print axioms tangent_two
#print axioms tangent_three
#print axioms tangent_successor
#print axioms rare_price
#print axioms relative_rank
#print axioms rank_loss
#print axioms rank_tail
#print axioms signed_pivot
#print axioms changed_budget
#print axioms signed_cost
#print axioms removal_square
#print axioms column_reveal
#print axioms atomic_cost
#print axioms closure_equality

end Circuits221
