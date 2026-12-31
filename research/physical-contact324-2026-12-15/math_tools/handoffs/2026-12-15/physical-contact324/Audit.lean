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
namespace Contact324
open Real

theorem first_cold (k j d n r : ℕ) (a : k ≤ j) (b : 2*j ≤ n)
    (c : n + j ≤ r) (e : 2*k ≤ d) : 3*k ≤ r ∧ 2*k ≤ min d n := by omega

theorem next_cold (d n k j : ℕ) (h : n ≤ j) (g : 2*n ≤ d)
    (b : k ≤ n) : k ≤ min j (d/2) := by omega

theorem compressed_ends (n j l : ℕ) (l₁ : j ≤ l) (l₂ : l+j ≤ n) :
    2*j ≤ n := by omega

theorem slope_intersection (r n j : ℕ) (h : 2*n ≤ r + j) :
    2*n-j ≤ r := by omega

theorem with_zero (r n j z : ℕ) (h : (r+2)/3 + n + z ≤ r)
    (e : 2*j ≤ n) : z + n ≤ 2*r/3 ∧ 3*z + 6*j ≤ 2*r := by omega

theorem nine (r n j : ℕ) (h : 3 ≤ j) (a : 2*j ≤ n) (b : n+j ≤ r) :
    9 ≤ r := by omega

theorem fourteen (r n j z : ℕ) (h : 3 ≤ j) (g : 3 ≤ z)
    (a : 2*j ≤ n) (b : (r+2)/3+n+z ≤ r) : 14 ≤ r := by omega

theorem order_three (r : ℕ) : 3*((r+2)/3) ≤ r+2 := by omega

theorem order_two (r n : ℕ) : 2*((n+1)/2)+(r+1) ≤ r+2+n := by omega

theorem two_weyl (x y z p q a : ℝ) (h : x+y ≤ p) (g : p+z ≤ q)
    (f : q ≤ -a) : x+y+z ≤ -a := by linarith

theorem negative_third (x a : ℝ) (h : x+x+x ≤ -a) : x ≤ -a/3 := by linarith

theorem negative_full (x a : ℝ) (h : x+x+a ≤ -a) : x ≤ -a := by linarith

theorem negative_extreme (x a : ℝ) (h : a+a+x ≤ -a) : x ≤ -3*a := by linarith

theorem pressure_loss (u v w a : ℝ) (h : u ≤ -a) (g : v ≤ u-a)
    (k : w ≤ v-a) : v ≤ -2*a ∧ w ≤ -3*a := by constructor <;> linarith

theorem tangent_better (z : ℝ) (h : 1/3 < z) (u : z < 1) : 1/z < 4-3*z := by
  apply (div_lt_iff₀ (by linarith : 0 < z)).mpr
  nlinarith [mul_pos (show 0 < 3*z-1 by linarith) (show 0 < 1-z by linarith)]

theorem positive_bias (a b c x y : ℝ) (h : b*x ≤ a) (g : c*y ≤ x) (e : 0 ≤ b) :
    b*c*y ≤ a := by
  calc
    b*c*y = b*(c*y) := by ring
    _ ≤ b*x := mul_le_mul_of_nonneg_left g e
    _ ≤ a := h

theorem offset (a b c d : ℝ) (h : a+b ≤ c) (g : d ≤ a-b) :
    2*b+d ≤ c := by linarith

theorem left_test (a b c d : ℝ) (ha : 0 < a) (hb : b < 2*c)
    (hd : a*(2*c-b) ≤ d) : 0 < d := lt_of_lt_of_le (mul_pos ha (sub_pos.mpr hb)) hd

theorem power_normalization (a t s u : ℝ) :
    exp (a*t*s) * exp (t*(u-a*s)) = exp (t*u) := by
  rw [← Real.exp_add]
  congr 1
  ring

theorem propagation (a b c d t : ℝ) (h : b ≤ exp (a*t)*c) (g : c ≤ exp (a*t)*d) :
    exp (-(2*a*t))*b ≤ d := by
  have hh := mul_le_mul_of_nonneg_left g (le_of_lt (Real.exp_pos (a*t)))
  have hx := mul_le_mul_of_nonneg_left (le_trans h hh) (le_of_lt (Real.exp_pos (-(2*a*t))))
  refine le_trans hx ?_
  rw [← mul_assoc, ← mul_assoc, ← Real.exp_add, ← Real.exp_add]
  rw [show -(2*a*t)+a*t+a*t = 0 by ring, Real.exp_zero, one_mul]

theorem spectral_product (u v : ℝ) :
    exp u * exp v = exp ((u+v)/2)^2 := by
  rw [sq, ← Real.exp_add, ← Real.exp_add]
  congr 1
  ring

theorem two_pair_lower (x y m : ℝ) (h : 0 ≤ x+y) (g : m^2 ≤ x*y) :
    2*m ≤ x+y := by nlinarith [sq_nonneg (x-y)]

theorem complex_pair (x y : ℝ) : (x+y)^2 - (x^2+y^2) = 2*(x*y) := by ring

theorem conjugate_loss (x y : ℝ) (h : x^2 < y^2) :
    2*(x^2-y^2) < 0 := by linarith

theorem square_sign (x : ℝ) (h : x ≠ 0) : 0 < x^2 := sq_pos_of_ne_zero h

theorem directional_scale (a c u v t : ℝ) :
    (t*u)^2 * c + (t^2*v)*a = t^2*(c*u^2+a*v) := by ring

theorem response_cost (delta u : ℝ) :
    delta * |u| ≤ delta^2/4 + u^2 := by
  nlinarith [sq_nonneg (delta - 2*|u|),sq_abs u]

theorem three_copy (a b : ℝ) (h : -1 ≤ b) (e : 0 ≤ a) (f : 2*a ≤ 1) :
    0 ≤ 1+2*a*b := by nlinarith

theorem three_copy_contact (a b : ℝ) (h : 2*a*b = -1) : 1+2*a*b = 0 := by linarith

theorem multiplicity (r n j : ℕ) (h : 3*j = r) (g : n+j ≤ r) (e : 2*j ≤ n) :
    n=2*j := by omega


theorem independent_two {K : Type} [Field K] {a b u v : K}
    (hne : a ≠ b) (eq : u+v=0) (ed : a*u+b*v=0) : u=0 ∧ v=0 := by
  have h : (a-b)*u=0 := by linear_combination ed - b*eq
  have hz : u=0 := (mul_eq_zero.mp h).resolve_left (sub_ne_zero.mpr hne)
  exact ⟨hz,by simpa [hz] using eq⟩

theorem derivative_cost {K : Type} [Field K] (g u v w a b c : K)
    (h : u+v+w=0) : (g+a)*u+(g+b)*v+(g+c)*w = a*u+b*v+c*w := by
  linear_combination g*h

theorem rhs_triple (a b x y : ℝ) (h : 2*x=-1) (k : a*x + b*y=0) :
    2*((a^2-b^2)*x+2*a*b*y)=a^2+b^2 := by
  linear_combination (-(a^2+b^2))*h + 4*a*k

theorem point_strict (a b : ℝ) (hb : 0 < b) : 0 < a^2+b^2 := by positivity

theorem triple_gap (a y : ℝ) (h : (1:ℝ) ≤ y) (c : 1-2*y ≥ a) : a<0 := by linarith

theorem phase_stationary (a b : ℝ) (ha : 0 < a) (hb : 0 < b) :
    -a * (1+b^2) < 0 := by nlinarith [mul_pos ha (sq_pos_of_pos hb)]

#print axioms first_cold
#print axioms next_cold
#print axioms compressed_ends
#print axioms slope_intersection
#print axioms with_zero
#print axioms nine
#print axioms fourteen
#print axioms order_three
#print axioms order_two
#print axioms two_weyl
#print axioms negative_third
#print axioms negative_full
#print axioms negative_extreme
#print axioms pressure_loss
#print axioms tangent_better
#print axioms positive_bias
#print axioms offset
#print axioms left_test
#print axioms power_normalization
#print axioms propagation
#print axioms spectral_product
#print axioms two_pair_lower
#print axioms complex_pair
#print axioms conjugate_loss
#print axioms square_sign
#print axioms directional_scale
#print axioms response_cost
#print axioms three_copy
#print axioms three_copy_contact
#print axioms multiplicity
#print axioms independent_two
#print axioms derivative_cost
#print axioms rhs_triple
#print axioms point_strict
#print axioms triple_gap
#print axioms phase_stationary

end Contact324
