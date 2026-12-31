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
namespace Subarc320
open Real

theorem filter_identity (x t : ℝ) :
    1 - t * (1-x)^2 = (1-t) + 2*t*x - t*x^2 := by ring

theorem filter_Flat (t : ℝ) : 1 - t * (1-(1:ℝ))^2 = 1 := by ring

theorem filter_lower {x t : ℝ} (h : t*(1-x)^2 ≤ 1) :
    0 ≤ 1-t*(1-x)^2 := by linarith

theorem filter_upper (x : ℝ) {t : ℝ} (ht : 0 ≤ t) :
    1 - t*(1-x)^2 ≤ 1 := by
  exact sub_le_self _ (mul_nonneg ht (sq_nonneg _))

theorem filter_abs (r t : ℝ) :
    (1-t) + 2*t*r + t*r^2 = 1 - t*(1-2*r-r^2) := by ring

theorem filter_gain {r : ℝ} (h : 0 ≤ r) (hr : r ≤ 1/4) :
    (7:ℝ)/16 ≤ 1-2*r-r^2 := by
  nlinarith [mul_nonneg h (sub_nonneg.mpr hr)]

theorem filter_deficit {r t : ℝ} (h : 0 ≤ r) (hr : r ≤ 1/4) (ht : 0 ≤ t) :
    (1-t)+2*t*r+t*r^2 ≤ 1-7*t/16 := by
  rw [filter_abs]
  linarith [mul_le_mul_of_nonneg_left (filter_gain h hr) ht]

theorem filter_exp {r t : ℝ} (h : 0 ≤ r) (hr : r ≤ 1/4) (ht : 0 ≤ t) :
    (1-t)+2*t*r+t*r^2 ≤ Real.exp (-7*t/16) := by
  linarith [filter_deficit h hr ht, Real.add_one_le_exp (-7*t/16)]

theorem filter_nodes {h n j : ℝ} (hn : 0 ≤ h) (hm : 2*n*h ≤ 1/4)
    (hj : j ≤ 2*n) : (3:ℝ)/4 ≤ 1-j*h := by
  linarith [mul_le_mul_of_nonneg_right hj hn]

theorem filter_minor {s f : ℝ} (s0 : -1 ≤ s) (s1 : s ≤ 1)
    (f0 : 0 ≤ f) (f1 : f ≤ 1) : s*f ≤ 1 := by
  nlinarith

theorem filter_lift {X Y h L U : ℝ} (hX : Y ≤ X+U)
    (hY : h-L ≤ Y) : h-(L+U) ≤ X := by linarith

theorem negative_sign_mass (a b : ℝ) :
    (a+b)-(a-b)=2*b := by ring

theorem second_diff (q u : ℝ) :
    q*(u^2-2*u+1)=q*(u-1)^2 := by ring

theorem second_positive (u : ℝ) {q : ℝ} (hq : 0 ≤ q) :
    0 ≤ q*(u^2-2*u+1) := by
  rw [second_diff]
  exact mul_nonneg hq (sq_nonneg _)

theorem far_negative {q u : ℝ} (hq : 0 ≤ q) (hu : u ≤ 1/2) :
    q ≤ 4*(q*(u^2-2*u+1)) := by
  have h : (1:ℝ) ≤ 4*(u^2-2*u+1) := by nlinarith [sq_nonneg (u-1/2)]
  nlinarith [mul_le_mul_of_nonneg_left h hq]

theorem period_double (h a b : ℝ) :
    (h+a+b)-(h+a-b)=2*b := by ring

theorem peak_slice {d p : ℝ} (hd : 0 ≤ d) (hp : 0 ≤ p) :
    (3:ℝ)*d/4 ≤ 35*d/36+2*p/3 := by linarith

theorem max_frequency_loss (x y z : ℝ) :
    x-y = (x-z)+(z-y) := by ring

theorem harmonic_difference (x y : ℝ) :
    2*(1-x)-(1-y) = 1-2*x+y := by ring

theorem spectral_step {u v m b : ℝ} (hh : u-v ≤ m-b) :
    u ≤ v+(m-b) := by linarith

theorem spectral_telescoping {m b n : ℝ} (h : m ≤ n*(m-b)) :
    n*b ≤ (n-1)*m := by nlinarith

theorem laplace_compare {a x y : ℝ} (ha : 0 ≤ a) (h : x ≤ y) :
    a*x ≤ a*y := mul_le_mul_of_nonneg_left h ha

theorem inverse_two (a b : ℝ) :
    (a+b)^2-(a^2+b^2) = 2*a*b := by ring

theorem coefficient_two (x y : ℝ) :
    ((x+y)^2+(x^2+y^2))/2 = x^2+x*y+y^2 := by ring

theorem coefficient_three (x y : ℝ) :
    ((x+y)^3+3*(x+y)*(x^2+y^2)+2*(x^3+y^3))/6 =
      x^3+x^2*y+x*y^2+y^3 := by ring

theorem slow_shield {r s a : ℝ} (h : 2*a ≤ r) (hs : 0 ≤ s) :
    0 ≤ r+s-2*a := by linarith

theorem negative_witness {x y a : ℝ} (h : x+y < 2) (ha : 0 < a) :
    a*(x+y-2) < 0 := mul_neg_of_pos_of_neg ha (by linarith)

#print axioms filter_identity
#print axioms filter_Flat
#print axioms filter_lower
#print axioms filter_upper
#print axioms filter_abs
#print axioms filter_gain
#print axioms filter_deficit
#print axioms filter_exp
#print axioms filter_nodes
#print axioms filter_minor
#print axioms filter_lift
#print axioms negative_sign_mass
#print axioms second_diff
#print axioms second_positive
#print axioms far_negative
#print axioms period_double
#print axioms peak_slice
#print axioms max_frequency_loss
#print axioms harmonic_difference
#print axioms spectral_step
#print axioms spectral_telescoping
#print axioms laplace_compare
#print axioms inverse_two
#print axioms coefficient_two
#print axioms coefficient_three
#print axioms slow_shield
#print axioms negative_witness

end Subarc320
