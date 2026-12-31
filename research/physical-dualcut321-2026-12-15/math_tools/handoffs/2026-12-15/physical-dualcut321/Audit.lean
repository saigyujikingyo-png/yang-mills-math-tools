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
namespace DualCut321
open Real

theorem deficit_identity (x u v : ℝ) :
    x - 2*u + v = (x - v) + 2*(v-u) := by ring

theorem gap_two (D a R : ℝ) (h : 2*D=a+R) (ha : 0 ≤ a) :
    R ≤ 2*D := by linarith

theorem resolvent_identity (s : ℝ) :
  (2*(s^2*(1+s)-2*s^2)) = (s^2-s)*(1+s)+s*(s-1)^2 := by ring

theorem rational_ratio {s : ℝ} (h : 0 ≤ s) :
    1+s^2 ≤ (1+s)^2 ∧ (1+s)^2 ≤ 2*(1+s^2) := by
  constructor <;> nlinarith [sq_nonneg (s-1)]

theorem cubic_weight (s : ℝ) : s^3-s^2=(s^2-s)+s*(s-1)^2 := by ring

theorem quartic_weight (s : ℝ) : s^4-s^2=2*(s^3-s^2)+s^2*(s-1)^2 := by ring

theorem fourth_moment (x : ℝ) : x^4-3*x^2+2*x=x*(x-1)^2*(x+2) := by ring

theorem large_root {s : ℝ} (h : 2 ≤ s) : s^3 ≤ 4*(s*(s-1)^2) := by
  have hs : 0 ≤ s := by linarith
  have ha : s^2 ≤ 4*(s-1)^2 := by nlinarith
  nlinarith [mul_le_mul_of_nonneg_left ha hs]

theorem column_complete (H x y g : ℝ) :
    H-4*g*x+2*g^2*(x+y) = H-2*g*x+2*g*(g*(x+y)-x) := by ring

theorem orthogonal_loss (H n tr : ℝ) :
    H+n/2-3*tr/2=3*(H+n-2*tr)/4+(H-n)/4 := by ring

theorem low_residual (s : ℝ) :
    s^2-2*(s^2-s)=2*s-s^2 := by ring

theorem high_residual (s : ℝ) :
    s^2-1-2*(s^2-s)=-(s-1)^2 := by ring

theorem schur_missing (s : ℝ) :
    s*(s-1)^2*(1+s)+4*s^2-s*(1+s)^2=s^2*(s-1)^2 := by ring

theorem shifted_loss (x d q : ℝ) :
    x+q^2-2*q*(x-d)=(q-x)^2+x-x^2+2*q*d := by ring

theorem path_identity (r a b : ℝ) :
    a^2+b^2-2*b*a*r = (a^2*(1-r))*(1+r)+(b-a*r)^2 := by ring

theorem path_lower {r a b : ℝ} (h : 0 ≤ r) (hr : r ≤ 1) :
    a^2*(1-r) ≤ a^2+b^2-2*b*a*r := by
  rw [path_identity]
  nlinarith [mul_nonneg (mul_nonneg (sq_nonneg a) (sub_nonneg.mpr hr)) h,
            sq_nonneg (b-a*r)]

theorem path_half {r a b : ℝ} (h : 0 ≤ a) (hh : a ≤ b) (hr : r ≤ 1) :
    2*(a^2*(1-r)) ≤ a^2+b^2-2*b*a*r := by
  nlinarith [sq_nonneg (b-a), mul_nonneg (mul_nonneg h (sub_nonneg.mpr hh)) (sub_nonneg.mpr hr)]

theorem positive_merge (x y z : ℝ) :
    x-z ≤ max (x-y) 0 + max (y-z) 0 := by
  linarith [le_max_left (x-y) 0, le_max_left (y-z) 0]

theorem harmonic_reject (a b : ℝ) :
    (a^2-b^2)^2 = (a-b)^2*(a+b)^2 := by ring

theorem heat_identity (u v : ℝ) (hu : 0 < u) (hv : 0 < v) :
    1/u-1/v=(v-u)/(u*v) := by
  field_simp

theorem heat_contr (u v C : ℝ) (h : u ≤ v) (hu : 0 < u) (hc : 0 ≤ C)
    (hv : v ≤ u+C*u^2) : (v-u)/(u*v) ≤ C := by
  have hv' : 0 < v := by linarith
  rw [div_le_iff₀ (mul_pos hu hv')]
  nlinarith [mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left h hu.le) hc]

theorem heat_small {u v L : ℝ} (hv : 0 ≤ v)
    (h : u*v*L=v-u) (hL : u*L ≤ 1/2) : v ≤ 2*u := by
  nlinarith [mul_le_mul_of_nonneg_right hL hv]

theorem fourth_compare {x : ℝ} (hx : 0 ≤ x) (hu : x ≤ 1) : x^4 ≤ x := by
  nlinarith [pow_le_pow_of_le_one hx hu (show (1:ℕ) ≤ 4 by decide)]

theorem single_score (q C d : ℝ) :
    q+C*q^2-C*(q-d)^2=(1+2*C*d)*q-C*d^2 := by ring

theorem score_test {u v q C d : ℝ} (hc : 0 ≤ C) (hq : 0 ≤ q) (hu : q ≤ u)
    (h : v-(1+2*C*d)*q+C*d^2 ≤ 0) : v ≤ u+C*u^2 := by
  have hqu : q^2 ≤ u^2 := by nlinarith
  nlinarith [mul_nonneg hc (sq_nonneg (q-d)), mul_le_mul_of_nonneg_left hqu hc]

theorem signed_square (p q x y : ℝ) (hxy : x*y=1) :
    p^2*x^2+q^2*y^2-2*p*q = (p*x-q*y)^2 := by
  linear_combination 2*p*q*hxy

theorem coin_disagreement (p : ℝ) :
    2*p*(1-p)=1-(p^2+(1-p)^2) := by ring

theorem coin_amplitude (p : ℝ) :
    2*(2*p*(1-p))=4*p*(1-p) := by ring

theorem pair_ratio (u c : ℝ) (hu : 0 < u) (hc : 0 ≤ c) :
    0 ≤ u+c*u^2 := by positivity

#print axioms deficit_identity
#print axioms gap_two
#print axioms resolvent_identity
#print axioms rational_ratio
#print axioms cubic_weight
#print axioms quartic_weight
#print axioms fourth_moment
#print axioms large_root
#print axioms column_complete
#print axioms orthogonal_loss
#print axioms low_residual
#print axioms high_residual
#print axioms schur_missing
#print axioms shifted_loss
#print axioms path_identity
#print axioms path_lower
#print axioms path_half
#print axioms positive_merge
#print axioms harmonic_reject
#print axioms heat_identity
#print axioms heat_contr
#print axioms heat_small
#print axioms fourth_compare
#print axioms single_score
#print axioms score_test
#print axioms signed_square
#print axioms coin_disagreement
#print axioms coin_amplitude
#print axioms pair_ratio

end DualCut321
