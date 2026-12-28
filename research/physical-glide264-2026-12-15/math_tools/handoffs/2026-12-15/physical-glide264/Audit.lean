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
namespace Glide264

/- No model of the Wilson integrals in this file. -/


variable {a b c d e f g h i j k l m n p q r s t u v w x y z : ℝ}



theorem affine_reflect (h1 : 0 < c) (h2 : 0 < b)
    (h3 : 3 * (c+b) < d) : 0 < d-c-b ∧ d-c-b < d-c ∧ d-c < d := by
  constructor
  · linarith
  constructor <;> linarith

theorem mirror_gap (h1 : 0 < c) (h2 : 0 < b)
    (h3 : 3 * (c+b) < d) :
    d/2 < 3*d/2-c-b ∧ 3*d/2-c < 2*d-c-b ∧ 2*d-c < 2*d := by
  constructor
  · linarith
  constructor <;> linarith

theorem shift_margin (h : -d/32 ≤ j ∧ j ≤ d/32)
    (hd : 0 < d) : 0 < d-d/8-j-d/64 ∧ d-d/8-j < d := by
  constructor <;> linarith [h.1, h.2]

theorem vol_square : d * d - d * (-d) = 2*d^2 := by ring

theorem cancel_conflict (h : x^2 ≤ y*z) (hy : y=0) : x = 0 := by
  rw [hy, zero_mul] at h
  nlinarith [sq_nonneg x]

theorem eliminate (h : k*d=k^2) (hz : d=0) : k=0 := by
  rw [hz, mul_zero] at h
  nlinarith [sq_nonneg k]

theorem select_one_root (h : k*d=k^2) : k=0 ∨ k=d := by
  have : k*(k-d) = 0 := by nlinarith
  rcases mul_eq_zero.mp this with he|he
  · exact Or.inl he
  · exact Or.inr (sub_eq_zero.mp he)

theorem residual (h : x = y) : 2*x-2*y=0 := by linarith

theorem no_loss (h : x = y) (a1 : p ≤ x) (a2 : y - p ≤ e) :
    0 ≤ x - p ∧ x-p ≤ e := by constructor <;> linarith

theorem hs_cut (h1 : 0 ≤ x) (h2 : x ≤ e) : x^2 ≤ e*x := by
  nlinarith [mul_le_mul_of_nonneg_right h2 h1]

theorem lost_mass {ι : Type*} (s : Finset ι) (z : ι → ℝ)
    (hz : ∀ a ∈ s, 0 ≤ z a) (hc : ∀ a ∈ s, z a ≤ e) :
    ∑ a ∈ s, (z a)^2 ≤ e * ∑ a ∈ s, z a := by
  rw [Finset.mul_sum]
  exact Finset.sum_le_sum fun a ha => hs_cut (hz a ha) (hc a ha)

theorem mixed_one (hw : (1-w)*w = 0) : w^2=w := by linarith

theorem two_mark (h1 : x*y = 0) (h2 : x+y=1) :
    (a*x + b*y)*(c*x + d*y) = a*c*x + b*d*y := by
  have xx : x*x=x := by nlinarith
  have yy : y*y=y := by nlinarith
  linear_combination a*c*xx + b*d*yy + (a*d+b*c)*h1

theorem no_shift_drift (hc : 0 < c) (h : a*c=b*c) : a=b :=
  mul_right_cancel₀ hc.ne' h

theorem ordinary_change (h : i*a+j*q=1) :
    i*(-a)-q*j = -1 ∧ i*(a*l)+j*(q*l)=l := by
  constructor
  · linarith
  · linear_combination l*h

theorem ordinary_multiple : q*(a*l)+(-a)*(q*l) = 0 := by ring

theorem same_tangent (hh : h=l-m*n) :
    l-h=m*n ∧ -l-h-m*n = -2*l := by constructor <;> linarith

theorem integer_ratio (hl : l=m*(q*w)+w) :
    l = ((m*q+1)/2)*(2*w) := by linarith

theorem positive_slack (h : 0 < w) (hq : 5 ≤ q) :
    2*w < q*w := by nlinarith

theorem fixed_odd_moment (x : ℝ) (n : ℕ) :
    x^(2*n+1) = x*(x^2)^n := by rw [pow_succ,pow_mul,mul_comm]

theorem tail_weight (hk : 0 ≤ k) (hn : n ≤ 1)
    (hp : p ≤ k*n) : p ≤ k := by nlinarith

theorem harmonic_mix
    (hh : (a+c)*h ≤ a/2) : -(1-h)*a + h*c ≤ -a/2 := by
  linarith

theorem det_one (h : m*a-n*b=1) : a*m-b*n=1 := by linarith

theorem reduce_time (h : m*a-n*b=1) (h1 : d-z=m*g) (h2 : l=n*g) :
    a*(d-z) + b*(-l)=g := by
  linear_combination g*h + a*h1 - b*h2

theorem reduce_x (h1 : d-z=m*g) (h2 : l=n*g) :
    n*(d-z)-m*l=0 ∧ n*(d+z)+m*l=2*n*d := by
  constructor
  · linear_combination n*h1 - m*h2
  · linear_combination -n*h1 + m*h2

theorem same_area (h : l=n*g) :
    (d-z)*l + (d+z)*l=g*(2*n*d) := by linear_combination (2*d)*h

theorem seam_sign (h : m*a-n*b=1) :
    (2*m*a-1)-1=2*n*b ∧ (2*m*a-1)+1=2*m*a := by
  constructor <;> linarith

theorem squared_congruence (h : m*a-n*b=1) :
    (2*m*a-1)^2 - 1 = 4*m*n*a*b := by linear_combination 4*m*a*h

theorem seam_invert (h : m*a-n*b=1) :
    (2*m*a-1) + (2*n*(-b)-1)=0 := by linarith

theorem period_shift (h : n*(d+z) + m*l = k) :
    (a+w*n)*(d+z)+(b+w*m)*l = a*(d+z)+b*l+w*k := by
  linear_combination w*h

theorem square_test (h : d=l/2) : 2*d=l := by linarith

theorem longer_trace (h : t*q ≤ (d-t)*a + t/2*b) (ht : 0 < t) :
    2*q - 2*(d-t)*a/t ≤ b := by
  field_simp
  linarith

theorem log_right (h : (d-u)*q ≤ (d-t)*a + (t-u)*b)
    (ht : 0 < t-u) :
    ((d-u)*q-(d-t)*a)/(t-u) ≤ b := by
  rw [div_le_iff₀ ht]
  linarith

theorem arith_geom (h1 : x^2 = a*b) (h2 : y^2 = c*d) :
    2*x*y ≤ a*b+c*d := by nlinarith [sq_nonneg (x-y)]

theorem positive_interpolation (hg : 0 ≤ g) (h : g^2 = a*b)
    (ha : 0 ≤ a) (hb : 0 ≤ b) : 2*a*b ≤ g*(a+b) := by
  have he : 2*g ≤ a+b := by nlinarith [sq_nonneg (a-b)]
  nlinarith [mul_le_mul_of_nonneg_left he hg]

theorem dual_product (hu : 0 ≤ u) (h1 : p^2 ≤ q*u) (h2 : q ≤ v) : p^2 ≤ v*u :=
  h1.trans (mul_le_mul_of_nonneg_right h2 hu)

theorem angle_harnack (hp : 0 ≤ p) (hu : 2*p ≤ a)
    (h : a^2 ≤ v*(2*(z+w))) : 2*p^2 ≤ (z+w)*v := by nlinarith

theorem back_zero (h : 2*x^2 ≤ (z+w)*v) (hv : v=0) : x=0 := by
  rw [hv, mul_zero] at h
  nlinarith [sq_nonneg x]

theorem strict_step (h : 2*x^2 ≤ (z+w)*v) (hu : 0 < x)
    (hs : 0 ≤ z+w) : 0 < v := by
  by_contra! he
  nlinarith [mul_nonpos_of_nonneg_of_nonpos hs he]

theorem conflict_lower (h1 : a ≤ x) (h2 : x ≤ y)
    : a*c^4 ≤ y*c^4 := by
  exact mul_le_mul_of_nonneg_right (h1.trans h2) (by positivity)

#print axioms affine_reflect
#print axioms mirror_gap
#print axioms shift_margin
#print axioms vol_square
#print axioms cancel_conflict
#print axioms eliminate
#print axioms select_one_root
#print axioms residual
#print axioms no_loss
#print axioms hs_cut
#print axioms lost_mass
#print axioms mixed_one
#print axioms two_mark
#print axioms no_shift_drift
#print axioms ordinary_change
#print axioms ordinary_multiple
#print axioms same_tangent
#print axioms integer_ratio
#print axioms positive_slack
#print axioms fixed_odd_moment
#print axioms tail_weight
#print axioms harmonic_mix
#print axioms det_one
#print axioms reduce_time
#print axioms reduce_x
#print axioms same_area
#print axioms seam_sign
#print axioms squared_congruence
#print axioms seam_invert
#print axioms period_shift
#print axioms square_test
#print axioms longer_trace
#print axioms log_right
#print axioms arith_geom
#print axioms positive_interpolation
#print axioms dual_product
#print axioms angle_harnack
#print axioms back_zero
#print axioms strict_step
#print axioms conflict_lower

end Glide264
