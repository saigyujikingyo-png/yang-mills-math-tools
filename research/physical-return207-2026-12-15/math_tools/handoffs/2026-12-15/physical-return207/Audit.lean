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
namespace Return207

/- Exact factors in edge normalization, cyclic tilting and the joint test. -/
theorem joint_cancel (a b c s t u : ℝ) (hs : 0 < s) (ht : 0 < t)
    (hu : 0 < u) :
    (a / (s*t)) * (b / (t*u)) * (c*t^2) = a*b*c/(s*u) := by
  field_simp

theorem tilt_cancel (k b w : ℝ) (hk : 0 < k) :
    k * (b / k) * w = b * w := by
  field_simp

theorem unit_density (r b : ℝ) (h : b^2 * r = 1) :
    r * b^2 = 1 := by
  rw [mul_comm, h]

theorem half_cost (m x y : ℝ) (hm : 0 < m) :
    (2*m*(x-y))/m/2 = x-y := by
  field_simp

theorem mixed_cost : (1:ℝ)/2 + 1/3 + 1/6 = 1 := by norm_num

theorem cauchy_point (a b : ℝ) : 2*a*b ≤ a^2+b^2 := by
  nlinarith [sq_nonneg (a-b)]

theorem odds_tail (a h p e : ℝ) (ha : 0 < a) (h₁ : p*a ≤ h)
    (h₂ : h ≤ e*a) : p ≤ e := by
  apply le_of_mul_le_mul_right _ ha
  exact h₁.trans h₂

theorem entropy_threshold (u L b v : ℝ)
    (h : u < L-2*b-2*v) : b+v < (L-u)/2 := by linarith

theorem combine_costs (n m b : ℝ)
    (h : (b-m+1)/n ≤ 1/m) : b/n ≤ (m-1)/n+1/m := by
  calc
    _ = (m-1)/n+(b-m+1)/n := by ring
    _ ≤ _ := add_le_add_right h _

theorem sample_factor (n b m i : ℝ) (hn : 0 < n) (hi : i < n)
    (hb : 0 ≤ b-m+1) (h₀ : 0 ≤ i) (h₂ : i ≤ m-1) :
    (b-m+1)/n ≤ (b-i)/(n-i) := by
  rw [div_le_div_iff₀ hn (sub_pos.mpr hi)]
  nlinarith [mul_nonneg hb h₀, mul_le_mul_of_nonneg_right h₂ hn.le]

theorem average_mask (x y z r : ℝ) (h₁ : x ≤ y+z) (h₂ : y ≤ r) :
    x ≤ r+z := by linarith

theorem slope (a a' c l h : ℝ)
    (h₁ : 2*c*l < (h-1)*(a-a')) :
    0 < (h-1)*a-2*c*l-(h-1)*a' := by linarith

theorem binom_count (m n d b : ℝ) (h₁ : 0 < m)
    (h₂ : n/m ≥ d) (h₃ : b < m*d) : b < n := by
  have hn := (le_div_iff₀ h₁).mp h₂
  nlinarith

theorem dual_diff (m i d u t : ℝ) :
    (2*m*(i-u)+t)-(2*m*i-d) = d-2*m*u+t := by ring

theorem dual_norm (m i u v t : ℝ) (hm : m > 0)
    (hv : v = u-t/(2*m)) :
    2*m*(i-v) = 2*m*(i-u)+t := by
  rw [hv]
  field_simp
  ring

theorem edge_loss (m i : ℝ) : 2*m*i - (2*m-1)*i = i := by ring

theorem edge_post (t b k : ℝ) (ht : 0 < t) (h : k = t*b) :
    k/t = b := by
  rw [h]
  field_simp

theorem ring_scale (x y z w l r a b : ℝ)
    (hl : l > 0) (hr : r > 0) (ha : a > 0) (hb : b > 0) :
    (x/(l*a))*(y/(r*a))*(z/(r*b))*(w/(l*b))*(l*r*a*b)^2 = x*y*z*w := by
  field_simp

theorem mixture_edge (a b e : ℝ) (h : e < 1) :
    (1-e)*((a-e*b)/(1-e))+e*b = a := by
  have hg : 1-e > 0 := by linarith
  field_simp
  ring

theorem coarse_upper (I J D E m : ℝ) (h : E ≤ D) :
    2*m*I-D ≤ 2*m*J-E+2*m*(I-J) := by linarith

theorem product_add (I J A B m : ℝ) :
    2*m*(I+J)-(A+B) = (2*m*I-A)+(2*m*J-B) := by ring

theorem conditional_trial (p q t x y : ℝ) (hp : 0 < p) (hq : 0 < q)
    (h : x = t*(p*q)) (hh : y = x/(p*q)) : y = t := by
  rw [hh,h]
  field_simp

theorem two_step (q : ℝ) (h : 0 < q) :
    (1/q)^2*q = 1/q := by field_simp

theorem pair_weights (q : ℝ) (h : 0 < q) :
    1/q + (q-1)/q = 1 := by
  field_simp
  ring

theorem centered_kernel (p k e : ℝ) :
    (1-e)*k+e*p-p = (1-e)*(k-p) := by ring

theorem triple_factor (p k e q : ℝ) :
    p+((1-e)*k+e*p-p)*(1-e)^2/q =
      p+(1-e)^3*(k-p)/q := by ring

theorem next_return (b p k e q : ℝ) :
    p+((p+b*(k-p))-p)*(1-e)^2/q =
      p+(b*(1-e)^2/q)*(k-p) := by ring

theorem exact_pair (q d : ℝ) (h : q ≥ 1) (hd : d > 0) (hm : 1 < q*d) :
    d*(d-1)/(q*d*(q*d-1)) ≤ 1/q^2 := by
  have hp : 0 < q := by linarith
  rw [div_le_div_iff₀ (mul_pos (mul_pos hp hd) (sub_pos.mpr hm)) (pow_pos hp 2)]
  nlinarith [mul_nonneg (mul_pos hp hd).le (show q-1 ≥ 0 by linarith)]

theorem tail_var (n a b : ℝ) (hn : 1 ≤ n) (h : b ≤ a^2) :
    n*a + n*(n-1)*b-(n*a)^2 ≤ n*a := by
  have g : 0 ≤ n := by linarith
  nlinarith [mul_le_mul_of_nonneg_left h
    (mul_nonneg g (sub_nonneg.mpr hn)),mul_nonneg g (sq_nonneg a)]

theorem two_sided (v p y : ℝ) (hy : y > 0)
    (h : p*(y/2)^2 ≤ v) (hv : v ≤ y) : p ≤ 4/y := by
  apply (le_div_iff₀ hy).mpr
  apply le_of_mul_le_mul_right _ hy
  nlinarith

theorem path_event (p q a b : ℝ) (h : p ≤ q+a) (h₁ : q ≤ b) :
    p ≤ a+b := by linarith

theorem flip_coeff (e p : ℝ) (he : 0 ≤ e) (hev : e ≤ 1) (hp : p ≥ 0) :
    (1-e)^2*p ≤ p := by
  nlinarith [mul_le_mul_of_nonneg_right (show (1-e)^2 ≤ 1 by nlinarith) hp]

#print axioms joint_cancel
#print axioms tilt_cancel
#print axioms unit_density
#print axioms half_cost
#print axioms mixed_cost
#print axioms cauchy_point
#print axioms odds_tail
#print axioms entropy_threshold
#print axioms combine_costs
#print axioms sample_factor
#print axioms average_mask
#print axioms slope
#print axioms binom_count
#print axioms dual_diff
#print axioms dual_norm
#print axioms edge_loss
#print axioms edge_post
#print axioms ring_scale
#print axioms mixture_edge
#print axioms coarse_upper
#print axioms product_add
#print axioms conditional_trial
#print axioms two_step
#print axioms pair_weights
#print axioms centered_kernel
#print axioms triple_factor
#print axioms next_return
#print axioms exact_pair
#print axioms tail_var
#print axioms two_sided
#print axioms path_event
#print axioms flip_coeff

end Return207
