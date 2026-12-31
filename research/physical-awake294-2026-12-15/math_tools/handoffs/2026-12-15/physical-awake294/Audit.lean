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
namespace Awake294
open Finset


/- The record, kernel and asymptotic estimates remain analytic inputs.
   Scalar implications only. -/

theorem sq_expense (x y : ℝ) : 2*x*y ≤ x^2 + y^2 := by
  nlinarith [sq_nonneg (x-y)]

theorem excess_split (v : ℝ) :
    |1-v| = 1-v + 2*max (v-1) 0 := by
  rcases le_total v 1 with h|h
  · rw [abs_of_nonneg (by linarith : 0 ≤ 1-v),
        max_eq_right (by linarith : v-1 ≤ 0)]
    ring
  · rw [abs_of_nonpos (by linarith : 1-v ≤ 0),
        max_eq_left (by linarith : 0 ≤ v-1)]
    ring

theorem positive_price (m a b : ℝ) (hm : 1 ≤ m) :
    a*b ≤ m*((a^2+b^2)/2) := by
  have h := mul_nonneg (sub_nonneg.mpr hm) (add_nonneg (sq_nonneg a) (sq_nonneg b))
  nlinarith [sq_expense a b]

theorem lower_anchor (u v : ℝ) (hu : 0 ≤ u) (hv : v ≤ 1) :
    u*(1-v) ≥ 0 := mul_nonneg hu (sub_nonneg.mpr hv)

theorem loss_triangle (x y a b : ℝ)
    (h : x ≤ 2*a+2*b) (h1 : a ≤ y) (h2 : b ≤ y) :
    x ≤ 4*y := by linarith

theorem two_anchors (a b c x y : ℝ) (hx : x ≥ 1)
    (h : x*b + (1-x)*a ≤ c) (ha : a ≤ y) (hb : -y ≤ b) :
    -(2*x-1)*y ≤ c := by
  nlinarith [mul_le_mul_of_nonneg_left hb (show 0 ≤ x by linarith),
      mul_le_mul_of_nonpos_left ha (show 1-x ≤ 0 by linarith)]

theorem cost_degree (k : ℝ) : k*(k+2)+1 = (k+1)^2 := by ring

theorem first_casimir : (1 : ℝ)*(1+2) = 3 := by norm_num
theorem next_casimir : (2 : ℝ)*(2+2) = 8 := by norm_num

theorem bad_weight_split (A B V I η : ℝ) (hp : V-A ≤ B)
    (hi : V ≤ I) (hη : 0 ≤ η) (h1 : η ≤ 1) (hb : 0 ≤ B) :
    V ≤ (1-η)*A + η*I+B := by
  nlinarith [mul_le_mul_of_nonneg_left hp (sub_nonneg.mpr h1),
    mul_le_mul_of_nonneg_left hi hη, mul_nonneg hη hb]

theorem log_odds_base (x d : ℝ) (hx : 0 < x) (hd : 0 < d) :
    1/((1+d)*x/(1+d*x)) = (1/x+d)/(1+d) := by
  have h : 0 < 1+d*x := by positivity
  field_simp

theorem odds_am (x d : ℝ) (hx : 0 < x) (hd : 0 < d) :
    (1+d)*x/(1+d*x) ≤ (x+d)/(1+d) := by
  apply (div_le_div_iff₀ (by positivity) (by positivity)).2
  nlinarith [mul_nonneg hd.le (sq_nonneg (x-1))]

theorem odds_at_zero (x : ℝ) (hx : 0 ≤ x) : 0 ≤ x/(1+x) := by positivity

theorem odds_under (x : ℝ) (hx : 0 ≤ x) : x/(1+x) ≤ min 1 x := by
  have h : 0 < 1+x := by linarith
  apply le_min
  · rw [div_le_iff₀ h]
    linarith
  · rw [div_le_iff₀ h]
    nlinarith [sq_nonneg x]

theorem odds_over (x : ℝ) (hx : 0 ≤ x) : min 1 x ≤ 2*(x/(1+x)) := by
  have h : 0 < 1+x := by linarith
  rw [← mul_div_assoc, le_div_iff₀ h]
  rcases le_total x 1 with h1|h1
  · rw [min_eq_right h1]
    nlinarith
  · rw [min_eq_left h1]
    linarith

theorem logistic_two (x : ℝ) (hx : 0 ≤ x) :
    (1-x)^2 ≤ (1+x)^2 := by nlinarith

theorem positive_z (a b : ℝ) : 0 ≤ a^2 + b^2 :=
  add_nonneg (sq_nonneg a) (sq_nonneg b)

theorem cut_noise (p t : ℝ) (hp : 0 ≤ p) (ht : 0 ≤ t) (h : t ≤ 1) :
    p*t^2 ≤ p*t := by
  exact mul_le_mul_of_nonneg_left (by nlinarith) hp

theorem energy_budget (i n w : ℝ) (h : i ≤ n*w^8) :
    i*w^12 ≤ n*w^20 := by
  calc
    _ ≤ n*w^8*w^12 := mul_le_mul_of_nonneg_right h (by positivity)
    _ = _ := by ring

theorem moment_square (l w m : ℝ) (hw : 0 ≤ w)
    (hl : 0 ≤ l) (h : l*w^10 ≤ m) (hm : m ≤ w^8) :
    l^2*w^12 ≤ m := by
  by_cases he : w=0
  · subst w
    simpa using h
  have ho : 0 < w^8 := by positivity
  apply (mul_le_mul_iff_right₀ ho).mp
  calc
    w^8*(l^2*w^12) = l*w^10*(l*w^10) := by ring
    _ ≤ w^8*m := mul_le_mul (h.trans hm) h (by positivity) (by positivity)

theorem record_gap (a r i : ℝ) : (i/2 - (a/2-r)) = (i-a)/2 + r := by ring

theorem odds_cost_inside (y : ℝ) :
    (1/2-y)*(1-(1/2-y))/2-(1/2-y)*y = (1/2-y)^2/2 := by ring

theorem odds_complete (y a : ℝ) :
    a*(1-a)/2-a*y = (1/2-y)^2/2 - (a-(1/2-y))^2/2 := by ring

theorem odds_cost_upper (y a : ℝ) :
    a*(1-a)/2-a*y ≤ (1/2-y)^2/2 := by
  rw [odds_complete]
  nlinarith [sq_nonneg (a-(1/2-y))]

theorem odds_cost_low (y a : ℝ) (hy : y ≤ -1/2) (ha : a ≤ 1) :
    a*(1-a)/2-a*y ≤ -y := by
  nlinarith [mul_le_mul_of_nonneg_left hy (sub_nonneg.mpr ha),sq_nonneg (1-a)]

theorem odds_cost_high (y a : ℝ) (hy : 1/2 ≤ y) (ha : 0 ≤ a) :
    a*(1-a)/2-a*y ≤ 0 := by
  nlinarith [mul_le_mul_of_nonneg_left hy ha,sq_nonneg a]

theorem odds_cost_center (I : ℝ) : (1/2:ℝ)*(1-1/2)*I/2 = I/8 := by ring

theorem odds_probability (y a : ℝ) (hy : y+a ≤ 1/2) (ha : a=1) :
    a^2/2 + max 0 (1/2-y-a) = -y := by
  rw [max_eq_right (by linarith : 0 ≤ 1/2-y-a),ha]
  ring

theorem perturb_price (x y z a b : ℝ)
    (hx : x-y ≤ a) (hy : y-z ≤ b) : x-z ≤ a+b := by linarith

theorem tail_eta (i a d b x : ℝ) (ha : 0 < a)
    (h : a*x ≤ b*i + d) :
    x ≤ (b*i+d)/a := by
  rw [le_div_iff₀ ha]
  linarith


/- Blocks and shared edges. -/

theorem star_cost : (6:ℝ)*(5/6)^2 + 30*(1/6)^2 = 5 := by norm_num

theorem tail_compare : (141:ℝ)/100+(9/16)^3 < 6*(4/15) := by norm_num

theorem power_root (g : ℝ) (hg : g < 4/15) :
    6*(3*g/2) < 8*(3/10) := by linarith

theorem cross_edge (a b t : ℝ) :
    a*(b+t*a)^2 = a*b^2 + 2*t*a^2*b + t^2*a^3 := by ring

theorem pair_split (x y a b : ℝ) :
    (x*a+y*b)^2 - x^2*a^2 - y^2*b^2 = 2*x*y*a*b := by ring

theorem odd_cancellation (x : ℝ) : x^3 + (-x)^3 = 0 := by ring

theorem edge_integrand (t : ℝ) :
    2*t*(2*t^(4+4+6-2)*(1/2)) = 2*t^13 := by ring

theorem seven_price (a : ℝ) :
    7 * 8 * a*(a-1)*(a-2)/14 = 4*a*(a-1)*(a-2) := by ring

theorem forward_price : -(7:ℝ)*8/14 = -4 := by norm_num
theorem reverse_price : -(7:ℝ)*8*2/14 = -8 := by norm_num
theorem cubic_reversal : (2:ℝ)*(-4) = -8 := by norm_num

theorem fold_pressure (x d : ℝ) (hx : 0 ≤ x) (hd : 0 ≤ d) :
    d*x/(1+d*x)^2 ≤ 1/4 := by
  apply (div_le_div_iff₀ (by positivity) (by norm_num)).mpr
  nlinarith [sq_nonneg (1-d*x)]

theorem reverse_tail (p a : ℝ) (hp : 0 < p) (h : p < 2*a) :
    p*(1+p)/2 - p*(1/2+a) < 0 := by nlinarith

theorem subset_compensation (i d a : ℝ) (h : i ≤ d*(1/2+a))
    (ha : 0 ≤ a) (hp : d ≤ 2) :
    i ≤ 1+2*a := by nlinarith

theorem tilt_removal (u v l d t : ℝ) (hl : 0 < l)
    (h : u*l ≤ t*l+v) (hv : v ≤ d) : u ≤ t+d/l := by
  rw [← sub_le_iff_le_add', le_div_iff₀ hl]
  linarith

theorem cost_signal (a b c x y z : ℝ) :
    a*b*c-x*y*z=(a-x)*b*c+x*(b-y)*c+x*y*(c-z) := by ring

theorem odds_entropy_split (i j v d : ℝ) :
    (i+j)/2-v-d = i/2+(j/2-v)-d := by ring

#print axioms sq_expense
#print axioms excess_split
#print axioms positive_price
#print axioms lower_anchor
#print axioms loss_triangle
#print axioms two_anchors
#print axioms cost_degree
#print axioms first_casimir
#print axioms next_casimir
#print axioms bad_weight_split
#print axioms log_odds_base
#print axioms odds_am
#print axioms odds_at_zero
#print axioms odds_under
#print axioms odds_over
#print axioms logistic_two
#print axioms positive_z
#print axioms cut_noise
#print axioms energy_budget
#print axioms moment_square
#print axioms record_gap
#print axioms odds_cost_inside
#print axioms odds_complete
#print axioms odds_cost_upper
#print axioms odds_cost_low
#print axioms odds_cost_high
#print axioms odds_cost_center
#print axioms odds_probability
#print axioms perturb_price
#print axioms tail_eta
#print axioms star_cost
#print axioms tail_compare
#print axioms power_root
#print axioms cross_edge
#print axioms pair_split
#print axioms odd_cancellation
#print axioms edge_integrand
#print axioms seven_price
#print axioms forward_price
#print axioms reverse_price
#print axioms cubic_reversal
#print axioms fold_pressure
#print axioms reverse_tail
#print axioms subset_compensation
#print axioms tilt_removal
#print axioms cost_signal
#print axioms odds_entropy_split

end Awake294
