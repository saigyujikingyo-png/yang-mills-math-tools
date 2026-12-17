import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic

/- Scalar checks only. The positive-operator and conditioning arguments are in the text. -/
noncomputable section
namespace Veil185



theorem area (L : ℝ) :
    4 * (9 * L / 32)^2 + (L^2 - 4 * (11 * L / 32)^2) = 27 / 32 * L^2 := by
  ring

theorem area_tiles (L : ℝ) :
    (4 * (9 * L / 32)^2 + (L^2 - 4 * (11 * L / 32)^2)) / 9 = 3 / 32 * L^2 := by
  rw [area]
  ring

theorem row_tile (a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) (h : a+b ≤ 6) : a*b ≤ 9 := by
  nlinarith [sq_nonneg (a-b), mul_nonneg (show 0 ≤ a+b by linarith) (show 0 ≤ 6-(a+b) by linarith)]

theorem cuts (L : ℝ) (h : 100 < L) :
    L / 4 + L / 96 + 2 < 9 * L / 32 ∧
    9 * L / 32 + 1 < 5 * L / 16 ∧ 5 * L / 16 + 1 < 11 * L / 32 := by
  constructor
  · linarith
  constructor <;> linarith

theorem sign_inverse (a b : ℝ) (ha : a^2=1) : a*(a*b) = b := by
  linear_combination b * ha

theorem four_list (r a b c : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c) :
    r ≤ 4 * ((r+a+b+c)/4) := by
  linarith

theorem lift4 (p m r u v : ℝ) (hp : 0 < p) (hm : 0 < m)
    (h : m*p ≤ 5/4) (hr : 0 ≤ r) (hu : r ≤ 4*u) (hv : u ≤ 4*p*v) :
    m*r ≤ 20*v := by
  have q : 0 ≤ v := by
    by_contra! q
    nlinarith [mul_neg_of_pos_of_neg hp q]
  nlinarith [mul_le_mul_of_nonneg_left (show r ≤ 16*p*v by linarith) hm.le,
    mul_le_mul_of_nonneg_right h q]

theorem overlap4 (a b c d : ℝ) :
    (a*c+b*d)^2 + (a*d-b*c)^2 = (a^2+b^2)*(c^2+d^2) := by ring

theorem shared_denom (p r s q : ℝ) : (p*r)*(s*q) = (p*s)*(q*r) := by ring

theorem residual_cut (p q : ℝ) (h : p ≤ 1) (hq : 0 ≤ q) :
    p*q ≤ q := mul_le_of_le_one_left hq h

theorem degree_same (x h : ℝ) : (2*x+h)*2+(4*x-2*h) = 8*x := by ring

theorem degree_cross (x u v : ℝ) : 2*x+u+v+(4*x-u-v) = 6*x := by ring

theorem degree_one (x u : ℝ) : x+u+(2*x-u) = 3*x := by ring

theorem critical_balance (x : ℝ) :
    2*x+2*x/3=8*x/3 ∧ 4*x-4*x/3=8*x/3 := by constructor <;> ring

theorem decay_balance (s t w v : ℝ) (hp : s+t ≤ 6*w-v) (hv : 0 < v) :
    s ≤ 2*w+(s-2*w) ∧ t < 4*w-(s-2*w) := by constructor <;> linarith

theorem hidden_factor (u v k : ℝ) :
    (1+u)*(1+v)*(1+k) + (1-u)*(1+v)*(1-k)
    + (1+u)*(1-v)*(1-k) + (1-u)*(1-v)*(1+k) =
    4*(1+u*v*k) := by ring

theorem endpoint_mix (a b k : ℝ) :
    (1+a*b*k)+(1-a*b*k) = 2 := by ring

theorem switch_cuts (a b k : ℝ) : 1+(-a)*(-b)*k = 1+a*b*k := by ring

theorem circle_even (a b k h : ℝ) :
    ((1+a*k)*(1+b*h)+(1-a*k)*(1-b*h))/2 = 1+a*b*(k*h) := by ring

theorem two_walls (a b k h u : ℝ) :
    ((1+a*k)*(1+b*h)*(1+u)+(1-a*k)*(1-b*h)*(1-u))/2
      = 1+a*b*(k*h)+u*(a*k+b*h) := by ring

theorem double_score (k : ℝ) (hk : k < 1) (hn : -1 < k) :
    0 < 1+k ∧ 0 < 1-k := by constructor <;> linarith

theorem bill (x y : ℝ) (hy : y ≤ 1) : 1+y ≤ (1+x)+(1-x) := by linarith

theorem odds (x y : ℝ) (hy : y ≤ 1) (hx : -1 < x) :
    (1+y)/(1+x) ≤ 1 + (1-x)/(1+x) := by
  have h : 0 < 1+x := by linarith
  have g : (1+x)/(1+x) = 1 := div_self h.ne'
  have w := div_le_div_of_nonneg_right (bill x y hy) h.le
  rwa [add_div (1+x) (1-x), g] at w

theorem tri_bud (x y z : ℝ) (hp : 0 ≤ z) (h : z ≤ 1)
    (q : x ≤ y) (hy : 0 ≤ y) : x*z ≤ y := by
  have h₁ := mul_le_mul_of_nonneg_right q hp
  have h₂ := mul_le_of_le_one_right hy h
  linarith

theorem two_bad (u v : ℝ) (a : u ≤ 2) (b : v ≤ 2) : u+v ≤ 4 := by linarith

theorem atten (u v : ℝ)  :
    1-(1-u)*(1-v) = u+v-u*v := by ring

theorem odd_erase (a b : ℝ) : (a+b)/2+(a-b)/2 = a := by ring

theorem half_trace (n t : ℝ) (h : 0 ≤ t) (hn : 0 ≤ n) :
    n/2 ≤ (1+t)/2*n := by nlinarith

theorem odd_trace (n t : ℝ) (h : t ≤ 1) (hn : 0 ≤ n) :
    (1+t)/2*n ≤ n := by nlinarith

theorem even_cov (n s a b : ℝ) :
    (n+s+a)^2-n*(n+2*s+b) = s^2 + 2*n*a + 2*s*a + a^2 - n*b := by ring

theorem even_gap (n s a b c : ℝ) :
    (n+s+a)*(n+3*s+c)-(n+2*s+b)^2 =
      n*(a+c-2*b) - s^2 + s*(3*a+c-4*b) + a*c-b^2 := by ring

theorem mean_shift (n s a b : ℝ) :
    n*((n+s+a)-(n+2*s+b)) + s*(n+2*s+b) = n*(a-b)+2*s^2+s*b := by ring

theorem moved_second (n s r d : ℝ) :
    (r+2*d*s+n*d^2)*n = n*r-s^2+(s+n*d)^2 := by ring

theorem transfer_constant (m n e : ℝ) (h : m/2-e ≤ n) (hb : e ≤ m/6) :
    m ≤ 3*n := by linarith

theorem edge_split (a b c d : ℝ) : (a*c)*(b*d) = (a*d)*(b*c) := by ring

theorem row_cross (a b c d u v x y : ℝ) :
    (a*u*v)*(b*x*y)*(c*d) = (a*b)*(c*x*v)*(d*u*y) := by ring

theorem conditional_cost (a b eta : ℝ) (h : eta ≤ a) (k : eta ≤ b) (e : 0 ≤ eta) :
    eta^2 ≤ a*b := by nlinarith [mul_le_mul h k e (show 0 ≤ a by linarith)]

theorem donor (a b : ℝ) (h : 0 ≤ a) (k : a ≤ 2) (t : b ≤ 2) : a*b ≤ 4 := by
  nlinarith

theorem residual_completion (e : ℝ) : e/2+(1-e/2) = 1 := by ring

theorem simultaneous (e : ℝ) :
    (4:ℝ)*4*4 = 64 ∧ (e^2/4)^2 = e^4/16 := by
  constructor
  · norm_num
  · ring

theorem posterior_upper (a b z : ℝ) (hb : b < a/z) (hz : 0 < z) :
    z*b < a := by rw [mul_comm]; exact (lt_div_iff₀ hz).mp hb

theorem excess (v x y : ℝ) (h : v ≤ x) (k : x-y ≤ v/2) : v/2 ≤ y := by linarith

theorem pair_excess (x y a b w : ℝ) (h : x-a ≤ w/4) (k : y-b ≤ w/4) :
    x+y-w ≤ a+b-w/2 := by linarith

theorem tv_mid (p q d : ℝ) (h : d < p-q) :
    d/2 < p-(p+q)/2 ∧ d/2 < (p+q)/2-q := by constructor <;> linarith

theorem bern_variance (p : ℝ) : p*(1-p) ≤ 1/4 := by nlinarith [sq_nonneg (2*p-1)]

theorem tv_triangle (a d b c : ℝ) (ha : 3*d < a)
    (hb : b ≤ d/2) (hc : c ≤ d/2) : 2*d < a-b-c := by linarith

theorem rare_mix (x y p u q : ℝ) (a : x ≤ y+p)
    (b : y ≤ 2*u) (c : u ≤ q) : x ≤ p+2*q := by linarith

theorem joint_repeat (m n e : ℝ) (a : m ≤ 3*n) (h : 0 ≤ e) :
    (1+2*m*e) ≤ 1+6*n*e := by nlinarith

theorem hetero (x y z : ℝ) (h : x+y+z=1) (ha : y ≤ z) :
    y ≤ (1-x)/2 := by linarith

theorem bound_weight (w a d : ℝ) (ha : 0 ≤ a) (hd : 0 ≤ d) (hw : w ≤ 1) :
    w * (a+d) ≤ a+d := by nlinarith

theorem pure_ratio (r s v : ℝ) (hr : r ≤ 4*s) (h : s ≤ 1+v) :
    r ≤ 4+4*v := by linarith

#print axioms area
#print axioms area_tiles
#print axioms row_tile
#print axioms cuts
#print axioms sign_inverse
#print axioms four_list
#print axioms lift4
#print axioms overlap4
#print axioms shared_denom
#print axioms residual_cut
#print axioms degree_same
#print axioms degree_cross
#print axioms degree_one
#print axioms critical_balance
#print axioms decay_balance
#print axioms hidden_factor
#print axioms endpoint_mix
#print axioms switch_cuts
#print axioms circle_even
#print axioms two_walls
#print axioms double_score
#print axioms bill
#print axioms odds
#print axioms tri_bud
#print axioms two_bad
#print axioms atten
#print axioms odd_erase
#print axioms half_trace
#print axioms odd_trace
#print axioms even_cov
#print axioms even_gap
#print axioms mean_shift
#print axioms moved_second
#print axioms transfer_constant
#print axioms edge_split
#print axioms row_cross
#print axioms conditional_cost
#print axioms donor
#print axioms residual_completion
#print axioms simultaneous
#print axioms posterior_upper
#print axioms excess
#print axioms pair_excess
#print axioms tv_mid
#print axioms bern_variance
#print axioms tv_triangle
#print axioms rare_mix
#print axioms joint_repeat
#print axioms hetero
#print axioms bound_weight
#print axioms pure_ratio

end Veil185
