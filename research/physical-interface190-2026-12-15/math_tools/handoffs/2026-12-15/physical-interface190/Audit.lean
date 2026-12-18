import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic

/- Scalar checks only. The positive-operator and conditioning arguments are in the text. -/
noncomputable section
namespace Window190

theorem unit_shift (r a b : ℝ) (u : a ≤ b) (h : 0 ≤ r) :
    r*a ≤ r*b := mul_le_mul_of_nonneg_left u h

theorem pure_second_difference (c a b d : ℝ) :
    (c+a)-2*(c+b)+(c+d)=a-2*b+d := by ring

theorem magnetic_bound (x y z c e : ℝ)
    (hx : x ≤ c+e) (hy : c-e ≤ y) (hz : z ≤ c+e) :
    x-2*y+z ≤ 4*e := by linarith

theorem cost_nonneg (r a b : ℝ) (u : r ≤ 1) (v : 0 ≤ a) (w : 0 ≤ b) :
    0 ≤ a+(1-r)*b := add_nonneg v (mul_nonneg (sub_nonneg.mpr u) w)

theorem cost_time (t b a r : ℝ) :
    (1-r)*t*b+t*a=t*(a+(1-r)*b) := by ring

theorem arc_length (j w s : ℝ) :
    (j+1)*w+j*s+w+2+(1+j*s)=2*w+3+j*(w+2*s) := by ring

theorem gap_factor (j s : ℝ) (u : 0 ≤ j) (v : 0 < s) (w : s ≤ 1) :
    (j+1)^2/(1+j*s) ≤ (j+1)/s := by
  have h : 0 < 1+j*s := by positivity
  rw [div_le_div_iff₀ h v]
  nlinarith [mul_nonneg (show 0 ≤ j+1 by linarith) (sub_nonneg.mpr w)]

theorem positive_row (p m u v : ℝ) (h : 0 ≤ p-m)
    (a : m-v ≤ u) (b : v-m ≤ u) :
    |p-v| ≤ p-m+u := by rw [abs_le]; constructor <;> linarith

theorem masked_row (a b c d : ℝ) (s : a ≤ b+c) (t : b ≤ d+c) :
    a ≤ d+2*c := by linarith

theorem successive_row (a b c d e : ℝ) (s : a ≤ b+c) (t : b ≤ d) (v : c ≤ e) :
    a ≤ d+e := by linarith

theorem unweighted_recur (a b j c : ℝ) (s : a ≤ b+c) (h : b ≤ j*c) :
    a ≤ (j+1)*c := by linarith

theorem joint_gap (m n u v g : ℝ) :
    m*v*n*u*g-m*u*n*v*g = m*(v-u)*n*u*g-m*u*n*(v-u)*g := by ring

theorem two_indices (lij a b c d : ℝ) :
    lij*a*b-lij*c*d = lij*((a-c)*b+c*(b-d)) := by ring

theorem diagonal_swap (l a b c : ℝ) :
    l*a*b - l*a*c = l*a*(b-c) := by ring

theorem two_tests (a p q : ℝ) :
    a*(p^2+q^2-2*p*q) = a*(p-q)^2 := by ring

theorem keep_submass (a b p q : ℝ) (h : b ≤ a) :
    b*(p-q)^2 ≤ a*(p-q)^2 := mul_le_mul_of_nonneg_right h (sq_nonneg _)

theorem weighted_prediction (p x y : ℝ) (h : 0 ≤ p) (u : p ≤ 1) :
    (p*x+(1-p)*y)^2 ≤ p*x^2+(1-p)*y^2 := by
  nlinarith [mul_nonneg (mul_nonneg h (sub_nonneg.mpr u)) (sq_nonneg (x-y))]

theorem test_binary (x y : ℝ) (a : 0 ≤ x) (b : x ≤ 1) (c : -1 ≤ y) (d : y ≤ 1) :
    0 ≤ x*(1+y)/2+(1-x)*(1-y)/2 := by
  have g : 0 ≤ 1+y := by linarith
  have k : 0 ≤ 1-x := by linarith
  have l : 0 ≤ 1-y := by linarith
  positivity

theorem binary_penalty (d y z r : ℝ) (h : -1 ≤ d) (v : d ≤ 1)
    (s : y ≤ r) (t : z ≤ r) :
    (1+d)/2*y+(1-d)/2*z ≤ r := by
  nlinarith [mul_nonneg (show 0 ≤ 1+d by linarith) (sub_nonneg.mpr s),
    mul_nonneg (sub_nonneg.mpr v) (sub_nonneg.mpr t)]

theorem information_chain (k h s c : ℝ) (p : 0 < k) (u : k*s-k*c ≤ h) :
    s ≤ h/k+c := by
  rw [← sub_le_iff_le_add, le_div_iff₀ p]
  linarith

theorem pay_entropy (k h s e : ℝ) (p : 0 < k) (u : h ≤ (s-e)*k) :
    h/k ≤ s-e := (div_le_iff₀ p).mpr u

theorem penalty_req (a h u e : ℝ) (s : a ≤ h+u) (t : h ≤ a-e) :
    e ≤ u := by linarith

theorem total_visible (b d c : ℝ) (p : 0 < d) (u : 0 < b)
    (s : b^2 ≤ c/d) : d ≤ c/b^2 := by
  have v := (le_div_iff₀ p).mp s
  rw [le_div_iff₀ (pow_pos u 2)]
  linarith

theorem selector_cancellation (s t p x y : ℝ) :
    (s+t) * ((p*x+(1-p)*y)^2 + p*(1-p)*(x-y)^2)
       = (s+t)*(p*x^2+(1-p)*y^2) := by ring

theorem improved_budget (a b c d : ℝ) (h : a-b=c-d) (s : 0 ≤ b) :
    c ≤ a+d := by linarith

theorem odd_part (p q : ℝ) : ((p-q)-(q-p))/2 = p-q := by ring

theorem rare_odd (p : ℝ) (v : 0 < p) (u : p < 1) :
    p^2 < p := by nlinarith

#print axioms unit_shift
#print axioms pure_second_difference
#print axioms magnetic_bound
#print axioms cost_nonneg
#print axioms cost_time
#print axioms arc_length
#print axioms gap_factor
#print axioms positive_row
#print axioms masked_row
#print axioms successive_row
#print axioms unweighted_recur
#print axioms joint_gap
#print axioms two_indices
#print axioms diagonal_swap
#print axioms two_tests
#print axioms keep_submass
#print axioms weighted_prediction
#print axioms test_binary
#print axioms binary_penalty
#print axioms information_chain
#print axioms pay_entropy
#print axioms penalty_req
#print axioms total_visible
#print axioms selector_cancellation
#print axioms improved_budget
#print axioms odd_part
#print axioms rare_odd

end Window190
