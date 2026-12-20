import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic

/- Scalar checks only. The positive-operator and conditioning arguments are in the text. -/
noncomputable section
namespace Window194

/- Cut chain losses and low singular windows. -/


theorem head_tail (p t h r : ℝ) 
    (hs : p ≤ t * h + t * r) :
    p ≤ t * (h + r) := by linarith

theorem endpoint_moment (p a f h : ℝ) (ha : 0 < a) 
    (e : f ≤ 1 / a) (g : p * p * h ≤ f) :
    a * p^2 * h ≤ 1 := by
  have b := (le_div_iff₀ ha).mp e
  linarith [mul_le_mul_of_nonneg_left g ha.le]

theorem cheb_first (x : ℝ) (hx : 0 < x) (hl : x ≤ 1) :
    1 / (2 / x - 1) = x / (2 - x) := by
  have h : 0 < 2 - x := by linarith
  rw [div_sub_one hx.ne']
  field_simp

theorem moment_window (p t q s r : ℝ)
    (h : p^2*t ≤ s) (h' : s ≤ r+q*t) :
    (p^2-q)*t ≤ r := by linarith

theorem table_union (e a b n p t : ℝ)
    (he : e ≤ a+b) (ha : a ≤ 1-p) (hb : b ≤ (n-1)*t) :
    e ≤ 1-p+(n-1)*t := by linarith

theorem map_square (v w : ℝ) (h : v*v ≤ w) :
    1-w ≤ 2*(1-v) := by linarith [sq_nonneg (1-v)]

theorem loss_bound (s v a : ℝ) (hs : 0 ≤ s)
    (hv : s ≤ v) (h : a ≤ 4*(1-v^2)) :
    a ≤ 4*(1-s^2) := by
  linarith [mul_nonneg (sub_nonneg.mpr hv) (by linarith : 0 ≤ v+s)]

theorem table_sum (n e b a : ℝ)
    (h : a ≤ 4*b) (h' : b ≤ 2*n*e) :
    a ≤ 8*n*e := by linarith

theorem bad_count (n e eta count : ℝ) (h : 0 < eta)
    (h' : eta*count ≤ 8*n*e) : count ≤ 8*n*e/eta := by
  apply (le_div_iff₀ h).mpr
  linarith

theorem martingale_step (a b c : ℝ) (h : c = a) :
    a + b - 2*c = b-a := by linarith

theorem gap_trial (g z eta d : ℝ)
    (h : g ≥ z-d) (h' : d ≤ eta*z) :
    (1-eta)*z ≤ g := by linarith

theorem gap_energy (m b w e z d q : ℝ)
    (hm : 0 < m) (hb : 0 ≤ b) (hz : 0 < z) (he : e < 1)
    (hc : d ≤ e*z) (hq : q*(2*m)^2 ≤ 2*b*w^2*d) :
    q / ((1-e)*z) ≤ 2*b*w^2/(2*m)^2*(e/(1-e)) := by
  have h : 0 < 1-e := by linarith
  have h' := mul_le_mul_of_nonneg_left hc (by positivity : 0 ≤ 2*b*w^2)
  field_simp
  linarith

theorem pair_error (a b : ℝ) (h : 0 < a+b) :
    (a+b)/2 * (1 - ((a-b)/(a+b))^2) = 2*a*b/(a+b) := by
  field_simp
  ring

theorem contraction (p : ℝ) (ha : 0 ≤ p) (hb : p < 1/10) :
    4*p^2 < 1/25 := by
  linarith [mul_pos (by linarith : 0 < 1/10 - p) (by linarith : 0 < 1/10 + p)]

#print axioms head_tail
#print axioms endpoint_moment
#print axioms cheb_first
#print axioms moment_window
#print axioms table_union
#print axioms map_square
#print axioms loss_bound
#print axioms table_sum
#print axioms bad_count
#print axioms martingale_step
#print axioms gap_trial
#print axioms gap_energy
#print axioms pair_error
#print axioms contraction

end Window194
