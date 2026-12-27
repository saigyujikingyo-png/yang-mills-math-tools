import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/- Finite sums and scalar reductions only. The path measures are treated in README.md. -/
noncomputable section
namespace Diffusion240

open Finset
variable {ι : Type*}

theorem spectral_pair (a b x y : ℝ) :
    a*x + b*y - a*y - b*x = (a-b)*(x-y) := by ring

theorem power_gap (a b : ℝ) (n : ℕ) (hb : 0 ≤ b) (h : b ≤ a) :
    a^(n+1) - b^(n+1) ≤ (n+1 : ℕ) * a^n * (a-b) := by
  have ha : 0 ≤ a := hb.trans h
  induction n with
  | zero => simp
  | succ n ih =>
    have step := mul_le_mul_of_nonneg_left ih ha
    have side := mul_le_mul_of_nonneg_right (pow_le_pow_left₀ hb h (n+1)) (sub_nonneg.mpr h)
    push_cast at step ⊢
    rw [pow_succ a (n+1), pow_succ b (n+1)]
    rw [pow_succ a n] at step side ⊢
    nlinarith [step, side]

theorem reverse_gap (a b : ℝ) (n r : ℕ) (hb : 0 ≤ b) (h : b ≤ a) :
    a^n * (a^r-b^r) ≤ a^(n+r) - b^(n+r) := by
  rw [pow_add, pow_add, mul_sub]
  exact sub_le_sub_left (mul_le_mul_of_nonneg_right
    (pow_le_pow_left₀ hb h n) (pow_nonneg hb r)) _

theorem lag_pair (a b : ℝ) (n r : ℕ) (hb : 0 ≤ b) (h : b ≤ a) :
    (a^(n+1)-b^(n+1))*(a^r-b^r) ≤
      (n+1 : ℕ)*(a-b)*(a^(n+r)-b^(n+r)) := by
  have pos : 0 ≤ a^r - b^r := sub_nonneg.mpr (pow_le_pow_left₀ hb h r)
  have alt : 0 ≤ (n+1 : ℕ)*(a-b) := mul_nonneg (by positivity) (sub_nonneg.mpr h)
  calc
    _ ≤ (n+1 : ℕ)*a^n*(a-b)*(a^r-b^r) :=
      mul_le_mul_of_nonneg_right (power_gap a b n hb h) pos
    _ = (n+1 : ℕ)*(a-b)*(a^n*(a^r-b^r)) := by ring
    _ ≤ _ := mul_le_mul_of_nonneg_left (reverse_gap a b n r hb h) alt

theorem one_step (q z : ℝ) (hz : 0 < z) :
    (q-(1-z))/z = q-(1-z)+(q-(1-z))*(1/z-1) := by field_simp; ring

theorem radial_defect (x y u : ℝ) :
    2*(1-x*y) - (1-x*u) = 1-x + x*(1-y)^2 + x*(u-y^2) := by ring

theorem bounded_moment (s : Finset ι) (w v : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hv : ∀ i ∈ s, 0 ≤ v i)
    (ht : ∀ i ∈ s, v i ≤ 1) :
    ∑ i ∈ s, w i * (v i)^2 ≤ ∑ i ∈ s, w i * v i := by
  apply Finset.sum_le_sum
  intro i hi
  apply mul_le_mul_of_nonneg_left _ (hw i hi)
  nlinarith [hv i hi, ht i hi]

theorem slope_bound (a defect q d e : ℝ) (hq : q = 2*a-defect)
    (hd : d ≤ q-a+e) : d ≤ a-defect+e := by linarith

theorem tail_domination (x l t : ℝ) (hl : 1 ≤ l) (ht : 0 ≤ t)
    (hx : x ≤ l+t) : x ≤ l*(1+t) := by nlinarith

theorem moment_reduction (a v c k : ℝ) (ha : 0 ≤ a) (hv : 0 ≤ v)
    (h : 2*a ≤ k) (hh : v ≤ c*k^2) : 2*a*v ≤ c*k^3 := by
  have hk : 0 ≤ k := by linarith
  nlinarith [mul_le_mul_of_nonneg_right h hv, mul_le_mul_of_nonneg_left hh hk]

theorem lag_tally (s : Finset ι) (d j : ι → ℝ) (a : ℝ) (ha : 0 ≤ a)
    (hd : ∀ i ∈ s, d i ≤ 2*j i*a)
    (hj : ∑ i ∈ s, j i ≤ 4) : ∑ i ∈ s, d i ≤ 8*a := by
  calc
    _ ≤ ∑ i ∈ s, 2*j i*a := Finset.sum_le_sum hd
    _ = 2*(∑ i ∈ s, j i)*a := by rw [Finset.mul_sum, Finset.sum_mul]
    _ ≤ _ := by nlinarith

theorem score_switch (v x y : ℝ) (hx : x ≤ v) (hy : y ≤ v) :
    x+max 0 (y-x) ≤ v := by
  rcases le_total 0 (y-x) with h | h
  · rw [max_eq_right h]
    linarith
  · rw [max_eq_left h]
    linarith

theorem gain_threshold (x y a b : ℝ) (ha : 0 ≤ a) (hb : b ≤ 1) :
    max 0 (y-x-1) ≤ max 0 ((y-b)-(x-a)) := by
  exact max_le_max le_rfl (by linarith)

theorem rare_fraction (w n g : ℝ)
    (h : w ≤ n) (hg : 0 ≤ g) : 0 ≤ (n-w)*g :=
  mul_nonneg (sub_nonneg.mpr h) hg

theorem fraction_kernel (h p g u v : ℝ)
    (hg : 0 ≤ g) (hp : h*p ≤ 16)
    (hu : u ≤ 1+10*g) (hv : h*v ≤ 1+10*g*(h*p)) :
    1+u+h*p+h*v ≤ 19+170*g := by
  nlinarith [mul_le_mul_of_nonneg_left hp hg]

theorem fraction_budget (d a t : ℝ) (ha : 0 < a)
    (ht : t ≤ d*a) : t/a ≤ d :=
  (div_le_iff₀ ha).mpr ht

theorem gate_budget (s : Finset ι) (x y : ι → ℝ) (v : ℝ)
    (h : ∀ i ∈ s, x i ≤ 4*y i) (hy : ∑ i ∈ s, y i ≤ v) :
    ∑ i ∈ s, x i ≤ 4*v := by
  have hh := Finset.sum_le_sum h
  rw [← Finset.mul_sum] at hh
  linarith

theorem clipped_heat (a b p : ℝ) (hp : 0 ≤ p) (hb : b ≤ 4*a) :
    max 0 (1-4*a)*p ≤ max 0 ((1-b)*p) := by
  rcases le_total 0 (1-4*a) with h | h
  · rw [max_eq_right h]
    exact le_trans (mul_le_mul_of_nonneg_right (by linarith) hp) (le_max_right _ _)
  · rw [max_eq_left h, zero_mul]
    exact le_max_left _ _

theorem reset_mass (m z : ℝ) (h : 0 < 1+(m-1)*z) :
    1 - m*z/(1+(m-1)*z) = (1-z)/(1+(m-1)*z) := by
  rw [eq_div_iff h.ne', sub_mul, div_mul_cancel₀ _ h.ne']
  ring

theorem reset_flips (m x y : ℝ) (hm : 1 ≤ m) (hx : x ≤ 1)
    (hy : 0 ≤ y) : (m-1)*(1-x)*(1-y) ≤ m*(1-x) := by
  have h : 0 ≤ (m-1)*(1-x)*y :=
    mul_nonneg (mul_nonneg (by linarith) (by linarith)) hy
  nlinarith

theorem hamming_tilt (s : Finset ι) (w v : ι → ℝ) (b : ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hv : ∀ i ∈ s, 1 ≤ b*v i) :
    ∑ i ∈ s, w i ≤ b * ∑ i ∈ s, w i * v i := by
  rw [Finset.mul_sum]
  apply Finset.sum_le_sum
  intro i hi
  nlinarith [mul_le_mul_of_nonneg_left (hv i hi) (hw i hi)]

theorem endpoint_cancel (p a b : ℝ) (hp : 0 < p) (hb : 0 < b) :
    (p/b)*(a/p) = a/b := by field_simp

theorem shift_sum (x y w z : ℝ) :
    (x+z)+(y-z)+(w-(x+y)) = w := by ring

theorem latent_moment (s : Finset ι) (p : ι → ℝ) (m : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hb : ∀ i ∈ s, p i ≤ m)
    (hn : ∑ i ∈ s, p i = 1) : ∑ i ∈ s, (p i)^2 ≤ m := by
  calc
    _ ≤ ∑ i ∈ s, m*p i := by
      apply Finset.sum_le_sum
      intro i hi
      rw [sq]
      exact mul_le_mul_of_nonneg_right (hb i hi) (hp i hi)
    _ = m := by rw [← Finset.mul_sum, hn, mul_one]

theorem sample_variance (n m a : ℝ) :
    n*a + n*(n-1)*m^2 - (n*m)^2 = n*(a-m^2) := by ring

theorem tv_cut (x y d b : ℝ) (hy : y ≤ 2*d) (hx : 0 ≤ x)
    (hb : x^2 ≤ b) : (max 0 ((x+y)/2-d))^2 ≤ b/4 := by
  have u : max 0 ((x+y)/2-d) ≤ x/2 := max_le (by linarith) (by linarith)
  have v := le_max_left (0 : ℝ) ((x+y)/2-d)
  nlinarith

theorem choose_table (r e v m : ℝ) (hr : 0 < r) (he : 0 ≤ e)
    (hv : r*v^2 ≤ m) (hm : m ≤ r*e^2) : v ≤ e := by
  have hh := le_of_mul_le_mul_left (hv.trans hm) hr
  nlinarith

theorem lower_threshold (p x y z : ℝ) (h : x ≤ p) (hu : y ≤ z)
    (hn : 0 ≤ x) (hy : 0 ≤ y) : x*y ≤ p*z :=
  mul_le_mul h hu hy (hn.trans h)

theorem separate_mass (p e a h : ℝ) (hp : p ≤ e+a+h)
    (he : e ≤ p/4) (ha : a ≤ p/4) : p/2 ≤ h := by linarith

theorem count_variables (n q : ℝ) :
    n*q-(n-1) = (n-1)*(q-1)+q := by ring

theorem uniform_rate (n q : ℝ) (hn : 2 ≤ n) (hq : 2 ≤ q) :
    n*q ≤ 4*(n-1)*(q-1) := by
  nlinarith [mul_nonneg (show 0 ≤ n-2 by linarith) (show 0 ≤ q-2 by linarith)]

theorem rate_penalty (s d q : ℝ) (hd : 0 ≤ d) (hq : 2 ≤ q)
    (hs : s ≤ 3*d) : q*s ≤ 6*d*(q-1) := by
  nlinarith [mul_le_mul_of_nonneg_left hs (show 0 ≤ q by linarith)]

theorem rank_lower (r v b q : ℝ) (h : q*b ≤ r + (q-1)*v) :
    (q-1)*(-v) + q*b ≤ r := by linarith

theorem rank_upper (d m p q x s c : ℝ)
    (h : p ≤ d*(q-1)*m + (d+1)*q*(x+s) + d*(c-s)) :
    p ≤ d*(q-1)*(m+s) + q*s + (d+1)*q*x + d*c := by linarith

#print axioms spectral_pair
#print axioms power_gap
#print axioms reverse_gap
#print axioms lag_pair
#print axioms one_step
#print axioms radial_defect
#print axioms bounded_moment
#print axioms slope_bound
#print axioms tail_domination
#print axioms moment_reduction
#print axioms lag_tally
#print axioms score_switch
#print axioms gain_threshold
#print axioms rare_fraction
#print axioms fraction_kernel
#print axioms fraction_budget
#print axioms gate_budget
#print axioms clipped_heat
#print axioms reset_mass
#print axioms reset_flips
#print axioms hamming_tilt
#print axioms endpoint_cancel
#print axioms shift_sum
#print axioms latent_moment
#print axioms sample_variance
#print axioms tv_cut
#print axioms choose_table
#print axioms lower_threshold
#print axioms separate_mass
#print axioms count_variables
#print axioms uniform_rate
#print axioms rate_penalty
#print axioms rank_lower
#print axioms rank_upper
end Diffusion240
