import Mathlib.Analysis.MeanInequalities
import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite identities for the massive conditional covariance, its two
   line symbols, the heat budget and the probability comparison. -/
noncomputable section
namespace Futures227
open Finset

theorem anchored_schur (c b p x : ℝ) (hp : 0 < p) :
    c-2*b*x+p*x^2=(c-b^2/p)+p*(x-b/p)^2 := by field_simp; ring

theorem variance_box (a h : ℝ)
    (hu : h ≤ 16) (hl : 0 < h+a) (hb : a ≤ 2) :
    1/18 ≤ 1/(h+a) := by
  rw [div_le_div_iff₀ (by norm_num) hl]
  linarith

theorem second_diff (h s : ℝ) (hh : 0 < h) (hs : 0 < s) :
    1-2*h/(h+s)+h/(h+2*s)=2*s^2/((h+s)*(h+2*s)) := by
  field_simp
  ring

theorem weight_comparison (h s : ℝ) (hh : 0 < h) (hs : 0 < s) :
    (s/(h+s))^2 ≤ 2*s^2/((h+s)*(h+2*s)) ∧
    2*s^2/((h+s)*(h+2*s)) ≤ 2*(s/(h+s))^2 := by
  constructor
  · field_simp
    nlinarith [mul_nonneg hh.le (sq_nonneg s)]
  · field_simp
    nlinarith [mul_nonneg hs.le (sq_nonneg s)]

theorem increment_factor (h s : ℝ) (hh : 0 < h) (hs : 0 < s) :
    h/(h+s)-h/(h+2*s) = h/(h+2*s)*(s/(h+s)) := by field_simp; ring

theorem increment_square (h s : ℝ) (hh : 0 < h) (hs : 0 < s) :
    h/(h+2*s)*(s/(h+s))^2 ≤ s^2/((h+s)*(h+2*s)) := by
  field_simp
  nlinarith [mul_nonneg hs.le (sq_nonneg s)]

theorem weighted_cauchy {ι : Type*} (I : Finset ι) (w z : ι → ℝ)
    (h : ∀ i ∈ I, 0 ≤ w i) :
    (∑ i ∈ I, w i*z i)^2 ≤ (∑ i ∈ I, w i)*(∑ i ∈ I, w i*z i^2) := by
  have e1 : ∑ i ∈ I, w i*z i = ∑ i ∈ I, Real.sqrt (w i)*(Real.sqrt (w i)*z i) := by
    refine sum_congr rfl ?_
    intro i hi
    rw [← mul_assoc, Real.mul_self_sqrt (h i hi)]
  have e2 : ∑ i ∈ I, w i = ∑ i ∈ I, (Real.sqrt (w i))^2 := by
    refine sum_congr rfl ?_
    intro i hi
    rw [Real.sq_sqrt (h i hi)]
  have e3 : ∑ i ∈ I, w i*z i^2 = ∑ i ∈ I, (Real.sqrt (w i)*z i)^2 := by
    refine sum_congr rfl ?_
    intro i hi
    rw [mul_pow, Real.sq_sqrt (h i hi)]
  rw [e1, e2, e3]
  exact sum_mul_sq_le_sq_mul_sq I (fun i => Real.sqrt (w i))
    (fun i => Real.sqrt (w i)*z i)

theorem product_gap {ι : Type*} (I : Finset ι) (w z : ι → ℝ)
    (a b d : ℝ) (hw : ∀ i ∈ I, 0 ≤ w i)
    (hd : d=∑ i ∈ I, w i) (hb : b-d=∑ i ∈ I, w i*z i)
    (h2 : ∑ i ∈ I, w i*z i^2 ≤ (a-2*b+d)/2) :
    d*(a-2*b+d)/2 ≤ a*d-b^2 ∧ a*d-b^2 ≤ d*(a-2*b+d) := by
  have h := weighted_cauchy I w z hw
  rw [← hb, ← hd] at h
  have hp : 0 ≤ d := hd ▸ sum_nonneg hw
  constructor
  · nlinarith [mul_le_mul_of_nonneg_left h2 hp]
  · nlinarith [sq_nonneg (d-b)]

theorem product_ratio (a b d : ℝ) (hb : 0 < b) :
    a*d/b^2 = 1+(a*d-b^2)/b^2 := by field_simp; ring

theorem low_filter (A h s : ℝ) (ha : 1 ≤ A) (hs : 0 < s) (hh : A*s ≤ h) :
    (s/(h+s))^2 ≤ (4/A^2)*(A*s/(h+A*s))^2 := by
  have hp : 0 < A := by linarith
  have hh' : 0 < h := lt_of_lt_of_le (mul_pos hp hs) hh
  have hq : 0 ≤ s/(h+s) := by positivity
  have h' : s/(h+s) ≤ (2/A)*(A*s/(h+A*s)) := by
    field_simp
    nlinarith
  have he : 4/A^2=(2/A)^2 := by ring
  rw [he, ← mul_pow]
  exact pow_le_pow_left₀ hq h' 2

theorem tail_subtraction (v lo hi C : ℝ)
    (h : v ≤ lo+hi) (hv : C ≤ v) (hu : hi ≤ C/2) : C/2 ≤ lo := by linarith

theorem mass_split (a c p w : ℝ) (h : 0 < p^2+a) :
    (w-p*c)^2 + a*c^2 =
      (p^2+a)*(c-p*w/(p^2+a))^2 + a/(p^2+a)*w^2 := by
  field_simp
  ring

theorem longitudinal_precision (q s D N : ℝ) (h : 0 < q+s) :
    s/(q+s)*D + q/(q+s)^2*((q+s)*N) = (s*D+q*N)/(q+s) := by
  field_simp

theorem bond_symbol (a x m : ℝ) (h : 0 < a+x+m) :
    (a+x)/(a+x+m) = 1-m/(a+x+m) := by field_simp; ring

theorem root_identity (r x a : ℝ) (hr : 0 < r) (ha : a*r=(1-r)^2) :
    a+2-2*x=(1+r^2-2*r*x)/r := by
  field_simp
  nlinarith

theorem conditional_scalar (f x h : ℝ) (hf : 0 < f) :
    (h^2/f)*x^2=f*(x*h/f)^2 := by field_simp

theorem fourier_dual (x y t : ℝ) (h : 1 ≤ x*t)
    (hu : t ≤ y) (hx : 0 ≤ x) : 1 ≤ x*y :=
  h.trans (mul_le_mul_of_nonneg_left hu hx)

theorem ring_images (u r : ℝ) (hu : r < 1)
    :
    u*(1+r)/(1-r)-u = 2*u*r/(1-r) := by
  have : 0 < 1-r := by linarith
  field_simp
  ring

theorem strip_comparison (r : ℝ) (hr : 0 < r) :
    1-(1-r)/(1+r) = 2*r/(1+r) := by field_simp; ring

theorem poly_filter (x m : ℝ) (hm : 0 < m)
    (h : x ≤ 1) (hw : m*x ≤ 1) : x ≤ 2/(1+m) := by
  rw [le_div_iff₀ (by positivity)]
  nlinarith

theorem lyapunov_step (j k f g d s : ℝ)
    (hh : k ≤ j-(f-s*j)/12+d/144) (hf : g=f-d/24) :
    k+g/6 ≤ j+f/6-(f-s*j)/12 := by linarith

theorem lyapunov_sum (p : ℕ → ℝ) (n : ℕ) (v z : ℝ)
    (hp : 0 ≤ p n)
    (h : ∀ i ∈ range n, p (i+1) ≤ p i-(v-z)/12) :
    n*(v-z) ≤ 12*p 0 := by
  have H : ∑ i ∈ range n, (p (i+1)-p i) ≤ ∑ _i ∈ range n, (-(v-z)/12) := by
    apply sum_le_sum
    intro i hi
    linarith [h i hi]
  rw [sum_range_sub] at H
  simp only [sum_const, card_range, nsmul_eq_mul] at H
  linarith

theorem ergodic_cost (v z n : ℝ) (hn : 0 < n) (h : n*(v-z/n) ≤ 12*z) :
    v ≤ 13*z/n := by
  apply (le_div_iff₀ hn).mpr
  have he : n*(v-z/n)=n*v-z := by field_simp
  linarith

theorem final_multiplier (h : ℝ) (hh : 0 ≤ h) (hu : h ≤ 16) :
    (1-h/6)^2 ≤ 25/9 := by nlinarith

theorem innovation_rows (a b x y : ℝ) (ha : a ≤ x) (hb : b=y) (hl : b ≤ a) :
    (a-b)^2 ≤ (x-y)^2 := by nlinarith

theorem diagonal_budget {ι : Type*} (I : Finset ι) (D : ι → ι → ℝ) :
    ∑ i ∈ I, D i i ^2 ≤ ∑ i ∈ I, ∑ j ∈ I, D i j ^2 := by
  apply sum_le_sum
  intro i hi
  exact single_le_sum (f := fun j => D i j ^2) (fun j _ => sq_nonneg _) hi

theorem mean_remainder {ι : Type*} (I : Finset ι) (r u : ι → ℝ)
    (C : ℝ) (h : ∀ i ∈ I, |r i| ≤ C*(u i)^2) :
    |∑ i ∈ I, r i| ≤ C*∑ i ∈ I, (u i)^2 := by
  rw [mul_sum]
  exact (abs_sum_le_sum_abs _ _).trans (sum_le_sum h)

theorem bad_fraction {ι : Type*} (I : Finset ι) (w a b : ι → ℝ)
    (s : ℝ)
    (h : ∀ i ∈ I, s*(w i-a i) ≤ b i)
    (hm : ∑ i ∈ I, a i ≤ (∑ i ∈ I, w i)/2) (hs : 0 ≤ s) :
    s*(∑ i ∈ I, w i)/2 ≤ ∑ i ∈ I, b i := by
  have H := sum_le_sum h
  rw [← mul_sum, sum_sub_distrib] at H
  nlinarith [mul_le_mul_of_nonneg_left hm hs]

theorem small_interval (a b c d r : ℝ) (h : 0 < c)
    (ha : |c*a-d| ≤ r) (hb : |c*b-d| ≤ r) :
    b-a ≤ 2*r/c := by
  rw [abs_le] at ha hb
  apply (le_div_iff₀ h).mpr
  linarith

theorem path_transfer {ι : Type*} (I : Finset ι) (x y : ι → ℝ) :
    ∑ i ∈ I, (x i)^2 ≤ 2*∑ i ∈ I, (y i)^2 + 2*∑ i ∈ I, (x i-y i)^2 := by
  rw [mul_sum, mul_sum, ← sum_add_distrib]
  apply sum_le_sum
  intro i _
  nlinarith [sq_nonneg (x i-2*y i)]

theorem variance_paid (a b : ℝ) (hb : 1/6 ≤ b) (h : b ≤ a) :
    a/b-1 ≤ 6*(a-b) := by
  have hp : 0 < b := by linarith
  rw [sub_le_iff_le_add, div_le_iff₀ hp]
  nlinarith [mul_nonneg (sub_nonneg.mpr h) (sub_nonneg.mpr hb)]

theorem dual_schur_min (a m q u x : ℝ) (h : 0 < a)
    (he : a=m+q) :
    (u-x)^2*m+x^2*q =
      m*q/a*u^2+a*(x-m*u/a)^2 := by
  rw [he] at h ⊢
  field_simp
  ring

theorem variance_loss {ι : Type*} (I : Finset ι) (v d : ι → ℝ)
    (h : ∀ i ∈ I, 0 ≤ d i)
    (hu : ∀ i ∈ I, d i ≤ v i) :
    ∑ i ∈ I, (d i)^2 ≤ ∑ i ∈ I, (v i)^2 :=
  sum_le_sum (fun i hi => pow_le_pow_left₀ (h i hi) (hu i hi) 2)

theorem shift_cost (s x y : ℝ) (hx : x ≤ 1) (hy : y ≤ 16)
    (hs : 0 ≤ s) (ha : 0 ≤ x) :
    s*x*(1+y/6) ≤ (11/3)*s := by
  nlinarith [mul_le_mul_of_nonneg_left hy (mul_nonneg hs ha),
    mul_le_mul_of_nonneg_left hx hs]

theorem product_derivative (q t N D N' D' : ℝ) (h : 0 < q+t) :
    ((D+t*D'+q*N')*(q+t)-(t*D+q*N))/(q+t)^2 =
      (t*D'+q*N')/(q+t)+q*(D-N)/(q+t)^2 := by
  field_simp
  ring

theorem damped_denominator (m x : ℝ) (hm : 0 < m) :
    1+(1-1/m)^2-2*(1-1/m)*x =
      1/m^2+2*(1-1/m)*(1-x) := by field_simp; ring

theorem three_color_remainder (x : ℝ) (hx : x < 1) :
    1/(1-x)^3-1-3*x = x^2*(6-8*x+3*x^2)/(1-x)^3 := by
  have : 0 < 1-x := by linarith
  field_simp
  ring

theorem optimized_density {ι : Type*} (I : Finset ι) (a b : ι → ℝ)
    (hb : ∀ i ∈ I, 0 < b i) (hn : ∑ i ∈ I, b i = 1) :
    (∑ i ∈ I, a i)^2 ≤ ∑ i ∈ I, (a i)^2/b i := by
  have h := weighted_cauchy I b (fun i => a i/b i) (fun i hi => (hb i hi).le)
  have e : ∑ i ∈ I, b i*(a i/b i) = ∑ i ∈ I, a i := by
    refine sum_congr rfl ?_
    intro i hi
    have := hb i hi
    field_simp
  have f : ∑ i ∈ I, b i*(a i/b i)^2 = ∑ i ∈ I, (a i)^2/b i := by
    refine sum_congr rfl ?_
    intro i hi
    have := hb i hi
    field_simp
  rw [e, f, hn, one_mul] at h
  exact h

theorem weighted_tail (r : ℝ) (n : ℕ) :
    (1-r)^2*(∑ j ∈ range n, ((j:ℝ)+1)*r^j) =
    1-r^n*(1+n*(1-r)) := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [sum_range_succ, mul_add, ih, pow_succ, Nat.cast_succ]
    ring

theorem regression_step (a b v w : ℝ) (ha : 0 < a) (h : w=v-b^2/a) :
    b^2 = a*(v-w) := by rw [h]; field_simp; ring

theorem partial_row (x y z : ℝ) (h : 0 ≤ x+y+z) (hz : z ≤ 0) :
    0 ≤ x+y := by linarith

theorem schur_row_sum (a b c d : ℝ) (ha : 0 ≤ a+b)
    (hb : b ≤ 0) (hc : 0 ≤ c+d) (hd : 0 < d) :
    0 ≤ a-b*c/d := by
  rw [sub_nonneg, div_le_iff₀ hd]
  nlinarith [mul_nonneg ha hd.le, mul_nonpos_of_nonpos_of_nonneg hb hc]

theorem tail_interval (v w : ℕ → ℝ) (n : ℕ) :
    ∑ i ∈ range n, w (i+1)*(v (i+1)-v i) =
    w n*v n - w 0*v 0 + ∑ i ∈ range n, (w i-w (i+1))*v i := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [sum_range_succ, ih, sum_range_succ]
    ring

theorem tent_pair (x y a b : ℝ)
    (hx : x^2 ≤ a) (hy : y^2 ≤ b) (ha : 0 ≤ a) :
    (x*y)^2 ≤ a*b := by
  rw [mul_pow]
  exact (mul_le_mul_of_nonneg_right hx (sq_nonneg y)).trans
    (mul_le_mul_of_nonneg_left hy ha)

theorem trim_loss (a b c d : ℝ) (h : a ≤ b+c) (hu : c ≤ d/2)
    (hl : d ≤ a) : d/2 ≤ b := by linarith

theorem conditional_tilt (a b c : ℝ)
    (ha : |a| ≤ c) (hb : |b| ≤ c) : |a-b| ≤ 2*c := by
  rw [abs_le] at *
  constructor <;> linarith

theorem finite_telescope_energy (w : ℕ → ℝ) (n : ℕ) :
    (w n-w 0)^2 ≤ n*∑ i ∈ range n, (w (i+1)-w i)^2 := by
  have h := weighted_cauchy (range n) (fun _ => 1)
    (fun i => w (i+1)-w i) (fun _ _ => zero_le_one)
  simp only [one_mul, sum_const, card_range, nsmul_eq_mul, mul_one, sum_range_sub] at h
  exact h

theorem extension_energy (u w a e r q : ℝ)
    (hu : q*u ≤ e) (hw : w ≤ r*e) (ha : q*a ≤ 2*e+16*r*e)
    (hq : 0 ≤ q) (hq' : q ≤ 8) (hr : 1 ≤ r) (he : 0 ≤ e) :
    q*(u+w+a) ≤ 27*r*e := by
  nlinarith [mul_le_mul_of_nonneg_left hw hq,
    mul_le_mul_of_nonneg_right hq' (mul_nonneg (show 0 ≤ r by linarith) he),
    mul_le_mul_of_nonneg_right hr he]

theorem extension_inverse (v t : ℝ) (hv : v ≤ 1) (ht : 0 ≤ t) :
    v-v/(1+t) ≤ t := by
  have : 0 < 1+t := by linarith
  field_simp
  nlinarith [mul_le_mul_of_nonneg_right hv ht]

theorem trace_loss (x : ℝ) (hx : 0 ≤ x) (hu : x ≤ 1) :
    x+x^2 ≤ 2*x := by nlinarith

end Futures227

#print axioms Futures227.anchored_schur
#print axioms Futures227.variance_box
#print axioms Futures227.second_diff
#print axioms Futures227.weight_comparison
#print axioms Futures227.increment_factor
#print axioms Futures227.increment_square
#print axioms Futures227.weighted_cauchy
#print axioms Futures227.product_gap
#print axioms Futures227.product_ratio
#print axioms Futures227.low_filter
#print axioms Futures227.tail_subtraction
#print axioms Futures227.mass_split
#print axioms Futures227.longitudinal_precision
#print axioms Futures227.bond_symbol
#print axioms Futures227.root_identity
#print axioms Futures227.conditional_scalar
#print axioms Futures227.fourier_dual
#print axioms Futures227.ring_images
#print axioms Futures227.strip_comparison
#print axioms Futures227.poly_filter
#print axioms Futures227.lyapunov_step
#print axioms Futures227.lyapunov_sum
#print axioms Futures227.ergodic_cost
#print axioms Futures227.final_multiplier
#print axioms Futures227.innovation_rows
#print axioms Futures227.diagonal_budget
#print axioms Futures227.mean_remainder
#print axioms Futures227.bad_fraction
#print axioms Futures227.small_interval
#print axioms Futures227.path_transfer
#print axioms Futures227.variance_paid
#print axioms Futures227.dual_schur_min
#print axioms Futures227.variance_loss
#print axioms Futures227.shift_cost
#print axioms Futures227.product_derivative
#print axioms Futures227.damped_denominator
#print axioms Futures227.three_color_remainder
#print axioms Futures227.optimized_density
#print axioms Futures227.weighted_tail
#print axioms Futures227.regression_step
#print axioms Futures227.partial_row
#print axioms Futures227.schur_row_sum
#print axioms Futures227.tail_interval
#print axioms Futures227.tent_pair
#print axioms Futures227.trim_loss
#print axioms Futures227.conditional_tilt
#print axioms Futures227.finite_telescope_energy
#print axioms Futures227.extension_energy
#print axioms Futures227.extension_inverse
#print axioms Futures227.trace_loss
