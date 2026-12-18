import Mathlib.Data.Real.Basic
import Mathlib.Analysis.MeanInequalities
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite scalar and counting checks. The transfer and limiting arguments
   are in README.md. -/
noncomputable section
namespace Transfer188
open Finset

theorem twice_square (u v : ℝ) : (u+v)^2 ≤ 2*u^2+2*v^2 := by
  nlinarith [sq_nonneg (u-v)]

theorem bridge_event (p q e : ℝ) (h : p ≤ q + e) (hp : 0 ≤ p) :
    p^2 ≤ 2*q^2 + 2*e^2 := by
  exact le_trans (by nlinarith : p^2 ≤ (q+e)^2) (twice_square q e)

theorem average_error {ι : Type*} (s : Finset ι) (a : ι → ℝ) (b : ℝ) :
    (∑ i ∈ s, (a i-b)^2) ≤ 2*(∑ i ∈ s, (a i)^2) + 2*s.card*b^2 := by
  have h : (∑ i ∈ s, (a i-b)^2) ≤ ∑ i ∈ s, (2*(a i)^2 + 2*b^2) :=
    sum_le_sum (fun i _ => by nlinarith [sq_nonneg (a i+b)])
  rw [sum_add_distrib, ←mul_sum, sum_const, nsmul_eq_mul] at h
  linarith

theorem change_normalization (x : ℝ) (hx : 0 ≤ x) (hy : x ≤ 1) :
    2*(1-x) ≤ 2*(1-x^2) := by nlinarith

theorem likelihood_split (p q : ℝ) :
    (p^2-q^2)^2 = (p-q)^2*(p+q)^2 := by ring

theorem endpoint_loss (p q : ℝ) (hp : 0 ≤ p) (hq : q ≤ p/2) :
    p^2 ≤ 4*(q-p)^2 := by nlinarith

theorem clipped_factor (v w y : ℝ) (h : v ≤ w) :
    v - min v y ≤ |w-y| := by
  rcases le_total v y with k|k
  · rw [min_eq_left k, sub_self]
    exact abs_nonneg _
  · rw [min_eq_right k]
    exact le_trans (by linarith : v-y ≤ w-y) (le_abs_self _)

theorem short_exponents :
    (1:ℝ) + 1/4 + 1/48 = 61/48 ∧
    (61:ℝ)/48 - 7/24 = 47/48 ∧
    (3:ℝ) * (7/24) = 7/8 ∧
    (3:ℝ) * (1/4 + 1/48) = 13/16 ∧
    (7:ℝ)/24 < 1/3 ∧ (47:ℝ)/48 < 1 := by norm_num

theorem character_variance (p a : ℝ) :
    1-p + p*a^2 = 1+p*(a^2-1) := by ring

theorem tilt_budget (z u e : ℝ) (hu : u = z/16) (he : e ≤ u*z/16) :
    2*u^2+2*e ≤ u*z/4 := by
  rw [hu] at *
  linarith

theorem slope_decay (z u p : ℝ) (hu : 0 ≤ u) (hp : p+z ≤ 1) :
    u*(p-1+z/2) ≤ -(u*z)/2 := by
  nlinarith [mul_le_mul_of_nonneg_left hp hu]

theorem tilt_tail (n u p z : ℝ) :
    2*n*u*(1-p-z) + 2*n*u*(p-1+z/2) = -n*u*z := by ring

theorem recursive_norm (a b r d c : ℝ) (hr : 0 ≤ r) (ha : a ≤ b+c)
    (hc : r*c+d ≤ c) : r*a+d ≤ r*b+c := by
  nlinarith [mul_le_mul_of_nonneg_left ha hr]

theorem two_sided_product (a b c : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (h : a ≤ c) (k : b ≤ c) : a*b ≤ c^2 := by
  nlinarith [mul_le_mul_of_nonneg_right h hb, mul_le_mul_of_nonneg_left k (ha.trans h)]

theorem block_count (good bad z error : ℝ)
    (hz : 0 ≤ z) (hb : 0 ≤ bad)
    (h : error ≤ z*good+bad) (k : 2*z*(good+bad) < error) :
    z*(good+bad) < bad := by
  nlinarith [mul_nonneg hz hb]

theorem grid_fraction (q z error : ℝ) (hz : 0 ≤ z) (hq : 0 ≤ q)
    (h : error ≤ 2*z*(1-q)+q) (k : 3*z < error) :
    z < q := by nlinarith [mul_nonneg hz hq]

theorem grid_identity (w b n h : ℝ) (eq : w = 8*n*h*b) :
    2*h*(4*n*b) = w := by rw [eq]; ring

theorem block_bounds (d b n : ℝ) (hd : 0 ≤ d) (he : d < 2*b) :
    -b ≤ d-b ∧ d-b+4*n*b < 4*n*b+b := by constructor <;> linarith

theorem amplification (s h z : ℝ) (hs : 0 ≤ s)
    (hh : 4194304 ≤ h*z^3) (hu : h ≤ s) :
    2*s+h - s*z^3*h/64 ≤ -8*s := by
  nlinarith [mul_le_mul_of_nonneg_left hh hs]

theorem scale_factor : (16:ℝ)^12 = 2^48 ∧ (2:ℝ)^48 = 16^12 := by norm_num

theorem subset_budget {ι : Type*} (s : Finset ι) (u : ι → ℝ) (t : ℝ)
    (h : ∀ i ∈ s, t ≤ u i) :
    (s.card:ℝ)*t ≤ ∑ i ∈ s, u i := by
  simpa only [sum_const,nsmul_eq_mul] using
    (sum_le_sum h : (∑ _i ∈ s, t) ≤ ∑ i ∈ s, u i)

theorem retained_square {ι : Type*} (s : Finset ι) (u : ι → ℝ) (t : ℝ)
    (hl : ∀ i ∈ s, 0 ≤ u i) (hu : ∀ i ∈ s, u i ≤ t) :
    (∑ i ∈ s, (u i)^2) ≤ t * ∑ i ∈ s, u i := by
  rw [mul_sum]
  apply sum_le_sum
  intro i hi
  rw [sq]
  exact mul_le_mul_of_nonneg_right (hu i hi) (hl i hi)

theorem tail_exponent (s : ℝ) : s + 2*(-8*s) = -15*s := by ring

theorem training_winner (a b v z : ℝ)
    (ha : |a-v| ≤ 3*z) (hb : |b-v| ≤ 3*z) :
    |a-b| ≤ 6*z := by
  rw [abs_le] at *
  constructor <;> linarith

theorem validation_winner (u v p w r z : ℝ) (hu : |u-p| ≤ r)
    (hp : |p-w| ≤ 3*z) (hv : |v-w| ≤ |u-w|) :
    |u-v|+r ≤ 3*r+6*z := by
  rw [abs_le] at hu hp
  have hb : |u-w| ≤ r+3*z := by
    rw [abs_le]
    constructor <;> linarith
  have hc : |v-w| ≤ r+3*z := le_trans hv hb
  rw [abs_le] at hb hc
  rw [←le_sub_iff_add_le, abs_le]
  constructor <;> linarith

theorem initial_selection (z : ℝ) : 3*(6*z)+6*z=24*z := by ring

theorem future_selection (r z t : ℝ)
    (hr : r ≤ 24*z) (hz : 0 ≤ z) (ht : t = 16*z) :
    3*r + 6*t ≤ 24*t := by linarith

theorem majority_radius (a b r : ℝ) (ha : a ≤ 2*r) (hb : b ≤ r) :
    a + b ≤ 3*r := by linarith

theorem product_errors (e f : ℝ) : 2*e*f ≤ e^2+f^2 := by nlinarith [sq_nonneg (e-f)]

theorem three_errors (e f g : ℝ) : e*f+e*g+f*g ≤ e^2+f^2+g^2 := by
  nlinarith [sq_nonneg (e-f), sq_nonneg (e-g), sq_nonneg (f-g)]

theorem output_radius (s : ℝ) : 3*(24*s)+s=73*s := by ring

theorem unmatched (p q : ℝ) : p+q-2*min p q = |p-q| := by
  rcases le_total p q with h|h
  · rw [min_eq_left h, abs_of_nonpos (by linarith : p-q ≤ 0)]
    ring
  · rw [min_eq_right h, abs_of_nonneg (by linarith : 0 ≤ p-q)]
    ring

theorem remove_bad_mass (all matched removed loss : ℝ)
    (h : all - 2*matched ≤ loss) :
    all - 2*(matched-removed) ≤ loss+2*removed := by linarith

theorem conditional_radius (a b d : ℝ) (ha : a ≤ d/2) (hb : b ≤ d/2) :
    a+b ≤ d := by linarith

theorem fixed_cancels (h a : ℝ) : (h-a) - (h-h) = h-a := by ring

theorem kernel_test_visible (aa bb ab ba e f : ℝ)
    (ha : 1-2*e ≤ aa) (hb : 1-2*f ≤ bb)
    (hc : ab ≤ e+f) (hd : ba ≤ e+f) :
    2-4*(e+f) ≤ aa+bb-ab-ba := by linarith

theorem kernel_test_hidden (aa bb ab ba e f : ℝ)
    (he : 0 ≤ e) (hf : 0 ≤ f)
    (ha : 1-2*e ≤ aa) (hb : 1-2*f ≤ bb)
    (hc : ab ≤ 1) (hd : ba ≤ 1) :
    -4*(e+f) ≤ aa+bb-ab-ba := by linarith

theorem signal_gap (d a b : ℝ) (hd : 0 < d) (ha : a ≤ d/5) (hb : b ≤ d/5) :
    a+b+2*(d/5) < d := by linarith

theorem charge {ι : Type*} (s : Finset ι) (a : ι → ℝ) :
    (∑ i ∈ s, a i)^2 ≤ (s.card:ℝ)*(∑ i ∈ s, (a i)^2) := by
  simpa using Finset.sum_mul_sq_le_sq_mul_sq s (fun _ => (1:ℝ)) a

theorem total_charge (d a b : ℝ) (hd : 0 ≤ d) (h : d ≤ a+b) :
    d^2 ≤ 2*a^2 + 2*b^2 := by
  apply le_trans _ (twice_square a b)
  nlinarith

theorem opposite_difference (a b c d : ℝ) :
    |(a-b)-(c-d)| ≤ |a-c|+|b-d| := by
  rw [show a-b-(c-d)=a-c-(b-d) by ring]
  exact abs_sub (a-c) (b-d)

theorem opposite_threshold (a b c d : ℝ)
    (h : b ≤ a+2*c) (hb : 2*d < b) (ha : a ≤ d) : d/2 < c := by linarith

theorem magnetic_three (a b r : ℝ) (ha : a ≤ 2*r) (hb : b ≤ 4*r) :
    a+b ≤ 6*r := by linarith

theorem two_magnetic_estimates (d : ℝ) (hd : 0 ≤ d) : 2*(6*(d/16)) ≤ d := by
  linarith

theorem far_mass (d n : ℝ) (hn : 0 < n) :
    (n-2)*(d/n) + 2*d/n = d := by field_simp; ring

theorem near_cost (d n : ℝ) : 2*d/n+2*d/n=4*d/n := by ring

theorem walsh_norm (r : ℝ) :
    r/(r+1) + r/(r+1) = 2*r/(r+1) := by ring

theorem sector_balance (z : ℝ) (hz : 0 < z) :
    1/z-1+(z-1)=(z-1)^2/z := by field_simp; ring

theorem free_semigroup (a b : ℝ) :
    (a-1)/8+(b-1)/8+8*((a-1)/8)*((b-1)/8)=(a*b-1)/8 := by ring

theorem neutral_trace (n z : ℝ) :
    n*(7+z)-8*n=n*(z-1) := by ring

theorem one_jump_residual (v : ℝ) :
    (1+v)^8 - 1 - 8*v*(1+v/8)^7 =
      v^2*(21 + (427:ℝ)/8*v + (4445:ℝ)/64*v^2 + (28637:ℝ)/512*v^3 +
           (114667:ℝ)/4096*v^4 + (262137:ℝ)/32768*v^5 + (262143:ℝ)/262144*v^6) := by
  ring

theorem bz_check : (2:ℝ)-40*(1/20)=0 := by norm_num

theorem thermal_difference (q : ℝ) :
    (1+3*q)*(1+3*q^3)-(1+3*q^2)^2=3*q*(1-q)^2 := by ring

theorem two_exponents (a b u v : ℝ) :
    (a+b)*(a*u^2+b*v^2)-(a*u+b*v)^2=a*b*(u-v)^2 := by ring

theorem half_gap (q b : ℝ) (h : q ≤ b) : b/2 ≤ b-q/2 := by linarith

theorem weighted_square (a b x y : ℝ) :
    (a+b)*(a*x^2+b*y^2)-(a*x+b*y)^2=a*b*(x-y)^2 := by ring

theorem bridge_Cauchy (a b x y : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    (a*x+b*y)^2 ≤ (a+b)*(a*x^2+b*y^2) := by
  apply sub_nonneg.mp
  rw [weighted_square]
  exact mul_nonneg (mul_nonneg ha hb) (sq_nonneg _)

theorem shell_loss (inside outer diff : ℝ) (h : |inside-1| ≤ diff) :
    outer-inside ≤ |outer-1|+diff := by
  have ho := le_abs_self (outer-1)
  rw [abs_le] at h
  linarith

theorem root_correction (u v d : ℝ) (hu : 0 ≤ u) (hv : 1/2 ≤ v)
    (hd : 0 ≤ d) (h : u^2 ≤ v^2+d) : u ≤ v+d := by
  by_contra! hn
  have h1 : (v+d)^2 < u^2 := by nlinarith
  nlinarith [mul_le_mul_of_nonneg_right hv hd, sq_nonneg d]

theorem excess_mean (b z a : ℝ) (hb : 2 < b*z)
    (ha : a ≤ b*(z/2)+1) : a < b*z := by linarith

theorem narrow_prediction (a b z : ℝ)
    (ha : a ≤ z) (hb : b ≤ 2*z) : a+b ≤ 3*z := by linarith

theorem broad_prediction (a b z : ℝ)
    (ha : a ≤ 2*z) (hb : b ≤ 8*z) : a+b ≤ 10*z := by linarith

theorem row_exclusion (p r z w : ℝ) (hz : 0 ≤ z)
    (hp : r ≤ 2*p) (h : 8*z*p ≤ 4*z*p+w) :
    2*z*r ≤ w := by nlinarith [mul_le_mul_of_nonneg_left hp hz]

theorem row_count (a b : ℝ) (h : a^2 ≤ b*(1+a)) :
    a^2 ≤ 2*b+b^2 := by nlinarith [sq_nonneg (a-b)]

theorem spatial_window : (61:ℝ)/48 < 4/3 ∧ (0.49:ℝ) < 1/2 := by norm_num

end Transfer188

#print axioms Transfer188.twice_square
#print axioms Transfer188.bridge_event
#print axioms Transfer188.average_error
#print axioms Transfer188.change_normalization
#print axioms Transfer188.likelihood_split
#print axioms Transfer188.endpoint_loss
#print axioms Transfer188.clipped_factor
#print axioms Transfer188.short_exponents
#print axioms Transfer188.character_variance
#print axioms Transfer188.tilt_budget
#print axioms Transfer188.slope_decay
#print axioms Transfer188.tilt_tail
#print axioms Transfer188.recursive_norm
#print axioms Transfer188.two_sided_product
#print axioms Transfer188.block_count
#print axioms Transfer188.grid_fraction
#print axioms Transfer188.grid_identity
#print axioms Transfer188.block_bounds
#print axioms Transfer188.amplification
#print axioms Transfer188.scale_factor
#print axioms Transfer188.subset_budget
#print axioms Transfer188.retained_square
#print axioms Transfer188.tail_exponent
#print axioms Transfer188.training_winner
#print axioms Transfer188.validation_winner
#print axioms Transfer188.initial_selection
#print axioms Transfer188.future_selection
#print axioms Transfer188.majority_radius
#print axioms Transfer188.product_errors
#print axioms Transfer188.three_errors
#print axioms Transfer188.output_radius
#print axioms Transfer188.unmatched
#print axioms Transfer188.remove_bad_mass
#print axioms Transfer188.conditional_radius
#print axioms Transfer188.fixed_cancels
#print axioms Transfer188.kernel_test_visible
#print axioms Transfer188.kernel_test_hidden
#print axioms Transfer188.signal_gap
#print axioms Transfer188.charge
#print axioms Transfer188.total_charge
#print axioms Transfer188.opposite_difference
#print axioms Transfer188.opposite_threshold
#print axioms Transfer188.magnetic_three
#print axioms Transfer188.two_magnetic_estimates
#print axioms Transfer188.far_mass
#print axioms Transfer188.near_cost
#print axioms Transfer188.walsh_norm
#print axioms Transfer188.sector_balance
#print axioms Transfer188.free_semigroup
#print axioms Transfer188.neutral_trace
#print axioms Transfer188.one_jump_residual
#print axioms Transfer188.bz_check
#print axioms Transfer188.thermal_difference
#print axioms Transfer188.two_exponents
#print axioms Transfer188.half_gap
#print axioms Transfer188.weighted_square
#print axioms Transfer188.bridge_Cauchy
#print axioms Transfer188.shell_loss
#print axioms Transfer188.root_correction
#print axioms Transfer188.excess_mean
#print axioms Transfer188.narrow_prediction
#print axioms Transfer188.broad_prediction
#print axioms Transfer188.row_exclusion
#print axioms Transfer188.row_count
#print axioms Transfer188.spatial_window
