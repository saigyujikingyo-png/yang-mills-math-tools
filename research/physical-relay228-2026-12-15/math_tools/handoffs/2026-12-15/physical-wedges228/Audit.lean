import Mathlib.Analysis.MeanInequalities
import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite identities. No claim about formalizing the continuum estimates. -/
noncomputable section
namespace Wedges228
open Finset

/- Gauge fixing and the two area processes. -/
theorem pin_path (x y p q r : ℝ) :
    x+p-q + (y+q-r) = x+y+p-r := by ring

theorem curl_shift (a b c d p q r s : ℝ) :
    (a+q-p)+(b+r-q)-(c+r-s)-(d+s-p)=a+b-c-d := by ring

theorem schur_value (a b p x : ℝ) (hp : 0 < p) :
    a-2*b*x+p*x^2=(a-b^2/p)+p*(x-b/p)^2 := by field_simp; ring

theorem radial_debit (i j h k : ℝ) (a : i=j+h) (b : i=k) :
    h=k-j := by linarith

theorem sector_difference (t q z : ℝ) :
    z^2*(t-q)-2*z*(-q*z)+(t-q*z^2)=t*(1+z^2) := by ring

theorem sector_sum (t q z : ℝ) :
    (t-q)+2*z*(-q*z)+z^2*(t-q*z^2)=(1+z^2)*(t-q*(1+z^2)) := by ring

theorem sector_orthogonal (t q z : ℝ) :
    z*(t-q)+(z^2-1)*(-q*z)-z*(t-q*z^2)=0 := by ring

theorem process_bridge (a b c m : ℝ) :
    (a-a*b*m)*(b-b*c*m)=(a-a*c*m)*(b-b*b*m) := by ring

theorem pair_variance (a b n : ℝ) (ha : 0 < a) (hb : 0 < b)
    (hn : 0 < n) (h2 : 0 < n-4*b) :
    (a*(n-4*b)/n)^2 / ((a*(n-4*a)/n)*(b*(n-4*b)/n)) =
      a*(n-4*b)/(b*(n-4*a)) := by field_simp

theorem bridge_loss (a b n : ℝ) (hb : 0 < b) (h : 0 < n-4*a) :
    1-a*(n-4*b)/(b*(n-4*a))=n*(b-a)/(b*(n-4*a)) := by
  rw [eq_div_iff (mul_pos hb h).ne', sub_mul, div_mul_cancel₀ _ (mul_pos hb h).ne']
  ring

theorem area_product (a b n : ℝ) (hb : 0 < b) (h : 0 < n-4*a) :
    (1-a/b)*(1-a*(n-4*b)/(b*(n-4*a))) =
    n*(b-a)^2/(b^2*(n-4*a)) := by
  rw [bridge_loss a b n hb h]
  field_simp

theorem bridge_below (a b n : ℝ) (ha : 0 ≤ a) (hb : 0 < b)
    (h : 0 < n-4*a) (he : a ≤ b) :
    a*(n-4*b)/(b*(n-4*a)) ≤ a/b := by
  rw [div_le_div_iff₀ (mul_pos hb h) hb]
  have he' := mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left he ha) hb.le
  linear_combination 4 * he'

theorem private_rect (k : ℝ) (h : 0 < k) :
    (2*k)^2*(1-(2*k)^2/(4*k)^2)=3*k^2 := by field_simp; ring

theorem middle_seam (k : ℝ) (h : 0 < k) :
    (-(2*k^2)^2/(4*k)^2)/(2*k^2*(1-(2*k^2)/(4*k)^2))= -1/7 := by
  have e : 2*k^2/(4*k)^2 = 1/8 := by field_simp; ring
  rw [e]
  field_simp
  ring

theorem spurious_phase (s t : ℝ) :
    (t^2+s^2/4)^2-(t^2-s^2/4)^2=t^2*s^2 := by ring

/- Information, crossing and midpoint bridge identities. -/
theorem crossed_gaussian (x y v w r : ℝ) :
    r*x*y+r*v*w-r*x*w-r*v*y=r*(x-v)*(y-w) := by ring

theorem gaussian_diagonal (r u v : ℝ) (hm : 0 < 1-r) (hp : 0 < 1+r) :
    r*((1+r)*u^2-(1-r)*v^2)/((1-r)*(1+r)) =
    r/(1-r)*u^2-r/(1+r)*v^2 := by field_simp

theorem gaussian_mean (r : ℝ) (hm : 0 < 1-r) (hp : 0 < 1+r) :
    r/(1-r)-r/(1+r)=2*r^2/((1-r)*(1+r)) := by field_simp; ring

theorem moment_denominator (r s : ℝ) (hm : 0 < 1-r) (hp : 0 < 1+r) :
    (1-2*s*r/(1-r))*(1+2*s*r/(1+r)) =
       (1-(1+2*s)^2*r^2)/((1-r)*(1+r)) := by field_simp; ring

theorem moment_threshold (r s : ℝ) (h : 0 < 1-r) :
    2*s*r/(1-r) < 1 ↔ (1+2*s)*r < 1 := by
  rw [div_lt_iff₀ h]
  constructor <;> intro h' <;> linarith

theorem dyadic_pole (k : ℝ) (hk : 0 < k) :
    (1+2*1)*(k/8)/(k/2-k/8)=1 := by
  have hp : 0 < k/2-k/8 := by linarith
  field_simp
  ring

theorem subcritical (r s : ℝ) (hr : 0 < r) (h1 : r < 1)
    (hs : s=(1-r)/(4*r)) : (1+2*s)*r < 1 := by
  rw [hs]
  field_simp
  nlinarith

theorem bridge_point (a b c d h j k l : ℝ)
    (hh : 0 < h) (hj : 0 < j) (hk : 0 < k) (hl : 0 < l) :
    (a*b/h)*(c*d/j)*(h*j/(k*l))=(a*d/k)*(c*b/l) := by
  field_simp

theorem midpoint_log (u u' v v' a a' b b' m m' : ℝ) :
    (u+a-m)+(v'+b'-m')-(u'+a'-m)-(v+b-m') =
      (u+v'-u'-v)+(a+b'-a'-b) := by ring

theorem midpoint_markov (a b c d e f : ℝ)
    (h : a+b=c+d) (k : d=e+f) : c=a+b-e-f := by linarith

theorem fractional_diagonal (a b c d p q : ℝ) :
    p*a+(1+p)*b-p*c+q*d = b+p*(a+b-c)+q*d := by ring

theorem gram_bound (x y t : ℝ) (h : x ≤ y) (ht : 0 ≤ t) :
    (1+t)*x ≤ (1+t)*y := mul_le_mul_of_nonneg_left h (by positivity)

/- Flat comparison and the scale of the thin ring. -/
theorem martingale_step (x y px py : ℝ) :
    2*(y-x)=(y-px)-(x-py)+(y-py)-(x-px) := by ring

theorem return_correction (y z e : ℝ) (hy : 0 < y) (hz : 0 < z)
    (h : y-z ≥ e*y^2) (he : 0 ≤ e) :
    1/z-1/y ≥ e := by
  have hzy : z ≤ y := by nlinarith [mul_nonneg he (sq_nonneg y)]
  have hmul := mul_le_mul_of_nonneg_left
    (mul_le_mul_of_nonneg_left hzy hy.le) he
  field_simp
  nlinarith

theorem roots_area (k r : ℝ) (hr : 0 < r) :
    (k*r+r^2)/(r^2)=1+k/r := by field_simp; ring

theorem strip_heat (k g x : ℝ) (hx : 0 < x) (hk : 0 ≤ k) (hg : g ≤ x) :
    (1+g/x)*(1+k/x) ≤ 2*(1+k/x) := by
  apply mul_le_mul_of_nonneg_right _ (by positivity)
  have he := (div_le_one hx).2 hg
  linarith

theorem correction_order (k g : ℝ) (hk : 0 < k) (hg : 0 < g) :
    (k/g)^2/(k/g)^3=g/k := by field_simp

theorem tangential_inverse (q x y : ℝ) (hq : 0 < q) (h : 0 < q+x+y) :
    (1-y/(q+x+y))/q = (q+x)/(q*(q+x+y)) := by field_simp; ring

theorem covariance_ratio (g z c : ℝ) (hg : 0 < g) (hc : 0 < c) :
    (c*g*z)/(c*g)=z := by field_simp

theorem face_coefficient (p : ℝ) : 3*(p/720)=p/240 := by ring

theorem loop_bound {ι : Type*} (I : Finset ι) (f g : ι → ℝ)
    (hf : ∀ i ∈ I, 0 ≤ f i) (h : ∀ i ∈ I, f i ≤ g i) :
    ∏ i ∈ I, f i ≤ ∏ i ∈ I, g i := prod_le_prod hf h

theorem trace_terms {ι : Type*} (I : Finset ι) (f g : ι → ℝ) (d : ℝ)
    (h : ∀ i ∈ I, f i ≤ d*g i) :
    ∑ i ∈ I, f i ≤ d*∑ i ∈ I, g i := by
  rw [Finset.mul_sum]
  exact sum_le_sum h

/- Relative angle, unit curvature direction and Fisher cost. -/
theorem charge_energy (a b v : ℝ) (ha : 0 < a) (hb : 0 < b) :
    v*(a*(1/a)^2+b*(-1/b)^2)=v*(1/a+1/b) := by field_simp

theorem flux_orthogonal (a b : ℝ) (ha : 0 < a) (hb : 0 < b) :
    a*(1/a)+b*(-1/b)=0 := by field_simp; ring

theorem angle_shape (k : ℝ) (h : 0 < k) :
    (8*k)*(32*k)*(1/(4*k^2)+1/(12*k^2))=256/3 := by field_simp; ring

theorem mean_projection (a b v x : ℝ) (ha : 0 < a) (hb : 0 < b) (hv : 0 < v) :
    (v*(1/a+1/b))*(x/v)=x/a-(-x/b) := by field_simp; ring

theorem angle_curvature (m v r : ℝ) (h : -r ≤ m) (hv : 0 ≤ v) :
    -r ≤ m+v := by linarith

theorem fisher_remainder (a b c : ℝ) (h : a ≤ 1) :
    a-2*b+c ≤ 1-2*b+c := by linarith

theorem angle_variance (u v : ℝ) : (u-v)^2=u^2-2*u*v+v^2 := by ring

theorem haardiv (p t z : ℝ) (ht : 0 < t) (hz : 0 < z) :
    (p*t/z)/(t/z)=p := by field_simp

/- A single diagonal envelope works across all separators. -/
theorem bridge_normalize {ι : Type*} (I : Finset ι) (a b : ι → ℝ)
    (l : ℝ) (hl : 0 < l) (h : l=∑ i ∈ I, a i*b i) :
    ∑ i ∈ I, a i*b i/l=1 := by
  rw [← Finset.sum_div, ← h, div_self hl.ne']

theorem amplitude_bound {ι : Type*} (I : Finset ι) (a b h : ι → ℝ)
    (hb : ∑ i ∈ I, (b i)^2=1) :
    (∑ i ∈ I, h i*a i*b i)^2 ≤ ∑ i ∈ I, h i^2*a i^2 := by
  have e := sum_mul_sq_le_sq_mul_sq I (fun i => h i*a i) b
  simp only [mul_pow, hb, mul_one] at e
  exact e

theorem diagonal_bound {ι κ : Type*} (I : Finset ι) (J : Finset κ)
    (a b d : ι → ℝ) (h : κ → ι → ℝ) (m : ℝ)
    (hb : ∑ i ∈ I, (b i)^2=1)
    (hd : ∀ i ∈ I, ∑ j ∈ J, (h j i)^2 ≤ m*d i) :
    ∑ j ∈ J, (∑ i ∈ I, h j i*a i*b i)^2 ≤ m*∑ i ∈ I, d i*a i^2 := by
  calc
    _ ≤ ∑ j ∈ J, ∑ i ∈ I, (h j i)^2*a i^2 :=
      sum_le_sum (fun j _ => amplitude_bound I a b (h j) hb)
    _ ≤ _ := by
      rw [sum_comm, Finset.mul_sum]
      refine sum_le_sum ?_
      intro i hi
      rw [← Finset.sum_mul, ← mul_assoc]
      exact mul_le_mul_of_nonneg_right (hd i hi) (sq_nonneg _)

theorem same_price {ι : Type*} (I : Finset ι) (f : ι → ℝ)
    (p q : ℝ) (h : ∀ i ∈ I, p*f i ≤ q)
    {i : ι} (hi : i ∈ I) : p*f i ≤ q := h i hi

theorem visibility {ι : Type*} (I : Finset ι) (w j e m : ι → ℝ)
    (p : ℝ) (hw : ∀ i ∈ I, 0 ≤ w i) (h : ∀ i ∈ I, p ≤ j i*e i)
    (hh : ∀ i ∈ I, j i*e i ≤ m i) :
    p*∑ i ∈ I, w i ≤ ∑ i ∈ I, w i*m i := by
  rw [Finset.mul_sum]
  refine sum_le_sum ?_
  intro i hi
  rw [mul_comm p]
  exact mul_le_mul_of_nonneg_left ((h i hi).trans (hh i hi)) (hw i hi)

theorem posterior_cell {ι : Type*} (I : Finset ι) (q r : ι → ℝ)
    (x : ℝ) (hq : ∀ i ∈ I, 0 ≤ q i) (hr : ∀ i ∈ I, 0 ≤ r i)
    (h : ∀ i ∈ I, r i ≤ x) :
    ∑ i ∈ I, q i*r i^2 ≤ x*∑ i ∈ I, q i*r i := by
  rw [Finset.mul_sum]
  refine sum_le_sum ?_
  intro i hi
  have hs := mul_le_mul_of_nonneg_left (h i hi) (mul_nonneg (hq i hi) (hr i hi))
  linear_combination hs

theorem witness_error (v u b m : ℝ) (h : 0 < v) (hu : 0 < u)
    (hv : v*u*b ≤ m) : b ≤ m/(v*u) := by
  rw [le_div_iff₀ (by positivity)]
  rwa [mul_comm]

theorem batch_exponent (n : ℝ) (h : 0 < n) :
    n^2/n^3=1/n := by field_simp

/- Independently checked scalar parts of the angular and bilinear bounds. -/
theorem wedge_decimals :
    324*(29/200:ℝ)^3 < 1 ∧ 1 < 65536*(1/40:ℝ)^3 ∧
    (29/200-1/40:ℝ)/(1-1/40) > (7/20:ℝ)^2 := by norm_num

theorem wedge_mass_ratio :
    (32*(1+7/20:ℝ)-33*(1-7/20))/(32*(1+7/20)+33*(1-7/20))
    = 145/431 ∧ (145/431:ℝ)>1/3 := by norm_num

theorem variance_contrast (x y c : ℝ) (h : 0 < x+y) :
    ((x+y+2*c)-(x+y-2*c))/((x+y+2*c)+(x+y-2*c))=2*c/(x+y) := by
  rw [show (x+y+2*c)+(x+y-2*c)=2*(x+y) by ring]
  field_simp
  ring

theorem variance_amgm (x y z : ℝ) (h : 0 ≤ z) (hp : 0 < x*y)
    (hs : 0 < x^2+y^2) : 2*z/(x^2+y^2) ≤ z/(x*y) := by
  rw [div_le_div_iff₀ hs hp]
  nlinarith [mul_nonneg h (sq_nonneg (x-y))]

theorem contrast_lower (a b u v : ℝ) (ha : 0 < a) (hb : 0 ≤ b)
    (hu : a ≤ u) (hv : v ≤ b) (hpos : 0 < u+v) :
    (a-b)/(a+b) ≤ (u-v)/(u+v) := by
  rw [div_le_div_iff₀ (by positivity) hpos]
  nlinarith [mul_le_mul_of_nonneg_left hv ha.le, mul_le_mul_of_nonneg_right hu hb]

theorem bilinear_energy (a b c d : ℝ) :
    (a-b)^2+(b-c)^2+(c-d)^2+(d-a)^2+2*(a-c)^2+2*(b-d)^2 =
      2*((b-a)^2+(b-a)*(c-d)+(c-d)^2+(d-a)^2+(d-a)*(c-b)+(c-b)^2) := by ring

theorem trace_two_cells (a b p q u v : ℝ) :
    (q-p)*(a+b)+(v-u)*(b+a)=((q-p)+(v-u))*(a+b) := by ring

theorem cell_integration (a b p q : ℝ) :
    (q-p)*(a+b)/2+(p-q)*(b+a)/2=0 := by ring

theorem certificate_ratio :
    let a : ℝ := 34726650309270881/9600
    let b : ℝ := 3607628662081/3
    let c : ℝ := 3646884266057
    (c^2-a*b)/(c^2+a*b)=
       257752368686616529302382607839/508314086674195835887666934561 ∧
    507/1000 < (c^2-a*b)/(c^2+a*b) := by norm_num

theorem half_pole (r : ℝ) (h : 507/1000 < r) :
    1 < (1+2*(1/2))*r := by linarith

theorem full_angle_shape (k : ℝ) (h : 0 < k) :
    2*((8*k)*(32*k))/(4*k^2)=128 := by field_simp; ring

theorem full_seam_corr (k : ℝ) (h : 0 < k) :
    (-(4*k^2)^2/(4*k)^2)/(4*k^2*(1-(4*k^2)/(4*k)^2))= -1/3 := by
  have e : 4*k^2/(4*k)^2 = 1/4 := by field_simp
  rw [e]
  field_simp
  ring

theorem residual_flux (a b u v : ℝ) (h : a+b+u+v=0) :
    (a-b)/2=a+(u+v)/2 := by linarith

#print axioms pin_path
#print axioms curl_shift
#print axioms schur_value
#print axioms radial_debit
#print axioms sector_difference
#print axioms sector_sum
#print axioms sector_orthogonal
#print axioms process_bridge
#print axioms pair_variance
#print axioms bridge_loss
#print axioms area_product
#print axioms bridge_below
#print axioms private_rect
#print axioms middle_seam
#print axioms spurious_phase
#print axioms crossed_gaussian
#print axioms gaussian_diagonal
#print axioms gaussian_mean
#print axioms moment_denominator
#print axioms moment_threshold
#print axioms dyadic_pole
#print axioms subcritical
#print axioms bridge_point
#print axioms midpoint_log
#print axioms midpoint_markov
#print axioms fractional_diagonal
#print axioms gram_bound
#print axioms martingale_step
#print axioms return_correction
#print axioms roots_area
#print axioms strip_heat
#print axioms correction_order
#print axioms tangential_inverse
#print axioms covariance_ratio
#print axioms face_coefficient
#print axioms loop_bound
#print axioms trace_terms
#print axioms charge_energy
#print axioms flux_orthogonal
#print axioms angle_shape
#print axioms mean_projection
#print axioms angle_curvature
#print axioms fisher_remainder
#print axioms angle_variance
#print axioms haardiv
#print axioms bridge_normalize
#print axioms amplitude_bound
#print axioms diagonal_bound
#print axioms same_price
#print axioms visibility
#print axioms posterior_cell
#print axioms witness_error
#print axioms batch_exponent
#print axioms wedge_decimals
#print axioms wedge_mass_ratio
#print axioms variance_contrast
#print axioms variance_amgm
#print axioms contrast_lower
#print axioms bilinear_energy
#print axioms trace_two_cells
#print axioms cell_integration
#print axioms certificate_ratio
#print axioms half_pole
#print axioms full_angle_shape
#print axioms full_seam_corr
#print axioms residual_flux

end Wedges228
