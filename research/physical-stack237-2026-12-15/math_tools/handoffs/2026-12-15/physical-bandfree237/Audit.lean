import Mathlib.Analysis.MeanInequalities
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Scalar reductions for the conditioned strip. Integration, gauge descent
   and spectral calculus are justified separately in the accompanying note. -/
noncomputable section
namespace BandFree237
open Finset
variable {ι : Type*}

theorem orbit_fit (x y p q a : ℝ) (hp : 0 < p) (hq : 0 < q) :
    p*(x-a)^2+q*(y+a)^2 =
    p*q/(p+q)*(x+y)^2+(p+q)*(a-(p*x-q*y)/(p+q))^2 := by
  field_simp
  ring

theorem defect_integrand (p q : ℝ) (hp : 0 < p) (hq : 0 < q) :
    p*(1-(p-q)/(p+q)) = 2*p*q/(p+q) := by
  field_simp
  ring

theorem tilted_weight (u v : ℝ) (hu : 0 < u) (hv : 0 < v) :
    2*u^2*v^2/(u^2+v^2)=u*v*(2/(u/v+v/u)) := by
  field_simp

theorem standardized_pair (x y r : ℝ) (h : 0 < 1-r^2) :
    ((x^2+y^2+2*r*x*y)/(2*(1-r^2)) -
     (x^2+y^2-2*r*x*y)/(2*(1-r^2)))/2 = r*x*y/(1-r^2) := by
  field_simp
  ring

theorem normal_cap (v : ℝ) (h : 0 ≤ v) :
    v*(1/Real.sqrt (1+v))^2 ≤ 1 := by
  rw [div_pow, one_pow, Real.sq_sqrt (by positivity)]
  field_simp
  linarith

theorem scalar_update (k D m : ℝ) (hk : 1 ≤ k) (hd : 0 < D) (h : D ≤ k)
    (hm : 0 ≤ m) : 1/(8*k^2) ≤ (1/D^2+m)/(8+m) := by
  have hp : 0 < k := by linarith
  have v : 1/k^2 ≤ 1/D^2 := by
    rw [div_le_div_iff₀ (by positivity) (by positivity)]
    nlinarith
  refine le_trans ?_ (div_le_div_of_nonneg_right (add_le_add_left v m) (by positivity))
  field_simp
  nlinarith [mul_le_mul_of_nonneg_left (show 1 ≤ k^2 by nlinarith) hm]

theorem incoming_edge (w w' c q : ℝ) (hq : 0 < q) :
    ((-w'/q)-(-w/q)-(c-(w'-w)/q))^2 + q^2*(-w/q)^2 =
    c^2 + w^2 := by
  field_simp
  ring

theorem lift_cost (u w v : ℝ) (hu : 0 ≤ u) (hw : w ≤ u)
    (hv : 0 ≤ v) (h : v ≤ u+4*w) : v^2 ≤ 25*u^2 := by
  have l : v ≤ 5*u := by linarith
  nlinarith [mul_nonneg (sub_nonneg.mpr l) (show 0 ≤ 5*u+v by linarith)]

theorem lift_gap (norm E q k : ℝ) (hk : 0 < k) (hn : 0 ≤ norm)
    (hq : 1/(64*k^2) ≤ q) (he : q*norm ≤ 25*E) :
    norm/(1600*k^2) ≤ E := by
  have h := (mul_le_mul_of_nonneg_right hq hn).trans he
  field_simp at h ⊢
  nlinarith

theorem row_path (x y z : ℝ) : (x-z)^2 ≤ 2*(x-y)^2+2*(y-z)^2 := by
  nlinarith [sq_nonneg (x-2*y+z)]

theorem path_sum (a : ℕ → ℝ) (n : ℕ) :
    (a n-a 0)^2 ≤ (n:ℝ)*∑ i ∈ range n, (a (i+1)-a i)^2 := by
  have h := sum_mul_sq_le_sq_mul_sq (range n) (fun _ => (1:ℝ))
    (fun i => a (i+1)-a i)
  simpa only [one_mul, one_pow, sum_const, card_range, nsmul_eq_mul, mul_one,
    sum_range_sub] using h

theorem leaf_budget (u v E t N D : ℝ)
    (hu : u ≤ 2*N^2*E+4*(2*D)^2*t) (hv : v ≤ 2*u+2*t) :
    u+v ≤ 6*N^2*E+(12*(2*D)^2+2)*t := by linarith

theorem leaf_scale (E T k D : ℝ) (hk : 1 ≤ k) (hd : 0 ≤ D) (h : D ≤ k)
    (ht : 0 ≤ T) :
    6*(4*k)^2*E+(12*(2*D)^2+2)*T ≤ 96*k^2*(E+T) := by
  have z : 12*(2*D)^2+2 ≤ 96*k^2 := by nlinarith
  linarith [mul_le_mul_of_nonneg_right z ht]

theorem flux_det (p q : ℝ) (hp : p < 1) (hq : q < 1) :
    1-p*q/((1-p)*(1-q))=(1-p-q)/((1-p)*(1-q)) := by
  have a : 0 < 1-p := by linarith
  have b : 0 < 1-q := by linarith
  field_simp
  ring

theorem flux_bound (p q s : ℝ) (hp : 0 ≤ p) (hq : 0 ≤ q)
    (h : s = 1-p-q) (hs : 0 < s) :
    (1-p)*(1-q)/s ≤ 1/s := by
  rw [div_le_div_iff₀ hs hs]
  exact mul_le_mul_of_nonneg_right (by nlinarith [mul_nonneg hp (show 0 ≤ 1-q by linarith)]) hs.le

theorem flux_move (p q l : ℝ) (hl : 0 ≤ l) (hp : p < 1) (hq : q < 1) :
    (1-p)*(1-q) ≤ (1-(p-l))*(1-(q-l)) := by
  nlinarith [mul_nonneg hl (show 0 ≤ 2-p-q by linarith)]

theorem ratio_cancel (a b c d : ℝ) (hc : 0 < c) (hd : 0 < d) :
    (a/c)*(b/c)/(d/c)=a*b/(c*d) := by field_simp

theorem endpoint_norm (x y z : ℝ)
    (hx : 0 < x) (hy : 0 < y) (h : x*y ≤ z) :
    x/z ≤ 1/y := by
  rw [div_le_div_iff₀ ((mul_pos hx hy).trans_le h) hy, one_mul]
  exact h

theorem shell_count (R S x : ℝ) (hr : 1 ≤ R) (hs : 1 ≤ S) (hx : 0 ≤ x) :
    (2*R*x+1)^2*(S*x+1)-1 ≤ R^2*S*(4*x^3+8*x^2+5*x) := by
  have a : R*S ≤ R^2*S := by
    nlinarith [mul_le_mul_of_nonneg_right (show R ≤ R^2 by nlinarith) (show 0 ≤ S by linarith)]
  have b : R^2 ≤ R^2*S := by nlinarith [mul_le_mul_of_nonneg_left hs (sq_nonneg R)]
  have c : S ≤ R^2*S := by
    nlinarith [mul_le_mul_of_nonneg_right (show 1 ≤ R^2 by nlinarith) (show 0 ≤ S by linarith)]
  have d : R ≤ R^2*S := by nlinarith
  linarith [mul_le_mul_of_nonneg_right a (sq_nonneg x),
    mul_le_mul_of_nonneg_right b (sq_nonneg x),
    mul_le_mul_of_nonneg_right c hx, mul_le_mul_of_nonneg_right d hx]

theorem protected_count (R S u v : ℝ) (hr : 0 ≤ R) (hs : 0 ≤ S)
    (hx : R ≤ 2*u) (hy : S ≤ 2*v) : R^2*S/8 ≤ u^2*v := by
  have a := pow_le_pow_left₀ hr hx 2
  linarith [mul_le_mul a hy hs (sq_nonneg _)]

theorem cyclic_image (u v : ℝ) (hu : 0 ≤ u) (hl : u ≤ 1)
    (hv : 0 ≤ v) : u ≤ (u+v)/(1+u*v) := by
  rw [le_div_iff₀ (by positivity)]
  nlinarith [mul_le_mul_of_nonneg_right (show u^2 ≤ 1 by nlinarith) hv]

theorem sinh_diff (c s : ℝ) (hc : 0 < c) (hs : 0 < s)
    (h : c^2-s^2=1) : c/s-s/c=2/(2*s*c) := by
  field_simp
  nlinarith

theorem seam_telescope (u v w : ℝ) (hv : 0 < v) (hw : 0 < w) :
    (u/v)*(v/w)=u/w := by field_simp

theorem gap_floor (k : ℝ) (hk : 1 ≤ k) :
    1/48005 ≤ k^2*(1/(9600*k^2))/(5*(1+1/(9600*k^2))) := by
  have h : 0 < k := by linarith
  field_simp
  nlinarith

theorem moment_point (x t : ℝ) (hx : 0 ≤ x) (hu : x ≤ 1) :
    x*(x-t) ≤ (1-t)*(if t ≤ x then (1:ℝ) else 0) := by
  split
  · rename_i a
    nlinarith [mul_nonneg (sub_nonneg.mpr hu) (sub_nonneg.mpr a)]
  · rename_i a
    nlinarith

theorem moment_sum (S : Finset ι) (p x : ι → ℝ) (t D : ℝ)
    (hp : ∀ i ∈ S, 0 ≤ p i) (hx : ∀ i ∈ S, 0 ≤ x i) (hu : ∀ i ∈ S, x i ≤ 1)
    (h1 : ∑ i ∈ S, p i*x i = D/5) (h2 : ∑ i ∈ S, p i*x i^2 = D/25)
    (ht : t < 1) :
    (1-5*t)/(25*(1-t))*D ≤ ∑ i ∈ S, p i*(if t ≤ x i then (1:ℝ) else 0) := by
  have h : (∑ i ∈ S, (p i*x i^2 - t*(p i*x i))) ≤
      ∑ i ∈ S, (1-t)*(p i*(if t ≤ x i then (1:ℝ) else 0)) := by
    refine sum_le_sum fun i hi => ?_
    linarith [mul_le_mul_of_nonneg_left (moment_point (x i) t (hx i hi) (hu i hi)) (hp i hi)]
  rw [sum_sub_distrib, ← mul_sum, h1, h2, ← mul_sum] at h
  rw [div_mul_eq_mul_div, div_le_iff₀ (by linarith : 0 < 25*(1-t))]
  linarith

theorem moment_half (t : ℝ) (ht : t ≤ 1/10) :
    1/50 ≤ (1-5*t)/(25*(1-t)) := by
  rw [div_le_div_iff₀ (by norm_num) (by linarith)]
  linarith

theorem complement_bound (d e r : ℝ) (hr : 0 ≤ r) (h : d ≤ e+r) :
    (max (d-e) 0)^2 ≤ r^2 :=
  pow_le_pow_left₀ (le_max_right _ _) (max_le (by linarith) hr) 2

theorem defect_telescope (d : ℕ → ℝ) (n : ℕ) :
    ∑ i ∈ range n, (d (i+1)-d i)=d n-d 0 := sum_range_sub d n

theorem layer_budget (l E D : ℝ) (hl : 0 < l) (h : E ≤ D) :
    4*(4*E/l^2)/5 ≤ 16*D/(5*l^2) := by
  field_simp
  linarith

theorem window_probe (u v w a : ℝ) (hu : 0 ≤ u)
    (h : u ≤ v+w) (hw : w ≤ a*v) : u^2 ≤ (1+a)^2*v^2 := by
  rw [← mul_pow]
  exact pow_le_pow_left₀ hu (by linarith) 2

theorem product_loss (s : ℕ → ℝ) (n : ℕ)
    (h : ∀ i, 0 ≤ s i) (u : ∀ i, s i ≤ 1) :
    1-∏ i ∈ range n, (1-s i) ≤ ∑ i ∈ range n, s i := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [prod_range_succ, sum_range_succ]
    have z : ∏ i ∈ range n, (1-s i) ≤ 1 := prod_le_one
      (fun i _ => sub_nonneg.mpr (u i)) (fun i _ => by linarith [h i])
    linarith [mul_le_mul_of_nonneg_right z (h n)]

theorem tangent_remainder (z w : ℝ) (hz : 0 < z) (hw : 0 < w) :
    1/(z*w)-1/w+((z*w)^2-w^2)/(2*w^3) =
    ((z*w)^2-w^2)^2/(w^4*(z*w))*((z+2)/(2*(z+1)^2)) := by
  field_simp
  ring

theorem tangent_factor (z : ℝ) (hz : 0 ≤ z) :
    (z+2)/(2*(z+1)^2) ≤ 1 := by
  rw [div_le_iff₀ (by positivity)]
  nlinarith

theorem chi_fourth_update (a b r : ℝ) :
    48*(a+r^8)+12*(b+r^4)^2 =
    (48*a+12*b^2) + 6*(2*b)*(2*r^4) + 60*r^8 := by ring

theorem chi_inverse_bound (b : ℝ) (hb : 8 ≤ b) :
    1/((b-2)*(b-4)) ≤ 4/b^2 := by
  have h : 0 < b-2 := by linarith
  have t : 0 < b-4 := by linarith
  have g : 0 < b := by linarith
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  nlinarith [mul_nonneg (show 0 ≤ b-8 by linarith) (show 0 ≤ b-4 by linarith)]

end BandFree237
#print axioms BandFree237.orbit_fit
#print axioms BandFree237.defect_integrand
#print axioms BandFree237.tilted_weight
#print axioms BandFree237.standardized_pair
#print axioms BandFree237.normal_cap
#print axioms BandFree237.scalar_update
#print axioms BandFree237.incoming_edge
#print axioms BandFree237.lift_cost
#print axioms BandFree237.lift_gap
#print axioms BandFree237.row_path
#print axioms BandFree237.path_sum
#print axioms BandFree237.leaf_budget
#print axioms BandFree237.leaf_scale
#print axioms BandFree237.flux_det
#print axioms BandFree237.flux_bound
#print axioms BandFree237.flux_move
#print axioms BandFree237.ratio_cancel
#print axioms BandFree237.endpoint_norm
#print axioms BandFree237.shell_count
#print axioms BandFree237.protected_count
#print axioms BandFree237.cyclic_image
#print axioms BandFree237.sinh_diff
#print axioms BandFree237.seam_telescope
#print axioms BandFree237.gap_floor
#print axioms BandFree237.moment_point
#print axioms BandFree237.moment_sum
#print axioms BandFree237.moment_half
#print axioms BandFree237.complement_bound
#print axioms BandFree237.defect_telescope
#print axioms BandFree237.layer_budget
#print axioms BandFree237.window_probe
#print axioms BandFree237.product_loss
#print axioms BandFree237.tangent_remainder
#print axioms BandFree237.tangent_factor
#print axioms BandFree237.chi_fourth_update
#print axioms BandFree237.chi_inverse_bound
