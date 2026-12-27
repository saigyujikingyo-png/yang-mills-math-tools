import Mathlib.Analysis.MeanInequalities
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! DGS 234. The finite algebra below accompanies the analytic arguments.
    The Gaussian quotient, integrations, operator limits and spectral
    comparisons are established in the note, not assumed by the checker. -/
noncomputable section
namespace Gauss234
open Finset

theorem gap_polynomial (g d t : ℝ) :
    (d-t)*(g+1-d-t)-d*(1-d) = g*d-t*(1+g-t) := by ring

theorem gap_lower (g d t : ℝ) (hg : 0 ≤ g)
    (ht : g*d=t*(1+g-t)) : g*d/(5*(1+g)) ≤ t/5 := by
  rw [div_le_div_iff₀ (by positivity) (by norm_num)]
  nlinarith [sq_nonneg t]

theorem source_split (fh fp d x : ℝ) :
    d*x = fh-(fh-fp)-(fp-d*x) := by ring

theorem source_cost (x y v : ℝ) :
    (x+v*y)^2 ≤ (1+v^2/4)*(x^2+4*y^2) := by
  nlinarith [sq_nonneg (v*x/2-2*y)]

theorem power_cost (x : ℝ) (n : ℕ) (hx : 0 ≤ x) (hu : x ≤ 1) :
    1-x^n ≤ (n:ℝ)*(1-x) := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [pow_succ, Nat.cast_succ]
    have e := mul_le_mul_of_nonneg_right
      (pow_le_one₀ hx hu (n := n)) (sub_nonneg.mpr hu)
    linarith

theorem power_square (x : ℝ) (n : ℕ) (hx : 0 ≤ x) (hu : x ≤ 1) :
    (1-x^n)^2 ≤ (n:ℝ)*(1-x) := by
  have h := pow_le_one₀ hx hu (n := n)
  have p := pow_nonneg hx n
  nlinarith [power_cost x n hx hu]

theorem overlap_lower {ι : Type*} (S : Finset ι) (u v : ι → ℝ)
    (hv : ∑ i ∈ S, (v i)^2 = 1) :
    (∑ i ∈ S, u i*v i)^2 ≤ ∑ i ∈ S, (u i)^2 := by
  have h := sum_mul_sq_le_sq_mul_sq S u v
  rwa [hv, mul_one] at h

theorem overlap_upper (s : ℝ) (hs : 0 ≤ s) :
    2*s^2/(1+s^2) ≤ s := by
  rw [div_le_iff₀ (by positivity)]
  nlinarith [mul_nonneg hs (sq_nonneg (s-1))]

theorem sum_diff_norm (x y : ℝ) :
    (x+y)^2+(x-y)^2=2*(x^2+y^2) := by ring

theorem left_restriction (x y : ℝ) :
    ((x+y)+(x-y))/2=x := by ring

theorem right_restriction (x y : ℝ) :
    ((x+y)-(x-y))/2=y := by ring

theorem reflection_odd (r x y : ℝ) (hr : 0 < r) :
    (y-1/r*x)/(1+1/r) = -(x-r*y)/(1+r) := by field_simp; ring

theorem reflection_optimum (r x y t : ℝ) (hr : 0 < r) :
    (x-t)^2+r*(y+t)^2 = r*(x+y)^2/(1+r)+(1+r)*(t-(x-r*y)/(1+r))^2 := by
  field_simp
  ring

theorem orbit_defect (r : ℝ) (hr : 0 < r) :
    1-(1-r)/(1+r)=2*r/(1+r) := by field_simp; ring

theorem pair_inverse (z : ℝ) (h : 0 < 1-z^2) :
    (1/(1-z^2))^2-(z/(1-z^2))^2=1/(1-z^2) := by
  field_simp

theorem spatial_path (a b : ℝ) :
    (a+b)^2 ≤ 2*a^2+2*b^2 := by nlinarith [sq_nonneg (a-b)]

theorem finite_path (w : ℕ → ℝ) (n : ℕ) :
    (w n-w 0)^2 ≤ (n:ℝ)*∑ i ∈ range n, (w (i+1)-w i)^2 := by
  have h := sum_mul_sq_le_sq_mul_sq (range n) (fun _ => (1:ℝ))
    (fun i => w (i+1)-w i)
  simpa only [one_mul, one_pow, sum_const, card_range, nsmul_eq_mul, mul_one,
    sum_range_sub] using h

theorem pinned_trace (u a b k : ℝ) (h : u ≤ 8*k*a+16*k*b)
    (ha : 0 ≤ a) (hk : 0 ≤ k) : u ≤ 16*k*(a+b) := by
  linarith [mul_nonneg hk ha]

theorem scalar_frame (k m : ℝ) (hk : 1 ≤ k) (hm : 0 ≤ m) :
    1/(512*k^2) ≤ (1/(64*k^2)+m)/(8+m) := by
  have hp : 0 < k := by linarith
  field_simp
  nlinarith [mul_le_mul_of_nonneg_left (show 1 ≤ k^2 by nlinarith) hm]

theorem vector_frame (q m u a : ℝ) (hq : 0 ≤ q)
    (hm : m ≤ u+a) :
    q*m ≤ q*u+q*a := by
  nlinarith [mul_le_mul_of_nonneg_left hm hq]

theorem eliminate_inner (a b c x : ℝ) (hc : 0 < c) :
    a+2*b*x+c*x^2 = a-b^2/c+c*(x+b/c)^2 := by field_simp; ring

theorem chain_ratio (x y z : ℝ)
    (hx : 0 < x) (hy : 0 < y) (hz : x*y ≤ z) :
    x/z ≤ 1/y := by
  have hp : 0 < z := (mul_pos hx hy).trans_le hz
  rw [div_le_div_iff₀ hp hy, one_mul]
  exact hz

theorem spring_bound (e a b : ℝ) (he : 0 ≤ e) :
    2*e*a*b ≤ e*(a^2+b^2) := by
  nlinarith [mul_nonneg he (sq_nonneg (a-b))]

theorem boundary_loss (x t : ℝ) (ht : 0 ≤ t)
    (h : 1 ≤ (1+t)*(1-x)) : 1/(1+t) ≤ 1-x := by
  rw [div_le_iff₀ (by positivity), mul_comm]
  exact h

theorem determinant_ratio (M L R B : ℝ)
    (hm : 0 < M) (hb : 0 < B) :
    ((L/M)*(R/M))/(B/M) = (L*R)/(M*B) := by field_simp

theorem noisy_endpoint (x : ℝ) (hx : 0 ≤ x) :
    1/(1+x) ≤ 1/(1+x/2) := by
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  linarith

theorem flux_fraction (k n : ℝ) (hk : 0 < k) (hn : 0 < n) :
    let p := (2*k-n)/(4*k)
    p/(1-p)=(2*k-n)/(2*k+n) := by
  dsimp
  have : 0 < 1-(2*k-n)/(4*k) := by
    rw [sub_pos, div_lt_iff₀ (by positivity)]
    linarith
  rw [div_eq_div_iff this.ne' (show 0 < 2*k+n by positivity).ne']
  field_simp
  ring

theorem flux_det (k n : ℝ) (hk : 0 < k) (hn : 0 < n) :
    1-((2*k-n)/(2*k+n))^2=8*k*n/(2*k+n)^2 := by field_simp; ring

theorem flux_lower (k n : ℝ) (hk : 0 < k) (hn : 0 < n)
    (h : n ≤ 2*k) :
    n/(2*k) ≤ 8*k*n/(2*k+n)^2 := by
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  have e : (2*k+n)^2 ≤ (4*k)^2 := by nlinarith
  nlinarith [mul_le_mul_of_nonneg_left e hn.le]

theorem shell_size (l : ℝ) (hl : 1 ≤ l) :
    24*((2*l+1)^3-(2*l-1)^3) ≤ 624*l^2 := by nlinarith

theorem gap_constant (k : ℝ) (hk : 1 ≤ k) :
    1/(2565*k^2) ≤ (1/(512*k^2))/(5*(1+1/(512*k^2))) := by
  have hp : 0 < k := by linarith
  field_simp
  nlinarith

theorem periodic_image (u v : ℝ) (hu : 0 ≤ u) (h : u ≤ 1)
    (hv : 0 ≤ v) : u ≤ (u+v)/(1+u*v) := by
  rw [le_div_iff₀ (by positivity)]
  nlinarith [mul_le_mul_of_nonneg_right (show u^2 ≤ 1 by nlinarith) hv]

theorem fourth_moment_bound (p : ℝ) (h : p^2 ≤ 1) :
    1+2*p^2 ≤ 3 := by linarith

theorem bilinear_cost (d p v : ℝ) (hd : 0 < d) (hp : 0 < p) (hv : 0 < v) :
    (v/(d*p*v^2)+v/(d*p*v^2))/5 = 2/(5*d*p*v) := by field_simp; ring

theorem probe_mass (s x t : ℝ) (h : s ≤ x+t) (ht : t ≤ s/2)
    (hs : 0 ≤ s) : s^2/12 ≤ x^2/3 := by
  have hx : s/2 ≤ x := by linarith
  nlinarith

theorem count_modes (R n : ℝ) (h : R ≤ 2*n) (hr : 0 ≤ R) :
    R^3/8 ≤ n^3 := by
  have h' := pow_le_pow_left₀ hr h 3
  nlinarith

theorem nested_loss (q : ℕ → ℝ) (n : ℕ) :
    ∑ j ∈ range n, (q (j+1)-q j)=q n-q 0 := sum_range_sub q n

theorem four_walls (e b r : ℝ) (hr : 0 < r)
    (h : e ≤ b) : (4*(4*e/r^2))/5 ≤ 16*b/(5*r^2) := by
  field_simp
  linarith

theorem terminal_bound (u v e a : ℝ) (hu : 0 ≤ u)
    (h : u ≤ e+v) (hv : v ≤ a*e) :
    u^2 ≤ (1+a)^2*e^2 := by
  have hp : u ≤ (1+a)*e := by linarith
  rw [← mul_pow]
  exact pow_le_pow_left₀ hu hp 2

theorem sweep_loss (d v loss : ℝ) (h : 5*d*v ≤ 15*loss) :
    v-loss ≤ (1-d/3)*v := by linarith

theorem word_energy (d H : ℝ) (h : d^2 ≤ 2*H*d) (hH : 0 ≤ H) :
    d ≤ 2*H := by
  by_contra! ht
  have hd : 0 < d := by linarith
  nlinarith [mul_lt_mul_of_pos_right ht hd]

theorem generator_gap (g d y t : ℝ) (hg : 0 < g) (hy : 0 < y)
    (h : (y*d-t)*(g+y*(1-d)-t)-y^2*d*(1-d)=0) :
    g*y*d/(g+y) ≤ t := by
  rw [div_le_iff₀ (by positivity)]
  nlinarith [sq_nonneg t]

theorem score_factor (r : ℝ) (h : 0 < r) :
    1-((1-r)/(1+r))^2=4*r/(1+r)^2 := by field_simp; ring

theorem score_overlap (s : ℝ) (hs : 0 ≤ s) :
    4*s^2/(1+s^2)^2 ≤ 4*s := by
  rw [div_le_iff₀ (by positivity)]
  have e : s ≤ (1+s^2)^2 := by nlinarith [sq_nonneg (s-1), sq_nonneg (s^2)]
  nlinarith [mul_le_mul_of_nonneg_left e hs]

theorem mean_zero_cost (d : ℝ) (hd : 0 < d) :
    1-2*d/d+d/d^2=1/d-1 := by field_simp; ring

theorem truncated_inverse (x t : ℝ) (hx : 0 < x) (ht : 0 ≤ t) (hu : t ≤ 1) :
    x*((1-t)/x)^2 ≤ 1/x := by
  field_simp
  nlinarith

end Gauss234

#print axioms Gauss234.gap_polynomial
#print axioms Gauss234.gap_lower
#print axioms Gauss234.source_split
#print axioms Gauss234.source_cost
#print axioms Gauss234.power_cost
#print axioms Gauss234.power_square
#print axioms Gauss234.overlap_lower
#print axioms Gauss234.overlap_upper
#print axioms Gauss234.sum_diff_norm
#print axioms Gauss234.left_restriction
#print axioms Gauss234.right_restriction
#print axioms Gauss234.reflection_odd
#print axioms Gauss234.reflection_optimum
#print axioms Gauss234.orbit_defect
#print axioms Gauss234.pair_inverse
#print axioms Gauss234.spatial_path
#print axioms Gauss234.finite_path
#print axioms Gauss234.pinned_trace
#print axioms Gauss234.scalar_frame
#print axioms Gauss234.vector_frame
#print axioms Gauss234.eliminate_inner
#print axioms Gauss234.chain_ratio
#print axioms Gauss234.spring_bound
#print axioms Gauss234.boundary_loss
#print axioms Gauss234.determinant_ratio
#print axioms Gauss234.noisy_endpoint
#print axioms Gauss234.flux_fraction
#print axioms Gauss234.flux_det
#print axioms Gauss234.flux_lower
#print axioms Gauss234.shell_size
#print axioms Gauss234.gap_constant
#print axioms Gauss234.periodic_image
#print axioms Gauss234.fourth_moment_bound
#print axioms Gauss234.bilinear_cost
#print axioms Gauss234.probe_mass
#print axioms Gauss234.count_modes
#print axioms Gauss234.nested_loss
#print axioms Gauss234.four_walls
#print axioms Gauss234.terminal_bound
#print axioms Gauss234.sweep_loss
#print axioms Gauss234.word_energy
#print axioms Gauss234.generator_gap
#print axioms Gauss234.score_factor
#print axioms Gauss234.score_overlap
#print axioms Gauss234.mean_zero_cost
#print axioms Gauss234.truncated_inverse
