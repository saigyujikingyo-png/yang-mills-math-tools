import Mathlib.Analysis.MeanInequalities
import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Scalar and finite sum checks. No hypothesis on the limiting Wilson law
   is proved in this file. -/
noncomputable section
namespace Maxwell226
open Finset

/- EXM1–8 -/
theorem shell_split (x y z a : ℝ) (h : y = a+x+z) (hx : 0 ≤ x)
    (hz : 0 ≤ z) : a ≤ y := by linarith

theorem two_rows (p v H T J e w a b : ℝ)
    (h : v*p ≤ 1+H+T+J) (hi : J ≤ e+(8/7)*(a+b))
    (ha : a ≤ w) (hb : b ≤ w) :
    v*p ≤ 1+H+T+e+16/7*w := by linarith

theorem shell_pinsker (x y : ℝ) (h : x^2 ≤ 2*y) : x^2/2 ≤ y := by linarith

theorem prefix_chain (a b c : ℝ) : a-c=(a-b)+(b-c) := by ring

theorem wire_cut (x y e : ℝ) (hx : |x| ≤ 2) (hy : |y| ≤ 2)
    (hd : |x-y| ≤ 2*e) : |x^2-y^2| ≤ 8*e := by
  rw [sq_sub_sq,abs_mul]
  have hb : |x+y| ≤ 4 := by linarith [abs_add_le x y]
  nlinarith [mul_le_mul_of_nonneg_right hb (abs_nonneg (x-y))]

theorem wire_total {ι : Type*} (s : Finset ι) (a : ι → ℝ) (e : ℝ)
    (h : ∀ i ∈ s, |a i| ≤ e) : ∑ i ∈ s, |a i| ≤ s.card*e := by
  calc
    _ ≤ ∑ _i ∈ s, e := Finset.sum_le_sum h
    _ = _ := by simp

theorem tilt_ratio (a b r : ℝ) (hb : 0 < b) (h : a ≤ r*b) :
    a/b-1 ≤ r-1 := by linarith [(div_le_iff₀ hb).mpr h]

/- EXM9–14 -/
theorem edge_projection (x y : ℝ) : x-(x-y)*6/6=y := by ring

theorem six_face (s a b c d e f : ℝ) :
    s-((s-a)+(s-b)+(s-c)+(s-d)+(s-e)+(s-f))/6 =
    (a+b+c+d+e+f)/6 := by ring

theorem mean_color (p x : ℝ) : (3*p+(p-x/6))/4=p-x/24 := by ring

theorem bit_budget (a b e : ℝ) (he : 0 ≤ e) (ha : a ≥ 8*e)
    (hb : a/4 ≤ b) : (a+e)/8 ≤ b-e/2 := by linarith

theorem posterior_floor (a b e : ℝ) (ha : a ≥ 16*e)
    (he : 0 ≤ e) (hb : a/4 ≤ b) : (a+e)/8 ≤ b-e := by linarith

theorem bit_center (x y a : ℝ) : (x-a)-(y-a)=x-y := by ring

theorem local_norm : (2:ℝ)^2+6=10 := by norm_num

theorem chain_telescope (a : ℕ → ℝ) (n : ℕ) :
    ∑ j ∈ range n, (a (j+1)-a j) = a n-a 0 :=
  sum_range_sub a n

theorem projection_cauchy {ι : Type*} (s : Finset ι) (a b : ι → ℝ) :
    (∑ i ∈ s, a i*b i)^2 ≤ (∑ i ∈ s, (a i)^2)*(∑ i ∈ s, (b i)^2) :=
  sum_mul_sq_le_sq_mul_sq s a b

/- EXM15–23 -/
theorem residual_pair (a b r : ℝ) (h : a = b+r) :
    a-r=b := by linarith

theorem fourier_potential (a b c : ℝ) (h : 0 < a+b+c) :
    -a/(a+b+c)-b/(a+b+c) = -1+c/(a+b+c) := by field_simp; ring

theorem variance_upper (q r n : ℝ) (hn : 0<n) (hr : 0 ≤ r)
    (hu : n ≤ 16) (h : n = q+r) : q/n ≤ 1-r/16 := by
  apply (div_le_iff₀ hn).mpr
  nlinarith [mul_le_mul_of_nonneg_left hu hr]

theorem cov_floor (x : ℝ) (h : x^2 ≤ (3/4)*(19/4)) : 1/10 < 2+x := by
  nlinarith [sq_nonneg (x+19/10)]

theorem green_relation (a r : ℝ) (e : a*r=(1-r)^2) :
    (a+2)*r=r^2+1 := by nlinarith

theorem green_tail (a r : ℝ) (hr : 0 < r) (e : a*r=(1-r)^2) :
    a*(1+r)=(1-r)*(1/r-r) := by
  field_simp
  nlinarith [congrArg (fun z : ℝ => z*(1+r)) e]

theorem small_root_denom (r : ℝ) (hr : 0 ≤ r) (hu : r ≤ 4/5) :
    1 ≤ (1+r)^2*(1-r^2) := by
  have h2 : r^2 ≤ 16/25 := by nlinarith
  have h3 : r^3 ≤ 64/125 := by
    nlinarith [mul_le_mul_of_nonneg_left h2 hr]
  nlinarith [mul_nonneg hr (show 0 ≤ 2-2*r^2-r^3 by linarith)]

theorem mass_ratio (q m : ℝ) (hq : 0 ≤ q) (hm : m ≤ 4)
    (h : 0 < q+m) : m/(q+m) ≤ 4/(q+4) := by
  rw [div_le_div_iff₀ h (by linarith : 0 < q+4)]
  nlinarith [mul_le_mul_of_nonneg_left hm hq]

theorem mass_square (q : ℝ) (hq : 0 ≤ q) :
    (q+2)*(4/(q+4))^2 ≤ 2 := by
  have : 0 < q+4 := by linarith
  field_simp
  nlinarith [sq_nonneg q]

theorem large_root_small_mass (a r : ℝ) (hr : 4/5 < r)
    (hu : r < 1) (h : a*r=(1-r)^2) : a < 1/20 := by
  nlinarith [mul_pos (show 0 < r-4/5 by linarith) (show 0 < 1-r by linarith)]

theorem large_root_fraction (a r : ℝ) (hr : 4/5 < r)
    (hu : r < 1) (h : a*r=(1-r)^2) : a/(1-r) < 1/4 := by
  apply (div_lt_iff₀ (by linarith : 0 < 1-r)).mpr
  apply (mul_lt_mul_iff_left₀ (by linarith : 0 < r)).mp
  nlinarith [mul_pos (show 0 < r-4/5 by linarith) (show 0 < 1-r by linarith)]

theorem green_budget (x : ℝ) (h : x ≤ 4+41/80) : x+1/5 < 19/4 := by linarith

theorem regression (r x y : ℝ) (hx : x ≠ 0) : r/x*(x*y)=r*y := by field_simp

theorem shell_bound (c n m s : ℝ) (hc : c^2 ≤ n*m) (hn : 0 ≤ n)
    (hm : m ≤ 10*(s+2)) (hs : 0 ≤ s) :
    c^2/(10*(s+2)) ≤ n := by
  apply (div_le_iff₀ (by positivity : 0 < 10*(s+2))).mpr
  exact hc.trans (mul_le_mul_of_nonneg_left hm hn)

theorem time_table (a b c : ℝ) (h : c ≤ a+b) (hb : b ≤ c/2) : c/2 ≤ a := by
  linarith

theorem free_symbol (s : ℝ) (hs : 0 ≤ s) (hu : s ≤ 16) :
    1/3 ≤ 1-s/24 ∧ 1-s/24 ≤ 1 := by constructor <;> linarith

/- EXM24–34 -/
theorem split_norm (x y u v : ℝ) :
    (u*x+v*y)^2+(v*x-u*y)^2=(u^2+v^2)*(x^2+y^2) := by ring

theorem sum_charge (a b c : ℝ) (h : a=b+c) (hc : 0 ≤ c) : b ≤ a := by linarith

theorem det_cancellation (x h e n l : ℝ) :
    (x-h-n)*l+(x-e-n)*l-(x-n)*l-(x-h-e-n)*l=0 := by ring

theorem schur_info (j o u jo : ℝ) :
    (j-u)+(o-u)-(jo-u) = j+o-u-jo := by ring

theorem loop_miss (a b : ℝ) : a+b-b-a=0 := by ring

theorem crossed_weight (w x y : ℝ) :
    w*x+w*y-w-w*x*y = -w*(1-x)*(1-y) := by ring

theorem holding (d : ℝ) : d/8+(1-d/8)=1 := by ring

theorem walk_factor (q x : ℝ) (h : 0 < 8+q) :
    (8+q)*(1-8/(8+q)*(1-x/8)) = q+x := by field_simp; ring

theorem diagonal_comparison (x : ℝ) (hx : 0 ≤ x) (hu : x ≤ 1) :
    1-x ≤ 1-x^2 := by nlinarith

theorem nash_drop (x y e : ℝ) (hx : 0 < x) (hy : 0 < y)
    (hd : e*x^2 ≤ x-y) (he : 0 ≤ e) : e ≤ 1/y-1/x := by
  have hb : y ≤ x := by nlinarith [mul_nonneg he (sq_nonneg x)]
  have h := mul_le_mul_of_nonneg_left hb (mul_nonneg he hx.le)
  field_simp
  nlinarith

theorem path_identity (a b c d : ℝ) :
    2*(b-a)=(b-c)-(a-d)+(b-d)-(a-c) := by ring

theorem path_sum (a b : ℕ → ℝ) (n : ℕ) :
    ∑ j ∈ range n, ((a (j+1)-b j)-(a j-b (j+1))) =
      (a n + b n)-(a 0 + b 0) := by
  rw [← sum_range_sub (fun j => a j+b j) n]
  apply sum_congr rfl
  intro i _
  ring

theorem path_max (a b x r : ℝ) (hx : 2*x ≤ a+b+2) (hr : 4 ≤ r)
    (ht : r ≤ x) : r/2 ≤ a ∨ r/2 ≤ b := by
  by_cases ha : r/2 ≤ a
  · exact Or.inl ha
  · exact Or.inr (by linarith)

theorem anchor_bound (x y : ℝ) :
    (x+y)^2 ≤ 2*x^2+2*y^2 := by nlinarith [sq_nonneg (x-y)]

theorem decay_window (a b : ℝ) :
    2*a*b ≤ a^2+b^2 := by nlinarith [sq_nonneg (a-b)]

theorem gap_mode (a b : ℝ) (hb : a ≤ b) (t : ℝ) (ht : 0<t) :
    a*t ≤ b*t := by exact mul_le_mul_of_nonneg_right hb ht.le

/- EXM35–42 -/
theorem canonical (r u v : ℝ) :
    ((1+r)*u^2+(1-r)*v^2)/2 - (u^2+v^2)/2 =
    r*(u^2-v^2)/2 := by ring

theorem tilted_pair (r : ℝ) : (1+r)*(1-r)=1-r^2 := by ring

theorem backward_strip (a b c : ℝ) : (b-a)-(c-b)=2*b-a-c := by ring

theorem forward_balance (s l : ℝ) (h : 0 < l) :
    s + l*(-s/l)=0 := by field_simp; ring

theorem filling_energy (s l : ℝ) (h : 0 < l) :
    l*(-s/l)^2=s^2/l := by field_simp

theorem regression_norm (x a r : ℝ) (hr : 0 ≤ r)
    (h : x=a^2+r+1/6) (hx : x ≤ 1) : a^2 ≤ 1 := by linarith

theorem interval_width (x y u v a b e c : ℝ) (hc : 0 < c)
    (hx : |u-b| ≤ a+e) (hy : |v-b| ≤ a+e) (h : c*(y-x) ≤ v-u) :
    y-x ≤ 2*(a+e)/c := by
  rw [abs_le] at hx hy
  apply (le_div_iff₀ hc).mpr
  nlinarith

theorem count_threshold (x n s : ℝ) (h : n/2 ≤ x) : n*s^2/2 ≤ x*s^2 := by
  nlinarith [mul_le_mul_of_nonneg_right h (sq_nonneg s)]

theorem gap_transfer (x y e a : ℝ) (hx : a ≤ x) (h : x ≤ y+e)
    (he : e ≤ a/2) : a/2 ≤ y := by linarith

end Maxwell226

#print axioms Maxwell226.shell_split
#print axioms Maxwell226.two_rows
#print axioms Maxwell226.shell_pinsker
#print axioms Maxwell226.prefix_chain
#print axioms Maxwell226.wire_cut
#print axioms Maxwell226.wire_total
#print axioms Maxwell226.tilt_ratio
#print axioms Maxwell226.edge_projection
#print axioms Maxwell226.six_face
#print axioms Maxwell226.mean_color
#print axioms Maxwell226.bit_budget
#print axioms Maxwell226.posterior_floor
#print axioms Maxwell226.bit_center
#print axioms Maxwell226.local_norm
#print axioms Maxwell226.chain_telescope
#print axioms Maxwell226.projection_cauchy
#print axioms Maxwell226.residual_pair
#print axioms Maxwell226.fourier_potential
#print axioms Maxwell226.variance_upper
#print axioms Maxwell226.cov_floor
#print axioms Maxwell226.green_relation
#print axioms Maxwell226.green_tail
#print axioms Maxwell226.small_root_denom
#print axioms Maxwell226.mass_ratio
#print axioms Maxwell226.mass_square
#print axioms Maxwell226.large_root_small_mass
#print axioms Maxwell226.large_root_fraction
#print axioms Maxwell226.green_budget
#print axioms Maxwell226.regression
#print axioms Maxwell226.shell_bound
#print axioms Maxwell226.time_table
#print axioms Maxwell226.free_symbol
#print axioms Maxwell226.split_norm
#print axioms Maxwell226.sum_charge
#print axioms Maxwell226.det_cancellation
#print axioms Maxwell226.schur_info
#print axioms Maxwell226.loop_miss
#print axioms Maxwell226.crossed_weight
#print axioms Maxwell226.holding
#print axioms Maxwell226.walk_factor
#print axioms Maxwell226.diagonal_comparison
#print axioms Maxwell226.nash_drop
#print axioms Maxwell226.path_identity
#print axioms Maxwell226.path_sum
#print axioms Maxwell226.path_max
#print axioms Maxwell226.anchor_bound
#print axioms Maxwell226.decay_window
#print axioms Maxwell226.gap_mode
#print axioms Maxwell226.canonical
#print axioms Maxwell226.tilted_pair
#print axioms Maxwell226.backward_strip
#print axioms Maxwell226.forward_balance
#print axioms Maxwell226.filling_energy
#print axioms Maxwell226.regression_norm
#print axioms Maxwell226.interval_width
#print axioms Maxwell226.count_threshold
#print axioms Maxwell226.gap_transfer
