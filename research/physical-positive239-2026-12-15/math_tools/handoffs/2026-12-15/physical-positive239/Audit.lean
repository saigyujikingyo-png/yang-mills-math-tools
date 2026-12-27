import Mathlib.Analysis.MeanInequalities
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/- Scalar checks only. The positive-operator and conditioning arguments are in the text. -/
noncomputable section
namespace Positive239

/- No model of the Wilson integrals in this file. -/

open Finset
variable {ι κ : Type*}






theorem positive_part_norm (x y : ℝ) (h : 0 ≤ y) (hxy : y ≤ x)
    (h2 : x^2 ≤ y^2) : x = y := by nlinarith

theorem doob_edge {x y a b w : ℝ} (hw : 0 ≤ w) (h : a^2 ≤ b^2 * (x-y)^2) :
    w * a^2 ≤ b^2 * (w * (x-y)^2) := by
  rw [← mul_assoc, mul_comm (b^2), mul_assoc]
  exact mul_le_mul_of_nonneg_left h hw

theorem compress_selector (b v c : ℝ) (h : 0 ≤ v) (hl : c ≤ b)
    (hc : 0 ≤ c) : c ^ 2 * v ≤ b ^ 2 * v :=
  mul_le_mul_of_nonneg_right (by nlinarith) h

theorem interpolation_two (d a z w : ℝ)
    (h : d^2 ≤ a*z) (hh : z^2 ≤ d*w) :
    d^4 ≤ a^2*d*w := by
  calc d^4 = (d^2)^2 := by ring
       _ ≤ (a*z)^2 := by nlinarith [mul_nonneg (sq_nonneg d) (sub_nonneg.mpr h)]
       _ = a^2*z^2 := by ring
       _ ≤ a^2*(d*w) := mul_le_mul_of_nonneg_left hh (sq_nonneg _)
       _ = _ := by ring

theorem column_loss (x y : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) :
    (x - max (x-y) 0)^2 ≤ x*y := by
  rcases le_total 0 (x-y) with h | h
  · rw [max_eq_left h]; nlinarith
  · rw [max_eq_right h]; nlinarith

theorem disjoint (x y : ℝ) :
    max (x-y) 0 * max (y-x) 0 = 0 := by
  rcases le_total x y with h | h
  · rw [max_eq_right (show x-y ≤ 0 by linarith),zero_mul]
  · rw [max_eq_right (show y-x ≤ 0 by linarith),mul_zero]

theorem edge_two (x y : ℝ) : (x-y)^2 ≤ 2*(x^2+y^2) := by nlinarith [sq_nonneg (x+y)]

theorem dropped (r m x y : ℝ) (hr : 0 < r) (hm : 0 ≤ m) (h : 32*m ≤ r)
    (hx : x*r ≤ 4*m*(m-1)) (hy : y ≤ m/8) : x+y ≤ m/4 := by
  have hx' : x ≤ m/8 := by
    apply le_of_mul_le_mul_right _ hr
    nlinarith
  linarith

theorem retained (r m b : ℝ) (hr : 64 ≤ r) (hm : r ≤ 32*(m+1))
    (hb : b ≤ m/4) : r / 128 ≤ m-b := by linarith

theorem normalise_column (g a v : ℝ) (hg : 1/2 ≤ g)
    (ha : 0 ≤ a) (hv : v ≤ 16*a) : v ≤ 64*a*g^2 := by
  have h : 1/4 ≤ g^2 := by nlinarith
  nlinarith

theorem signed_forms (a x y u v w : ℝ) (h : u ≤ 64*a*x)
    (h' : v ≤ 64*a*y) (hw : w ≤ 2*(u+v)) : w ≤ 128*a*(x+y) := by linarith

theorem hermite_step (x p : ℝ) (hp : p ≤ 1) :
    x*x*p ≤ x^2 := by
  have h : x^2*p ≤ x^2*1 := mul_le_mul_of_nonneg_left hp (sq_nonneg _)
  nlinarith

theorem hermite_sum (s : Finset ι) (e p : ι → ℝ) (x : ℝ)
    (he : ∀ i ∈ s, 0 ≤ e i) (hp : ∀ i ∈ s, p i ≤ x*x) :
    ∑ i ∈ s, e i*p i ≤ x^2*∑ i ∈ s, e i := by
  rw [Finset.mul_sum]
  apply Finset.sum_le_sum
  intro i hi
  rw [mul_comm (x^2),sq]
  exact mul_le_mul_of_nonneg_left (hp i hi) (he i hi)

theorem uniform_v (v x m : ℝ) (hx : 0 < x)
    (hv : 4*v^2*x ≤ m-1) : 4*v^2 ≤ (m-1)/x := (le_div_iff₀ hx).2 hv

theorem killed_power (x : ℝ) (n : ℕ) (h : 0 ≤ x) (hu : x ≤ 1) :
    1 - x^n ≤ n * (1-x) := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [pow_succ, Nat.cast_succ]
    nlinarith [show x^n ≤ 1 from pow_le_one₀ h hu]

theorem gap_loss (a b c : ℝ) (h : c ≤ (a+b)^2) :
    c ≤ 2*a^2 + 2*b^2 := by nlinarith [sq_nonneg (a-b)]

theorem optimise_gap (x t : ℝ) (hx : 0 < x) :
    2*(2*x*t) + 2*(2+4*t/(2*x))*x^2 = 8*t*x+4*x^2 := by field_simp; ring

theorem finite_slot (d z h : ℝ) (hz : 0 ≤ z) (hd : d ≤ z*h) (hh : h ≤ 1) :
    d ≤ z := by nlinarith

theorem cap_charges (p s w : ι → ℝ) (b : Finset ι)
    (h : ∀ i ∈ b, p i ≤ s i * w i) (a : ℝ)
    (h' : ∀ i ∈ b, w i ≤ a) (hs : ∀ i ∈ b, 0 ≤ s i) :
    ∑ i ∈ b, p i ≤ a*∑ i ∈ b, s i := by
  rw [Finset.mul_sum]
  apply Finset.sum_le_sum
  intro i hi
  rw [mul_comm a]
  exact (h i hi).trans (mul_le_mul_of_nonneg_left (h' i hi) (hs i hi))

theorem deficit_squares (s : Finset ι) (a w : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (ha : ∀ i ∈ s, a i ≤ w i)
    (hn : ∀ i ∈ s, 0 ≤ a i) :
    ∑ i ∈ s, (a i)^2 ≤ ∑ i ∈ s, (w i)^2 := by
  apply Finset.sum_le_sum
  intro i hi
  have h := hw i hi
  have h' := hn i hi
  have k := ha i hi
  nlinarith

theorem error_union (s v t d : ℝ) (h : t ≤ 2*s) (hv : v ≤ d) :
    t + v ≤ 2*s+d := by linarith

theorem bridge_project (m a v e z q : ℝ)
    (hz : z ≥ m*(1-a-v)) (hq : z ≤ m - e*(m-q)) :
    e*(m-q) ≤ m*(a+v) := by nlinarith

theorem marginal_clip (x y a : ℝ) (hx : x ≤ y) (ha : 0 ≤ a) :
    a*x ≤ a*y := mul_le_mul_of_nonneg_left hx ha

theorem cutoff_precise (x y z h : ℝ)
    (hx : x ≤ z) (hy : y ≤ z) (hew : z ≤ h) :
    (x+y)/2 ≤ h := by linarith

theorem orbit_projection (a b : ℝ) (ha : a = (1-b)/2) (hb : 0 ≤ b) :
    a ≤ 1/2 := by linarith

theorem orbit_bad (p w : ℝ) (h : p/2 ≤ w) : p ≤ 2*w := by linarith

theorem angular_cancel (p a b : ℝ) (hp : 0 < p) (ha : a ≤ 8*p)
    (hb : 0 ≤ b) : a*(b/p) ≤ 8*b := by
  field_simp
  nlinarith

theorem balance_phase (m d h : ℝ) (hd : 0 < d) :
    m*d + (1+m^2/(m*d))*d^2*h = m*d + d^2*h + m*d*h := by field_simp; ring

theorem prefix_bound (p m : ℝ) (hp : 2*(1/m) ≤ p) :
    p ≤ 2*(p-1/m) := by linarith


theorem dependence_id (p q z h lp lq k : ℝ) :
    ((k-1)*p + z - lp) - ((k-1)*q + h - lq)
      = (k-1)*(p-q) + (z-h) - (lp-lq) := by ring

theorem lift_surprise (n q a b c d i j h : ℝ) (hq : 1 ≤ q)
    (hi : b ≤ i) (hj : j ≤ q*((n-1)*c+a))
    (hd : -(n*(q-1))*a ≤ d) (hh : -a ≤ h) :
    (q-1)*b-q*(n-1)*c-(n*(q-1)+q+1)*a ≤ d+(q-1)*i+h-j := by
  nlinarith

theorem error_tally (k n m a c : ℝ) :
    (k-1)*((n-1)*m-a) - k*(n-1)*c - (n*(k-1)+k+1)*a =
      (n-1)*((k-1)*m-k*c)-(n*(k-1)+2*k)*a := by ring

theorem overlap_lower (r v p t q : ℝ) (hq : 0 < q) (h : p ≤ v+(r-t)/q) :
    t + q*(p-v) ≤ r := by
  have hh : p-v ≤ (r-t)/q := by linarith
  have := (le_div_iff₀ hq).mp hh
  nlinarith

theorem tariff (n q : ℝ) (hn : 2 ≤ n) (hq : 2 ≤ q) :
    n*(q-1)+2*q ≤ 6*(n-1)*(q-1) := by
  nlinarith [mul_nonneg (show 0 ≤ n-2 by linarith) (show 0 ≤ q-2 by linarith)]

theorem orbit_spacing (z d n : ℝ) (hn : 0 < n)
    (hs : 3*z*n ≤ 1) (hd : 1 ≤ n*d) : 2*z < d := by
  apply lt_of_mul_lt_mul_left _ hn.le
  nlinarith

theorem dyadic_rate (z n : ℝ) (hn : 0 < n) (h : 1 < 6*n*z) :
    1/n ≤ 6*z := by
  rw [div_le_iff₀ hn]
  nlinarith

theorem radial_difference (r s u : ℝ) :
    2*(r^2+s^2-2*r*s*u)-(r^2+s^2-2*r*s*u^2) =
        (r-s)^2+2*r*s*(1-u)^2 := by ring

theorem radial_tensor (r s u : ℝ) (hr : 0 ≤ r) (hs : 0 ≤ s) :
    r^2+s^2-2*r*s*u^2 ≤ 2*(r^2+s^2-2*r*s*u) := by
  have h : 0 ≤ 2*r*s*(1-u)^2 := by positivity
  linarith [sq_nonneg (r-s),radial_difference r s u]

theorem inner_bridge (s t p : ℝ) (h : 2*(1-p) ≤ 4*(1-t)) (ht : 1-t ≤ s) :
    2-2*p ≤ 4*s := by linarith

theorem inner_cauchy (z h r : ℝ) (hz : 0 ≤ z)
    (hr : z^2 ≤ r) (hv : r ≤ h) :
    2-2*h ≤ 4*(1-z) ∧ z ≥ 0 := by
  exact ⟨by nlinarith [sq_nonneg (1-z)],hz⟩

theorem distance_tally (s : Finset ι) (d j : ι → ℝ) (a : ℝ) (ha : 0 ≤ a)
    (hd : ∀ i ∈ s, d i ≤ 4*j i*a)
    (hj : ∑ i ∈ s, j i ≤ 4) : ∑ i ∈ s, d i ≤ 16*a := by
  calc ∑ i ∈ s, d i ≤ ∑ i ∈ s, 4*j i*a := Finset.sum_le_sum hd
       _ = 4*(∑ i ∈ s, j i)*a := by rw [Finset.mul_sum,Finset.sum_mul]
       _ ≤ _ := by nlinarith

theorem kernel_budget (x y : ℝ) (hx : x ≤ 6) (hy : y ≤ 1/2) :
    1+x+12*y ≤ 13 := by linarith

theorem cap_test (d s : ℝ) (h : d ≤ 1) (hs : s = 1-d/2) :
    1 ≤ 4*s^2 := by nlinarith

theorem lost_score (v p n b d : ℝ)
    (h : v ≥ (n-1)*b-p*d) :
    (n-1)*b-v ≤ p*d := by linarith

theorem combined_call (n q r u a d : ℝ) (ha : (q-1)*((n-1)*u-d)-a ≤ r) :
    (q-1)*(n-1)*u - ((q-1)*d+a) ≤ r := by linarith


theorem first_hit_edge (x y a b k c v : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hk : 0 ≤ k) (h : x ≤ y + c*a*b)
    (hc : c ≤ 2*k) (hy : a*b ≤ v) :
    x ≤ y + 2*k*v := by
  have ht := mul_le_mul_of_nonneg_right hc (mul_nonneg ha hb)
  nlinarith

theorem first_hit_tally (s : Finset ι) (x y v : ι → ℝ) (k h t : ℝ)
    (hk : 0 ≤ k) (hy : ∑ i ∈ s, y i ≤ h) (hv : ∑ i ∈ s, v i ≤ t)
    (hx : ∀ i ∈ s, x i ≤ y i + 2*k*v i) :
    ∑ i ∈ s, x i ≤ h + 2*k*t := by
  have hp := Finset.sum_le_sum hx
  rw [Finset.sum_add_distrib,← Finset.mul_sum] at hp
  nlinarith

theorem sector_proportion (a z : ℝ) (h : 10*z < a) :
    a ≤ 10*((a/2-z)/4) := by linarith

theorem relative_packing (a z b n k : ℝ) (hz : 0 ≤ z) (hn : 0 ≤ n)
    (hm : a ≤ 10*z*k) (hcount : k*n ≤ b) : a*n ≤ 10*z*b := by
  nlinarith [mul_le_mul_of_nonneg_right hm hn, mul_le_mul_of_nonneg_left hcount hz]

theorem retained_dot (t x : ℝ) (ht : 3/4 ≤ t) (hx : t-1/2 ≤ x) : 1 ≤ 16*x^2 := by
  nlinarith

theorem tilted_switch (x d w : ℝ) (hd : 1/2 < d) (hw : 0 ≤ w)
    (h : x ≤ w) : x ≤ 4*d^2*w := by
  have h2 : 1 ≤ 4*d^2 := by nlinarith
  nlinarith

theorem harmonic_normalize (g c : ℝ) :
    g/max 1 (g*c)*c ≤ 1 := by
  have h : 0 < max 1 (g*c) := by positivity
  rw [div_mul_eq_mul_div, div_le_iff₀ h,one_mul]
  exact le_max_right _ _

theorem multiply_rates (a h c s : ℝ) (ha : 0 ≤ a)
    (hc : h*c ≤ 1) (hs : h*s ≤ 1) :
    h*(s+a*c) ≤ 1+a := by nlinarith

theorem spread_tail (a c h : ℝ) (ha : a ≤ 1) (hc : c ≤ 16) (hh : h ≤ 2) :
    1+a+5*h+1+c+16*5*h ≤ 200 := by linarith

theorem cut_weight {x y : ℝ} (hx : 0 ≤ x) (hy : y ≤ 1) :
    x*y^2 ≤ x*y ∨ y < 0 := by
  rcases lt_or_ge y 0 with h | h
  · exact Or.inr h
  · exact Or.inl (mul_le_mul_of_nonneg_left (by nlinarith) hx)

theorem mean_penalty (z d h x a e : ℝ) (ha : 0 ≤ a)
    (hz : z ≤ 4*e) (hd : d ≤ 16*x)
    (hh : h ≤ 1) : h+(z+4*d)*a ≤ 1+(4*e+64*x)*a := by nlinarith

theorem heavy_price (s : Finset ι) (p : ι → ℝ) (a : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (h : ∀ i ∈ s, p i ≤ a)
    (hg : ∑ i ∈ s, p i ≤ 1) (ha : 0 ≤ a) : ∑ i ∈ s, p i^2 ≤ a := by
  have h1 : ∑ i ∈ s, p i^2 ≤ a * ∑ i ∈ s, p i := by
    rw [Finset.mul_sum]
    apply Finset.sum_le_sum
    intro i hi
    rw [sq]
    exact mul_le_mul_of_nonneg_right (h i hi) (hp i hi)
  exact h1.trans (by nlinarith)

#print axioms positive_part_norm
#print axioms doob_edge
#print axioms compress_selector
#print axioms interpolation_two
#print axioms column_loss
#print axioms disjoint
#print axioms edge_two
#print axioms dropped
#print axioms retained
#print axioms normalise_column
#print axioms signed_forms
#print axioms hermite_step
#print axioms hermite_sum
#print axioms uniform_v
#print axioms killed_power
#print axioms gap_loss
#print axioms optimise_gap
#print axioms finite_slot
#print axioms cap_charges
#print axioms deficit_squares
#print axioms error_union
#print axioms bridge_project
#print axioms marginal_clip
#print axioms cutoff_precise
#print axioms orbit_projection
#print axioms orbit_bad
#print axioms angular_cancel
#print axioms balance_phase
#print axioms prefix_bound
#print axioms dependence_id
#print axioms lift_surprise
#print axioms error_tally
#print axioms overlap_lower
#print axioms tariff
#print axioms orbit_spacing
#print axioms dyadic_rate
#print axioms radial_difference
#print axioms radial_tensor
#print axioms inner_bridge
#print axioms inner_cauchy
#print axioms distance_tally
#print axioms kernel_budget
#print axioms cap_test
#print axioms lost_score
#print axioms combined_call
#print axioms first_hit_edge
#print axioms first_hit_tally
#print axioms sector_proportion
#print axioms relative_packing
#print axioms retained_dot
#print axioms tilted_switch
#print axioms harmonic_normalize
#print axioms multiply_rates
#print axioms spread_tail
#print axioms cut_weight
#print axioms mean_penalty
#print axioms heavy_price

end Positive239
