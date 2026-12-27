import Mathlib.Data.Real.Basic
import Mathlib.Analysis.SpecialFunctions.Exp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset

/- Finite algebra for XZH. The analytic limits and transfer operators are in README.md. -/
noncomputable section
namespace Shifts240
open Finset
variable {ι : Type*}

/- Integer basis of a mixed half shift. Components are computed separately. -/
theorem basis_new (a b c e : ℤ) :
    2*a - (2*a-b-e*c) - e*c = b := by ring

theorem basis_old (a b c e : ℤ) :
    2*a - (2*a-b-e*c) = b+e*c := by ring

theorem volume (s v L : ℝ) : (2*s)*(v/2)*L = s*v*L := by ring

theorem volume_x (t : ℝ) : (t/2) * (8*8*32) = t * (4*8*32) := by ring

theorem volume_z (t : ℝ) : t*(8*8*16) = t*(4*8*32) := by ring

theorem trace_coeff (s : Finset ι) (w u : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hu : ∀ i ∈ s, |u i| ≤ 1) :
    |∑ i ∈ s, u i * w i| ≤ ∑ i ∈ s, w i := by
  apply (Finset.abs_sum_le_sum_abs _ _).trans
  apply Finset.sum_le_sum
  intro i hi
  rw [abs_mul, abs_of_nonneg (hw i hi)]
  exact mul_le_of_le_one_left (hw i hi) (hu i hi)

theorem half_squares (s : Finset ι) (a b : ι → ℝ)
    (h : ∑ i ∈ s, a i ^ 2 = ∑ i ∈ s, b i ^ 2) :
    ∑ i ∈ s, (a i - b i)^2 =
      2 * ((∑ i ∈ s, a i^2) - ∑ i ∈ s, a i * b i) := by
  simp_rw [sub_sq, mul_assoc, Finset.sum_add_distrib, Finset.sum_sub_distrib,
           ← Finset.mul_sum]
  linarith

/- The one-variable pressure comparisons include the infinite endpoint. -/
theorem interpolate (p q b : ℝ) (h : 8^2*(p-q) ≤ 4^2*(b-q)) :
    p ≤ 3*q/4+b/4 := by linarith

theorem endpoint (b r q₈ q₁₆ q₃₂ : ℝ) (hr : r ≤ b)
    (h₈ : q₈ ≤ b/4)
    (h₁₆ : 16^2*(q₁₆-q₈) ≤ 4^2*(r-q₈))
    (h₃₂ : 32^2*(q₃₂-q₈) ≤ 4^2*(r-q₈)) :
    q₁₆ ≤ 19*b/64 ∧ q₃₂ ≤ 67*b/256 := by
  constructor <;> linarith

theorem mixed_x (b q p : ℝ) (hq : q ≤ 17*b/64)
    (hp : 8^2*(p-q) ≤ 4^2*(b-q)) : p ≤ 115*b/256 := by linarith

theorem mixed_x_tight (b q p : ℝ) (hq : q ≤ 67*b/256)
    (hp : 8^2*(p-q) ≤ 4^2*(b-q)) : p ≤ 457*b/1024 := by linarith

theorem recurse (b c prev r : ℝ) (hr : r ≤ b)
    (h : 16^2*(c-r) ≤ 2^2*(16*prev-r)) : c ≤ 63*b/64 + prev/4 := by linarith

theorem limsup_bound (b c : ℝ) (h : c ≤ 63*b/64+c/4) : c ≤ 21*b/16 := by
  linarith

theorem mixed_z (b c q p : ℝ) (hq : q ≤ 19*b/64) (hc : c ≤ 21*b/16)
    (hp : 8^2*(p-q) ≤ 4^2*(c-q)) : p ≤ 141*b/256 := by linarith

theorem compare_rates (b : ℝ) (hb : 0 ≤ b) : 457*b/1024 ≤ 141*b/256 := by
  linarith

theorem exponent (a t w : ℝ) (ht : 0 ≤ t) (hw : w ≤ 141*a/256) :
    t*w-t*a ≤ -(115*a/256)*t := by
  nlinarith [mul_le_mul_of_nonneg_left hw ht]

theorem margin (a t : ℝ) (ha : 0 < a) (ht : 0 < t) :
    a*t/4 < 115*a*t/256 := by nlinarith [mul_pos ha ht]

theorem divide_heat (a w k l c : ℝ) (hk : 1 ≤ k)
    (hl : 0 ≤ l) (hc : l ≤ c) :
    (Real.exp w * l) / (Real.exp a * k) ≤ c * Real.exp (w-a) := by
  rw [Real.exp_sub, ← mul_div_assoc]
  rw [div_le_div_iff₀ (mul_pos (Real.exp_pos a) (by linarith)) (Real.exp_pos a)]
  have h : l ≤ c*k := by nlinarith
  have := mul_le_mul_of_nonneg_left h (mul_pos (Real.exp_pos w) (Real.exp_pos a)).le
  nlinarith

/- XZ residues and the three nonzero elements of a graph over XZ. -/
theorem eight_weights (p k a b c d e f g : ℝ)
    (h : 8*p = 1+k+a+b+c+d+e+f) (ha : |a| ≤ g) (hb : |b| ≤ g)
    (hc : |c| ≤ g) (hd : |d| ≤ g) (he : |e| ≤ g) (hf : |f| ≤ g) :
    |p - (1+k)/8| ≤ 3*g/4 := by
  rw [abs_le] at *
  constructor <;> linarith

theorem four_weights (p a b c g : ℝ)
    (h : 4*p = 1+a+b+c) (ha : |a| ≤ g) (hb : |b| ≤ g) (hc : |c| ≤ g) :
    |p - 1/4| ≤ 3*g/4 := by
  rw [abs_le] at *
  constructor <;> linarith

theorem small_odd_mass (p k : ℝ) (h : p/2 ≤ k) : p ≤ 2*k := by
  linarith

theorem orbit_budget (a b c g : ℝ) (ha : a ≤ 2*g)
    (hb : b ≤ 2*g) (hc : c ≤ 2*g) : a+b+c ≤ 6*g := by linarith

/- Positive roots at a fixed length, with multiplicities. -/
theorem lead_bound (s : Finset ι) (w : ι → ℝ) (n : ℕ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (j : ι) (hj : j ∈ s) :
    (w j)^n ≤ ∑ i ∈ s, (w i)^n :=
  Finset.single_le_sum (fun i hi => pow_nonneg (hw i hi) n) hj

theorem one_test (s : Finset ι) (w : ι → ℝ) (q : ℝ) (n : ℕ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hq : 0 ≤ q) (ht : ∑ i ∈ s, w i ≤ q) :
    ∑ i ∈ s, (w i)^(n+1) ≤ q^(n+1) := by
  calc
    ∑ i ∈ s, (w i)^(n+1) ≤ ∑ i ∈ s, w i*q^n := by
      apply Finset.sum_le_sum
      intro i hi
      rw [pow_succ']
      have hu : w i ≤ q := (Finset.single_le_sum hw hi).trans ht
      exact mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (hw i hi) hu n) (hw i hi)
    _ = (∑ i ∈ s, w i) * q^n := (Finset.sum_mul _ _ _).symm
    _ ≤ q^(n+1) := by
      rw [pow_succ']
      exact mul_le_mul_of_nonneg_right ht (pow_nonneg hq n)

theorem tail_bound (s : Finset ι) (w : ι → ℝ) (q : ℝ) (n : ℕ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (ht : ∀ i ∈ s, w i ≤ q) :
    ∑ i ∈ s, (w i)^(n+1) ≤ q^n * ∑ i ∈ s, w i := by
  rw [Finset.mul_sum]
  apply Finset.sum_le_sum
  intro i hi
  rw [pow_succ]
  exact mul_le_mul_of_nonneg_right (pow_le_pow_left₀ (hw i hi) (ht i hi) n) (hw i hi)

theorem multiplicity_ratio (r k x y : ℝ) (hr : 0 < r) (hx : 0 ≤ x)
    (hk : 0 ≤ k) (hkr : k ≤ r) (hy : 0 ≤ y) :
    |(k+y)/(r+x)-k/r| ≤ (x+y)/r := by
  have hd : 0 < r+x := by linarith
  rw [div_sub_div _ _ hd.ne' hr.ne',abs_div,abs_of_pos (mul_pos hd hr)]
  have h : |(k+y)*r-(r+x)*k| ≤ (x+y)*(r+x) := by
    rw [abs_le]
    constructor <;> nlinarith [mul_nonneg hx hy, sq_nonneg x,
      mul_le_mul_of_nonneg_right hkr hx, mul_nonneg hk hx, mul_nonneg hr.le hy]
  rw [div_le_div_iff₀ (mul_pos hd hr) hr, ← mul_assoc]
  exact mul_le_mul_of_nonneg_right h hr.le

/- Finite slope test and the strict secant criterion. -/
theorem slope_count (s a : Finset ι) (b m : ι → ℝ)
    (hsub : a ⊆ s) (hzero : ∀ i ∈ s, i ∉ a → b i = 0)
    (h : ∀ i ∈ a, |b i| ≤ m i) : ∑ i ∈ s, b i ≤ ∑ i ∈ a, m i := by
  rw [← Finset.sum_subset hsub hzero]
  exact Finset.sum_le_sum (fun i hi => (le_abs_self _).trans (h i hi))

theorem secant_test (a b c d : ℝ) (h : b < 79*a/64)
    (hc : (a-b)/2 ≤ c) (hd : 4*d ≤ -(15/32)*a) : d < c := by linarith

theorem pressure_test (p q : ℝ) (h : q < 79*p/32) :
    4*4*32*q < 79*(4*8*32*p)/64 := by linarith

theorem marked_speed (s a b w v r : ℝ) (hs : 0 ≤ s)
    (h : w/r ≤ v) :
    s*(a-v) ≤ s/r*(b-w) + s*(a-b/r) := by
  have h' := mul_le_mul_of_nonneg_left h hs
  rw [← mul_div_assoc] at h'
  rw [mul_sub, mul_sub, mul_sub]
  rw [div_mul_eq_mul_div, div_mul_eq_mul_div, ← mul_div_assoc]
  linarith

theorem half_difference (x y : ℝ) : x^2-y^2 = (x-y)*(x+y) := by ring

theorem positive_localisation (s : Finset ι) (p f g : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (h : ∀ i ∈ s, |g i| ≤ f i) :
    |∑ i ∈ s, p i*g i| ≤ ∑ i ∈ s, p i*f i := by
  apply (Finset.abs_sum_le_sum_abs _ _).trans
  apply Finset.sum_le_sum
  intro i hi
  rw [abs_mul, abs_of_nonneg (hp i hi)]
  exact mul_le_mul_of_nonneg_left (h i hi) (hp i hi)

theorem slope_drop (s : Finset ι) (m n h : ι → ℝ)
    (hc : ∀ i ∈ s, m i ≤ n i - h i) :
    ∑ i ∈ s, m i ≤ ∑ i ∈ s, n i - ∑ i ∈ s, h i := by
  rw [← Finset.sum_sub_distrib]
  exact Finset.sum_le_sum hc

theorem next_scale (b c q x z : ℝ)
    (hc : c ≤ 21*b/16) (hq : q ≤ b/16)
    (hx : x ≤ 3*q/4 + b/4) (hz : z ≤ 3*q/4 + c/4) :
    x ≤ 19*b/64 ∧ z ≤ 3*b/8 := by
  constructor <;> linarith

theorem improved_rate (a t p : ℝ) (ht : 0 ≤ t) (hp : p ≤ 3*a/8) :
    p*t - a*t ≤ -(5*a/8)*t := by
  nlinarith [mul_le_mul_of_nonneg_right hp ht]

theorem improved_secant (a b c d : ℝ) (h : b < 23*a/16)
    (hc : (a-b)/2 ≤ c) (hd : 4*d ≤ -(7/8)*a) : d < c := by linarith

theorem improved_pressure (p q : ℝ) (h : q < 23*p/8) :
    4*4*32*q < 23*(4*8*32*p)/16 := by linarith

theorem curvature_cap (s : Finset ι) (w : ι → ℝ) (q r : ℝ)
    (hq : 0 ≤ q) (h : ∀ i ∈ s, 1 ≤ q * w i)
    (hc : ∑ i ∈ s, w i ≤ r) : (s.card : ℝ) ≤ q * r := by
  calc
    (s.card : ℝ) = ∑ _i ∈ s, (1 : ℝ) := by simp
    _ ≤ ∑ i ∈ s, q * w i := Finset.sum_le_sum h
    _ = q * ∑ i ∈ s, w i := (Finset.mul_sum _ _ _).symm
    _ ≤ q * r := mul_le_mul_of_nonneg_left hc hq

theorem near_shapes (b c q a d : ℝ) (ha : a = 1024*b)
    (hs : (a-512*c)/2 ≤ d) (hd : 4*d ≤ -a+1024*q/8) :
    3*b-q/8 ≤ c := by linarith

theorem adjacent_layers (b p q c : ℝ) (hp : c ≤ 3*b/4+4*p)
    (hq : q ≤ b) (hl : 3*b-q/8 ≤ c) :
    18*b ≤ 32*p+q ∧ 17*b/32 ≤ p := by constructor <;> linarith

#print axioms basis_new
#print axioms basis_old
#print axioms volume
#print axioms volume_x
#print axioms volume_z
#print axioms trace_coeff
#print axioms half_squares
#print axioms interpolate
#print axioms endpoint
#print axioms mixed_x
#print axioms mixed_x_tight
#print axioms recurse
#print axioms limsup_bound
#print axioms mixed_z
#print axioms compare_rates
#print axioms exponent
#print axioms margin
#print axioms divide_heat
#print axioms eight_weights
#print axioms four_weights
#print axioms small_odd_mass
#print axioms orbit_budget
#print axioms lead_bound
#print axioms one_test
#print axioms tail_bound
#print axioms multiplicity_ratio
#print axioms slope_count
#print axioms secant_test
#print axioms pressure_test
#print axioms marked_speed
#print axioms half_difference
#print axioms positive_localisation
#print axioms slope_drop
#print axioms next_scale
#print axioms improved_rate
#print axioms improved_secant
#print axioms improved_pressure
#print axioms curvature_cap
#print axioms near_shapes
#print axioms adjacent_layers

end Shifts240
