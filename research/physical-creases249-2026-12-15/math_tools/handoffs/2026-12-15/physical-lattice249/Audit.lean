import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Group identities, the scalar mode and the finite trace comparisons of LAT. -/
noncomputable section
namespace Lattice249

variable {a b c d e f h k l m n p q r s t u v x y z : ℝ}

theorem flat_square {G : Type*} [Group G] (a b c d h : G) :
    (a*h*c⁻¹) * (c*d⁻¹) = (a*b⁻¹) * (b*h*d⁻¹) := by
  simp [mul_assoc]

theorem return_loop {G : Type*} [Group G] (a c h : G) :
    (a*h*c⁻¹) * (c*a⁻¹) = a*h*a⁻¹ := by
  simp [mul_assoc]

theorem reverse_loop {G : Type*} [Group G] (a h : G) :
    (a*h*a⁻¹)⁻¹ = a*h⁻¹*a⁻¹ := by
  simp [mul_assoc]

theorem same_charge {G H : Type*} [Group G] [Group H] (ρ : G →* H) (a c h : G)
    (ht : ρ h = 1) : ρ (a*h*c⁻¹) = ρ (a*c⁻¹) := by
  simp [ht]

theorem different_orbits : ∀ i j : Fin 3, 2^i.val % 7 ≠ (6 * 2^j.val) % 7 := by
  decide

theorem no_central_translation : ∀ i : Fin 7, (2*i.val) % 7 = i.val → i.val = 0 := by
  decide

theorem no_central_rotation : ∀ i : Fin 3, 2^i.val % 7 = 1 → i.val = 0 := by
  decide

theorem soft_link (ha : 0 ≤ a) (he : 0 < e) : 0 < a+e := by positivity

theorem soft_face (ha : 0 ≤ a) (he : 0 < e) (hu : e < 1) :
    0 < (1-e)*a + e := by
  have : 0 < 1-e := by linarith
  positivity

theorem half_weight (ha : 0 ≤ a) (hb : 0 ≤ b) :
    (a-b)^2 ≤ |a^2-b^2| := by
  rcases le_total a b with h | h
  · nlinarith [neg_le_abs (a^2-b^2)]
  · nlinarith [le_abs_self (a^2-b^2)]

theorem mode_square (x y c d : ℝ) :
    -c*(x^2+y^2)/2 + x*y - d*y^2/2 =
      -(c+d)*y^2/2+x*y-c*x^2/2 := by ring

theorem oscillator_root (h : c^2-d^2=1) :
    (c-d)*(c+d)=1 := by nlinarith

theorem oscillator_ground (h : (c-d)*(c+d)=1) (hs : 0 < c+d) :
    -c/2 + 1/(2*(c+d)) = -d/2 := by
  field_simp
  nlinarith

theorem oscillator_variance (h : (c-d)*(c+d)=1) :
    (c-d)^2+2*d*(c-d)=1 := by nlinarith

theorem cycle_factor (q c : ℝ) :
    1 - 2*q*c + q^2 = (1-q)^2 + 2*q*(1-c) := by ring

theorem cycle_positive (hq : 0 < q) (hq' : q < 1) (hc : c ≤ 1) :
    0 < 1-2*q*c+q^2 := by
  rw [cycle_factor]
  nlinarith [sq_pos_of_pos (show 0 < 1-q by linarith)]

theorem twist_log (hq : 0 < q) (hq' : q < 1) (hc : c < 1) :
    Real.log ((1-q)^2) < Real.log (1-2*q*c+q^2) := by
  apply Real.log_lt_log (sq_pos_of_pos (show 0 < 1-q by linarith))
  rw [cycle_factor]
  nlinarith

theorem trivial_log (hq : 0 < q) (hq' : q < 1) :
    Real.log (1-q) < 0 := Real.log_neg (by linarith) (by linarith)

theorem heat_decrease (hx : 0 < x) (hs : s < t) :
    Real.exp (-t*x) < Real.exp (-s*x) := by
  apply Real.exp_lt_exp.mpr
  nlinarith

theorem integrand_strict (hx : 0 < x) (hs : 0 < s) (ht : s < t) :
    Real.log (1-Real.exp (-s*x)) < Real.log (1-Real.exp (-t*x)) := by
  have h : Real.exp (-s*x) < 1 := Real.exp_lt_one_iff.mpr (by nlinarith)
  exact Real.log_lt_log (by linarith) (by linarith [heat_decrease hx ht])

theorem offset_positive (h : r < 0) : 0 < -2*r/4 := by linarith

theorem at_four (r : ℝ) : 4 * (-2*r/4) + 2*r = 0 := by ring

theorem below_four (h : r < 0) (hs : s < 4) (ht : t < r) :
    s * (-2*r/4) + 2*t < 0 := by nlinarith

theorem above_four (h : r < 0) (hs : 4 < s) (ht : r < t) :
    0 < s * (-2*r/4) + 2*t := by nlinarith

theorem nontrivial_higher (h : x < y) : s*a+2*x < s*a+2*y := by linarith

theorem cancellation (h : m = s*k) (hk : 0 < k) :
    -k*m*(a-b/k^2) + k*(m*a + x/k) = s*b+x := by
  rw [h]
  field_simp
  ring

theorem heat_weight_bound (hp : 0 < p) (hp' : p < 1) (hq : 0 ≤ q) (hq' : q ≤ p) :
    q/(1-q) ≤ q/(1-p) := by
  have hl : 0 < 1-q := by linarith
  have hr : 0 < 1-p := by linarith
  field_simp
  nlinarith

theorem simple_root_limit (h : 0 ≤ x) (h' : x ≤ e) (hy : 0 ≤ y) (hy' : y ≤ e) :
    |(1+x)-(1+y)| ≤ e := by
  rw [abs_le]
  constructor <;> linarith

theorem trace_deficit (hc : -1 ≤ c) (hc' : c ≤ 1) (hp : 0 ≤ p) :
    0 ≤ (1-c)*p ∧ (1-c)*p ≤ 2*p := by
  constructor <;> nlinarith

theorem trace_midpoint {ι : Type*} (I : Finset ι) (d f g : ι → ℝ)
    (hd : ∀ i ∈ I, 0 ≤ d i) (hf : ∀ i ∈ I, 0 ≤ f i)
    (hg : ∀ i ∈ I, 0 ≤ g i) (r : ι → ℝ)
    (hr : ∀ i ∈ I, r i ^ 2 = f i * g i) :
    (∑ i ∈ I, d i * r i)^2 ≤ (∑ i ∈ I, d i*f i) * ∑ i ∈ I, d i*g i := by
  refine Finset.sum_sq_le_sum_mul_sum_of_sq_le_mul I
    (fun i hi => mul_nonneg (hd i hi) (hf i hi))
    (fun i hi => mul_nonneg (hd i hi) (hg i hi)) ?_
  intro i hi
  rw [mul_pow, hr i hi]
  exact le_of_eq (by ring)

theorem exponent_margin (hk : 0 < k) (hx : a-k/4 < x) (hy : y < a+k/4) :
    (a-k+y)/2 < x-k/16 := by linarith

theorem spectral_weight {ι : Type*} (I : Finset ι) (u v : ι → ℝ)
    (h : ∀ i ∈ I, (u i)^2 ≤ (v i)^2) :
    (∑ i ∈ I, u i ^ 2) ≤ ∑ i ∈ I, v i ^ 2 := Finset.sum_le_sum h

theorem twist_square (h : c^2+d^2 = 1) :
    (1-c)^2+d^2 = 2*(1-c) := by nlinarith

theorem half_trace {ι : Type*} (I : Finset ι) (u v : ι → ℝ)
    (hu : ∑ i ∈ I, u i^2 ≤ 2*d) (hv : ∑ i ∈ I, v i^2 ≤ z) :
    (∑ i ∈ I, u i*v i)^2 ≤ 2*d*z := by
  refine le_trans (Finset.sum_mul_sq_le_sq_mul_sq I u v) ?_
  have h : 0 ≤ ∑ i ∈ I, u i^2 := Finset.sum_nonneg (fun i _ => sq_nonneg _)
  exact mul_le_mul hu hv (Finset.sum_nonneg (fun i _ => sq_nonneg _)) (h.trans hu)

theorem legal_split (hl : 2*l ≤ s) : 0 ≤ s/2-l ∧ s/2-l+s/2=s-l := by
  constructor <;> linarith

theorem three_shift (p q : ℝ) :
    3*((1+2*p)/3+(1-p)/3)*q=(2+p)*q := by ring

theorem long_failure :
    (2+((1:ℝ)/4)^3)^2*((1:ℝ)/4)^2 >
      2*(3*((1:ℝ)/4)^4)*(1+2*((1:ℝ)/4)^4) := by norm_num

theorem local_filter (hk : 0 < k) (hb : x ≤ a-k)
    (hy : y > a-k/2) : x < y := by linarith

theorem pressure_sandwich (he : a ≤ p) (hz : p ≤ b) (ha : -e ≤ a) (hb : b ≤ e) :
    |p| ≤ e := by
  rw [abs_le]
  constructor <;> linarith

theorem left_tilt_variance {ι : Type*} (I : Finset ι) (p x y : ι → ℝ) (z : ℝ)
    (hx : ∑ i ∈ I, p i * x i ^ 2 = 1) (hy : ∑ i ∈ I, p i * y i ^ 2 = 1)
    (hxy : ∑ i ∈ I, p i * x i * y i = z) :
    ∑ i ∈ I, p i * (y i - z * x i)^2 = 1-z^2 := by
  calc
    _ = ∑ i ∈ I, (p i * y i ^ 2 - 2*z*(p i*x i*y i) + z^2*(p i*x i^2)) :=
      Finset.sum_congr rfl (fun i _ => by ring)
    _ = 1-z^2 := by
      rw [Finset.sum_add_distrib, Finset.sum_sub_distrib,
          ← Finset.mul_sum, ← Finset.mul_sum, hx, hy, hxy]
      ring

theorem left_tilt_bound {ι : Type*} (I : Finset ι) (p x y : ι → ℝ) (z : ℝ)
    (hp : ∀ i ∈ I, 0 ≤ p i)
    (hx : ∑ i ∈ I, p i * x i ^ 2 = 1) (hy : ∑ i ∈ I, p i * y i ^ 2 = 1)
    (hxy : ∑ i ∈ I, p i * x i * y i = z) :
    (∑ i ∈ I, |p i*x i*(y i-z*x i)|)^2 ≤ 1-z^2 := by
  have h : (∑ i ∈ I, |p i*x i*(y i-z*x i)|)^2 ≤
           (∑ i ∈ I, p i * x i ^ 2) * ∑ i ∈ I, p i * (y i-z*x i)^2 := by
    refine Finset.sum_sq_le_sum_mul_sum_of_sq_le_mul I
      (fun i hi => mul_nonneg (hp i hi) (sq_nonneg _))
      (fun i hi => mul_nonneg (hp i hi) (sq_nonneg _)) ?_
    intro i _
    rw [sq_abs]
    exact le_of_eq (by ring)
  rwa [hx, one_mul, left_tilt_variance I p x y z hx hy hxy] at h

theorem erase_face {ι κ : Type*} (I : Finset ι) (J : Finset κ)
    (f : ι → ℝ) (K : ι → κ → ℝ) (h : ∀ i ∈ I, ∑ j ∈ J, K i j = 1) :
    (∑ i ∈ I, ∑ j ∈ J, f i*K i j) = ∑ i ∈ I, f i := by
  apply Finset.sum_congr rfl
  intro i hi
  rw [← Finset.mul_sum, h i hi, mul_one]

theorem pure_energy (h : m=s*k) :
    -(k*m)*x = s*(-(k^2)*x) := by rw [h]; ring

end Lattice249

#print axioms Lattice249.flat_square
#print axioms Lattice249.return_loop
#print axioms Lattice249.reverse_loop
#print axioms Lattice249.same_charge
#print axioms Lattice249.different_orbits
#print axioms Lattice249.no_central_translation
#print axioms Lattice249.no_central_rotation
#print axioms Lattice249.soft_link
#print axioms Lattice249.soft_face
#print axioms Lattice249.half_weight
#print axioms Lattice249.mode_square
#print axioms Lattice249.oscillator_root
#print axioms Lattice249.oscillator_ground
#print axioms Lattice249.oscillator_variance
#print axioms Lattice249.cycle_factor
#print axioms Lattice249.cycle_positive
#print axioms Lattice249.twist_log
#print axioms Lattice249.trivial_log
#print axioms Lattice249.heat_decrease
#print axioms Lattice249.integrand_strict
#print axioms Lattice249.offset_positive
#print axioms Lattice249.at_four
#print axioms Lattice249.below_four
#print axioms Lattice249.above_four
#print axioms Lattice249.nontrivial_higher
#print axioms Lattice249.cancellation
#print axioms Lattice249.heat_weight_bound
#print axioms Lattice249.simple_root_limit
#print axioms Lattice249.trace_deficit
#print axioms Lattice249.trace_midpoint
#print axioms Lattice249.exponent_margin
#print axioms Lattice249.spectral_weight
#print axioms Lattice249.twist_square
#print axioms Lattice249.half_trace
#print axioms Lattice249.legal_split
#print axioms Lattice249.three_shift
#print axioms Lattice249.long_failure
#print axioms Lattice249.local_filter
#print axioms Lattice249.pressure_sandwich
#print axioms Lattice249.left_tilt_variance
#print axioms Lattice249.left_tilt_bound
#print axioms Lattice249.erase_face
#print axioms Lattice249.pure_energy
