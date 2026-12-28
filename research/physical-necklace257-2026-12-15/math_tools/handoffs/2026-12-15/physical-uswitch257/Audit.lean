import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite parts of USW. All probabilities here are scalar masses or finite sums. -/
noncomputable section
namespace USwitch257

variable {a b c d e f g h j k m n p q r s t u v w x y z : ℝ}
variable {ι : Type*}

/- USW2–5. Use each marginal separately. -/
theorem endpoint_swap (ha : a ≠ 0) (hb : b ≠ 0) :
    (c / a) * (d / b) = d * c / (a * b) := by
  field_simp

theorem inward_step (S : Finset ι) (l r v : ι → ℝ)
    (hl : ∀ i ∈ S, l i ≠ 0) (hz : z ≠ 0) :
    (∑ i ∈ S, (l i * r i / z) * (v i / l i)) = (∑ i ∈ S, v i * r i) / z := by
  rw [div_eq_mul_inv, Finset.sum_mul]
  refine Finset.sum_congr rfl fun i hi => ?_
  have hx := hl i hi
  field_simp

theorem stopped_mass (S : Finset ι) (w v : ι → ℝ)
    (hw : ∀ i ∈ S, 0 ≤ w i) (hit : ∀ i ∈ S, t ≤ v i)
    (budget : ∑ i ∈ S, w i * v i ≤ 1) :
    (∑ i ∈ S, w i) * t ≤ 1 := by
  rw [Finset.sum_mul]
  exact le_trans (Finset.sum_le_sum fun i hi =>
    mul_le_mul_of_nonneg_left (hit i hi) (hw i hi)) budget

theorem one_crosses (hy : 0 ≤ y) (ht : 0 < t) (hxy : t^2 ≤ x*y) :
    t ≤ x ∨ t ≤ y := by
  by_cases hx : t ≤ x
  · exact Or.inl hx
  · right
    by_contra h
    have hi := mul_le_mul_of_nonneg_right (not_le.mp hx).le hy
    have hj := mul_lt_mul_of_pos_left (not_le.mp h) ht
    nlinarith

theorem four_cuts (ht : 0 < t) (hp : p ≤ a+b+c+d)
    (ha : a*t ≤ 1) (hb : b*t ≤ 1) (hc : c*t ≤ 1) (hd : d*t ≤ 1) :
    p ≤ 4/t := by
  apply (le_div_iff₀ ht).mpr
  linarith [mul_le_mul_of_nonneg_right hp ht.le]

theorem heat_witness (r : ℝ) :
    1+r^2+r^4/4 = (1+r^2/2)^2 ∧
    (r^2/2+r*r+r^2/2)^2 = 4*(r^2)^2 := by
  constructor <;> ring

theorem half_exponent (hp : 0 < p) (hs : s = 4*p^2) (ht : 4*p < 1) :
    s < p := by nlinarith

/- USW6–10. Change of variables and the conditional Cauchy estimates. -/
theorem finite_transport [Fintype ι] (F : ι ≃ ι) (u v : ι → ℝ)
    (hu : ∀ i, u i ≠ 0) (hz : z ≠ 0) :
    (∑ i, u i / z * (v (F i) / u i)) = (∑ i, v i) / z := by
  calc
    _ = (∑ i, v (F i)) / z := by
      rw [div_eq_mul_inv, Finset.sum_mul]
      refine Finset.sum_congr rfl fun i _ => ?_
      have hx := hu i
      field_simp
    _ = _ := by rw [Equiv.sum_comp]

theorem coupled_root (S : Finset ι) (w x y a : ι → ℝ)
    (hw : ∀ i ∈ S, 0 ≤ w i) (hx : ∀ i ∈ S, 0 ≤ x i)
    (hy : ∀ i ∈ S, 0 ≤ y i) (ha : ∀ i ∈ S, (a i)^2 = x i * y i) :
    (∑ i ∈ S, w i * a i)^2 ≤ (∑ i ∈ S, w i * x i)*(∑ i ∈ S, w i * y i) := by
  refine Finset.sum_sq_le_sum_mul_sum_of_sq_le_mul S
    (fun i hi => mul_nonneg (hw i hi) (hx i hi))
    (fun i hi => mul_nonneg (hw i hi) (hy i hi)) ?_
  intro i hi
  rw [mul_pow, ha i hi]
  exact le_of_eq (by ring)

theorem trial_cost (h₁ : a = c + x) (h₂ : b = d + y)
    (hx : 0 ≤ x) (hy : 0 ≤ y) : c+d ≤ a+b := by linarith

theorem trial_hit (ht : 0 < t) (h : p*t ≤ r) : p ≤ r / t :=
  (le_div_iff₀ ht).mpr h

theorem selection_envelope (ht : 0 < t)
    (hp : p ≤ h / x) (h₁ : 0 ≤ h) (h₂ : t ≤ x) : p ≤ h / t :=
  hp.trans (div_le_div_of_nonneg_left h₁ ht h₂)

/- USW13–18. Real parts after opposite left rotations, quadratic cost. -/
theorem paired_angles (c d x y a b : ℝ) :
    c - (a*c-b*x) + (d - (a*d+b*y)) = (1-a)*(c+d)+b*(x-y) := by ring

theorem temporal_upper (hc : c ≤ 1) (hd : d ≤ 1)
    (ha : a ≤ 1) (h : 2*(1-a) ≤ x^2) :
    (1-a)*(c+d)+b*(y-z) ≤ x^2+b*(y-z) := by
  linarith [mul_le_mul_of_nonneg_left (show c+d ≤ 2 by linarith)
    (show 0 ≤ 1-a by linarith)]

theorem temporal_pairing (S : Finset ι) (s a b : ι → ℝ)
    (h : ∀ i ∈ S, (s i)^2 ≤ (a i)^2) :
    (∑ i ∈ S, s i * b i)^2 ≤ (∑ i ∈ S, (a i)^2)*(∑ i ∈ S, (b i)^2) := by
  exact (Finset.sum_mul_sq_le_sq_mul_sq S s b).trans
    (mul_le_mul_of_nonneg_right (Finset.sum_le_sum h)
      (Finset.sum_nonneg fun _ _ => sq_nonneg _))

theorem profile_lower (S : Finset ι) (δ : ι → ℝ)
    (h : (∑ i ∈ S, δ i) = x) :
    x^2 ≤ (S.card : ℝ) * ∑ i ∈ S, (δ i)^2 := by
  have h₁ := Finset.sum_mul_sq_le_sq_mul_sq S (fun _ => (1 : ℝ)) δ
  simpa [h] using h₁

theorem straight_profile (hm : m ≠ 0) : m*(x/m)^2 = x^2/m := by
  field_simp

theorem sine_weight (h : (x-y)^2 ≤ r^2) :
    x^2 ≤ 2*x*y+r^2 := by nlinarith [sq_nonneg y]

theorem polar_bound (hx : 0 ≤ x) (hy : 0 ≤ y) (hh : 0 < h)
    (hs : x^2 ≤ 2*x*y+r^2) :
    x^2/(1+h*x*y) ≤ 2/h + r^2 := by
  have ht : 0 ≤ h*x*y := by positivity
  apply (div_le_iff₀ (by linarith : 0 < 1+h*x*y)).mpr
  have hd : 0 ≤ 2/h := by positivity
  have eq : (2/h+r^2)*(1+h*x*y) = 2/h+2*x*y+r^2+r^2*(h*x*y) := by
    field_simp
    ring
  linarith [mul_nonneg (sq_nonneg r) ht]

theorem plaquette_cost (hp : p^2 ≤ (a+b+c+d)^2) :
    p^2 ≤ 4*(a^2+b^2+c^2+d^2) := by
  nlinarith [sq_nonneg (a-b), sq_nonneg (a-c), sq_nonneg (a-d),
    sq_nonneg (b-c), sq_nonneg (b-d), sq_nonneg (c-d)]

theorem summed_faces (S : Finset ι) (a b : ι → ℝ)
    (h : ∀ i ∈ S, a i ≤ 4*b i) (hz : (∑ i ∈ S, b i) ≤ z) :
    (∑ i ∈ S, a i) ≤ 4*z := by
  have hi := Finset.sum_le_sum h
  rw [← Finset.mul_sum] at hi
  linarith

/- USW19–21. Finite aggregation of conditional entropy costs. -/
theorem cap_scale (hb : 1 ≤ b) : (1+6*b)/b ≤ 7 := by
  apply (div_le_iff₀ (by linarith : 0 < b)).mpr
  linarith

theorem two_bins (h₁ : 0 ≤ p) (h₂ : p ≤ 1) (h₃ : 0 ≤ b)
    (hx : u ≤ a) (he : e ≤ h) : p*u-h ≤ p*a+(1-p)*b-e := by
  linarith [mul_le_mul_of_nonneg_left hx h₁,
    mul_nonneg (show 0 ≤ 1-p by linarith) h₃]

theorem averaged_cost (S : Finset ι) (w a b : ι → ℝ)
    (hw : ∀ i ∈ S, 0 ≤ w i) (hs : (∑ i ∈ S, w i) = 1)
    (h : ∀ i ∈ S, a i * x - y ≤ b i) :
    (∑ i ∈ S, w i * a i)*x - y ≤ ∑ i ∈ S, w i * b i := by
  have hp := Finset.sum_le_sum fun i hi =>
    mul_le_mul_of_nonneg_left (h i hi) (hw i hi)
  simp_rw [mul_sub, ← mul_assoc] at hp
  rw [Finset.sum_sub_distrib, ← Finset.sum_mul, ← Finset.sum_mul, hs] at hp
  simpa using hp

/- USW22–29. Centering, covariance and the exactly solvable example. -/
theorem centered_response (ha : a = u - b*x) (hc : c = v + b*y) :
    -(a+c) = b*(x-y) - u - v := by linarith

theorem remove_constant (S : Finset ι) (w b h : ι → ℝ)
    (hx : (∑ i ∈ S, w i*b i) = 0) :
    (∑ i ∈ S, w i*b i*(h i-x)) = ∑ i ∈ S, w i*b i*h i := by
  simp_rw [mul_sub]
  rw [Finset.sum_sub_distrib, ← Finset.sum_mul, hx]
  simp

theorem metric_trace (S : Finset ι) (a g v : ι → ℝ)
    (ha : ∀ i ∈ S, 0 < a i) (hg : ∀ i ∈ S, 0 ≤ g i)
    (hv : ∀ i ∈ S, (v i)^2 ≤ g i) :
    (∑ i ∈ S, v i)^2 ≤ (∑ i ∈ S, a i)*(∑ i ∈ S, g i / a i) := by
  refine Finset.sum_sq_le_sum_mul_sum_of_sq_le_mul S
    (fun i hi => (ha i hi).le) (fun i hi => div_nonneg (hg i hi) (ha i hi).le) ?_
  intro i hi
  rw [mul_div_cancel₀ _ (ha i hi).ne']
  exact hv i hi

theorem resample (S : Finset ι) (x y : ι → ℝ)
    (hx : (∑ i ∈ S, x i) = 0) :
    (∑ i ∈ S, ∑ j ∈ S, (x i - x j)*(y i - y j)) =
      2*(S.card : ℝ)*(∑ i ∈ S, x i*y i) := by
  have row (i : ι) :
      (∑ j ∈ S, (x i - x j)*(y i-y j)) =
        S.card * (x i*y i) - x i*(∑ j ∈ S, y j) + ∑ j ∈ S, x j*y j := by
    simp_rw [show ∀ j, (x i-x j)*(y i-y j) =
        x i*y i - y i*x j - x i*y j + x j*y j from fun _ => by ring]
    rw [Finset.sum_add_distrib, Finset.sum_sub_distrib, Finset.sum_sub_distrib,
      Finset.sum_const, nsmul_eq_mul, ← Finset.mul_sum, ← Finset.mul_sum, hx]
    ring
  simp_rw [row]
  rw [Finset.sum_add_distrib, Finset.sum_sub_distrib,
    ← Finset.mul_sum, ← Finset.sum_mul, hx, Finset.sum_const, nsmul_eq_mul]
  ring

theorem harmonic_cancel (b h a r z : ℝ) :
    b*z*(h*a+r*z)-b*r*z^2 = b*h*a*z := by ring

theorem common_noise (h₁ : h*l = k) (h₂ : z = u*x+l*y) :
    b*h*x*z = b*k*x*y+b*h*u*x^2 := by
  rw [← h₁,h₂]
  ring

theorem zero_mode (hd : 0 < d) (h : b*x^2 = d) :
    b*(2/d)*x*x = 2 ∧ b*((d-2)/d)*x^2 = d-2 := by
  constructor <;> field_simp <;> nlinarith [congrArg (fun z : ℝ => z*(d-2)) h]

/- USW31–40. Weighted coordinate paths, loop moments and the terminal contrast. -/
theorem chart_pair (x y u v : ℝ) :
    (x*y-u*v)^2 ≤ 2*x^2*(y-v)^2 + 2*(x-u)^2*v^2 := by
  nlinarith [sq_nonneg (x*(y-v) - (x-u)*v)]

theorem strip_pair (x y : ℝ) : (x+y)^2 ≤ 2*(x^2+y^2) := by
  nlinarith [sq_nonneg (x-y)]

theorem power_support (hx : 0 ≤ x) (hy : 0 ≤ y) (N : ℕ) :
    y^(N+1) + ((N:ℝ)+1)*y^N*(x-y) ≤ x^(N+1) := by
  induction N with
  | zero => simp
  | succ N ih =>
    have h := mul_le_mul_of_nonneg_left ih hx
    have h' : 0 ≤ ((N:ℝ)+1)*y^N*(x-y)^2 := by positivity
    rw [Nat.cast_succ, pow_succ x (N+1), pow_succ y (N+1)]
    simp only [pow_succ] at h ⊢
    nlinarith

theorem color_moment (S : Finset ι) (w v : ι → ℝ) (N : ℕ)
    (hw : ∀ i ∈ S, 0 ≤ w i) (hv : ∀ i ∈ S, 0 ≤ v i)
    (hs : (∑ i ∈ S, w i) = 1) (h : (∑ i ∈ S, w i*v i) = y) :
    y^(N+1) ≤ ∑ i ∈ S, w i*(v i)^(N+1) := by
  have hy : 0 ≤ y := h ▸ Finset.sum_nonneg (fun i hi =>
    mul_nonneg (hw i hi) (hv i hi))
  have ht := Finset.sum_le_sum (fun i hi =>
    mul_le_mul_of_nonneg_left (power_support (hv i hi) hy N) (hw i hi))
  let c := ((N:ℝ)+1)*y^N
  change (∑ i ∈ S, w i * (y^(N+1) + c*(v i-y))) ≤ _ at ht
  simp_rw [mul_add, mul_left_comm (w _) c, mul_sub (w _)] at ht
  rw [Finset.sum_add_distrib, ← Finset.sum_mul, ← Finset.mul_sum,
    Finset.sum_sub_distrib, ← Finset.sum_mul, hs, h] at ht
  simpa using ht

theorem strip_loss (hx : 0 ≤ x) (N : ℕ) (h : x^(N+1) ≤ y) :
    1-y ≤ ((N:ℝ)+1)*(1-x) := by
  have v := power_support hx (show (0:ℝ) ≤ 1 by norm_num) N
  simp only [one_pow] at v
  linarith

theorem signed_endpoint (h₁ : x ≤ a+b) (h₂ : z ≤ c+x*y)
    (hy : 0 ≤ y) : z ≤ c+a*y+b*y := by
  linarith [mul_le_mul_of_nonneg_right h₁ hy]

theorem logarithmic_compensation (h : v = c-s)
    (h₁ : |c-2| ≤ x) (h₂ : |s| ≤ y) : |v-2| ≤ x+y := by
  rw [abs_le] at h₁ h₂ ⊢
  constructor <;> linarith

/- USW44–49. Weighted rectangles, doubling and cutoffs. -/
theorem area_charge (S : Finset ι) (h d : ι → ℝ)
    (hh : ∀ i ∈ S, 0 < h i) :
    (∑ i ∈ S, d i)^2 ≤ (∑ i ∈ S, h i)*(∑ i ∈ S, (d i)^2 / h i) :=
  metric_trace S h (fun i => (d i)^2) d hh
    (fun _ _ => sq_nonneg _) (fun _ _ => le_rfl)

theorem double_shift (ht : 0 < t) :
    ((z+y)/2 - (y+x)/2)/t = (z-x)/(2*t) := by
  field_simp
  ring

theorem commutator (hu : 0 < u) :
    ((a+x)/2-(y+z)/2)/u - ((b-y)/u+(x-z)/u)/2 = (a-b)/(2*u) := by
  field_simp
  ring

theorem bad_scale (h : 3/4-k ≤ x) (hx : x < 1/2) : 1 ≤ 16*k^2 := by
  nlinarith

theorem norm_update (hc : c^2+s^2 = 1) (hv : v = 1) :
    c^2 + s^2*v = 1 := by rw [hv, mul_one, hc]

theorem gate_distance (ht : 0 ≤ t) (hs' : s ≤ 1) (ht' : t ≤ 1)
    (hv : 0 ≤ z) : x + s*t*z ≤ x + z := by
  have h : s*t ≤ 1 := by
    simpa using mul_le_mul hs' ht' ht (show (0:ℝ) ≤ 1 by norm_num)
  linarith [mul_le_mul_of_nonneg_right h hv]

theorem gate_variance (S : Finset ι) (a v : ι → ℝ) (h : (∑ i ∈ S, (a i)^2) = 1)
    (hv : ∀ i ∈ S, a i = 0 ∨ 1/4 ≤ v i) :
    1/16 ≤ ∑ i ∈ S, (a i)^2*(v i)^2 := by
  calc
    (1:ℝ)/16 = (∑ i ∈ S, (a i)^2)*(1/16) := by rw [h, one_mul]
    _ ≤ _ := by
      rw [Finset.sum_mul]
      refine Finset.sum_le_sum fun i hi => ?_
      rcases hv i hi with h₁ | h₂
      · simp [h₁]
      · exact mul_le_mul_of_nonneg_left (by nlinarith) (sq_nonneg _)

/- USW50–56. Gauge coordinate counts, log-density and positive tails. -/
theorem full_count (t a : ℝ) :
    (3*t-2)*a - (t-1)*a = (2*t-1)*a := by ring

theorem face_count (t a : ℝ) :
    2*(t-1)*a + (a-1) + 1 = (2*t-1)*a := by ring

theorem density_cost (h₁ : x ≤ s*m*(c+3*b/2))
    (h₂ : y ≤ s*(m-1)*(c-3*b/2)+u) :
    x+y ≤ (2*s*m-s)*c + 3*s*b/2 + u := by linarith

theorem information_identity (x y z t : ℝ) :
    (x-z)-(y-t) = (x-y)-(z-t) := by ring

theorem excess_cost (hx : x ≤ a) (hy : y ≤ b) (hz : -z ≤ c)
    (h₁ : 0 ≤ a) (h₂ : 0 ≤ b) (h₃ : 0 ≤ c) :
    max (x+y-z) 0 ≤ a+b+c := by
  exact max_le (by linarith) (by linarith)

theorem changed_source (h : p ≤ a+b) (hb : b ≤ r*q)
    (hr : 0 ≤ r) (hq : q ≤ u) : p ≤ a+r*u := by
  linarith [mul_le_mul_of_nonneg_left hq hr]

/- USW57–60. Two-sided exchange and the four-corner bound. -/
theorem tie_symmetry (hb : 0 ≤ b) :
    min a b ≤ (if x ≤ y then a else 0) + (if y ≤ x then b else 0) := by
  split <;> split
  · exact (min_le_left _ _).trans (by linarith)
  · simp
  · simp
  · linarith

theorem rectangle_cap (hx : 0 ≤ x) (hy : 0 ≤ y) (hx' : x ≤ 1) (hy' : y ≤ 1)
    (ha : u^2*x ≤ a) (hb : u^2*y ≤ b) : u^2*x*y ≤ min a b := by
  refine le_min ?_ ?_
  · nlinarith [mul_le_mul_of_nonneg_left hy' (show 0 ≤ u^2*x by positivity)]
  · nlinarith [mul_le_mul_of_nonneg_left hx' (show 0 ≤ u^2*y by positivity)]

theorem double_square (h : a^2 ≤ b) (h' : b^2 ≤ c) : a^4 ≤ c := by
  have hp : 0 ≤ b+a^2 := by nlinarith [sq_nonneg a]
  nlinarith [mul_nonneg (sub_nonneg.mpr h) hp]

theorem incidence_count (hq : 0 < q) :
    (2*q^4-q^3)/q^6 = 2/q^2-1/q^3 := by
  field_simp

#print axioms endpoint_swap
#print axioms inward_step
#print axioms stopped_mass
#print axioms one_crosses
#print axioms four_cuts
#print axioms heat_witness
#print axioms half_exponent
#print axioms finite_transport
#print axioms coupled_root
#print axioms trial_cost
#print axioms trial_hit
#print axioms selection_envelope
#print axioms paired_angles
#print axioms temporal_upper
#print axioms temporal_pairing
#print axioms profile_lower
#print axioms straight_profile
#print axioms sine_weight
#print axioms polar_bound
#print axioms plaquette_cost
#print axioms summed_faces
#print axioms cap_scale
#print axioms two_bins
#print axioms averaged_cost
#print axioms centered_response
#print axioms remove_constant
#print axioms metric_trace
#print axioms resample
#print axioms harmonic_cancel
#print axioms common_noise
#print axioms zero_mode

#print axioms chart_pair
#print axioms strip_pair
#print axioms power_support
#print axioms color_moment
#print axioms strip_loss
#print axioms signed_endpoint
#print axioms logarithmic_compensation

#print axioms area_charge
#print axioms double_shift
#print axioms commutator
#print axioms bad_scale
#print axioms norm_update
#print axioms gate_distance
#print axioms gate_variance

#print axioms full_count
#print axioms face_count
#print axioms density_cost
#print axioms information_identity
#print axioms excess_cost
#print axioms changed_source

#print axioms tie_symmetry
#print axioms rectangle_cap
#print axioms double_square
#print axioms incidence_count

end USwitch257
