import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! DLG230 的有限恒等式。连续积分、Hodge 截断和尺度极限见正文。 -/
noncomputable section
namespace LinkLaw230
open Finset
variable {ι κ : Type*}

theorem plane_loss (x : ℝ) : (2-2*x)/2 = 1-x := by ring

theorem inverse_chart (u : ℝ) (hu : 0 ≤ u) :
    ((1-u)/(1+u))^2 + 4*u/(1+u)^2 = 1 := by
  have h : 0 < 1+u := by linarith
  field_simp
  ring

theorem chart_roundtrip (u t : ℝ) (hu : 0 ≤ u) :
    (2*t/(1+u))/(1+(1-u)/(1+u)) = t := by
  have h : 0 < 1+u := by linarith
  have h' : 1+(1-u)/(1+u) = 2/(1+u) := by field_simp; ring
  rw [h']
  field_simp

theorem least_squares (s : Finset ι) (a r : ι → ℝ)
    (h : ∑ i ∈ s, a i*r i = 0) :
    (∑ i ∈ s, (a i)^2) ≤ ∑ i ∈ s, (a i+r i)^2 := by
  have he : ∀ i, (a i+r i)^2 = (a i)^2 + 2*(a i*r i) + (r i)^2 :=
    fun _ => by ring
  simp_rw [he]
  rw [sum_add_distrib, sum_add_distrib, ← mul_sum, h, mul_zero, add_zero]
  exact le_add_of_nonneg_right (sum_nonneg fun i _ => sq_nonneg (r i))

theorem finite_score_projection (s : Finset ι) (w f : ι → ℝ) (m : ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (h : ∑ i ∈ s, w i = 1)
    (hf : ∑ i ∈ s, w i*f i = m) :
    m^2 ≤ ∑ i ∈ s, w i*(f i)^2 := by
  have h0 : 0 ≤ ∑ i ∈ s, w i*(f i-m)^2 :=
    sum_nonneg fun i hi => mul_nonneg (hw i hi) (sq_nonneg _)
  have he : ∀ i, w i*(f i-m)^2 =
      w i*(f i)^2 - (w i*f i)*(2*m) + w i*m^2 := fun _ => by ring
  simp_rw [he] at h0
  rw [sum_add_distrib, sum_sub_distrib, ← sum_mul, ← sum_mul, h, hf] at h0
  linarith

theorem tangential_split (w q : ℝ) (hs : 0 < w+q) :
    (w/(w+q))^2 + w*q/(w+q)^2 = w/(w+q) := by
  field_simp

theorem root_recurrence (s ρ : ℝ) (h : ρ^2 = s*(s+4)) :
    ((2+s-ρ)/2)^2 - (2+s)*((2+s-ρ)/2) + 1 = 0 := by
  nlinarith

theorem root_jump (s ρ : ℝ) :
    2+s - 2*((2+s-ρ)/2) = ρ := by ring

theorem collar_edge (u v a b : ℝ) :
    (v*b-u*a)^2 =
      a*b*(v-u)^2 + u^2*a*(a-b) + v^2*b*(b-a) := by ring

theorem collar_site (l a r s u : ℝ) :
    u^2*a*(a-l)+u^2*a*(a-r)+s*(u*a)^2 =
      u^2*a*((2+s)*a-l-r) := by ring

theorem collar_orthogonal (s : Finset ι) (u v : ι → ℝ) (a b : ℝ)
    (h : ∑ i ∈ s, u i*v i = 0) :
    (∑ i ∈ s, (a*u i+b*v i)^2) =
       a^2*(∑ i ∈ s, (u i)^2) + b^2*(∑ i ∈ s, (v i)^2) := by
  have he : ∀ i, (a*u i+b*v i)^2 =
    a^2*(u i)^2 + b^2*(v i)^2 + (2*a*b)*(u i*v i) := fun _ => by ring
  simp_rw [he]
  rw [sum_add_distrib, sum_add_distrib, ← mul_sum, ← mul_sum, ← mul_sum, h]
  ring

theorem face_symmetry (a b c d : ℝ) (h : 0 < a+b+c+d) :
    (a+b+c)/(a+b+c+d)+(b+c+d)/(a+b+c+d)+
    (c+d+a)/(a+b+c+d)+(d+a+b)/(a+b+c+d) = 3 := by
  field_simp
  ring

theorem mode_count (R : ℕ) (h : 1 ≤ R) :
    (R*R-1)+(R-1)*(R-1) = 2*R*(R-1) := by
  obtain ⟨n, rfl⟩ := Nat.exists_eq_add_of_le h
  have h1 : (1+n)*(1+n) = 1+(2*n+n*n) := by ring
  rw [h1, Nat.add_sub_cancel_left, Nat.add_sub_cancel_left]
  ring

theorem protected_cut (a b u : ℝ) (ha : 0 ≤ a)
    (hb : 0 < b) (hu : b ≤ u) :
    0 ≤ a/b - a/u := by
  exact sub_nonneg.mpr (div_le_div_of_nonneg_left ha hb hu)

theorem curvature_error (a s ρ : ℝ) (hs : 0 < s) (ha : 0 < a)
    (hρ : ρ^2 = s*(s+4)) :
    (ρ*a/s)^2/a = (s+4)*a/s := by
  rw [div_pow, mul_pow, hρ]
  field_simp

theorem score_square (m j u : ℝ) (hu : 0 < u) (hj : j ≤ u) :
    m - 2/u + j/u^2 ≤ m - 1/u := by
  field_simp
  linarith

theorem score_orthogonal (s : Finset ι) (w u v : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (h : ∑ i ∈ s, w i*(u i-v i)*v i = 0) :
    (∑ i ∈ s, w i*(u i-v i)^2) ≤ ∑ i ∈ s, w i*(u i)^2 := by
  have he : ∀ i, w i*(u i)^2 = w i*(u i-v i)^2 +
        2*(w i*(u i-v i)*v i) + w i*(v i)^2 := fun _ => by ring
  rw [sum_congr rfl (fun i _ => he i)]
  rw [sum_add_distrib, sum_add_distrib, ← mul_sum, h, mul_zero, add_zero]
  exact le_add_of_nonneg_right
    (sum_nonneg fun i hi => mul_nonneg (hw i hi) (sq_nonneg _))

theorem charge_trace (s : Finset ι) (a m u : ι → ℝ) (p e : ℝ)
    (h : ∑ i ∈ s, a i*m i ≤ p+e)
    (ht : p - (∑ i ∈ s, a i/u i) ≤ e) :
    (∑ i ∈ s, a i*(m i-1/u i)) ≤ 2*e := by
  simp_rw [mul_sub, mul_one_div]
  rw [sum_sub_distrib]
  linarith

theorem fitted_precision (x u l a θ : ℝ) (hu : 0 < u)
    (hx : 1/u ≤ x) (hl : l ≤ u) (hbound : l ≤ a/θ) :
    l*x-1 ≤ a*(x-1/u)/θ := by
  have h0 := mul_le_mul_of_nonneg_right hbound (sub_nonneg.mpr hx)
  have h1 := div_le_one_of_le₀ hl hu.le
  rw [mul_sub l, mul_one_div, div_mul_eq_mul_div] at h0
  linarith

theorem finite_div (s : Finset ι) (f : ι → ℝ) (a : ℝ) :
    (∑ i ∈ s, f i)/a = ∑ i ∈ s, f i/a := by
  simp_rw [div_eq_mul_inv, sum_mul]

theorem gaussian_budget (s : Finset ι) (x u l a : ι → ℝ)
    (H D θ : ℝ)
    (hu : ∀ i ∈ s, 0 < u i)
    (hx : ∀ i ∈ s, 1/u i ≤ x i)
    (hl : ∀ i ∈ s, l i ≤ u i) (hl' : ∀ i ∈ s, l i ≤ a i/θ)
    (h : 2*D ≤ H + ∑ i ∈ s, (l i*x i-1)) :
    2*D ≤ H + (∑ i ∈ s, a i*(x i-1/u i))/θ := by
  refine h.trans (add_le_add_right ?_ _)
  rw [finite_div]
  exact sum_le_sum fun i hi =>
    fitted_precision _ _ _ _ _ (hu i hi) (hx i hi) (hl i hi) (hl' i hi)

theorem conditional_split (x p a q : ℝ) (hp : 0 < p)
    (ha : 0 < a) (hq : 0 < q) :
    x*Real.log (p/q) = x*Real.log (p/a) + x*Real.log (a/q) := by
  rw [Real.log_div hp.ne' hq.ne', Real.log_div hp.ne' ha.ne',
      Real.log_div ha.ne' hq.ne']
  ring

theorem tilt_norm (x y r : ℝ) (hx : 0 < x) (hy : 0 < y) (hr : 0 < r) :
    (x+r)*(x/(x+r)-y/(y+r))^2/r = r*(x-y)^2/((x+r)*(y+r)^2) := by
  field_simp
  ring

theorem tilt_projection (x y r : ℝ) (hx : 0 < x) (hr : 0 < r) :
    (x+r)*(x/(x+r)-y/(y+r)) = x - (x+r)*(y/(y+r)) := by
  rw [mul_sub, mul_div_cancel₀ _ (by positivity : x+r ≠ 0)]

theorem filter_split (x y u v : ℝ) (hx : x ≤ y+u) (hu : u ≤ v) :
    x ≤ y+v := by linarith

theorem strip_cutoff (u v x y : ℝ) :
    v*y-u*x = u*(y-x)+(v-u)*y := by ring

theorem closed_flow (s : Finset ι) (m b : ι → ℝ)
    (h : ∀ i ∈ s, m i = 0 ∨ b i = 0) :
    ∑ i ∈ s, m i*b i = 0 := by
  apply sum_eq_zero
  intro i hi
  exact mul_eq_zero.mpr (h i hi)

theorem dual_energy (s : Finset ι) (u b : ι → ℝ) (v : ℝ) (hv : 0 < v)
    (h : ∑ i ∈ s, u i*b i = 1) (hu : ∑ i ∈ s, (u i)^2 = v) :
    1/v ≤ ∑ i ∈ s, (b i)^2 := by
  have h0 : 0 ≤ ∑ i ∈ s, (v*b i-u i)^2 :=
    sum_nonneg fun _ _ => sq_nonneg _
  have he : ∀ i, (v*b i-u i)^2 =
      v^2*(b i)^2 - 2*v*(u i*b i) + (u i)^2 := fun _ => by ring
  simp_rw [he] at h0
  rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, ← mul_sum, h, hu] at h0
  rw [div_le_iff₀ hv]
  apply le_of_mul_le_mul_left _ hv
  nlinarith

theorem dual_normalize (s : Finset ι) (u : ι → ℝ) (v : ℝ) (hv : 0 < v)
    (hu : ∑ i ∈ s, (u i)^2 = v) :
    (∑ i ∈ s, (u i/v)^2) = 1/v := by
  simp_rw [div_pow]
  rw [← finite_div, hu]
  field_simp

theorem gaussian_local_gap (v j m : ℝ) (hv : 0 < v) (hm : m = 3*v) :
    (m/v+v*j-6)/2 = (v*j-3)/2 := by
  rw [hm]
  field_simp
  ring

theorem rare_cell (p q r c : ℝ) (hc : c ≤ q) (hr : r ≤ 1)
    (hp : p ≤ r*q) : c*(1-r) ≤ q-p := by
  nlinarith [mul_le_mul_of_nonneg_right hc (sub_nonneg.mpr hr)]

end LinkLaw230
#print axioms LinkLaw230.plane_loss
#print axioms LinkLaw230.inverse_chart
#print axioms LinkLaw230.chart_roundtrip
#print axioms LinkLaw230.least_squares
#print axioms LinkLaw230.finite_score_projection
#print axioms LinkLaw230.tangential_split
#print axioms LinkLaw230.root_recurrence
#print axioms LinkLaw230.root_jump
#print axioms LinkLaw230.collar_edge
#print axioms LinkLaw230.collar_site
#print axioms LinkLaw230.collar_orthogonal
#print axioms LinkLaw230.face_symmetry
#print axioms LinkLaw230.mode_count
#print axioms LinkLaw230.protected_cut
#print axioms LinkLaw230.curvature_error
#print axioms LinkLaw230.score_square
#print axioms LinkLaw230.score_orthogonal
#print axioms LinkLaw230.charge_trace
#print axioms LinkLaw230.fitted_precision
#print axioms LinkLaw230.finite_div
#print axioms LinkLaw230.gaussian_budget
#print axioms LinkLaw230.conditional_split
#print axioms LinkLaw230.tilt_norm
#print axioms LinkLaw230.tilt_projection
#print axioms LinkLaw230.filter_split
#print axioms LinkLaw230.strip_cutoff
#print axioms LinkLaw230.closed_flow
#print axioms LinkLaw230.dual_energy
#print axioms LinkLaw230.dual_normalize
#print axioms LinkLaw230.gaussian_local_gap
#print axioms LinkLaw230.rare_cell
