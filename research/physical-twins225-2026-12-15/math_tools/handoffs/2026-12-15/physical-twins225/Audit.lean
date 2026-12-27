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
namespace Twins225

open Finset


/- TW2 through TW15. -/
theorem swap_gate {G : Type*} [Group G] (x t h : G) :
    (x*h*t⁻¹)*t*h⁻¹=x := by
  simp [mul_assoc]

theorem reverse_gate {G : Type*} [Group G] (x y u v h : G)
    (e : h*(y⁻¹*v)*h⁻¹=u⁻¹*x) :
    (u*h*y⁻¹)⁻¹*x*h=v := by
  calc
    _ = y*h⁻¹*(u⁻¹*x)*h := by simp [mul_assoc]
    _ = v := by rw [← e]; simp [mul_assoc]

theorem matrix_gram (a b : ℝ) : (a+b)^2+(a-b)^2=2*(a^2+b^2) := by ring

theorem cut_frame (a b u v : ℝ) (ha : a*u = -(b*v)) : a*u+b*v=0 := by linarith

theorem weighted_bound (r R : ℝ) (hr : 0 ≤ r) (hR : r ≤ R) :
    1+(r+3*R)/(4+r) ≤ 5*(1+R)/(1+r) := by
  have : 0 ≤ R := by linarith
  field_simp
  nlinarith [mul_le_mul_of_nonneg_left hR hr]

theorem bochner_pair (D Q E H : ℝ) (e : D=Q+2*E) (f : Q=H-2*E) : D=H := by
  linarith

theorem gram_polarization (d e g : ℝ) (h : 0 < d) (e0 : 0 ≤ e)
    (c : d^2 ≤ e*g) (x : ℝ) (h' : g ≤ x*d) :
    d ≤ x*e := by
  nlinarith [mul_le_mul_of_nonneg_left h' e0]

theorem moment_budget (d r R n m : ℝ) (hr : 0 ≤ r) (hR : r ≤ R)
    (he : m ≤ d+R*n) (h : (2+r/2)*n ≤ d) :
    m + (r+R)/2*n ≤ (1+(r+3*R)/(4+r))*d := by
  have : 0 ≤ R := by linarith
  field_simp
  nlinarith [mul_le_mul_of_nonneg_right he hr, mul_le_mul_of_nonneg_left h hr,
             mul_le_mul_of_nonneg_left h this]

theorem stationary_chord (u v : ℝ) :
    (u+v)^2 ≤ 2*u^2+2*v^2 := by nlinarith [sq_nonneg (u-v)]

theorem split_errors (p q s t : ℝ) (h1 : p ≤ s) (h2 : q ≤ t)
    (hp : 0 ≤ p) (hq : 0 ≤ q) :
    (p+q)^2 ≤ 2*s^2+2*t^2 := by
  nlinarith [sq_nonneg (s-t)]

theorem step_telescopes (a b : ℝ) (h : 0 ≤ a) (h' : a ≤ 1) :
    (1-a)*b^2 ≤ b^2-(a*b)^2 := by
  nlinarith [mul_nonneg (mul_nonneg h (sub_nonneg.mpr h')) (sq_nonneg b)]

theorem power_cost (a c : ℝ) (h : 0 ≤ c) (g : c^2 ≤ a*(2*c)) :
    c ≤ 2*a ∨ c=0 := by
  by_cases hc : c=0
  · exact Or.inr hc
  left
  have : c>0 := lt_of_le_of_ne h (Ne.symm hc)
  nlinarith

/- TW16 through TW25. -/
theorem angle_gate (m t : ℝ) :
    (m+1)*t/2 + (m-1)*t/2=m*t ∧ (m+1)*t/2 - (m-1)*t/2=t := by
  constructor <;> ring

theorem fast_coordinate (u m : ℝ) (hu : 1 ≤ u) (hm : m ≤ u+1) (h : 0 ≤ m) :
    m^2 ≤ 4*u^2 := by nlinarith

theorem scaled_gap (r R b : ℝ) (h : 1+R ≤ b*(1+r))
    (hv : 0 ≤ b) : (1+R)/2 ≤ b*(2+r/2) := by nlinarith

theorem scaled_hess (r R b : ℝ) (g : b*(1+r) ≤ 4*(1+R))
    (h : 0 ≤ b) : (b*r+R)/2 ≤ 5*(1+R)/2 := by linarith

theorem two_speeds (q u z R : ℝ)
    (h : u ≤ q+4*(1+R)*z) (g : (1+R)*z/2 ≤ q) :
    u+(5/2)*(1+R)*z ≤ 14*q := by linarith

theorem six_circles : (1:ℝ)/6 /14 = 1/84 := by norm_num

theorem upper_tangent (K v t : ℝ) (g : K*t^2 ≤ 1/4)
    (a : |v| ≤ 5*K*t^2/2) : 0 ≤ 5/8-v ∧ 5/8-v ≤ 5/4 := by
  obtain ⟨b,c⟩ := abs_le.mp a
  constructor <;> linarith

theorem tail_tangent (J t : ℝ) : -(t^2) ≤ -(2*J*t-J^2) := by
  nlinarith [sq_nonneg (J-t)]

theorem envelope_ratio (Δ x : ℝ) (h : 0 ≤ Δ) (e : 32*(1+Δ) ≤ x) :
    Δ+5/2-x ≤ 0 := by linarith

theorem alignment (a b c D : ℝ) (h : a ≤ 2*b + 2*c) (g : b ≤ D)
    (k : c ≤ 16*D) : a ≤ 34*D := by linarith

theorem double_alignment (a b c D : ℝ) (h : a ≤ 2*b + 2*c) (g : b ≤ D)
    (k : c ≤ 64*D) : a ≤ 130*D := by linarith

theorem product_comparison (a b : ℝ) (h : 0 ≤ a) (g : a ≤ 83/84)
    (t : b ≤ 1) : 1/84 ≤ 1-a*b := by nlinarith

theorem axis_cost (q a b : ℝ) :
    (a-q*b)^2+(a+q*b)^2=2*a^2+2*q^2*b^2 := by ring

theorem speed_frame (a b : ℝ) :
    (a-b)^2+(2*a-b)^2=5*a^2-6*a*b+2*b^2 := by ring

theorem speed_eigen (x : ℝ) :
    (5-6*x)*(2-6*x)-9=36*x^2-42*x+1 := by ring

theorem speed_bound (u q v R : ℝ) (h : u ≤ q+4*(1+R)*v)
    (g : (1+R)*v/2 ≤ q) : 5*u + 17*(1+R)*v ≤ 79*q := by linarith


/- TW26 through TW35. -/
theorem mask_comparison {ι : Type*} (s : Finset ι) (a b : ι → ℝ)
    (h : ∀ i ∈ s, a i ≤ 84*b i) :
    ∑ i ∈ s, a i ≤ 84 * ∑ i ∈ s, b i := by
  rw [mul_sum]
  exact sum_le_sum h

theorem shell_domination (f g x y : ℝ) (h : g ≤ f)
    (eq : y = x+f) (hx : 0 ≤ x) : g ≤ y := by linarith

theorem shell_angle (a b e d : ℝ) (h : 0 ≤ e)
    (g : a+b-2*b ≥ e+d) : d ≤ a-b := by linarith

theorem optimal_local (t v r e : ℝ) (h : v=t+r+e) (g : 0 ≤ r)
    (a : 0 ≤ e) : t ≤ v := by linarith

theorem infinite_local (t v r e : ℝ) (h : v=t+r+e) (g : r=0) (a : e=0) :
    t=v := by linarith

theorem shell_variance (d u v : ℝ) (h : d=u+v-2*v) : d=u-v := by linarith

theorem pair_difference (a b x y : ℝ)
    (h : ∀ u v : ℝ, u^2*x+v^2*y ≤ u^2*a+(v^2+2*u*v)*b) :
    x+y ≤ a-b := by
  linarith [h 1 (-1)]

theorem pair_complement (a b x y : ℝ)
    (h : ∀ u v : ℝ, u^2*x+v^2*y ≤ u^2*a+(v^2+2*u*v)*b)
    (ha : 0 < a) (y0 : 0 ≤ x) : y ≤ b-b^2/a := by
  have g := h (-b) a
  have ha2 := sq_pos_of_pos ha
  apply (mul_le_mul_iff_right₀ ha2).mp
  field_simp
  nlinarith [mul_nonneg (sq_nonneg b) y0]

theorem sign_energy (a e : ℝ) : (-a)^2*e=a^2*e := by ring

theorem alternating_sum (a b : ℝ) (h : a=0 ∨ a=1)
    (g : b=1-a) : b=0 ∨ b=1 := by
  rcases h with h|h
  · exact Or.inr (by linarith)
  · exact Or.inl (by linarith)

theorem layer_budget {ι : Type*} (s : Finset ι) (a b : ι → ℝ)
    (h : ∀ i ∈ s, 0 ≤ a i) (g : ∀ i ∈ s, (b i)^2 ≤ 1) :
    ∑ i ∈ s,a i*(b i)^2 ≤ ∑ i ∈ s,a i := by
  exact sum_le_sum fun i hi => mul_le_of_le_one_right (h i hi) (g i hi)

theorem trial_energy (v d q z b : ℝ) (hv : 0 < v) (hd : 0 < d)
    (hq : q ≤ 1/v) (hz : z ≤ d^2/v) (hb : 0 ≤ b) :
    q+b/d^2*z ≤ (1+b)/v := by
  calc
    _ ≤ 1/v+b/d^2*(d^2/v) := add_le_add hq (mul_le_mul_of_nonneg_left hz (by positivity))
    _ = _ := by field_simp

theorem trial_dual (v d R b : ℝ) (hv : 0 < v) (hb : 0 ≤ b)
    (h : d^2 ≤ R*((1+b)/v)) : d^2/(1+b)*v ≤ R := by
  field_simp at h ⊢
  linarith

/- TW36 through TW48. -/
theorem test_moment (u c v : ℝ) (h : v^2 ≤ u*v) (g : 0 ≤ c)
    (e' : u ≤ c) : v ≤ c := by nlinarith

theorem trig_step (x y : ℝ) : 2*(2*x-1)*y-y=4*x*y-3*y := by ring

theorem normalized_dirichlet (y x a : ℝ)
    (h : y^2 ≤ 1) (hx : 0 ≤ x) (ha : a*y^2 ≤ 1) :
    (x+a)*y^2 ≤ x+1 := by nlinarith [mul_le_mul_of_nonneg_left h hx]

theorem bernstein_step (i : ℝ) (h : 0 ≤ i) :
    (2*i+1)*(i+3/2)^2 ≤ (2*i+3)*(i+1)^2 := by nlinarith

theorem critical_average (c h x r : ℝ) (h0 : 0 ≤ h) (g : 0 ≤ r)
    (a : c ≤ 2*h*r) (b : x ≤ h*r) : c+x ≤ 3*h*r := by
  have := mul_nonneg h0 g
  linarith

theorem laplace_split (a b : ℝ) (hb : 0 < b) :
    a^2/b^2 * (1/b) = a^2/b^3 := by field_simp

theorem binomial_tail (m p q x : ℝ) (hm : |m| ≤ p)
    (he : |x-m| ≤ q) : |x| ≤ p+q := by
  obtain ⟨h₁,h₂⟩ := abs_le.mp hm
  obtain ⟨h₃,h₄⟩ := abs_le.mp he
  exact abs_le.mpr (by constructor <;> linarith)

theorem weighted_delay (r M d a : ℝ)
    (h : 0 ≤ r) (g : M ≤ d) (e : r*d ≤ a) : r*M ≤ a := by nlinarith

theorem spin_pair (t : ℝ) :
    1 - 2*t/(1+t^2) = (1-t)^2/(1+t^2) := by
  have : 0 < 1+t^2 := by positivity
  field_simp
  ring

theorem ring_recur (t u v : ℝ) :
    (1+t^2)*(t*u+t*v)=t*((u+t^2*v)+(v+t^2*u)) := by ring

theorem sparse_budget (m d u : ℝ) (h : m ≤ d*u)
    (hd : 0 ≤ d) (g : u ≤ 1/3) : m ≤ d/3 := by nlinarith

theorem telescoping_error (a b c d : ℝ) :
    a*b-c*d=(a-c)*d+a*(b-d) := by ring

theorem multiplication_bound (a b c : ℝ) (ha : |a| ≤ 1)
    (h : |b| ≤ c) : |a*b| ≤ c := by
  rw [abs_mul]
  simpa using (mul_le_mul ha h (abs_nonneg b) (by norm_num))

theorem test_weight (w x y : ℝ) (hw : 0 < w) (h : x ≤ w*y) :
    1/w*x ≤ y := by field_simp; linarith

theorem spin_coeff (t : ℝ) (h : 0 ≤ t) :
    0 ≤ (2*t)/(1+t^2) ∧ (2*t)/(1+t^2) ≤ 1 := by
  constructor
  · positivity
  · have : 0 < 1+t^2 := by positivity
    field_simp
    nlinarith [sq_nonneg (t-1)]

theorem spin_distance (x y z : ℝ) (h : x^2 ≤ y*z) 
    (g : z ≤ 1) (hy : 0 ≤ y) : x^2 ≤ y := by nlinarith

theorem sparse_barrier (w x z : ℝ) (h : 1 ≤ w) (hx : w^16*x ≤ z) :
    x ≤ z/w^16 := by
  have : 0 < w := by linarith
  rw [le_div_iff₀ (by positivity)]
  linarith

#print axioms swap_gate
#print axioms reverse_gate
#print axioms matrix_gram
#print axioms cut_frame
#print axioms weighted_bound
#print axioms bochner_pair
#print axioms gram_polarization
#print axioms moment_budget
#print axioms stationary_chord
#print axioms split_errors
#print axioms step_telescopes
#print axioms power_cost
#print axioms angle_gate
#print axioms fast_coordinate
#print axioms scaled_gap
#print axioms scaled_hess
#print axioms two_speeds
#print axioms six_circles
#print axioms upper_tangent
#print axioms tail_tangent
#print axioms envelope_ratio
#print axioms alignment
#print axioms double_alignment
#print axioms product_comparison
#print axioms axis_cost
#print axioms speed_frame
#print axioms speed_eigen
#print axioms speed_bound
#print axioms mask_comparison
#print axioms shell_domination
#print axioms shell_angle
#print axioms optimal_local
#print axioms infinite_local
#print axioms shell_variance
#print axioms pair_difference
#print axioms pair_complement
#print axioms sign_energy
#print axioms alternating_sum
#print axioms layer_budget
#print axioms trial_energy
#print axioms trial_dual
#print axioms test_moment
#print axioms trig_step
#print axioms normalized_dirichlet
#print axioms bernstein_step
#print axioms critical_average
#print axioms laplace_split
#print axioms binomial_tail
#print axioms weighted_delay
#print axioms spin_pair
#print axioms ring_recur
#print axioms sparse_budget
#print axioms telescoping_error
#print axioms multiplication_bound
#print axioms test_weight
#print axioms spin_coeff
#print axioms spin_distance
#print axioms sparse_barrier

end Twins225
