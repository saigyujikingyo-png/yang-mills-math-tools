import Mathlib.Data.Real.Basic
import Mathlib.Analysis.MeanInequalities
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite algebraic steps for the magnetic switch and jump test.
   The Wilson representation and transfer estimates are given in README.md. -/
noncomputable section
namespace Weld187
open Finset

theorem odd_half_difference (e o : ℝ) :
    ((e+o)-(e-o))/2 = o := by ring

theorem projected_triangle (a b c : ℝ) :
    |a - c| ≤ |a - b| + |b - c| := abs_sub_le a b c

theorem two_involutions (u v w z : ℝ) (hw : 0 ≤ w) :
    2 * (v+z) ≤ ((u+v+w+z) - (u+v-w-z)) + ((u+v+w+z)-(u-v-w+z)) := by
  linarith

theorem square_trace (a b : ℝ) :
    a^2 - 2*(a*b) + b^2 = (a-b)^2 := by ring

theorem short_trace (a b : ℝ) :
    a^2 ≤ 4*(a*b) + 4*(a-b)^2 := by
  nlinarith [sq_nonneg (a-2*b), sq_nonneg a]

theorem short_deficit (a b c H r : ℝ) (ha : a ≤ H+r)
    (hb : H-r ≤ b) (hc : c ≤ H+r) : a-2*b+c ≤ 4*r := by linarith

theorem op_bound (d : ℝ) (h : 2 ≤ d) :
    d ≤ d * (1-d)^2 := by
  have hd : 0 ≤ d := by linarith
  have h' : 1 ≤ (1-d)^2 := by nlinarith
  simpa only [mul_one] using mul_le_mul_of_nonneg_left h' hd

theorem slot_width : (1:ℝ)/2+1/16 < 3/4 ∧ (3:ℝ)/16 < 1/4 := by norm_num

theorem diagonal_basis (p q x y : ℝ) (h : x*p + y*q = 1) :
    (x*p-y*q)*q - (2*p)*x*q = -q := by
  calc
    _ = -(x*p + y*q)*q := by ring
    _ = _ := by rw [h]; ring

theorem shifted_splits (p q : ℝ) :
    p*(1:ℝ)+q*(p/q) = 2*p ∨ q = 0 := by
  by_cases h : q = 0
  · exact Or.inr h
  · left; field_simp; ring

theorem rare_HS (u L s : ℝ) (h : u^2 ≤ s + u*L) :
    u^2 ≤ 2*s+L^2 := by nlinarith [sq_nonneg (u-L)]

theorem two_gaps (a b A B : ℝ) :
    a*b-A*B=(a-A)*b + A*(b-B) := by ring

theorem scalar_error (u v : ℝ) : 2*u*v ≤ u^2+v^2 := by
  nlinarith [sq_nonneg (u-v)]

theorem sum_error {ι : Type*} (s : Finset ι) (u v : ι → ℝ) :
    (∑ i ∈ s, 2*u i*v i) ≤ (∑ i ∈ s, u i^2)+(∑ i ∈ s, v i^2) := by
  rw [←sum_add_distrib]
  exact sum_le_sum (fun i _ => scalar_error (u i) (v i))

theorem root_density (x y : ℝ) :
    (x^2-y^2)^2=(x-y)^2*(x+y)^2 := by ring

theorem two_step (x y z : ℝ) : (x-z)^2 ≤ 2*(x-y)^2+2*(y-z)^2 := by
  nlinarith [sq_nonneg (x-2*y+z)]

theorem remove_prior (u v : ℝ) :
    u^2 ≤ 2*(u-v)^2+2*v^2 := by nlinarith [sq_nonneg (u-2*v)]

theorem common_label (e p : ℝ) (he : e ≤ 1) (h : 0 ≤ e)
    (hp : 1/2 ≤ p) : e^2 ≤ 2*p*e := by
  nlinarith [mul_le_mul_of_nonneg_right hp h]

theorem octants (w : ℝ) : 8 * (w/8) = w := by ring

theorem near_cancel (k r a b : ℝ) :
    (k+r+(2*a+2*b)/8)-(k+r+(0*a+4*b)/8) = (a-b)/4 := by ring

theorem spacing_formula (n s t a b : ℝ) :
    ((s-2)*a + (n-s-2)*b) - ((t-2)*a + (n-t-2)*b) =
       (s-t)*(a-b) := by ring

theorem odd_tensor (x y u v : ℝ) :
    (x*v+y*u-x*u-y*v)/4 =
      -((x-y)*(u-v)+(y-x)*(v-u))/8 := by ring

theorem antisymmetry (x y u v : ℝ) :
    (x-y)*(v-u) = -((x-y)*(u-v)) := by ring

theorem antisym_bound (r s t B D : ℝ)
    (h : |r-s| ≤ B) (h₁ : |r + t/8| ≤ D) (h₂ : |s - t/8| ≤ D) :
    |t| ≤ 4*B+8*D := by
  rw [abs_le] at *
  constructor <;> linarith

theorem signed_visible (a d : ℝ) :
    a*(d-(-d))^2 = 4*a*d^2 := by ring

theorem posterior_weight (p d : ℝ) (hp : 0 < p) :
    (p*d)/p = d := by field_simp

theorem orbit_loss (d : ℝ) (hd : d < 1/2) : 1 ≤ 2*(1-d) := by linarith

theorem threshold (a d q : ℝ) (ha : 0 ≤ a) (hq : 0 ≤ q) (h : q ≤ d) :
    a*q^2 ≤ a*d^2 := by
  apply mul_le_mul_of_nonneg_left _ ha
  nlinarith

theorem trace_compression (d : ℝ) (h : 0 ≤ d) (k : d ≤ 1) : d^2 ≤ d := by
  nlinarith

theorem square_tail (A u v : ℝ) (hu : 0 ≤ u) (hv : 0 ≤ v)
    (hA : 0 ≤ A) (h : A ≤ u+v) : A^2 ≤ 2*u^2 + 2*v^2 := by
  nlinarith [sq_nonneg (u-v), mul_nonneg hu hv]

theorem small_count {ι : Type*} (s : Finset ι) (a : ι → ℝ) :
    (∑ i ∈ s, a i)^2 ≤ (s.card:ℝ) * (∑ i ∈ s, (a i)^2) := by
  simpa using Finset.sum_mul_sq_le_sq_mul_sq s (fun _ => (1:ℝ)) a

theorem large_count {ι : Type*} (s : Finset ι) (a d : ι → ℝ)
    (q : ℝ) (hq : 0 ≤ q) (ha : ∀ i ∈ s, 0 ≤ a i) (hd : ∀ i ∈ s, q ≤ d i) :
    (∑ i ∈ s, a i)*q^2 ≤ ∑ i ∈ s, a i*(d i)^2 := by
  rw [sum_mul]
  exact sum_le_sum (fun i hi => threshold (a i) (d i) q (ha i hi) hq (hd i hi))

theorem remove_m (X m n k : ℝ) :
    (X-7*m-n)+7*(m-k) = X-n-7*k := by ring

theorem combine_loss (a b e : ℝ) (he : 0 ≤ e) (ha : -e ≤ a) (hb : -e ≤ b) :
    max a 0 + max b 0 ≤ max (a + 7*b) 0 + 8*e := by
  have h1 := le_max_left (a+7*b) (0:ℝ)
  have h2 := le_max_right (a+7*b) (0:ℝ)
  rcases le_total a 0 with h|h <;> rcases le_total b 0 with k|k <;>
    simp only [max_eq_left, max_eq_right, h, k] <;> linarith

theorem parity_fill (a b c d : ℝ) (ha : a^2 = 1) (hb : b^2 = 1) :
    (a*c)*(b*d)*(a*b)=c*d := by
  calc
    _ = (a^2)*(b^2)*(c*d) := by ring
    _ = c*d := by rw [ha,hb]; ring

theorem walsh_cost (r : ℝ) :
    r/(r+1) + r/(r+1) = (2*r)/(r+1) := by ring

theorem bz : (2:ℝ)-40*(1/20)=0 := by norm_num

theorem strict_heat (z : ℝ) :
    (1+3*z)*(1+3*z^3)-(1+3*z^2)^2=3*z*(1-z)^2 := by ring

theorem fake_mass (a b u v : ℝ) :
    (a+b)*(a*u^2+b*v^2)-(a*u+b*v)^2 = a*b*(u-v)^2 := by ring


theorem orbital_Cauchy (a b c d : ℝ) :
    (a+b+c+d)^2 ≤ 4*(a^2+b^2+c^2+d^2) := by
  nlinarith [sq_nonneg (a-b), sq_nonneg (a-c), sq_nonneg (a-d),
             sq_nonneg (b-c), sq_nonneg (b-d), sq_nonneg (c-d)]

theorem common_rank (X m : ℝ) : (X-7*m)+3*m = X-4*m := by ring

theorem four_axis_trace (X m T : ℝ) :
    (6*(X-4*m)-T)/2 = (16*X-48*m-(4*X+2*T))/4 := by ring

theorem fraction_budget (a b c d : ℝ) (ha : 0 ≤ a) (hd : 0 ≤ d) :
    a+(7/2)*(b+c) ≤ (7/2)*(a+b+c+d) := by linarith

theorem trace_scale (M E Q D : ℝ) (h : Q ≤ M + (7/2)*E)
    (he : E ≤ D/4) : Q ≤ M + (7/8)*D := by linarith

end Weld187

#print axioms Weld187.odd_half_difference
#print axioms Weld187.projected_triangle
#print axioms Weld187.two_involutions
#print axioms Weld187.square_trace
#print axioms Weld187.short_trace
#print axioms Weld187.short_deficit
#print axioms Weld187.op_bound
#print axioms Weld187.slot_width
#print axioms Weld187.diagonal_basis
#print axioms Weld187.shifted_splits
#print axioms Weld187.rare_HS
#print axioms Weld187.two_gaps
#print axioms Weld187.scalar_error
#print axioms Weld187.sum_error
#print axioms Weld187.root_density
#print axioms Weld187.two_step
#print axioms Weld187.remove_prior
#print axioms Weld187.common_label
#print axioms Weld187.octants
#print axioms Weld187.near_cancel
#print axioms Weld187.spacing_formula
#print axioms Weld187.odd_tensor
#print axioms Weld187.antisymmetry
#print axioms Weld187.antisym_bound
#print axioms Weld187.signed_visible
#print axioms Weld187.posterior_weight
#print axioms Weld187.orbit_loss
#print axioms Weld187.threshold
#print axioms Weld187.trace_compression
#print axioms Weld187.square_tail
#print axioms Weld187.small_count
#print axioms Weld187.large_count
#print axioms Weld187.remove_m
#print axioms Weld187.combine_loss
#print axioms Weld187.parity_fill
#print axioms Weld187.walsh_cost
#print axioms Weld187.bz
#print axioms Weld187.strict_heat
#print axioms Weld187.fake_mass
#print axioms Weld187.orbital_Cauchy
#print axioms Weld187.common_rank
#print axioms Weld187.four_axis_trace
#print axioms Weld187.fraction_budget
#print axioms Weld187.trace_scale
