import Mathlib.Order.Interval.Finset.Nat
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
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

noncomputable section
namespace MomentTower317
open Real

/- Algebra used before shearing. The root parameter is independent of
   the differentiation parameter. Complex identities follow by base
   change for commutative rings. -/
section
variable {R : Type*} [CommRing R]

theorem shear_filter (z x : R) :
    (1-z*x)*((1-z)+z*(1-z)*x+z^2*x^2) =
    1-z+z^3*x^2*(1-x) := by ring

theorem quadratic_extra (z x : R) :
    1-z+z^3*x^2*(1-x) =
    (1-z*x)*(1-(1-x)*z-x*(1-x)*z^2) := by ring

theorem substitute_constant (z : R) : (1-z)+z*(1-z)+z^2=1 := by ring

theorem filter_vanish (y : R) : y - y = 0 := sub_self y

theorem filter_apply (x w : R) :
    w*x^2 - w*x^3 = w*(x^2*(1-x)) := by ring

theorem filter_twice (x : R) : x^4-2*x^5+x^6=(x^2*(1-x))^2 := by ring

theorem annihilate_root (x u : R) (n : ℕ) :
    u*x^(n+1)-x*(u*x^n)=0 := by rw [pow_succ]; ring

theorem annihilate_many {ι : Type*} (s : Finset ι) (x : R) (u : ι → R) (n : ℕ) :
    (∑ i ∈ s, u i*x^(n+1))-x*(∑ i ∈ s, u i*x^n)=0 := by
  rw [Finset.mul_sum, ← Finset.sum_sub_distrib]
  exact Finset.sum_eq_zero fun i _ => annihilate_root x (u i) n

theorem eliminate_near (x c u : R) (n : ℕ) :
    u*x^(n+1)-c*(u*x^n)=u*x^n*(x-c) := by rw [pow_succ]; ring

theorem annihilate_two (x c d u : R) (n : ℕ) :
    u*x^(n+2)-(c+d)*(u*x^(n+1))+c*d*(u*x^n)=u*x^n*(x-c)*(x-d) := by
  rw [pow_succ, pow_succ]; ring

theorem coefficients_restore (z x p a b : R) :
   (1-x*z)*(a+z*b+z^2*p) = a + z*(b-x*a) + z^2*(p-x*b-z*x*p) := by ring

theorem convolution_two (u v t x y : R) :
    (t-x*v)-y*(v-x*u)=t-(x+y)*v+x*y*u := by ring

theorem commute_shifts (u v t x y : R) :
    (t-x*v)-y*(v-x*u)=(t-y*v)-x*(v-y*u) := by ring

theorem signed_sum_first (l v y w : R) :
    (l-y*w)+y*(w-v)=l-y*v := by ring

end

theorem circle_mod_sq (a b c : ℝ) :
    (1-a*b)^2+(a*c)^2=1-2*a*b+a^2*(b^2+c^2) := by ring

theorem nonpos_disc (r : ℝ) (hr : 1 < r) :
    (r-1)^2-4*r*(r-1)<0 := by nlinarith

theorem large_extra (r : ℝ) (hr : 1 < r) : r*(r-1)<r^2 := by nlinarith

theorem small_extra (r : ℝ) (hr : 0<r) : (1-r)*(1+r)<1 := by
  nlinarith [sq_pos_of_pos hr]

theorem coarse_cut (r k : ℝ) (hr : 0≤r) (h : r≤1) (hk : 0≤k) (hl : k≤1) :
    k*(1-r)+k^2*r*(1-r)≤k := by
  have h1 : k*r*(1-r)≤r := calc
    k*r*(1-r) ≤ 1*r*(1-r) := by gcongr
    _ ≤ r := by nlinarith
  nlinarith [mul_le_mul_of_nonneg_left h1 hk]

theorem signed_overlap (x y : ℝ) :
    x^2+y^2 - (x^2-y^2)=2*y^2 := by ring

theorem imag_filter (x y : ℝ) :
    2*x*y-(3*x^2*y-y^3) = y*(2*x-3*x^2+y^2) := by ring

theorem filter_norm (x y : ℝ) :
    (x^2-y^2-(x^3-3*x*y^2))^2 + (2*x*y-(3*x^2*y-y^3))^2 =
      (x^2+y^2)^2*((1-x)^2+y^2) := by ring

theorem residual_cost (D j D₁ D₂ : ℝ) (h : j*D₁+D₂ < D) :
    j*D₁-D < -D₂ := by linarith

theorem coarse_cost (C D₁ D₂ : ℝ) (h : 3*C+D₂ < D₁) :
    3*C-D₁ < -D₂ := by linarith

theorem forward_cost (a e q : ℝ) (he : 0<e) (h : q < e/16) :
    a+e/8+q < a+e/4 := by linarith

theorem node_cost (a e i g : ℝ) (he : 0<e) (h : i*g < e/4) :
    a+e/4+i*g < a+e := by linarith

theorem tail_cost (C l i g : ℝ) (h : C+1<(l-i)*g) :
    C-(l-i)*g < -1 := by linarith

theorem threshold_cost (n : ℝ) (h : 4≤n) : 0≤2*(n-2)-n := by linarith

theorem heat_peak_cut (p c D a : ℝ) (h : D+a+2 < 2*p*c) :
    a+1 < 2*p*c-D := by linarith

theorem threshold_exponent (A m x : ℝ) (hm : 4≤m) (hx : 0<x)
    (h : x*m=2*A) : A - x*(m-2)≤0 := by
  nlinarith [mul_le_mul_of_nonneg_left hm hx.le]

theorem grid_absorb (e B Y q : ℝ)
    (hb : q*B≤e*Y/2) : (e/2)*Y+q*B≤e*Y := by linarith

theorem uniform_moment (C Z T X Y : ℝ) (hZ : 0<Z) (hb : Z≤T)
    (h : X≤C*Z*Y) (hc : 0≤C) (hy : 0≤Y) :
    X/T ≤ C*Y := by
  apply (div_le_iff₀ (lt_of_lt_of_le hZ hb)).mpr
  calc
    X ≤ C*Z*Y := h
    _ = C*Y*Z := by ring
    _ ≤ C*Y*T := mul_le_mul_of_nonneg_left hb (mul_nonneg hc hy)


theorem residual_small {ι : Type*} (s : Finset ι) (x y : ι → ℝ)
    (M δ : ℝ) (q : ℕ) (hm : 0 ≤ M)
    (hx : ∀ i ∈ s, 0 ≤ x i ∧ x i ≤ δ) (hy : ∀ i ∈ s, y i ≤ M) :
    (∑ i ∈ s, y i*(x i)^(q+2)) ≤ M*δ^q*(∑ i ∈ s, (x i)^2) := by
  rw [Finset.mul_sum]
  refine Finset.sum_le_sum fun i hi => ?_
  have h := hx i hi
  rw [pow_add, ← mul_assoc]
  exact mul_le_mul_of_nonneg_right
    (mul_le_mul (hy i hi) (pow_le_pow_left₀ h.1 h.2 q)
      (pow_nonneg h.1 _) hm) (sq_nonneg _)

theorem shell_split {ι : Type*} (s : Finset ι) (x y : ι → ℝ)
    (M δ : ℝ) (q : ℕ) (hm : 0 ≤ M)
    (hx : ∀ i ∈ s, 0 ≤ x i) (hy : ∀ i ∈ s, y i ≤ M)
    (hdeep : ∀ i ∈ s, δ < x i → y i = 0) :
    (∑ i ∈ s, y i*(x i)^(q+2)) ≤ M*δ^q*(∑ i ∈ s with x i ≤ δ, (x i)^2) := by
  have hh : ∑ i ∈ s, y i*(x i)^(q+2) =
      ∑ i ∈ s with x i ≤ δ, y i*(x i)^(q+2) := by
    symm
    refine Finset.sum_subset (Finset.filter_subset _ _) ?_
    intro i hi hn
    have hh : ¬ x i ≤ δ := fun h => hn (Finset.mem_filter.mpr ⟨hi,h⟩)
    rw [hdeep i hi (lt_of_not_ge hh), zero_mul]
  rw [hh]
  apply residual_small _ _ _ _ _ _ hm
  · intro i hi
    exact ⟨hx i (Finset.mem_filter.mp hi).1,(Finset.mem_filter.mp hi).2⟩
  · intro i hi
    exact hy i (Finset.mem_filter.mp hi).1

theorem merged_values {ι : Type*} [DecidableEq ℝ] (w : Finset ℝ) (z : ι → ℝ) (i : ι)
    (hi : z i ∈ w) : (∏ x ∈ w, (z i - x)) = 0 := by
  exact Finset.prod_eq_zero hi (sub_self _)

theorem reverse_tail (δ z R L : ℝ) (h : δ≤1-z*R)
    (hL : L ≤ 1) (h0 : 0≤z*R) : δ≤1-z*R*L := by
  nlinarith [mul_le_mul_of_nonneg_left hL h0]

theorem hermite_shear (n i q : ℕ) (h : q≤n) :
    (n-q)+i+q=n+i := by omega

#print axioms shear_filter
#print axioms quadratic_extra
#print axioms substitute_constant
#print axioms filter_vanish
#print axioms filter_apply
#print axioms filter_twice
#print axioms annihilate_root
#print axioms annihilate_many
#print axioms eliminate_near
#print axioms annihilate_two
#print axioms coefficients_restore
#print axioms convolution_two
#print axioms commute_shifts
#print axioms signed_sum_first
#print axioms circle_mod_sq
#print axioms nonpos_disc
#print axioms large_extra
#print axioms small_extra
#print axioms coarse_cut
#print axioms signed_overlap
#print axioms imag_filter
#print axioms filter_norm
#print axioms residual_cost
#print axioms coarse_cost
#print axioms forward_cost
#print axioms node_cost
#print axioms tail_cost
#print axioms threshold_cost
#print axioms heat_peak_cut
#print axioms threshold_exponent
#print axioms grid_absorb
#print axioms uniform_moment
#print axioms residual_small
#print axioms shell_split
#print axioms merged_values
#print axioms reverse_tail
#print axioms hermite_shear

end MomentTower317
