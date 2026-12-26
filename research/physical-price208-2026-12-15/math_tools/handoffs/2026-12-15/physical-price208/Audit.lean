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
namespace Price208

/- Local scalar identities for the certified estimates. -/
theorem ratio_cancel (a b c d j k l r : ℝ)
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (hj : 0 < j) (hr : 0 < r) :
    (a*k*d)*(b*l*c)/((a*j*c)*(b*r*d)) = k*l/(j*r) := by
  field_simp

theorem ratio_tensor (x y u v : ℝ) :
    (x*y)/(u*v) = (x/u)*(y/v) := by ring

theorem support_lower (s g x : ℝ)
    (h : 1 ≤ x) (h₂ : x ≤ s*g) : 1 ≤ s*g := by
  exact h.trans h₂

theorem primal_sum (g h e u v : ℝ) (he : e ≤ g) (hu : u ≤ h)
    (hv : v = e+u) : v ≤ g+h := by linarith

theorem abs_price (a b s : ℝ)
    (h : |a| ≤ s) : a*b ≤ s*|b| := by
  calc
    _ ≤ |a*b| := le_abs_self _
    _ = |a| * |b| := abs_mul _ _
    _ ≤ _ := mul_le_mul_of_nonneg_right h (abs_nonneg b)

theorem endpoint_weight (x y a b : ℝ) (ha : 0 < a) (hb : 0 < b) :
    (x/(a*b))*y*(a*b) = x*y := by
  field_simp

theorem pair_cs (x y : ℝ) : 2*|x*y| ≤ x^2+y^2 := by
  rw [abs_mul]
  nlinarith [sq_nonneg (|x|-|y|),sq_abs x,sq_abs y]

theorem hs_close (x y : ℝ) (hy : 0 ≤ y)
    (h : x*x ≤ y*x) : x ≤ y := by
  nlinarith

theorem primal_scale (x g s : ℝ) (hs : 0 < s)
    (h : s*x ≤ g) : x ≤ g/s := by
  rw [le_div_iff₀ hs]
  linarith

theorem mass_cap (x a r b : ℝ) (h : x*r ≤ a) (hr : b ≤ r)
    (hx : 0 ≤ x) : x*b ≤ a := by
  exact (mul_le_mul_of_nonneg_left hr hx).trans h

theorem subscore (s a : ℝ) (ha : 0 ≤ a) (hs : a ≤ s)
    (hu : s ≤ 1) : a^2 ≤ a := by nlinarith

theorem product_budget (s t a b : ℝ) (ha : a ≤ s) (hb : b ≤ t)
    (hn : 0 ≤ b) (hs : 0 ≤ s) : a*b ≤ s*t := by
  exact mul_le_mul ha hb hn hs

theorem shift_to_square (x y g a : ℝ) (hx : g ≤ x^2)
    (hy : 0 ≤ x) (ha : x ≤ a*y) : g ≤ a^2*y^2 := by
  nlinarith [mul_self_le_mul_self hy ha]

theorem bridge_join (f g u v a b r t : ℝ) (hf : 0 < f)
    (hg : 0 < g) (ha : 0 < a) (hb : 0 < b) :
    (f*r/a)*(g*t/b)*(u*v/(f*g)) = u*v*r*t/(a*b) := by
  field_simp

theorem hellinger (x y z w : ℝ) :
    (x*y+z*w)^2 ≤ (x^2+z^2)*(y^2+w^2) := by
  nlinarith [sq_nonneg (x*w-y*z)]

theorem two_arm_kernel (x y u v : ℝ)
    (hx : 0 < x) (hy : 0 < y) :
    x*y*(u*v/(x*y)) = u*v := by field_simp

theorem centered_law (k f d u v : ℝ)  
    (hd : 0 < d) (hu : 0 < u) (hv : 0 < v) :
    k*(f/d)/((u/d)*(v/d)) = k*f*d/(u*v) := by
  field_simp

theorem center_back (k f d u v : ℝ) (hd : 0 < d) :
    k*f*d/(u*v)*(f/d) = k*f^2/(u*v) := by
  by_cases h : u*v=0
  · rw [h]
    simp
  · field_simp

theorem center_moment (k f c u v : ℝ) (hu : 0 < u) (hv : 0 < v) :
    k*f^2*c^2/(u*v)*u*v = k*c^2*f^2 := by
  field_simp

theorem price_rate (a d x h : ℝ) (ha : a ≤ d) (hh : 1 ≤ h) (hx : 0 ≤ x) :
    (h-1)*a*x ≤ (h-1)*d*x := by
  gcongr

theorem pack_low (a b s t : ℝ) (h : t*s ≤ b) (ha : 0 < t) (ht : s ≥ a) :
    a ≤ b/t := by
  rw [le_div_iff₀ ha]
  nlinarith

theorem square_domination (a b : ℝ) : a*b ≤ ((a+b)/2)^2 := by
  nlinarith [sq_nonneg (a-b)]

theorem centered_table (x y u v m : ℝ) :
    (x-u-v+m)-(y-u-v+m) = x-y := by ring

theorem gaussian_score (s x : ℝ) (hs : 0 ≤ s) :
    (1+2*s)^2 * (x/(1+2*s))^2 = x^2 := by
  have hp : 1+2*s > 0 := by linarith
  field_simp

theorem one_direction (s a b : ℝ) (hs : 0 ≤ s)
    (h : a^2+b^2 ≤ 2) : s*((a+b)/2)^2 ≤ s := by
  apply le_trans (mul_le_mul_of_nonneg_left
    (show ((a+b)/2)^2 ≤ (1:ℝ) by nlinarith [sq_nonneg (a-b)]) hs)
  simp

theorem phi_positive (s : ℝ) (hs : 0 ≤ s) :
    1+4*s ≤ (1+2*s)^2 := by nlinarith

theorem jacobian_average (m a b f : ℝ) (h : m = a*f)
    (h₁ : m ≤ b) (ha : 0 < a) : f ≤ b/a := by
  rw [le_div_iff₀ ha]
  nlinarith

theorem bad_fiber (t x g a : ℝ) (h : 0 < t) (h₁ : t*x ≤ a)
    (h₂ : a ≤ t*g) : x ≤ g := by
  exact le_of_mul_le_mul_left (h₁.trans h₂) h

theorem test_spectrum (n s : ℝ) (hn : 1 ≤ n) (hs : 0 < s) :
    n*s/(s+n-1)*(1+(n-1)/s) = n := by
  by_cases h : s+n-1=0
  · exfalso
    linarith
  · field_simp
    ring

theorem semidefinite_diagonal (a x y : ℝ) (ha : x ≤ a)
    (hb : y ≤ a) : x+y ≤ 2*a := by linarith

theorem crossing_eigen (n s : ℝ) (hn : 1 ≤ n) (hs : 1 ≤ s) :
    0 ≤ n*(s-1)/(s+n-1) := by
  exact div_nonneg (mul_nonneg (by linarith) (by linarith)) (by linarith)

theorem singular_sum (x y c p q : ℝ) (h : x ≤ p) (h₂ : y ≤ q)
    (hc : 0 ≤ c) : x+c*y ≤ p+c*q := by
  nlinarith

theorem direct_mixed (u v w c d : ℝ) (hw : 0 < w) :
    (c+d)/w-u*v/w^2 = (w*(c+d)-u*v)/(w^2) := by
  field_simp

theorem dirichlet_inv (p q k : ℝ) (h : p^2-q^2=1) :
    (k*p)^2-(k*q)^2=k^2 := by
  linear_combination k^2*h

theorem discrete_flux (x y s : ℝ) (hs : 0 < s) :
    (x/s-y/s)*s = x-y := by field_simp

#print axioms ratio_cancel
#print axioms ratio_tensor
#print axioms support_lower
#print axioms primal_sum
#print axioms abs_price
#print axioms endpoint_weight
#print axioms pair_cs
#print axioms hs_close
#print axioms primal_scale
#print axioms mass_cap
#print axioms subscore
#print axioms product_budget
#print axioms shift_to_square
#print axioms bridge_join
#print axioms hellinger
#print axioms two_arm_kernel
#print axioms centered_law
#print axioms center_back
#print axioms center_moment
#print axioms price_rate
#print axioms pack_low
#print axioms square_domination
#print axioms centered_table
#print axioms gaussian_score
#print axioms one_direction
#print axioms phi_positive
#print axioms jacobian_average
#print axioms bad_fiber
#print axioms test_spectrum
#print axioms semidefinite_diagonal
#print axioms crossing_eigen
#print axioms singular_sum
#print axioms direct_mixed
#print axioms dirichlet_inv
#print axioms discrete_flux

end Price208
