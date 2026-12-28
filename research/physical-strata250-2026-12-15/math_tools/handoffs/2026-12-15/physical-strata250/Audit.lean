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
namespace Strata250

/- No model of the Wilson integrals in this file. -/


variable {a b c d e f g h i j k l m n p q r s t u v w x y z : ℝ}


/- Three independent arms, one-arm scores and block moments. -/



theorem triangle_cancel :
    (a-b+x) + (b-c+y) + (c-a+z) = x+y+z := by ring

theorem orthogonal_energy (h1 : p = q + 2*r) (h2 : d=3*q) :
    3*p=d+6*r := by linarith

theorem pair_variance (h1 : q = a^2+b^2+c^2)
    (h2 : r=a*b+b*c+c*a) : (a+b+c)^2=q+2*r := by rw [h1,h2];ring

theorem opposite_triangle (h1 : a+b+c=3 ∨ a+b+c= -3) :
    (a+b+c)^2=9 := by rcases h1 with h|h <;> rw [h] <;> norm_num

theorem cycle_probability (h : 9*x ≤ 3*d) : x ≤ d/3 := by linarith

theorem two_legs (ha : 0≤a) (hb : b≤1) (h : a≤1-d) :
    a*b≤1-d := (mul_le_of_le_one_right ha hb).trans h

theorem split_tail (h : 2*a + b ≤ t) (h' : 0≤a) : b ≤ t := by linarith

theorem projected_error (h : d*x≤4*e) (hd : 0<d) :
    x≤4*e/d := by rw [le_div_iff₀ hd];linarith

theorem skew_entry (h : a = -a) : a=0 := by linarith

theorem third_direction (h : b≤p + 4*e/d) :
    b-4*e/d ≤ p := by linarith

theorem min_product (hm : 0≤m) (h : m≤x) (hp : 2*m*x≤3*e) :
    2*m^2≤3*e := by nlinarith [mul_le_mul_of_nonneg_left h hm]

theorem pivot_small (h : 2*x*y ≤ 3*e) (hm : 0≤x) (hl : d-3*e≤4*y)
    (hd : 0<d-3*e) : x≤6*e/(d-3*e) := by
  rw [le_div_iff₀ hd]
  linarith [mul_le_mul_of_nonneg_left hl hm]

theorem binary_cost (h : x≤6*e/(d-3*e)) (h' : z ≤ 3*e+2*x) :
    z ≤ 3*e+12*e/(d-3*e) := by
  have h0 : 12*e/(d-3*e)=2*(6*e/(d-3*e)) := by ring
  linarith

theorem binary_cap : 2*p*(1-p) ≤ 1/2 := by nlinarith [sq_nonneg (2*p-1)]

theorem collision (h : x≤y) (h' : 1-e≤x) : 1-e≤y := by linarith

theorem constant_bad (h : d≤2*w+z) (h' : v≤d) (hp : 0<v) :
    1≤(2*w+z)/v := by rw [le_div_iff₀ hp]; linarith

theorem cap_loss (h : |d-2*p*(1-p)|≤z) :
    d≤1/2+z := by linarith [binary_cap (p:=p),(abs_le.mp h).2]

theorem dense_copy_two (h : x^2≤a) (h' : 0≤a) :
    x^4≤a^2 := by nlinarith [sq_nonneg (x^2),mul_le_mul_of_nonneg_left h h',
      mul_le_mul_of_nonneg_right h (sq_nonneg x)]

theorem trace_extreme (h : 2*x≤a+b) (ha : a≤x) (hb : b≤x) :
    a=x ∧ b=x := by constructor <;> linarith

theorem offdiag_equal (h : 0≤a+b-2*c) (h0 : a=b) (h1 : a=c) :
    a+b-2*c=0 := by linarith

theorem edge_cap (ha : a+b=1) : 2*a*b≤1/2 := by
  nlinarith [sq_nonneg (a-b),congrArg (fun x : ℝ => x^2) ha]

theorem pentagon : ((-5:ℝ)+1/2)/(95+5/2)= -3/65 := by norm_num

theorem posterior_price (h : |a-b|≤e) (h1 : 0≤c) :
    c*b≥c*a-c*e := by linarith [mul_le_mul_of_nonneg_left (abs_le.mp h).2 h1]

theorem binary_entropy_poly (h : x=1-2*p) :
    1-x^2=4*p*(1-p) := by rw [h];ring

theorem equiclass (hd : 0<r)
    (hy : 1/d≤m/r) (hn : 0<d) : r≤d*m := by
  have hy' := (div_le_div_iff₀ hn hd).mp hy
  linarith

theorem without_replacement (h : 0<n) (ha : p=1/d) :
    (n+n*(n-1)*p)/n^2 - 1/d = (1-1/d)/n := by
  rw [ha]
  field_simp
  ring

theorem tri_det (h : 0≤1-3*x+2*x*y) : (3-2*y)*x≤1 := by linarith

theorem complex_cube :
    x^3-3*x*y^2=4*x^3-3*x*(x^2+y^2) := by ring

theorem balanced_three :
    (3:ℝ)/27=1/9 ∧ 18/27=(2:ℝ)/3 ∧ ((6:ℝ)/27)*9/3=2/3 := by norm_num

theorem second_moment (h : p=2/3) : (4:ℝ)/9-p^2=0 := by rw [h];norm_num

theorem third_forced (h : d=2*b+q) (h1 : d≥2/3-e) (h2 : q≤e) : b≥1/3-e := by linarith

#print axioms triangle_cancel
#print axioms orthogonal_energy
#print axioms pair_variance
#print axioms opposite_triangle
#print axioms cycle_probability
#print axioms two_legs
#print axioms split_tail
#print axioms projected_error
#print axioms skew_entry
#print axioms third_direction
#print axioms min_product
#print axioms pivot_small
#print axioms binary_cost
#print axioms binary_cap
#print axioms collision
#print axioms constant_bad
#print axioms cap_loss
#print axioms dense_copy_two
#print axioms trace_extreme
#print axioms offdiag_equal
#print axioms edge_cap
#print axioms pentagon
#print axioms posterior_price
#print axioms binary_entropy_poly
#print axioms equiclass
#print axioms without_replacement
#print axioms tri_det
#print axioms complex_cube
#print axioms balanced_three
#print axioms second_moment
#print axioms third_forced

end Strata250
