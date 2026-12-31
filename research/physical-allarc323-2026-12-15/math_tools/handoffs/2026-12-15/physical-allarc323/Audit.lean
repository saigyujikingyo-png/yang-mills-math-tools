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
namespace AllArc323
open Real

theorem area_relation (x y u v : ℝ) : x*y-(v*y)*(u*x)=x*y*(1-u*v) := by ring

theorem opposite_axis (x t f r : ℝ) (ht : t*r = -(f*x)) :
    f*x+t*r=0 := by linarith

theorem other_axis (x t f r : ℝ) (ht : t*r = -(f*x)) :
    r+t*(f*x)=r*(1-t^2) := by
  linear_combination t*ht

theorem basis_check (c n d f z : ℝ) (h : c*n-d*f=1) :
    c*(f*z+n)-f*(c*z+d)=1 := by linarith

theorem shift_cancel (f a c w : ℝ) :
    2*(w + (f+1)*a/2) - (2*w + f*a-c)=a+c := by ring

theorem odd_basis (f : ℝ) : ((f+1)/2)*2-f=1 := by ring

theorem reduced_slope (p q j : ℝ) :
    (1-2*j*q)*p+(2*j*p)*q=p := by ring

theorem gap_positive (u v : ℝ) (h : 0 < u) (hv : 0 < v) : 0 < u+v := by positivity

theorem left_weight (u v : ℝ) (h : 0 < u) (hv : 0 < v) :
    0 < v/(u+v) := by positivity

theorem weights_sum (u v : ℝ) (h : u+v ≠ 0) :
    v/(u+v)+u/(u+v)=1 := by field_simp; ring

theorem linear_cancel (u v q : ℝ) : v*(-u*q)+u*(v*q)=0 := by ring

theorem first_cost (u v : ℝ) (h : u+v ≠ 0) :
    v/(u+v)*u+u/(u+v)*v=2*u*v/(u+v) := by field_simp; ring

theorem second_cost (u v : ℝ) (h : u+v ≠ 0) :
    v/(u+v)*u^2+u/(u+v)*v^2=u*v := by field_simp

theorem both_weights (u v R : ℝ) :
    v*(u+R*u^2)+u*(v+R*v^2)=2*u*v+R*(u+v)*(u*v) := by ring

theorem gap_recover (w x y z e : ℝ) (hw : 0 ≤ 1-w)
    (hy : y-e ≤ w*x+(1-w)*z+e) (hz : z ≤ y+e) :
    w*(y-x) ≤ (3-w)*e := by
  nlinarith [mul_le_mul_of_nonneg_left hz hw]

theorem slope_cancel (w a b d : ℝ)
    (h : w*a+(1-w)*b=0) :
    w*(1+a*d)+(1-w)*(1+b*d)=1 := by linear_combination d*h

theorem chord_upper (w b c x u e : ℝ) (hw : 0 ≤ w) (hw' : w ≤ 1)
    (hb : b ≤ u+e) (hc : c ≤ u+e)
    (hx : x ≤ w*b+(1-w)*c+e) : x ≤ u+2*e := by
  nlinarith [mul_le_mul_of_nonneg_left hb hw,
    mul_le_mul_of_nonneg_left hc (sub_nonneg.mpr hw')]

theorem large_threshold : (578:ℝ)/579 < 1023/1024 := by norm_num

theorem positive_margin : (0:ℝ) < 1 - (578/579)/(1023/1024) := by norm_num

theorem bernoulli_linear (z : ℝ) : z*(2-z)=1-(z-1)^2 := by ring

theorem ratio_bound : (13:ℝ)/21 < 1 := by norm_num

theorem alternate_drop : (9/8:ℝ)^4 < 2 := by norm_num

theorem cutoff_linear (x : ℝ) (h : x ≤ 1) : 0 ≤ 1-x := sub_nonneg.mpr h

theorem clip_residual (c x : ℝ) : c - max (c-x) 0 ≤ x := by
  linarith [le_max_left (c-x) 0]

theorem tangent_spread (c r x n : ℝ) :
    c*(1+n*(x-r))=c+c*n*(x-r) := by ring

theorem tilted_power (x : ℝ) : (x-1)^2 = x^2 -(1+2*(x-1)) := by ring

theorem spectral_L2 (x y : ℝ) : x*y ≤ (x^2+y^2)/2 := by
  nlinarith [sq_nonneg (x-y)]

theorem swap_reparam (b y : ℝ) (hy : y ≠ 0) : b/y*y=b := by field_simp

theorem minuscule_shift (q y : ℝ) (hy : 0 < y) :
    y*(q/y)^2=q^2/y := by field_simp

theorem same_normalization (x a b t y : ℝ) :
    b*x*y*(1-t^2)-a*y=(b-a)*y+b*(x-1)*y-b*x*y*t^2 := by ring

#print axioms area_relation
#print axioms opposite_axis
#print axioms other_axis
#print axioms basis_check
#print axioms shift_cancel
#print axioms odd_basis
#print axioms reduced_slope
#print axioms gap_positive
#print axioms left_weight
#print axioms weights_sum
#print axioms linear_cancel
#print axioms first_cost
#print axioms second_cost
#print axioms both_weights
#print axioms gap_recover
#print axioms slope_cancel
#print axioms chord_upper
#print axioms large_threshold
#print axioms positive_margin
#print axioms bernoulli_linear
#print axioms ratio_bound
#print axioms alternate_drop
#print axioms cutoff_linear
#print axioms clip_residual
#print axioms tangent_spread
#print axioms tilted_power
#print axioms spectral_L2
#print axioms swap_reparam
#print axioms minuscule_shift
#print axioms same_normalization

end AllArc323
