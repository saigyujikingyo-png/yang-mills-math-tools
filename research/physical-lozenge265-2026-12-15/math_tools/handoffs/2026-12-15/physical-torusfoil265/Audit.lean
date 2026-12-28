import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/- Only finite identities and conditional inequalities. The analytical
   and lattice arguments and the derivation of the enclosures are in the text. -/
noncomputable section
namespace TorusFoil265

variable {a b c d e f g h j k l m n p q r s t u v w x y z : ℝ}

theorem recover_pair (hw : w=p-q) (hz : z=(p+q)/2) :
    z+w/2=p ∧ z-w/2=q := by constructor <;> linarith

theorem same_lift (h : p-q=x-y) : p-x=q-y := by linarith

theorem polarized : (p-q)*((p+q)/2)=(p^2-q^2)/2 := by ring

theorem skew_lift (h : a+b=c) : a-c = -b := by linarith

theorem area_triangles :
    (a*d-b*c)+(c*f-d*e)+(e*h-f*g)+(g*b-h*a) =
      ((c-a)*(f-b)-(d-b)*(e-a))-((g-a)*(f-b)-(h-b)*(e-a)) := by
  ring

theorem edge_translation :
    (a+x)*(d+y)-(b+y)*(c+x) =
      a*d-b*c + x*(d-b)-y*(c-a) := by ring

theorem period_cancel (h1 : a=b+c) (h2 : d = -c) : a+d=b := by linarith

theorem seam_lift (hs : y=x+k) :
    m*k*w+(l+m*w)*x=(l+m*w)*y-l*k := by
  rw [hs]
  ring

theorem wrong_sign (hs : y=x+k) :
    m*k*w-(l+m*w)*x=-((l+m*w)*y)+l*k+2*m*k*w := by
  rw [hs]
  ring

theorem wrong_quarter : (2:ℝ)*(1/4)=1/2 := by norm_num

theorem center_mass (hx : x+y=0) :
    (x+t)^2+(y+t)^2=x^2+y^2+2*t^2 := by
  linear_combination 2*t*hx

theorem oscillator (h : c^2-s^2=1) (hx : 0<c+s) :
    c-1/(c+s)=s := by
  field_simp
  linarith

theorem dispersion :
    (1+2*x^2)^2-1 = 4*x^2*(1+x^2) := by ring

theorem pair_mass : (l+w/2)^2+(l-w/2)^2=2*l^2+w^2/2 := by ring

theorem integer_momentum (hs : b*w=0) :
    (l+m*b+w/2)^2-(l+m*b-w/2)^2 = 2*l*w := by
  linear_combination 2*m*hs

theorem casimir_left (hj : 0≤j) (h : 2*j≤n) : n*j/2 ≤ j*(n-j) := by
  nlinarith [mul_le_mul_of_nonneg_left h hj]

theorem casimir_right (hj : j≤n) (h : n≤2*j) : n*(n-j)/2 ≤ j*(n-j) := by
  nlinarith [mul_le_mul_of_nonneg_left h (sub_nonneg.mpr hj)]

theorem thermal_weight (hx : 0≤x) (hp : 0≤p) (hp' : p≤1) :
    x*p*(x*p-1)^2 ≤ x*p*(x+1)^2 := by
  have h0 : 0 ≤ x*p := by positivity
  have h1 : x*p ≤ x := by nlinarith
  apply mul_le_mul_of_nonneg_left _ h0
  nlinarith [mul_le_mul_of_nonneg_left h1 h0, mul_le_mul_of_nonneg_left h1 hx]

theorem positive_factor_lower (ht : 0≤t) (hx : x≤1) :
    (1-t)^2 ≤ 1-2*t*x+t^2 := by nlinarith

theorem positive_factor_upper (ht : 0≤t) (hx : -1≤x) :
    1-2*t*x+t^2 ≤ (1+t)^2 := by nlinarith

theorem strict_mother (ha : 0<a) (hb : 0<b) (h : a*b≤c) : 0<c :=
  lt_of_lt_of_le (mul_pos ha hb) h

theorem diagonal_base (h : m*a-r*b=1) (h1 : d-z=m*g) (h2 : l=r*g) :
    a*(d-z)-b*l=g := by linear_combination g*h + a*h1 - b*h2

theorem diagonal_period (h1 : d-z=m*g) (h2 : l=r*g) :
    r*(d-z)-m*l=0 ∧ r*(d+z)+m*l=2*r*d := by
  constructor
  · linear_combination r*h1-m*h2
  · linear_combination -r*h1+m*h2

theorem diagonal_area (h : l=r*g) : g*(2*r*d)=2*d*l := by
  linear_combination -2*d*h

theorem rank_weight (hd : 0<d) : d^2*(1/d)^2 = 1 := by
  field_simp

theorem schmidt_tail (h0 : 0≤r) (hn : 0<n) (hd : n≤d) :
    r/d ≤ r/n := by
  exact div_le_div_of_nonneg_left h0 hn hd

theorem finite_loss {ι : Type*} (s : Finset ι) (a b : ι → ℝ)
    (h : ∀ i ∈ s, a i ≤ c*b i) :
    ∑ i ∈ s, a i ≤ c * ∑ i ∈ s, b i := by
  rw [Finset.mul_sum]
  exact Finset.sum_le_sum h

theorem whitened_lower (hk : 0≤k) (hc : 0<c) (h : d≤x+k*y) (h' : c*y≤x) :
    d≤(1+k/c)*x := by
  have hh : k*y≤k*x/c := (le_div_iff₀ hc).mpr (by
    nlinarith [mul_le_mul_of_nonneg_left h' hk])
  rw [add_mul, one_mul, div_mul_eq_mul_div]
  linarith

theorem overlap_product (hu : u≤1) (hv : v≤1) :
    1-u*v≤(1-u)+(1-v) := by nlinarith [mul_nonneg (sub_nonneg.mpr hu) (sub_nonneg.mpr hv)]

theorem overlap_square (hx : 0≤x) : 1-x ≤ (1-x/4)^2 := by
  nlinarith [sq_nonneg x]

theorem leakage (h : a=b) (h' : x^2=a-b) : x=0 := by nlinarith

theorem agree_projection (h : a=b) (hp : 0<p) (hx : p*x≤a-b)
    (hn : 0≤x) : x=0 := by
  by_contra he
  have : 0<x := lt_of_le_of_ne hn (Ne.symm he)
  nlinarith [mul_pos hp this]

theorem theta_product (ha : (559 / 1000 : ℝ) ≤ a) (hb : b ≤ -574 / 1000) :
    a^3*b < -1/10 := by
  have h0 : 0≤a := by linarith
  have h1 : (559 / 1000 : ℝ)^3 ≤ a^3 := pow_le_pow_left₀ (by norm_num) ha 3
  have h2 := mul_le_mul_of_nonneg_left hb (show 0≤a^3 by positivity)
  linarith

theorem geometric_tail (ht : 0<t) (hs : t<2/(10:ℝ)^35) :
    16*(12:ℝ)^24*t/(1-4*t) < 3/(10:ℝ)^8 := by
  have hd : 0<1-4*t := by linarith
  rw [div_lt_iff₀ hd]
  linarith

theorem negative_total (ht : 0<t) (hw : w < -1/10)
    (hx : x-2*t*w ≤ 3/(10:ℝ)^8*t) : x<0 := by
  linarith [mul_lt_mul_of_pos_left hw ht]

theorem thermal_sign (hh : 0<h) (hs : x<0) : h*x<0 :=
  mul_neg_of_pos_of_neg hh hs

theorem tail_positive (hr : b<a) (hf : a-b≤x) : 0<x := by linarith


#print axioms recover_pair
#print axioms same_lift
#print axioms polarized
#print axioms skew_lift
#print axioms area_triangles
#print axioms edge_translation
#print axioms period_cancel
#print axioms seam_lift
#print axioms wrong_sign
#print axioms wrong_quarter
#print axioms center_mass
#print axioms oscillator
#print axioms dispersion
#print axioms pair_mass
#print axioms integer_momentum
#print axioms casimir_left
#print axioms casimir_right
#print axioms thermal_weight
#print axioms positive_factor_lower
#print axioms positive_factor_upper
#print axioms strict_mother
#print axioms diagonal_base
#print axioms diagonal_period
#print axioms diagonal_area
#print axioms rank_weight
#print axioms schmidt_tail
#print axioms finite_loss
#print axioms whitened_lower
#print axioms overlap_product
#print axioms overlap_square
#print axioms leakage
#print axioms agree_projection
#print axioms theta_product
#print axioms geometric_tail
#print axioms negative_total
#print axioms thermal_sign
#print axioms tail_positive

end TorusFoil265
