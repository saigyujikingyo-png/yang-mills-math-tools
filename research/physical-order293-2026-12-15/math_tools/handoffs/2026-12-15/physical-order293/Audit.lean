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
namespace Order293
open Finset

/- S1, TW. The letters in these lemmas are real coordinates or costs.
   No distributional or infinite-dimensional premise is imported here. -/

theorem cross_square (x y z a b c : ℝ) :
    (y*c-z*b)^2+(z*a-x*c)^2+(x*b-y*a)^2 =
    (x^2+y^2+z^2)*(a^2+b^2+c^2)-(x*a+y*b+z*c)^2 := by ring

theorem cross_orthogonal (x y z a b c : ℝ) :
    x*(y*c-z*b)+y*(z*a-x*c)+z*(x*b-y*a) = 0 := by ring

theorem cross_determinant (x y z t a b c d : ℝ) :
    (x*a+y*c)*(z*b+t*d)-(x*b+y*d)*(z*a+t*c) = (x*t-y*z)*(a*d-b*c) := by ring

theorem midpoint (u v : ℝ) :
    ((u+v)/2)^2+((u-v)/2)^2=(u^2+v^2)/2 := by ring

theorem midpoint_dot (u v : ℝ) :
    (u+v)/2*((u-v)/2)=(u^2-v^2)/4 := by ring

theorem loss_comm (s t r : ℝ) :
    (1-(1-2*s*t*(1-r^2)))/2=s*t*(1-r^2) := by ring

theorem cross_axis (a b : ℝ) :
    1 - (4/3)*(3*a)*(3*b)=1-12*a*b := by ring

theorem one_step_character (x : ℝ) :
    (4*(1-3*x)-1)/3=1-4*x := by ring

theorem covariance (a b c : ℝ) :
    (a*b-c^2)+(a*b-c^2)+(a*b-c^2)=3*(a*b-c^2) := by ring

theorem gram_lower (x y z w : ℝ) (h : z^2 ≤ (x-w)*(y-w))
    (hx : w ≤ x) (hy : w ≤ y) (hw : 0 ≤ w) :
    w^2 ≤ x*y-z^2 := by
  nlinarith [mul_nonneg hw (sub_nonneg.mpr hx), mul_nonneg hw (sub_nonneg.mpr hy)]

theorem cs_product (x y p q : ℝ) :
    (x*y+p*q)^2+(x*q-p*y)^2=(x^2+p^2)*(y^2+q^2) := by ring

theorem ky_fan (a b r : ℝ) (h : a+b ≤ 1+r) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    a*b ≤ ((1+r)/2)^2 := by
  nlinarith [sq_nonneg (a-b), mul_nonneg (show 0 ≤ 1+r-a-b by linarith)
    (show 0 ≤ 1+r+a+b by linarith)]

theorem second_sv (a b p : ℝ) (hb : 0 ≤ b) (hp : 0 ≤ p) (hle : b ≤ a)
    (h : a*b ≤ p^2) : b ≤ p := by
  nlinarith [mul_nonneg hb (sub_nonneg.mpr hle)]

theorem casimir (i : ℝ) : i*(i+2)=(i+1)^2-1 := by ring

theorem speed (d H : ℝ) (hp : 0 < H) :
    4*d/(6*H)^2=d/(9*H^2) := by field_simp; ring

theorem band (u v w : ℝ) (hu : 0 ≤ u) (hv : 0 ≤ v)
    (h1 : u ≤ v) (h2 : u ≤ w) : u^2 ≤ v*w := by
  nlinarith [mul_le_mul h1 h2 hu hv]

theorem loss_pos (a v : ℝ) (h : 0 ≤ a) (hv : v^2 ≤ 1) :
    0 ≤ a*(1-v^2) := mul_nonneg h (sub_nonneg.mpr hv)

theorem tail_factor (u c : ℝ) :
    u*c ≤ max (u^2) (c^2) := by
  have h1 := le_max_left (u^2) (c^2)
  have h2 := le_max_right (u^2) (c^2)
  nlinarith [sq_nonneg (u-c)]

/- Walsh costs, Haar smoothing and a finite second-moment bound. -/
theorem walsh_eq (a : ℝ) : (1+a)/2+(1-a)/2=1 := by ring
theorem walsh_ne (a : ℝ) : (1+a)/2-(1-a)/2=a := by ring

theorem walsh_sq (a x y : ℝ) :
    x^2 + y^2+2*a*x*y=((1+a)/2)*(x+y)^2+((1-a)/2)*(x-y)^2 := by ring

theorem walsh_mass (a x : ℝ) (ha : a ≤ 1) :
    (1+a)/2 ≤ (1+a)/2+(1-a)/2*x^2 := by
  have h := mul_nonneg (sub_nonneg.mpr ha) (sq_nonneg x)
  linarith

theorem remove_diagonal (u v : ℝ) (h : v < 1) :
    v+(1-v)*((u-v)/(1-v))=u := by
  field_simp [ne_of_gt (sub_pos.mpr h)]
  ring

theorem pair_cost (a x : ℝ) (h : a ≤ 1) :
    (1+a)/2 ≤ x^2+(1-x)^2+2*x*(1-x)*a := by
  nlinarith [mul_nonneg (sub_nonneg.mpr h) (sq_nonneg (2*x-1))]

theorem codes_max (p q v : ℝ) (h1 : p ≤ v) (h2 : q ≤ v) :
    max p q ≤ v := max_le h1 h2

theorem sample_mean (n a b : ℝ) (h : 0 < n) :
    (n*a+n*(n-1)*b)/n^2=a/n+(1-1/n)*b := by field_simp

theorem heat_test (x y d : ℝ) (h : 2 ≤ x) (h' : x ≤ 1+y*d) :
    1 ≤ y*d := by linarith

theorem mode_cut (m n : ℝ) (hm : n*(n+1)*(2*n+1) ≥ 12*m) :
    2*m ≤ n*(n+1)*(2*n+1)/6 := by linarith

theorem fourier_band (n s : ℝ) (hn : 0 ≤ n) (hs : n+1 ≤ s) :
    2*(2*n)*(2*n+2) ≤ 8*s^2 := by nlinarith


/- Set increments and finite averages. -/
theorem unbiased (t : ℝ) : (1+t)/2-(1-t)/2=t := by ring

theorem rounding (t a : ℝ) :
    ((1+t)/2)*((1-t)*a)^2+((1-t)/2)*((-1-t)*a)^2=(1-t^2)*a^2 := by ring

theorem rounding_le (t a : ℝ) : (1-t^2)*a^2 ≤ a^2 := by
  nlinarith [sq_nonneg (t*a)]

theorem support_choice (v : ℝ) :
    max v (-v) = |v| := abs_eq_max_neg.symm

theorem two_expansion (x y : ℝ) :
    x^2/2+y^2/2+x*y=(x+y)^2/2 := by ring

theorem cascade (d a c e r : ℝ) (h : d ≤ a+c) (v : a ≤ e) (w : c ≤ r) :
    d ≤ e+r := h.trans (add_le_add v w)

theorem shift_bound (x y η : ℝ) (h : x-y ≤ η) (hu : 0 ≤ x+y)
    (he : 0 ≤ η) (hm : x+y ≤ 7) : x^2-y^2 ≤ 7*η := by
  nlinarith [mul_nonneg hu (sub_nonneg.mpr h), mul_nonneg he (sub_nonneg.mpr hm)]

theorem cone_cover (x r t π₀ : ℝ) (h : 0 ≤ t) (h₁ : x ≤ r+t)
    (h₂ : x ≤ (π₀:ℝ)) : x ≤ min r (π₀:ℝ) + t := by
  rcases le_total r (π₀:ℝ) with a | a
  · rwa [min_eq_left a]
  · rw [min_eq_right a]
    linarith

theorem net_sums {α : Type} (s : Finset α) (a : α → ℝ) (i : α) (h : i ∈ s) :
    a i ^ 2 ≤ ∑ j ∈ s, a j ^ 2 :=
  Finset.single_le_sum (f:=fun j => a j ^ 2) (fun j _ => sq_nonneg (a j)) h

theorem full_estimate {α : Type} (s : Finset α) (a b : α → ℝ)
    (h : ∀ i ∈ s, a i ≤ b i) :
    ∑ i ∈ s, a i ≤ ∑ i ∈ s, b i := Finset.sum_le_sum h

theorem variance_split (x y z : ℝ) :
    (x-z)^2=(x-y)^2+(y-z)^2+2*(x-y)*(y-z) := by ring

theorem empirical (n d h : ℝ) (hn : 1 ≤ n) (hd : 0 ≤ d) :
    (1-1/n)*d+h/n ≤ d+h/n := by
  have hx : 0 < n := by linarith
  nlinarith [show 0 ≤ (1/n)*d from mul_nonneg (by positivity) hd]

theorem trace_constant : (3:ℝ)*16^2/2=384 := by norm_num

theorem spectral_schur (a b c r : ℝ) (hb : 0 < b)
    (h : ∀ y : ℝ, r ≤ a-2*c*y+b*y^2) : r ≤ a-c^2/b := by
  have hm := h (c/b)
  convert hm using 1
  field_simp
  ring

theorem threshold_converse (x y z : ℝ) (hx : 0 < x) :
    (z/x ≤ y ↔ z ≤ x*y) := by rw [div_le_iff₀ hx, mul_comm y x]

theorem directed_charge (p q v t : ℝ) (h : v ≤ q+t) (k : p ≤ v) :
    p-q ≤ t := by linarith

theorem entropy_gap (s t u : ℝ) (h : u ≤ s+t) : u-s ≤ t := by linarith

theorem charge_chain (a b c d : ℝ) (h₁ : a ≤ b+c) (h₂ : c ≤ d) :
    a ≤ b+d := by linarith

theorem sign_error (d x u : ℝ) (hu : 0 < u) (hd : 2*u*(x-u) ≤ d) :
    x ≤ u+d/(2*u) := by
  rw [← sub_le_iff_le_add', le_div_iff₀ (by positivity : 0 < 2*u)]
  linarith

theorem single_direction (a b c : ℝ) (h : 0 < c)
    (hab : c*a ≤ b) : a ≤ b/c := by rw [le_div_iff₀ h]; linarith

theorem endpoint_lex (d u r : ℝ) (h₁ : 0 < d) (h₂ : r < u) :
    r*d < u*d := mul_lt_mul_of_pos_right h₂ h₁

theorem gap_variational (a t q : ℝ) (ha : 0 < a) :
    t*q-a*t^2 ≤ q^2/(4*a) := by
  rw [le_div_iff₀ (by positivity : 0 < 4*a)]
  nlinarith [sq_nonneg (q-2*a*t)]

theorem rate_cut (h m n : ℝ) (hm : 0 < m) (hh : h ≤ n) :
    h/m ≤ n/m := div_le_div_of_nonneg_right hh hm.le

theorem rounding_share (n d l b : ℝ) (hn : 0 < n) (hl : 0 < l)
    (hc : n*l*d ≤ n*l*b+n*384) :
    d-384/l ≤ b := by
  rw [sub_le_iff_le_add, ← sub_le_iff_le_add',le_div_iff₀ hl]
  apply le_of_mul_le_mul_left _ hn
  linarith

theorem two_price (x y r : ℝ) (h : x ≤ r) (v : y ≤ r) :
    (x+y)/2 ≤ r := by linarith

theorem freeze_cost (a b c : ℝ) (v : 0 < b) (w : a < c) :
    a/b < c/b := div_lt_div_of_pos_right w v

#print axioms cross_square
#print axioms cross_orthogonal
#print axioms cross_determinant
#print axioms midpoint
#print axioms midpoint_dot
#print axioms loss_comm
#print axioms cross_axis
#print axioms one_step_character
#print axioms covariance
#print axioms gram_lower
#print axioms cs_product
#print axioms ky_fan
#print axioms second_sv
#print axioms casimir
#print axioms speed
#print axioms band
#print axioms loss_pos
#print axioms tail_factor
#print axioms walsh_eq
#print axioms walsh_ne
#print axioms walsh_sq
#print axioms walsh_mass
#print axioms remove_diagonal
#print axioms pair_cost
#print axioms codes_max
#print axioms sample_mean
#print axioms heat_test
#print axioms mode_cut
#print axioms fourier_band
#print axioms unbiased
#print axioms rounding
#print axioms rounding_le
#print axioms support_choice
#print axioms two_expansion
#print axioms cascade
#print axioms shift_bound
#print axioms cone_cover
#print axioms net_sums
#print axioms full_estimate
#print axioms variance_split
#print axioms empirical
#print axioms trace_constant
#print axioms spectral_schur
#print axioms threshold_converse
#print axioms directed_charge
#print axioms entropy_gap
#print axioms charge_chain
#print axioms sign_error
#print axioms single_direction
#print axioms endpoint_lex
#print axioms gap_variational
#print axioms rate_cut
#print axioms rounding_share
#print axioms two_price
#print axioms freeze_cost

end Order293
