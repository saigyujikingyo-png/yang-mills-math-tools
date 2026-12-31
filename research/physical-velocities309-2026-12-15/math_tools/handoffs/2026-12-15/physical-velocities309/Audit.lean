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
namespace Velocities309
open Real

/- Common scalar checks, excluding heat estimates and limit interchanges. -/

theorem nearest_node {n i j : ℝ} (hi : 0 < i) (hj : 0 < j)
    (hn : 0 < n) (ha : i ≤ n) (hb : j ≤ n) :
    1 / n^2 ≤ 1 / (i*j) := by
  apply one_div_le_one_div_of_le (by positivity)
  rw [sq]
  exact mul_le_mul ha hb hj.le hn.le

theorem small_end {n q p : ℝ} (hq : 0 < q) (hp : 0 < p)
    (hs : n ≤ p+q) (h : p ≤ q) :
    n/(p*q) ≤ 2/p := by
  field_simp
  linarith

theorem segment_tally (u w q t : ℝ) (hq : 0 < q) (ht : 0 < t)
    (hu : u ≤ 2*(1+4*q^2*(w + 4/q)/t)) :
    u*(2/q) ≤ 4/q + 16*q*w/t + 64/t := by
  calc
    _ ≤ 2*(1+4*q^2*(w + 4/q)/t)*(2/q) :=
      mul_le_mul_of_nonneg_right hu (by positivity)
    _ = _ := by field_simp; ring

theorem intervals_left {l r n a t : ℝ}
    (ha : 0 < a) (ht : 0 < t) (he : r ≤ l/2)
    (hc : l ≤ r + (n+1)*(2/(a*t))) :
    a*t*l/4-1 ≤ n := by
  have hh : l/2 ≤ (n+1)*(2/(a*t)) := by linarith
  field_simp at hh
  linarith

theorem endpoint_shift {s d : ℝ} (h : s ≤ d/2) :
    max (d-s) (d/2) = d-s := max_eq_left (by linarith)

theorem seam_outer {s d : ℝ} (h : d/2 ≤ s) :
    max (d-s) (d/2) = d/2 := max_eq_right (by linarith)

theorem square_replacement {t a c : ℝ}
    (ht : 0 ≤ t) (hc : -1 ≤ c) (hb : c ≤ 1) :
    a + t*c ≤ a+t ∧ a+t ≤ a+t*c+2*t := by constructor <;> nlinarith

theorem critical_offset (d g t x : ℝ) (hg : 0 < g)
    (h : x=d-2*g*t/Real.pi) :
    Real.pi * (d-x) / (2*g) = t := by
  rw [h]
  field_simp
  ring

theorem exponent_cancel (g z s d : ℝ) (hg : 0 < g)
    (hd : d = s - 2*g*z/Real.pi) :
    z - Real.pi*(s-d)/(2*g)=0 := by
  rw [critical_offset s g z d hg hd]
  ring

theorem window_shift (j r d : ℝ) (hj : 1 ≤ j) (hr : 0 ≤ r) :
    r+(j-1)*d ≤ j*(d+r)-d := by nlinarith

theorem doubled_threshold (a v : ℝ) (hv : v < a^2) :
     2*v/2 < a^2 := by linarith

theorem single_threshold (a v : ℝ) (hv : v < a^2/2) :
     2*v < a^2 := by linarith

theorem tail_upper {b t x : ℝ} (hb : 0 ≤ b)
    (hx : x ≤ t) : x*b ≤ t*b := mul_le_mul_of_nonneg_right hx hb

theorem trig_bound {b u w c : ℝ} (hb : 0 < b)
    (h : b * u ≤ b * w+c) : u ≤ w+c/b := by
  field_simp
  linarith

theorem rare_test {u v c d t : ℝ}
    (hd : 0 < d) (ht : d ≤ t) (hv : c ≤ v) (hu : c ≤ u)
    (he : t*u+(1-t)*v ≤ c+d) (hl : t ≤ 1) : u ≤ c + 1 := by
  have hm : 0 ≤ (1-t)*(v-c) := mul_nonneg (by linarith) (by linarith)
  by_contra! hf
  have ht' := mul_pos hd (sub_pos.mpr hf)
  nlinarith [mul_nonneg (sub_nonneg.mpr ht) (sub_nonneg.mpr hu)]

theorem variance_two (p x y : ℝ) :
    p*x^2+(1-p)*y^2-(p*x+(1-p)*y)^2 = p*(1-p)*(x-y)^2 := by ring

theorem independent_second (p x y q z w : ℝ) :
    p*q*(x+z)^2+(1-p)*q*(y+z)^2+
    p*(1-q)*(x+w)^2+(1-p)*(1-q)*(y+w)^2 =
    (p*x+(1-p)*y+q*z+(1-q)*w)^2+
    p*(1-p)*(x-y)^2+q*(1-q)*(z-w)^2 := by ring

theorem extra_variance {m s r d c : ℝ}
    (h : c ≤ s) (hs : s+r+m^2 ≤ 2*d) :
    (c+r+m^2)/2 ≤ d := by linarith

theorem conditional_centres {x y c u v b p : ℝ}
    (hp : 0 ≤ p) (hq : p ≤ 1)
    (hx : c+x^2 ≤ u) (hy : c+y^2 ≤ v)
    (ht : p*u+(1-p)*v ≤ 2*b) :
    c+p*x^2+(1-p)*y^2 ≤ 2*b := by
  nlinarith [mul_nonneg hp (sub_nonneg.mpr hx),
     mul_nonneg (sub_nonneg.mpr hq) (sub_nonneg.mpr hy)]

theorem modal_mass (p q h a : ℝ)
    (hq : 0 < q) (hp : p ≤ a) (h1 : q*a-1 ≤ h) :
    p ≤ (1+h)/q := by
  apply (le_div_iff₀ hq).mpr
  nlinarith

theorem modulo_contraction (a b x y : ℝ) (hy : 0 ≤ y) :
    |a*(x-y)| ≤ |a*x-b*y|+|b-a| *y := by
  calc
    _ = |(a*x-b*y)+(b-a)*y| := by congr 1; ring
    _ ≤ |a*x-b*y|+|(b-a)*y| := abs_add_le _ _
    _ = _ := by rw [abs_mul, abs_of_nonneg hy]

theorem list_mass {h b r n d : ℝ}
    (hn : 0 ≤ n) (ha : b ≤ h*r) (hc : n*b ≤ d)
    : n*b ≤ min d (n*h*r) := by
  apply le_min
  · exact hc
  · nlinarith

theorem compensation (a w k v : ℝ) (hv : 0 < v) (hk : 0 < k)
    (h : a ≤ k*w/v) : a*v/k ≤ w := by
  have h0 := (le_div_iff₀ hv).mp h
  exact (div_le_iff₀ hk).mpr (by linarith)

theorem slant_transform (x y a b m p : ℝ)
    (h : a*b-m*p=1) : -m*(x*p)+a*(b*x)=x ∧ -b*(x*p)+p*(b*x)=0 ∧ a*y=y*a := by
  refine ⟨?_, by ring, by ring⟩
  linear_combination x*h

theorem shifted_window (g c e x d : ℝ) (he : 0 < e) (hx : x ≤ 1)
    (hd : d=1-x) (hg : g ≤ c*e/2) (hl : e ≤ d) (hc : 0 ≤ c) :
    0 ≤ c*d^2 - g*d := by
  nlinarith [mul_nonneg hc (sub_nonneg.mpr hl),
    mul_nonneg (show 0 ≤ d by linarith) (show 0 ≤ c*d-g by nlinarith)]

theorem residual_count {p m z c : ℝ}
    (hp : p ≤ m*z) (hc : c ≤ p) (hz : 0 < z) : c/z ≤ m :=
  (div_le_iff₀ hz).mpr (by linarith)

#print axioms nearest_node
#print axioms small_end
#print axioms segment_tally
#print axioms intervals_left
#print axioms endpoint_shift
#print axioms seam_outer
#print axioms square_replacement
#print axioms critical_offset
#print axioms exponent_cancel
#print axioms window_shift
#print axioms doubled_threshold
#print axioms single_threshold
#print axioms tail_upper
#print axioms trig_bound
#print axioms rare_test
#print axioms variance_two
#print axioms independent_second
#print axioms extra_variance
#print axioms conditional_centres
#print axioms modal_mass
#print axioms modulo_contraction
#print axioms list_mass
#print axioms compensation
#print axioms slant_transform
#print axioms shifted_window
#print axioms residual_count

end Velocities309
