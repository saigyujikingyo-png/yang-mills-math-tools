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
namespace Rootmarks308
open Real

theorem arc_area (q a h : ℝ) :
    (a-h)*(q*a) - (a-2*h)*(q*(a-h)) = 2*q*h*(a-h) := by ring

theorem shear_shift (q a h : ℝ) :
    -(q*(a-h)) + q*(a-2*h) = -(q*h) := by ring

theorem shear_loss (q a h : ℝ) :
    q*a - q*(-(a-2*h)) = 2*(q*(a-h)) := by ring

theorem symmetric_step (s a : ℝ) :
    s*a - a^2/4 = s^2 - (s-a/2)^2 := by ring

theorem fan_scalar (x y : ℝ) :
    2*(1-x) - (1-(x^2+y^2)) = (1-x)^2+y^2 := by ring

theorem fan_compress {r h f z : ℝ}
    (a : h + z ≤ 2 * f) (hz : 0 ≤ z) (hr : r ≤ h) : r ≤ 2*f := by linarith

theorem fan_rank {r b k c : ℝ} (hb : 0 < b) (hc : 0 < c)
    (hm : (r-k)*(c*b) ≤ 2*r*b) : (1-2/c)*r ≤ k := by
  have h : (r-k)*c ≤ 2*r := by
    apply le_of_mul_le_mul_right _ hb
    linarith
  field_simp
  linarith

theorem fan_four {r b k : ℝ} (hb : 0 < b)
    (hm : (r-k)*(4*b) ≤ 2*r*b) : r/2 ≤ k := by
  have h := fan_rank hb (show (0:ℝ)<4 by norm_num) hm
  linarith

theorem tail_cancellation (x : ℝ) : 2*(1-x)-x = -(3*x-2) := by ring

theorem critical_renyi {x : ℝ} (hx : 2/3 < x) :
    2*(1-x)-x < 0 := by linarith

theorem critical_layer (v : ℝ) (hv : 0 < v) :
    (v^2)^3 * (1/v^3)^2 = 1 := by field_simp

theorem tail_budget {t d : ℝ} (hd : 0 ≤ d) (h : d ≤ t) :
    d^2 ≤ t*d := by nlinarith

theorem exponential_filter (z : ℝ) :
    z^4*(1-z^2)^2 = z^2*(1+z)^2*(z^2*(1-z)^2) := by ring

theorem grid_count {t r : ℝ} (ht : 1 ≤ t) (hr : 1 ≤ r) :
    (4*r*t^2+1)*(2*Real.sqrt (2*r*t)+1)^2 ≤ 90*r^2*t^3 := by
  have hy : 1 ≤ 2*r*t := by nlinarith
  have hs : 1 ≤ Real.sqrt (2*r*t) := by
    apply (Real.le_sqrt (by norm_num) (by linarith)).2
    linarith
  have hz := Real.sq_sqrt (show 0 ≤ 2*r*t by linarith)
  have hrt : 1 ≤ r*t^2 := by
    have : 1 ≤ t^2 := by nlinarith
    nlinarith
  have h : (2*Real.sqrt (2*r*t)+1)^2 ≤ 18*r*t := by nlinarith
  calc
    _ ≤ (5*r*t^2)*(18*r*t) := by
      apply mul_le_mul _ h (by positivity) (by positivity)
      linarith
    _ = _ := by ring

theorem box_mass {p c a n : ℝ} (h : p ≤ n*a) (l : c ≤ p)
    (ha : 0 < a) : c/a ≤ n := (div_le_iff₀ ha).2 (le_trans l h)

theorem window_tilt (s t l b r g : ℝ) (ht : t ≠ 0) :
    l + b*l*s/t + g*s^2/t + (1-s/t)*(b*l+g*r/4)
       = (1+b)*l + g*r/4 + (g/t)*s*(s-r/4) := by field_simp; ring

theorem tilt_guard {s r g : ℝ} (h : 0 ≤ r) (h' : r ≤ s) (hg : 0 ≤ g) :
    0 ≤ g*s*(s-r/4) := by
  have hs : 0 ≤ s := by linarith
  exact mul_nonneg (by positivity) (by linarith)

theorem angle_tail {c k t : ℝ} (hk : 0 < k) (h : k*t ≤ c) :
    t ≤ c/k := by exact (le_div_iff₀ hk).2 (by linarith)

theorem chirp_center {v w : ℝ} (hv : 0 ≤ v) (hw : 0 ≤ w) :
    2 * Real.sqrt (v*w) ≤ v+w := by
  have hr := Real.sq_sqrt (show 0 ≤ v*w by positivity)
  have hs := Real.sqrt_nonneg (v*w)
  nlinarith [sq_nonneg (v-w)]

theorem tilt_deep (s t l b g : ℝ) :
    (l+(b*l+g*s/2)*s/t) - (l + b*l*s/t + g*s^2/t)
      = -(g*s^2/t)/2 := by ring

theorem mixed_gram {a b c d : ℝ} (h : a+b ≤ c) (k : 2*d ≤ b) :
    a+2*d ≤ c := by linarith

theorem budget_shift (p q : ℝ) (hp : 0 < p) (hq : 0 < q) :
    Real.log (p * q^3) = Real.log p + 3 * Real.log q := by
  rw [Real.log_mul hp.ne' (by positivity), Real.log_pow]
  norm_num

theorem powers_entropy (a : ℝ) (ha : 0 < a) (h : a < 1) :
    Real.log a ≤ 0 := Real.log_nonpos ha.le h.le

theorem split_layers {a c d : ℝ} (h : 0 < a) (h' : d ≤ c/a) :
    d*a ≤ c := (le_div_iff₀ h).mp h'

theorem cutoff_gain {a : ℝ} (ha : 0 < a) :
    3*(a/20) < a/2 := by linarith

theorem deep_count {c r : ℝ} (hr : 0 ≤ r) (h : c ≤ 2*r) :
    5*r ≤ 8*r - c := by linarith

#print axioms arc_area
#print axioms shear_shift
#print axioms shear_loss
#print axioms symmetric_step
#print axioms fan_scalar
#print axioms fan_compress
#print axioms fan_rank
#print axioms fan_four
#print axioms tail_cancellation
#print axioms critical_renyi
#print axioms critical_layer
#print axioms tail_budget
#print axioms exponential_filter
#print axioms grid_count
#print axioms box_mass
#print axioms window_tilt
#print axioms tilt_guard
#print axioms angle_tail
#print axioms chirp_center
#print axioms tilt_deep
#print axioms mixed_gram
#print axioms budget_shift
#print axioms powers_entropy
#print axioms split_layers
#print axioms cutoff_gain
#print axioms deep_count

end Rootmarks308
