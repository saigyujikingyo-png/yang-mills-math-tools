import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic

/- Scalar checks only. The positive-operator and conditioning arguments are in the text. -/
noncomputable section
namespace Window189

theorem posterior_dom (x : ℝ) (hx : -1 ≤ x) (hy : x ≤ 1) :
    x^2 ≤ 1 := by nlinarith [mul_nonneg (sub_nonneg.mpr hy) (sub_nonneg.mpr hx)]

theorem marginal (x t : ℝ) (h : t= x ∨ t= -x) (ht : 0 ≤ t) (hu : t ≤ 1) :
    x^2 ≤ t := by
  rcases h with a|a <;> subst t <;> nlinarith

theorem loss (l q s r : ℝ) (h : l = q-s) (u : r ≤ s) : l ≤ q-r := by linarith

theorem variance_with_cap (x c q r e : ℝ) (hq : q ≥ x^2)
    (hs : r ≤ e) (hc : c=q-r) :
    c ≥ x^2-e := by linarith

theorem window_count (k d m s : ℝ) (h' : k ≤ 2*m)
    (hm : 0≤s) (hl : s*m ≤ d) : k*s ≤ 2*d := by
  nlinarith [mul_le_mul_of_nonneg_right h' hm]

theorem weighted_trace (L x y : ℝ) (h : x ≤ 4) (g : y ≤ 4) (hL : L=x+y) :
    L ≤ 8 := by linarith

theorem common_root (d q m t x y z : ℝ) (hq : d^2 ≤ q)
    (hl : q ≤ m+t+x+y) (ht : t ≤ d^2/4)
    (hu : x+y ≤ d^2/4+z) : d^2/2-z ≤ m := by linarith

theorem common_shift (x e c m : ℝ) (he : e=x/32) (hm : x/2-2*e-c ≤ m) :
    7*x/16-c ≤ m := by linarith

theorem loss_factor (d j k s loss vol : ℝ) (hs : 0 ≤ s)
    (hv : d^2 ≤ 8*vol)
    (hl : k*d^2*loss ≤ 32*(j+1)^2*s) :
    k*d^4*loss ≤ 256*(j+1)^2*s*vol := by
  have h₁ := mul_le_mul_of_nonneg_left hl (sq_nonneg d)
  have h₂ := mul_le_mul_of_nonneg_left hv (show 0 ≤ 32*(j+1)^2*s by positivity)
  linarith

theorem single_factor (d k s loss vol : ℝ) (hs : 0 ≤ s)
    (hv : d^2 ≤ 8*vol)
    (hl : k*d^2*loss ≤ 16*s) :
    k*d^4*loss ≤ 128*s*vol := by
  have h₁ := mul_le_mul_of_nonneg_left hl (sq_nonneg d)
  have h₂ := mul_le_mul_of_nonneg_left hv (show 0 ≤ 16*s by positivity)
  linarith

theorem two_roots (x y : ℝ) : (x+y)^2 ≤ 2*(x^2+y^2) := by
  nlinarith [sq_nonneg (x-y)]

theorem elimination (p q a b t : ℝ) :
    (p+q)*(p*(a-t)^2+q*(b-t)^2) - p*q*(a-b)^2 = (p*(a-t)+q*(b-t))^2 := by
  ring

theorem elimination_nonneg (p q a b t : ℝ) :
    p*q*(a-b)^2 ≤ (p+q)*(p*(a-t)^2+q*(b-t)^2) := by
  nlinarith only [elimination p q a b t, sq_nonneg (p*(a-t)+q*(b-t))]

theorem hit (m p : ℝ) (h : 2*m ≤ m+4*p) : m/4 ≤ p := by linarith

theorem fail (m p l : ℝ) (hp : 0 < l)
    (h : 32*l*p ≤ 4*l*m) : p ≤ m/8 := by
  have : 0 ≤ (m-8*p) := by
    by_contra! u
    nlinarith [mul_neg_of_pos_of_neg hp u]
  linarith

theorem two_counts (x y m : ℝ) (hx : m/4 ≤ x) (hy : y ≤ m/8) :
    m/8 ≤ x-y := by linarith

theorem outer_probability (d v l k s : ℝ) (hv : d^2 ≤ 8*v)
    (hvp : 0≤v) (h0 : 0≤s) (h1 : k*d^2*l ≤ 16*s) :
    32*l*k*d^6 ≤ 32768*s*v^2 := by
  have h2 : (d^2)^2 ≤ (8*v)^2 := by
    nlinarith [mul_le_mul_of_nonneg_left hv (sq_nonneg d),
        mul_le_mul_of_nonneg_right hv (show 0 ≤ 8*v by positivity)]
  have e := mul_le_mul_of_nonneg_left h1 (show 0 ≤ 32*(d^2)^2 by positivity)
  have f := mul_le_mul_of_nonneg_left h2 (show 0 ≤ 512*s by positivity)
  linarith

theorem error_budget (s t u d : ℝ) (h : t ≥ (1-2*s)^2)
    (q : u ≤ 8*s+2*d) : 1-t+u ≤ 12*s+2*d := by nlinarith [sq_nonneg s]

theorem two_caps (s e x y a b : ℝ) (hx : x ≤ 12*s+2*a)
    (hy : y ≤ 12*s+2*b) (h : a+b ≤ 2*e) : x+y ≤ 24*s+4*e := by linarith

theorem test_risk (x y : ℝ) (hp : 0 ≤ x) (hq : 0 ≤ y) :
    min x y ^ 2 ≤ x*y := by
  rcases le_total x y with h|h
  · rw [min_eq_left h]; nlinarith
  · rw [min_eq_right h]; nlinarith

theorem parity_floor (k r : ℝ) (h : 2*k*(1-r) = 1) :
    k*(1-r^2) = (1+r)/2 := by
  linear_combination (1+r)/2*h

#print axioms posterior_dom
#print axioms marginal
#print axioms loss
#print axioms variance_with_cap
#print axioms window_count
#print axioms weighted_trace
#print axioms common_root
#print axioms common_shift
#print axioms loss_factor
#print axioms single_factor
#print axioms two_roots
#print axioms elimination
#print axioms elimination_nonneg
#print axioms hit
#print axioms fail
#print axioms two_counts
#print axioms outer_probability
#print axioms error_budget
#print axioms two_caps
#print axioms test_risk
#print axioms parity_floor

end Window189
