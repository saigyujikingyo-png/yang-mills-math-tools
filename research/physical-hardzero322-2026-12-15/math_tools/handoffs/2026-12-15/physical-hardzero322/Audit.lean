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
namespace HardZero322
open Real

theorem short_chord (y a mu : ℝ) : (mu/y - a)*y = mu-a*y ∨ y = 0 := by
  by_cases h : y = 0
  · exact Or.inr h
  · left; field_simp

theorem energy_scale (a w y : ℝ) : y*(w-a) = y*w - a*y := by ring

theorem support_cut (xi d : ℝ) (hx : xi < 3*d/4) : d-xi > d/4 := by
  linarith

theorem power_shift (a y w z j t : ℝ) :
    (1+z-t*j)*y*(w-a) = (1+z)*y*(w-a) - t*j*y*(w-a) := by ring

theorem common_count (h c v : ℝ) :
    (v-c) + (c-h) = v-h := by ring

theorem low_budget (b n U : ℝ) 
    (hu : U ≤ b*n/8) : U - b*n/4 ≤ -(b*n)/8 := by
  linarith

theorem tail_budget (b n U V : ℝ) (hu : U ≤ b*n/8)
    (hv : V ≤ b*n/16) : U+V-b*n/4 ≤ -(b*n)/16 := by linarith

theorem phase_shift (k q z : ℝ) : k*(q+z) = k*q+k*z := by ring

theorem cut_charges (m e r : ℝ) : m-e-r = m-(e+r) := by ring

theorem common_center (a b c x : ℝ) :
    x*a+x*b+x*c=x*(a+b+c) := by ring

theorem moment_sub (a b : ℝ) : a^2 - b^2 = (a-b)*(a+b) := by ring

theorem second_at_center (a b : ℝ) :
    (a+b)^2 - 2*a*(a+b)+a^2=b^2 := by ring

theorem one_root_control (s d : ℝ) (hs : 0 ≤ s) (hd : s ≤ d) :
    s^2 ≤ d*s := by nlinarith

theorem two_sided (x z e : ℝ) (h : |x-z| ≤ e) : z-e ≤ x ∧ x ≤ z+e := by
  rw [abs_le] at h
  constructor <;> linarith

theorem cutoff_lipschitz (p q e : ℝ) (he : 0 ≤ e) (hp : p ≤ q+e) :
    max p 0 ≤ max q 0 + e := by
  apply max_le
  · linarith [le_max_left q 0]
  · linarith [le_max_right q 0]

theorem hard_character (k u : ℝ) (hk : k = 0) : k*u=0 := by rw [hk, zero_mul]

theorem conjugate_mode (x u : ℝ) :
    (x-1)*u + (1-x)*u=0 := by ring

theorem residue_filter (s err q : ℝ) (hq : 0 ≤ q)
    (h : s ≤ err) : q*s ≤ q*err := by exact mul_le_mul_of_nonneg_left h hq

theorem fee_product (k q x e : ℝ) (hq : q ≤ k)
    (hx : 0 ≤ x) (he : k*x ≤ e) : q*x ≤ e := by
  exact (mul_le_mul_of_nonneg_right hq hx).trans he

theorem residue_min (p q e : ℝ) (h : |q*p-1| ≤ e) : 1-e ≤ q*p := by
  rw [abs_le] at h
  linarith

theorem residue_max (p q e : ℝ) (h : |q*p-1| ≤ e) : q*p ≤ 1+e := by
  rw [abs_le] at h
  linarith

theorem positive_total (m e : ℝ) (hm : e < m) : 0 < m-e := sub_pos.mpr hm

theorem spectral_gap (x y c : ℝ) (h : c ≤ x-y) : y ≤ x-c := by linarith

theorem residual_tilt (b n gamma v : ℝ)
    (hv : v ≤ b*n/12) (hg : gamma ≤ b*n/12) : v+gamma-b*n/4 ≤ -b*n/12 := by
  linarith

theorem quadratic_mask (x : ℝ) (hx : 0 ≤ x) (hu : x ≤ 1) :
    x^2 ≤ x := by nlinarith

theorem shifted_square (x y : ℝ) : (x-y)^2 ≤ 2*(x^2+y^2) := by
  nlinarith [sq_nonneg (x+y)]

theorem positive_pair (a b : ℝ) : a*b ≤ (a^2+b^2)/2 := by
  nlinarith [sq_nonneg (a-b)]

theorem moment_count (p q : ℝ) (hp : 0 ≤ p) (hq : 0 ≤ q) :
    (p+q)^2 ≥ p^2 + q^2 := by nlinarith

#print axioms short_chord
#print axioms energy_scale
#print axioms support_cut
#print axioms power_shift
#print axioms common_count
#print axioms low_budget
#print axioms tail_budget
#print axioms phase_shift
#print axioms cut_charges
#print axioms common_center
#print axioms moment_sub
#print axioms second_at_center
#print axioms one_root_control
#print axioms two_sided
#print axioms cutoff_lipschitz
#print axioms hard_character
#print axioms conjugate_mode
#print axioms residue_filter
#print axioms fee_product
#print axioms residue_min
#print axioms residue_max
#print axioms positive_total
#print axioms spectral_gap
#print axioms residual_tilt
#print axioms quadratic_mask
#print axioms shifted_square
#print axioms positive_pair
#print axioms moment_count

end HardZero322
