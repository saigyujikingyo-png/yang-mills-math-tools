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
namespace Hinge244

/- No model of the Wilson integrals in this file. -/


theorem first_union (x y z l g v : ℝ) (h : x - 2*y - 2*z - l ≤ 17*v)
    (a : y ≤ g) (b : z ≤ g) : x ≤ 4*g + l + 17*v := by linarith

theorem powers : (2:ℚ) + 1 + 7 + 7 = 17 := by norm_num

theorem two_bases (p p' u v a : ℝ)
    (h : p^2 ≤ p') (g : p' ≤ u + v) (k : u + v ≤ a^2) (ha : 0 ≤ a) : p ≤ a := by
  nlinarith

theorem change_law (p q e v c : ℝ) (hc : 0 ≤ c)
    (h : p ≤ e + 2*(1+c)*v + c*q) (hq : q ≤ e) :
    p ≤ (1+c)*(e+2*v) := by nlinarith

theorem rearrange (m d far pair extra : ℝ) (h : d + far = pair + m + extra) :
    m - d = far - pair - extra := by linarith

theorem shield (m d far pair extra k v : ℝ) (h : d + far = pair + m + extra)
    (a : -v ≤ pair) (b : -v ≤ extra) (c : far ≤ k+2*v) : m ≤ d + k+4*v := by
  linarith

theorem budget : (1:ℚ)/4 + 1/4 + 1/2 = 1 := by norm_num

theorem two_tails (u v t : ℝ) :
    4 * u * v * t^2 ≤ u^4 + v^4 + 2*t^4 := by
  nlinarith [sq_nonneg (u^2-v^2), sq_nonneg (u*v-t^2)]

theorem order_swap (d1 d2 j b w : ℝ) (a : w = b + d1) (e : w = j + d2) :
    d1 - d2 = j - b := by linarith

theorem triangle (x y z b r c val : ℝ) (a : x - z = r - b) (h : val = r + y + c) :
    val = x + y - z + c + b := by linarith

theorem three_hole (x y z b c val left right : ℝ)
    (h : val = x + y - z + c + b) (l : left = x+c) (r : right = y+c) :
    left + right - val = c+z-b := by linarith

theorem joint_not_low (x y z b c val t k v : ℝ)
    (h : val = x + y - z + c + b) (cz : -v ≤ z) (cc : -v ≤ c)
    (hb : b ≤ k + 2*v) (hx : x+c ≤ t) (hy : y+c ≤ t) :
    val ≤ 2*t + k + 4*v := by linarith

theorem low_margin (p a b both : ℝ) (ha : a = b) (h : a+b ≤ p + both) :
    a ≤ (p+both)/2 := by linarith

theorem smaller_pocket (d d' e z b x y c val : ℝ)
    (h : d = d'+e) (k : d' = y+c) (j : val = x+y-z+c+b) :
    x = val-d+e+z-b := by linarith

theorem inside_cost (x val d e z b v k t r : ℝ)
    (h : x = val - d + e + z - b) (ha : b ≤ k+2*v)
    (hb : -v ≤ e) (hc : -v ≤ z) (hd : d ≤ t) (he : x ≤ r) :
    val ≤ t+r+k+4*v := by linarith

theorem extra_cost (d y c e v q : ℝ) (h : d = y+c+e)
    (a : d ≤ q) (b : -v ≤ y) (f : -v ≤ e) : c ≤ q+2*v := by linarith

theorem orientation_expansion (x y s t u a b c d : ℝ)
    (h : x + s = a + c) (g : y+t = b+d) (i : u = c+d) :
    x+y+s+t-u = a+b := by linarith

theorem orientation_bound (x y s t u a b c d k v q : ℝ)
    (h : x+y+s+t-u = a+b+c+d) (f : x ≤ q) (g : y ≤ q)
    (i : s ≤ k+2*v) (j : t ≤ k+2*v) (l : -v ≤ a) (m : -v ≤ b)
    (n : -v ≤ c) (o : -v ≤ d) : u ≤ 2*q+2*k+8*v := by linarith

theorem signed_pair (p q u v : ℝ) :
    (p-q)*(u-v) = p*u+q*v-p*v-q*u := by ring

theorem odd_mirror {ι : Type*} (s : Finset ι) (w g : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) :
    (∑ i ∈ s, w i * g i * (-g i)) ≤ 0 := by
  apply Finset.sum_nonpos
  intro i hi
  nlinarith [mul_nonneg (hw i hi) (sq_nonneg (g i))]

theorem self_square (a b : ℝ) (ha : a = 0 ∨ a = 1) (hb : b = 0 ∨ b = 1) :
    (a-b)^2 ≤ 1 ∧ (a-b)^2 ≤ a+b := by
  rcases ha with ha | ha <;> rcases hb with hb | hb <;> subst a <;> subst b <;> norm_num

theorem count_exception (a b c : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (f : c ≤ a) (g : c ≤ b) (e : a*b = c) :
    a+b ≤ |a-b|+2 := by
  rcases le_total a b with ab | ba
  · rw [abs_of_nonpos (sub_nonpos.mpr ab)]
    by_cases h : a ≤ 1
    · linarith
    nlinarith
  · rw [abs_of_nonneg (sub_nonneg.mpr ba)]
    by_cases h : b ≤ 1
    · linarith
    nlinarith

theorem count_with_error (a b c n : ℝ) (ha : a ≤ n) (hb : b ≤ n)
    (hc : 1 ≤ c) (hn : 0 ≤ n) : a+b ≤ |a-b| + 2 + 2*n*c := by
  nlinarith [abs_nonneg (a-b)]

theorem coarse_root (n p s q : ℝ) (h : 2*n*s ≤ q+2*p) (hn : 0 < n)
    (hp : 0 ≤ p) (g : q^2 ≤ n*p) :
    s ≤ Real.sqrt p / (2*Real.sqrt n) + p/n := by
  have e : q ≤ Real.sqrt p * Real.sqrt n := by
    rw [← Real.sqrt_mul hp, mul_comm]
    exact Real.le_sqrt_of_sq_le g
  have t := Real.sq_sqrt hn.le
  have k := Real.sqrt_pos.mpr hn
  have f : Real.sqrt p / (2*Real.sqrt n) = (Real.sqrt p * Real.sqrt n)/(2*n) := by
    field_simp
    nlinarith [congrArg (fun r => Real.sqrt p * r) t]
  rw [f]
  field_simp
  linarith

theorem refined_identity (s p n : ℝ) :
    (4*n*s-5*p)^2 - (9*p^2+4*n*p*(1-p)) =
      4*((2*n*s-2*p)^2-n*p*(2*s+1-p)) := by ring

theorem refined_root (s p n : ℝ) (hn : 0 < n) (hp : 0 ≤ p)
    (h : (max (2*n*s-2*p) 0)^2 ≤ n*p*(2*s+1-p)) :
    s ≤ (5*p+Real.sqrt (9*p^2+4*n*p*(1-p)))/(4*n) := by
  have k : 0 < 4*n := by positivity
  rw [le_div_iff₀ k]
  by_cases q : 0 ≤ 2*n*s-2*p
  · rw [max_eq_left q] at h
    have e : 4*n*s - 5*p ≤ Real.sqrt (9*p^2+4*n*p*(1-p)) :=
      Real.le_sqrt_of_sq_le (by linarith [refined_identity s p n])
    linarith
  · linarith [Real.sqrt_nonneg (9*p^2+4*n*p*(1-p))]

theorem full_mass (s n : ℝ) (hn : 0 < n)
    (h : (max (2*n*s-2) 0)^2 ≤ n*(2*s)) : s ≤ 2/n := by
  have t := refined_root s 1 n hn (by norm_num) (by norm_num; linarith)
  have e : Real.sqrt (9*1^2+4*n*1*(1-1)) = 3 := by
    apply (Real.sqrt_eq_iff_mul_self_eq_of_pos (by norm_num)).mpr
    norm_num
  rw [e] at t
  field_simp at t ⊢
  linarith

#print axioms first_union
#print axioms powers
#print axioms two_bases
#print axioms change_law
#print axioms rearrange
#print axioms shield
#print axioms budget
#print axioms two_tails
#print axioms order_swap
#print axioms triangle
#print axioms three_hole
#print axioms joint_not_low
#print axioms low_margin
#print axioms smaller_pocket
#print axioms inside_cost
#print axioms extra_cost
#print axioms orientation_expansion
#print axioms orientation_bound
#print axioms signed_pair
#print axioms odd_mirror
#print axioms self_square
#print axioms count_exception
#print axioms count_with_error
#print axioms coarse_root
#print axioms refined_identity
#print axioms refined_root
#print axioms full_mass

end Hinge244
