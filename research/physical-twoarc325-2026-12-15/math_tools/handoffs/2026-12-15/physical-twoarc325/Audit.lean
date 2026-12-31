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
namespace TwoArc325
open Real

theorem change_sum (q : ℕ) (d : ℝ) (h : 0 < q) :
    |d*(1-1/(q:ℝ))| + (q-1:ℝ)*|d*(0-1/(q:ℝ))| = 2*(1-1/(q:ℝ))*|d| := by
  have hq : (1:ℝ) ≤ (q:ℝ) := by exact_mod_cast h
  have hp : (0:ℝ) < (q:ℝ) := by linarith
  have a : 0 ≤ 1-1/(q:ℝ) := by
    rw [sub_nonneg, div_le_iff₀ hp]; linarith
  rw [abs_mul, abs_of_nonneg a, zero_sub, abs_mul, abs_neg, abs_of_pos (one_div_pos.mpr hp)]
  field_simp
  ring

theorem q1_difference (h a b c x y z r : ℝ)
    (a1 : x = a-h) (a2 : y = b-r*h) (a3 : z = c-r^2*h) :
    r^2*x-2*r*y+z = r^2*a-2*r*b+c := by rw [a1,a2,a3]; ring

theorem active_weight (x : ℝ) (hx : 1 + 1/16 ≤ x) :
    1/256 ≤ (x-1)^2 := by nlinarith [sq_nonneg (x-1-1/16)] 

theorem powers_cost (j a b d t : ℝ) (hj : 1 ≤ j) (ha : -t ≤ a) (hb : b ≤ d) :
    a+j^2*(b-a) ≤ j^2*d + (j^2-1)*t := by
  have hj' : 0 ≤ j^2-1 := by nlinarith
  nlinarith [mul_nonneg hj' (show 0 ≤ a+t by linarith),
    mul_nonneg (sq_nonneg j) (show 0 ≤ d-b by linarith)]

theorem eliminate_torsion (ψ c d f : ℝ) (e : ℝ) (he : c*f+d=e) :
    e*ψ - c*(f*ψ) = d*ψ := by rw [← he]; ring

theorem scalar_slip (X U M t ξ : ℝ) (h : M*U ≠ 0) :
    t*ξ - (t*U-X)/(M*U)*(M*ξ) = X/U*ξ := by
  have hm : M ≠ 0 := left_ne_zero_of_mul h
  have hu : U ≠ 0 := right_ne_zero_of_mul h
  field_simp
  ring

theorem capped_offset (a j M e t : ℝ) (h : a*M-e=t*j) (hj : j ≠ 0) (hM : M ≠ 0) :
    a/j-t/M=e/(j*M) := by field_simp; linarith

theorem two_steps (a b : ℝ) :
    a^2 - 2*a*b + b^2 = (a-b)^2 := by ring

theorem loss_change (a b e C : ℝ)
    (p : 0 ≤ a) (q : 0 ≤ b) (h : |a-b| ≤ e) (hc : b ≤ C) :
    |a^2-b^2| ≤ e*(2*C+e) := by
  rw [sq_sub_sq,abs_mul,abs_of_nonneg (add_nonneg p q), mul_comm (a+b)]
  exact mul_le_mul h (by linarith [(abs_le.mp h).2]) (add_nonneg p q) ((abs_nonneg _).trans h)

theorem cutoff_denominator (x y m : ℝ) (hx : x ≠ 0) (hy : y ≠ 0) (hm : m ≠ 0) :
    (x/y)/(m/x) = x^2/(y*m) := by field_simp

theorem interpolation_hit (c t g w : ℝ) (ht : t ≠ 0) (hc : c ≠ 0)
    (hw : w = c^2) (hg : g=1/(c*t)) : t^2*w*g^2=1 := by
  rw [hw,hg]; field_simp

theorem aperture_error (c L s a : ℝ) (h : s*a ≤ c/2) (hL : 0 ≤ L) :
    s*a*L-c*L ≤ -(c*L)/2 := by nlinarith

theorem omitted_gap (x y R a : ℝ) (h : (x-y)*R ≥ 2) (hx : x ≤ 1) (ha : 0 ≤ a) :
    x*a-(x-y)*R*a ≤ -a := by nlinarith

theorem extra_root (C D n : ℝ) (err : C + D < 1) :
    ¬(n+1 ≤ n + C + D) := by linarith

theorem shape_product (U V j : ℝ) (hj : j ≠ 0) : j*U*(V/j)=U*V := by
  field_simp

theorem shape_reverse (y w d B : ℝ) (hd : d ≠ 0) (hB : B ≠ 0) :
    y/(d*B)*(d*B*w)=y*w := by field_simp

theorem collision (r s t u j p : ℤ) (d : ℕ)
    (hp : p*r ≡ t [ZMOD d]) (hj : j*s ≡ u [ZMOD d]) (hi : j*p ≡ 1 [ZMOD d]) :
    r*s ≡ t*u [ZMOD d] := by
  have h : (j*p)*(r*s) ≡ t*u [ZMOD d] := by
    rw [show j*p*(r*s) = p*r*(j*s) by ring]; exact hp.mul hj
  have hz := hi.mul (show r*s ≡ r*s [ZMOD d] from rfl)
  rw [one_mul] at hz
  exact hz.symm.trans h

theorem no_wrap (r s t u n : ℤ) (h : r*s ≡ t*u [ZMOD n])
    (h1 : 0 < r*s) (h2 : 9*(r*s) ≤ n) (h3 : 2*|t*u| < n) :
    r*s=t*u := by
  have he := (Int.modEq_iff_dvd.mp h)
  have hd : |t*u-r*s| < n := by
    apply abs_lt.mpr
    constructor <;> linarith [le_abs_self (t*u),neg_le_abs (t*u)]
  by_contra ht
  have hn : t*u-r*s ≠ 0 := by omega
  exact (not_le.mpr hd) (Int.le_of_dvd (abs_pos.mpr hn)
    (by rcases le_total 0 (t*u-r*s) with h0|h0
        · simpa only [abs_of_nonneg h0] using he
        · rw [abs_of_nonpos h0]; exact dvd_neg.mpr he))

theorem few_denoms (q d t B : ℕ) (h : q = t*d) (h1 : q < B*d) :
    t < B := by
  by_contra! hn; have := Nat.mul_le_mul_right d hn; omega

theorem inverse_fixed (p j t r u s : ℤ) (a : p*r=t) (b : j*s=u) (h : p*j=1) :
    r*s=t*u := by rw [← a,← b]; linear_combination -(r*s)*h

theorem grid_factor (B x d y : ℝ) (hd : d ≠ 0) (hB : B ≠ 0) :
    (d*x)*(y/d) = B*x*(y/B) := by field_simp

theorem crop_cost (s t m n : ℝ) (h : |s-t|≤m) (ht : |t|≤n) :
    |s| ≤ m+n := by simpa using (abs_sub_le s t 0).trans (by simpa using add_le_add h ht :
        |s-t| + |t-0| ≤ m+n)

theorem residual_order (y x d e : ℝ) (hp : 0≤y) (h : x ≤ d+e) :
    y*x ≤ y*d + y*e := by nlinarith

theorem discard_tail (q n F τ : ℝ) (hq : 0 < q)
    (h : n/q ≤ F+τ/q) : n ≤ q*F+τ := by
  rw [div_le_iff₀ hq] at h; field_simp at h; nlinarith

theorem scalar_critical (x w s K : ℝ) (hx : 0 < x) (h : w*x ≤ K*s) :
    w ≤ K*s/x := (le_div_iff₀ hx).mpr h

theorem sum_removed (t p M : ℝ) (n : ℕ) (a : p ≤ M) (h : t ≤ n*p) :
    t ≤ n*M := h.trans (mul_le_mul_of_nonneg_left a (Nat.cast_nonneg _))

theorem cold_polynomial (z t r : ℝ) (l : ℕ) (hz : 0 ≤ z) :
    0 ≤ z^l*(z-t)^2*(z-r)^2 :=
  mul_nonneg (mul_nonneg (pow_nonneg hz _) (sq_nonneg _)) (sq_nonneg _)

theorem point_group_factor (x a d : ℝ) (ha : a ≠ d) :
    (x-d)/(a-d) - 1 = (x-a)/(a-d) := by
  have h := sub_ne_zero.mpr ha
  field_simp
  ring

theorem cluster_count (m n : ℕ) (u v : ℝ)
    (a : |u-(m:ℝ)| < 1/3) (b : |v-(n:ℝ)| < 1/3) (c : |u-v| < 1/3) :
    m=n := by
  have d := abs_lt.mp a
  have e := abs_lt.mp b
  have f := abs_lt.mp c
  by_contra hn
  rcases lt_or_gt_of_ne hn with h|h
  · have hz : (m:ℝ)+1 ≤ n := by exact_mod_cast h
    linarith
  · have hz : (n:ℝ)+1 ≤ m := by exact_mod_cast h
    linarith

theorem fibre_max (mass e j c : ℝ) (h : |mass-e|≤c) (he : e≤j) :
    mass≤j+c := by linarith [(abs_le.mp h).2]


theorem residue_recenter (m r c t q : ℝ) :
    (q * r - m) - (q*t - 1)*c = q*(r - t*c) - (m-c) := by ring

theorem row_zero (r m c a e q : ℝ) (hq : 0 < q)
    (h : |q*r - m - (q-1)*c| ≤ e) (hc : |c-a| ≤ e/q) :
    q*(r-a) ≤ m-c+2*e := by
  have g := (le_div_iff₀ hq).mp (le_trans (le_abs_self _) hc)
  nlinarith [(abs_le.mp h).2]

theorem odd_product (Y q : ℝ) (hq : Y ≤ 6*q) (hy : 0 ≤ Y) (h : 36 < q) :
    Y^2 < q*(q+2)*(q+4) := by
  have f := pow_le_pow_left₀ hy hq 2
  have g := mul_pos (sub_pos.mpr h) (sq_pos_of_pos (show 0 < q by linarith))
  nlinarith [sq_nonneg q]

theorem cluster_too_many (j k : ℕ) (h : j ≤ k+1)
    (b : (j:ℝ) - 1/4 ≤ (k:ℝ)+1/4) : j ≤ k := by
  by_contra he
  have t : (k:ℝ)+1 = j := by exact_mod_cast (show k+1 = j by omega)
  linarith

theorem zero_new_atom (x a : ℝ) (k : ℕ) : x^k * (x-a)^2 * (x-x)^2 = 0 := by
  simp

theorem two_pass (x a b : ℝ) : (x-a)^2 * (x-b)^2 =
    x^4 - 2*(a+b)*x^3 + (a^2+4*a*b+b^2)*x^2 - 2*a*b*(a+b)*x + a^2*b^2 := by
  ring

#print axioms change_sum
#print axioms q1_difference
#print axioms active_weight
#print axioms powers_cost
#print axioms eliminate_torsion
#print axioms scalar_slip
#print axioms capped_offset
#print axioms two_steps
#print axioms loss_change
#print axioms cutoff_denominator
#print axioms interpolation_hit
#print axioms aperture_error
#print axioms omitted_gap
#print axioms extra_root
#print axioms shape_product
#print axioms shape_reverse
#print axioms collision
#print axioms no_wrap
#print axioms few_denoms
#print axioms inverse_fixed
#print axioms grid_factor
#print axioms crop_cost
#print axioms residual_order
#print axioms discard_tail
#print axioms scalar_critical
#print axioms sum_removed
#print axioms cold_polynomial
#print axioms point_group_factor
#print axioms cluster_count
#print axioms fibre_max
#print axioms residue_recenter
#print axioms row_zero
#print axioms odd_product
#print axioms cluster_too_many
#print axioms zero_new_atom
#print axioms two_pass

end TwoArc325
