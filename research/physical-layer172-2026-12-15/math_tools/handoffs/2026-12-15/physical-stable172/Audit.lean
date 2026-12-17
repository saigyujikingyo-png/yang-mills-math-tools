import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Tactic.GCongr
import Mathlib.Tactic.NormNum

/- Finite identities for NV2, NV15, NV23, NV28, NV40 and NV49.
   The analytic input is always an explicit hypothesis. -/
noncomputable section
namespace Stable172
open Finset Real

private theorem scalar (x y : ℝ) (hx : 0 ≤ x) (hy : 0 < y) :
    x - y ≤ x * (log x - log y) := by
  rcases hx.eq_or_lt with hz | hpos
  · subst x
    simpa using hy.le
  have a := log_le_sub_one_of_pos (div_pos hy hpos)
  rw [log_div hy.ne' hpos.ne'] at a
  have b := mul_le_mul_of_nonneg_left a hpos.le
  rw [mul_sub, mul_sub, mul_div_cancel₀ _ hpos.ne'] at b
  linarith

/-- The reference need not be a probability. Zeros in the tilted law are allowed. -/
theorem tiltedCount {ι : Type*} (s : Finset ι) (p q f : ι → ℝ) (z : ℝ)
    (hp : ∀ i ∈ s, 0 < p i) (hq : ∀ i ∈ s, 0 ≤ q i)
    (mass : ∑ i ∈ s, q i = 1)
    (hz : ∑ i ∈ s, p i * exp (f i - z) ≤ 1) :
    (∑ i ∈ s, q i * f i) ≤ (∑ i ∈ s, q i * (log (q i) - log (p i))) + z := by
  have hi : ∀ i ∈ s, q i - p i * exp (f i - z) ≤
      q i * (log (q i) - log (p i)) - q i * f i + q i * z := by
    intro i h
    have a := scalar _ _ (hq i h) (mul_pos (hp i h) (exp_pos (f i - z)))
    rw [log_mul (hp i h).ne' (exp_pos _).ne', log_exp] at a
    linarith
  have h := sum_le_sum hi
  rw [sum_sub_distrib, sum_add_distrib, sum_sub_distrib, ← sum_mul, mass] at h
  linarith

/-- Transfer the third moment from the coupled reference. -/
theorem thirdMoment (x y z : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) (h : x ≤ y+z) :
    x^3 ≤ 8*y^3 + 4*x*z^2 := by
  rcases le_total x (2*y) with hxy | hyx
  · have a : x^3 ≤ (2*y)^3 := by gcongr
    nlinarith only [a, mul_nonneg hx (sq_nonneg z)]
  · have hxz : x ≤ 2*z := by linarith
    have a : x^2 ≤ (2*z)^2 := by gcongr
    nlinarith only [mul_le_mul_of_nonneg_left a hx, pow_nonneg hy 3]

/-- A support restriction of positive mass has to pay local entropy. -/
theorem costlyRestriction (x m b d : ℝ) (hl : 2*m ≤ x) (hu : x ≤ m+b*d) :
    m ≤ b*d := by linarith

/-- Unroll the bad-parent recursion before choosing its scale ratio. -/
theorem cascade (m : ℕ) (T E : ℕ → ℝ) (A : ℝ) (hA : 0 ≤ A)
    (h : ∀ i, T i ≤ E i + A*T (i+1)) :
    T 0 ≤ (∑ i ∈ range m, A^i * E i) + A^m * T m := by
  induction m with
  | zero => simp
  | succ m ih =>
    rw [sum_range_succ, pow_succ]
    linarith only [ih, mul_le_mul_of_nonneg_left (h m) (pow_nonneg hA m)]

/-- Squared form of the geometric decrease. -/
theorem scaleStep (A d e : ℝ) (h : 4*A^2*e ≤ d) (m : ℕ) :
    4^(m+1)*(A^(m+1))^2*e ≤ 4^m*(A^m)^2*d := by
  have b := mul_le_mul_of_nonneg_left h
    (show (0:ℝ) ≤ 4^m*(A^m)^2 by positivity)
  rw [pow_succ, pow_succ A]
  linarith only [b]

theorem tailTransfer (x y z v : ℝ) (h : x ≤ v+y+z)
    (hh : 3*v < x) : v < y ∨ v < z := by
  by_contra! nh
  linarith

/-- Fourth powers of four Euclidean lengths after orthogonal mixing. -/
theorem fourMix (a b c d x y z t : ℝ)
    (h : a^2+b^2+c^2+d^2 = x^2+y^2+z^2+t^2) :
    a^4+b^4+c^4+d^4 ≤ 4*(x^4+y^4+z^4+t^4) := by
  calc
    _ ≤ (a^2+b^2+c^2+d^2)^2 := by
      nlinarith only [sq_nonneg (a*b), sq_nonneg (a*c), sq_nonneg (a*d),
        sq_nonneg (b*c), sq_nonneg (b*d), sq_nonneg (c*d)]
    _ = (x^2+y^2+z^2+t^2)^2 := by rw [h]
    _ ≤ _ := by
      nlinarith only [sq_nonneg (x^2-y^2), sq_nonneg (x^2-z^2), sq_nonneg (x^2-t^2),
        sq_nonneg (y^2-z^2), sq_nonneg (y^2-t^2), sq_nonneg (z^2-t^2)]

theorem budget :
    (2:ℚ) - 10/100000 = 19999/10000 ∧
    (4:ℚ)/3*(1+2/16) + 4/8 = 2 ∧
    (4:ℚ)/3*(1+1/14) + 4/7 = 2 ∧
    (1:ℚ)/2 - 40000/100000 > 38/100000 := by norm_num

/-- The tree exponent balances after cubing. Here b is √β and t is Λ^(3^i). -/
theorem treeBalance (b t : ℝ) :
    (b/t)^12 * b^4 = (b^2)^6 * (b/t^3)^4 := by
  simp only [div_pow]
  ring

/-- Active small boxes pay their quadratic determinant cost from their walls. -/
theorem wallCount (n r w : ℝ) (hn : 0 ≤ n) (hr : 1 ≤ r)
    (h : n * r^3 ≤ w) : n * r^2 ≤ w := by
  have a := mul_nonneg (mul_nonneg hn (sq_nonneg r)) (sub_nonneg.mpr hr)
  linarith only [a, h]

/-- Any finite binary continuation remains normalised, including rejection mass zero. -/
theorem branchLaw {ι : Type*} (s : Finset ι) (p q : ι → ℝ) (a : ℝ)
    (hp : ∑ i ∈ s, p i = 1)
    (hq : ∀ i ∈ s, q i = 1) :
    a + (1-a) * (∑ i ∈ s, p i*q i) = 1 := by
  have h : ∑ i ∈ s, p i*q i = ∑ i ∈ s, p i := by
    exact sum_congr rfl (fun i hi => by rw [hq i hi, mul_one])
  rw [h, hp]
  ring

end Stable172
