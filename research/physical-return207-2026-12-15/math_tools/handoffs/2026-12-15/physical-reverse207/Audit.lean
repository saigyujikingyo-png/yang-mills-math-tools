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

/- Real inequalities and finite sums for NG207. This file makes no
   assertion about continuum operators or infinite-volume limits. -/
noncomputable section
namespace Reverse207
open Finset

theorem upwardPair (x y : ℝ) (hx : x ≤ 1/12) (hy : y ≤ 6) :
    1/12 ≤ 2*(1/6) - x - (1/6)^2*y := by linarith

theorem positivePatch (d r : ℝ) (hd : 1/24 ≤ d) (hr : r ≤ 1/48) :
    1/48 ≤ d-r := by linarith

theorem wSquare (d s a cross h : ℝ) (h₀ : 0 ≤ d+cross+s)
    (hi : cross = -a-s) (hh : h = d) : a ≤ h := by linarith

theorem chordLift (t x y : ℝ) (ht : 0 ≤ t) (hu : t ≤ 1) :
    (1-t)*x^2+t*y^2 - ((1-t)*x+t*y)^2 = t*(1-t)*(x-y)^2 ∧
    ((1-t)*x+t*y)^2 ≤ (1-t)*x^2+t*y^2 := by
  have he : (1-t)*x^2+t*y^2 - ((1-t)*x+t*y)^2 = t*(1-t)*(x-y)^2 := by ring
  exact ⟨he, by linarith [mul_nonneg (mul_nonneg ht (sub_nonneg.mpr hu)) (sq_nonneg (x-y))]⟩

theorem normalizedWeight (a b x y : ℝ) (hx : 0 < x) (hy : 0 < y)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hax : a ≤ x) (hby : b ≤ y) :
    a*b / min x y ≤ a+b := by
  rw [div_le_iff₀ (lt_min hx hy)]
  rcases le_total x y with h|h
  · rw [min_eq_left h]
    nlinarith [mul_nonneg ha hx.le, mul_le_mul_of_nonneg_right hax hb]
  · rw [min_eq_right h]
    nlinarith [mul_nonneg hb hy.le, mul_le_mul_of_nonneg_left hby ha]

theorem coverPowers (t : ℝ) (ht : 0 < t) :
    ((1/t^6)^3*t^2)*t^16 = 1 := by field_simp

theorem layerIteration (x : ℕ → ℝ) (a q : ℝ) (ha : 0 ≤ a)
    (hq : 0 ≤ q) (hs : q ≤ 1/2) (h : ∀ i, x i ≤ a + q*x (i+1)) :
    ∀ k : ℕ, x 0 ≤ 2*a*(1-q^k) + q^k*x k := by
  intro k
  induction k with
  | zero => simp
  | succ k ih =>
    rw [pow_succ]
    have hn := pow_nonneg hq k
    have hn' := mul_nonneg hn (mul_nonneg ha (sub_nonneg.mpr (show 2*q ≤ 1 by linarith)))
    linarith [mul_le_mul_of_nonneg_left (h k) hn]

theorem shellTail (b c d : ℝ) (hb : 0 < b) :
    (c/b)^17*b^16*d = c^17*d/b := by
  rw [div_pow]
  field_simp

theorem goodStar (v d b r : ℝ) (hv : 0 ≤ v) (hr : 1/24 ≤ r)
    (hb : 0 ≤ b) (h : (2+b*r/2)*v ≤ d) : b*v ≤ 48*d := by
  have hp := mul_nonneg (mul_nonneg hb (sub_nonneg.mpr hr)) hv
  linarith

theorem orderedDecrease (w e : ℕ → ℝ) (h : ∀ i, w i = e i + w (i+1))
    (n : ℕ) : (∑ i ∈ range n, e i) = w 0 - w n := by
  induction n with
  | zero => simp
  | succ n ih => rw [sum_range_succ, ih, h n]; ring

theorem orderedLeak (x d : ℕ → ℝ) (h0 : x 0 = 0)
    (h : ∀ i, x (i+1) ≤ x i + d i) (n : ℕ) :
    x n ≤ ∑ i ∈ range n, d i := by
  induction n with
  | zero => simp [h0]
  | succ n ih => rw [sum_range_succ]; linarith [h n]

theorem sumSquare (s : Finset ℕ) (x : ℕ → ℝ) :
    (∑ i ∈ s, x i)^2 ≤ (s.card:ℝ) * ∑ i ∈ s, (x i)^2 := by
  have hu : 0 ≤ ∑ i ∈ s, ∑ j ∈ s, (x i - x j)^2 :=
    sum_nonneg fun _ _ => sum_nonneg fun _ _ => sq_nonneg _
  simp_rw [sub_sq, sum_add_distrib, sum_sub_distrib, ← mul_sum,
    sum_const, nsmul_eq_mul, ← sum_mul] at hu
  simp_rw [← mul_sum] at hu
  linarith

theorem bochnerBound (a b e x : ℝ) (hb : 0 ≤ b)
    (ha : a ≤ b + 18*e) (hx : x = b+e) : a ≤ 18*x := by linarith

theorem boundedEnergy (e l : ℝ) (he : 0 ≤ e) (hh : e^2 ≤ l * (18*e)) :
    e ≤ 18*l ∨ e = 0 := by
  rcases he.eq_or_lt with hz|hp
  · exact Or.inr hz.symm
  · left
    apply le_of_mul_le_mul_right _ hp
    linarith

theorem cappedTriangle (a b d : ℝ) (h : a ≤ b+d)
    (ha : 0 ≤ a) : a^2 ≤ 2*b^2+2*d^2 := by
  nlinarith [sq_nonneg (b-d)]

theorem twoLevel (a b e l : ℝ) (he : e ≤ 2*a + 2*b)
    (ha : a ≤ 8*l) (hb : b ≤ 18*18^2*l) :
    e ≤ (16+36*18^2)*l := by linarith

theorem spectralSandwich (x t : ℝ) (hx : 0 ≤ x) (ht : 0 < t) :
    (t+x/(1+x))⁻¹ ≤ (t+x)⁻¹+1 := by
  have hp : 0 < 1+x := by positivity
  have hp' : 0 < t+x/(1+x) := by positivity
  rw [inv_le_iff_one_le_mul₀ hp']
  field_simp
  nlinarith [mul_nonneg hx (sq_nonneg t)]

theorem absorbMass (x t : ℝ) (hx : 0 ≤ x) (ht : 0 < t) (hm : t ≤ 1) :
    1 ≤ (t+x)⁻¹+x := by
  have hp : 0 < t+x := by positivity
  rw [← sub_le_iff_le_add, ← one_div, le_div_iff₀ hp]
  nlinarith [sq_nonneg ((1-t)-x), sq_nonneg x, sq_nonneg t, mul_nonneg ht.le (sub_nonneg.mpr hm)]

theorem dualSquare (c u a : ℝ) (ha : 0 < a) :
    2*c*u - a*u^2 = c^2/a-a*(u-c/a)^2 := by field_simp; ring

theorem highRoot (l n r c : ℝ) (hr : 0 < r) (hl : r ≤ l) (hn : 0 < n) :
    c^2/(l+n) ≤ l*c^2/r^2 := by
  have hp : 0 < l := by linarith
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  nlinarith [mul_le_mul_of_nonneg_left (show r^2 ≤ l*(l+n) by nlinarith)
    (sq_nonneg c)]

theorem reflectionSwap (a b c d : ℝ) :
    (a^2+d^2)+(c^2+b^2) = (a^2+b^2)+(c^2+d^2) := by ring

theorem chebRec (x y t w : ℝ) (h : x + y = 2*(2*t-1)*w) :
    x = 2*(2*t-1)*w - y := by linarith

theorem dampedTel (a : ℝ) (x : ℕ → ℝ) (m : ℕ) :
    (∑ i ∈ range m, a^i * (x i-a*x (i+1))) = x 0-a^m*x m := by
  induction m with
  | zero => simp
  | succ m ih => rw [sum_range_succ, ih, pow_succ]; ring

theorem transferMass (a z : ℝ) :
    1+a^2-2*a*(2*z-1)=(1-a)^2+4*a*(1-z) := by ring

theorem numerator (a z : ℝ) (ha : 0 ≤ a) (hl : -1 ≤ z) (hu : z ≤ 1) :
    (1-a)^2 ≤ 1+a^2-2*a*z ∧ 1+a^2-2*a*z ≤ (1+a)^2 := by
  constructor <;> nlinarith

theorem sandwichWave (a t x y : ℝ) (ha : 1/2 ≤ a) (hu : a ≤ 1)
    (ht : 0 ≤ t) (hx : 1 ≤ x) (hy : x ≤ y) :
    (1/(1+t))/4 ≤ x/(1+4*a*t) ∧ x/(1+4*a*t) ≤ y/(1+t) := by
  have hp : 0 < a := by linarith
  have h' : 0 ≤ y := by linarith
  constructor
  · rw [div_div, div_le_div_iff₀ (by positivity) (by positivity)]
    nlinarith [mul_nonneg (sub_nonneg.mpr hx) ht]
  · rw [div_le_div_iff₀ (by positivity) (by positivity)]
    have : 1+t ≤ 1+4*a*t := by nlinarith
    nlinarith [mul_le_mul_of_nonneg_left this h']

theorem waveNorm (w b a : ℝ) (h : w ≤ a*b)
    (hw : 0 ≤ w) : w^2 ≤ a^2*b^2 := by
  rw [← mul_pow]
  nlinarith

theorem morePasses (u v c : ℝ) (hu : 0 ≤ u) (h : u ≤ c*v) (k : ℕ) :
    u^k ≤ c^k*v^k := by
  rw [← mul_pow]
  exact pow_le_pow_left₀ hu h _

theorem siteSplit (a b w : ℝ) (h : a = b+w) :
    a^2 = b^2+2*b*w+w^2 := by rw [h]; ring

theorem pairResponse (a b m n : ℝ) (ha : a ≤ 2*m+2*n)
    (hb : b ≤ 12*a) : b ≤ 24*(m+n) := by linarith

theorem shellResponse (s b l d k : ℝ) (hk : 0 ≤ k)
    (hs : s ≤ l+k*b) (hb : b ≤ 24*d) : s ≤ l+24*k*d := by
  linarith [mul_le_mul_of_nonneg_left hb hk]

theorem scalePullback (n r w d : ℝ) (hn : 0 < n) (hd : d ≤ 24*(1+2*w))
    (hw : w ≤ n^2*r) : d/n ≤ 24/n + 48*n*r := by
  field_simp
  linarith

theorem framePythagoras (a b c x y z : ℝ) (ha : a = b+c)
    (hx : b = x+y) (hz : c = z) : a = x+y+z := by linarith

theorem onePass (s c x y e : ℝ) (hs : s ≤ c*(x+e))
    (hc : 0 ≤ c) (hx : x ≤ 13) (hy : e ≤ y) : s ≤ c*(13+y) := by
  exact hs.trans (mul_le_mul_of_nonneg_left (add_le_add hx hy) hc)

theorem exactShift (cu cv eu ev a b : ℝ) (ha : a = cu)
    (hb : b = ev) (h : cv = eu+ev) (hu : eu = 0) :
    cu+cv = a+b := by linarith

theorem cutGradient (x y z q : ℝ) (hq : 0 ≤ q) (hx : x^2 ≤ 4*q*y)
    (hz : 0 ≤ z) :
    x^2 ≤ 4*q*(y+z) := by linarith [mul_nonneg hq hz]

theorem absorbCut (e b d : ℝ) (h : e ≤ b+e/2+d) :
    e ≤ 2*b+2*d := by linarith

theorem grossBound (p n a : ℝ) (hp : 0 ≤ p) (hn : 1 ≤ n)
    (ha : a ≤ n^5*(1+n^2*n^6)*p) :
    a ≤ 2*n^13*p := by
  have he : 1 ≤ n^8 := one_le_pow₀ hn
  have hn' : 0 ≤ n := by linarith
  linarith [mul_le_mul_of_nonneg_right he (mul_nonneg (show 0 ≤ n^5 by positivity) hp)]

theorem geometricError (a b r : ℝ) (ha : 0 ≤ a) (hr : b ≤ r) :
    a*b ≤ a*r := mul_le_mul_of_nonneg_left hr ha

theorem maxwell (v n d : ℝ) (hn : 0 < n) (hd : 1 ≤ d*n) :
    v^2/d ≤ n*v^2 := by
  have hp : 0 < d := by by_contra! h; nlinarith
  rw [div_le_iff₀ hp]
  linarith [mul_le_mul_of_nonneg_left hd (sq_nonneg v)]

#print axioms upwardPair
#print axioms positivePatch
#print axioms wSquare
#print axioms chordLift
#print axioms normalizedWeight
#print axioms coverPowers
#print axioms layerIteration
#print axioms shellTail
#print axioms goodStar
#print axioms orderedDecrease
#print axioms orderedLeak
#print axioms sumSquare
#print axioms bochnerBound
#print axioms boundedEnergy
#print axioms cappedTriangle
#print axioms twoLevel
#print axioms spectralSandwich
#print axioms absorbMass
#print axioms dualSquare
#print axioms highRoot
#print axioms reflectionSwap
#print axioms chebRec
#print axioms dampedTel
#print axioms transferMass
#print axioms numerator
#print axioms sandwichWave
#print axioms waveNorm
#print axioms morePasses
#print axioms siteSplit
#print axioms pairResponse
#print axioms shellResponse
#print axioms scalePullback
#print axioms framePythagoras
#print axioms onePass
#print axioms exactShift
#print axioms cutGradient
#print axioms absorbCut
#print axioms grossBound
#print axioms geometricError
#print axioms maxwell

end Reverse207
