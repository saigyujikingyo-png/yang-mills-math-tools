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
namespace Alcove269

/- No model of the Wilson integrals in this file. -/


variable {a b c d e f g h i j k l m n p q r s t u v w x y z : ℝ}



/- Domination of an empirical filter and splitting of the nonnegative remainder. -/
theorem splitKernel (h : q * d ≤ x) (k : (1-q) * d ≤ b-x) :
    0 ≤ x-q*d ∧ x-q*d ≤ b-d := by constructor <;> linarith

theorem splitTotal (hw : w ≤ 1) (hr : w ≥ 0)
    (hq : a ≤ b) (hl : w*a ≤ x) (hh : (1-w)*a ≤ b-x) :
    |x-w*b| ≤ b-a := by
  rw [abs_le]
  constructor <;> nlinarith [mul_nonneg hr (sub_nonneg.mpr hq),
    mul_nonneg (sub_nonneg.mpr hw) (sub_nonneg.mpr hq)]

theorem clipLow (h : a < 1/2) : 1 ≤ 2*(1-a) := by linarith
theorem clipHigh (h : 1/2 ≤ a) : 1 ≤ 2*a := by linarith

theorem productFailure (hp : p ≤ 1) (hq : q ≤ 1) :
    1-p*q ≤ (1-p)+(1-q) := by nlinarith

theorem disjointFilter (ha : a ≤ x) (hb : b ≤ y)
    (hy : 0 ≤ y) (hc : 0 ≤ a) : a*b ≤ x*y := by
  exact le_trans (mul_le_mul_of_nonneg_left hb hc) (mul_le_mul_of_nonneg_right ha hy)

theorem averagedTents (hb : p ≤ 1) (hd : 0 ≤ s)
    (hm : m ≤ x) : m*p*s ≤ x*s + |m| *(1-p)*s := by
  have hp : m*p ≤ x + |m| *(1-p) := by
    nlinarith [mul_nonneg (show 0 ≤ |m| + m by linarith [neg_le_abs m]) (sub_nonneg.mpr hb)]
  nlinarith [mul_le_mul_of_nonneg_right hp hd]

theorem residualFilter (h : a ≤ b) (hi : -c ≤ a) (he : c ≤ b) :
    |a| ≤ b := abs_le.mpr ⟨by linarith, h⟩

theorem nearConstant : q*(1-q) ≤ 1/4 := by
  nlinarith [sq_nonneg (q-1/2)]

theorem conditionalSieve (hx : 0 ≤ x) (hx' : x ≤ 1)
    (hs : 0 ≤ y) (hs' : y ≤ 1) :
    |x-y| ≤ (1-x)+(1-y) ∧ |x-y| ≤ x+y := by
  constructor <;> apply abs_le.mpr <;> constructor <;> linarith

theorem jointRemainder (hx : 0 ≤ x) (hx' : x ≤ 1)
    (h : |y| ≤ z) : |x*y| ≤ z := by
  rw [abs_mul, abs_of_nonneg hx]
  exact (mul_le_of_le_one_left (abs_nonneg y) hx').trans h

/- Rate comparison, thermal truncation and the common-vector argument. -/
theorem smoothLoss (h₁ : x ≤ c*m + e*u) (h₂ : u ≤ c*s + e*v)
    (he : 0 ≤ e) (hc : 0 ≤ c) (hm : m ≤ s) :
    x ≤ c*(1+e)*s + e^2*v := by
  nlinarith [mul_le_mul_of_nonneg_left h₂ he, mul_le_mul_of_nonneg_left hm hc]

theorem smoothIter (hc : 0 ≤ c) (hm : m ≤ s) (he : 0 ≤ e)
    (hu : u ≤ k + v) (hk : k = c*s+e*k)
    (hx : x ≤ c*m+e*u) : x ≤ k+e*v := by
  nlinarith [mul_le_mul_of_nonneg_left hm hc, mul_le_mul_of_nonneg_left hu he]

theorem compareRate (he : 0 < c) (hm : n ≤ c*m + e) (hv : e ≤ n/2) :
    n/(2*c) ≤ m := by
  rw [div_le_iff₀ (by positivity)]
  nlinarith

theorem powerError (ht : t ≤ n*c*d)
    (hr : r ≤ t*c + c*c*d) (hc : 0 ≤ c) :
    r ≤ (n+1)*c^2*d := by
  nlinarith [mul_le_mul_of_nonneg_right ht hc]

theorem strictPower (hk : u ≤ v + a) (hl : v + b < t)
    (hi : a ≤ b) : u < t := by linarith

theorem gramCross (hs : 0 ≤ s) :
    a^2 + b^2 + 2*s*a*b ≤ (1+s)*(a^2+b^2) := by
  nlinarith [mul_nonneg hs (sq_nonneg (a-b))]

theorem rateGap (hz : 0 ≤ z) (ha : u ≤ p) (hb : u ≤ 1-z+z*x)
    (hg : x+p ≤ 1+c) : u ≤ 1-z/(1+z)*(1-c) := by
  have : 0 < 1+z := by linarith
  field_simp
  nlinarith [mul_le_mul_of_nonneg_left ha hz, mul_le_mul_of_nonneg_left hg hz]

theorem noLoss (h : 1 ≤ 1-z*(1-c)) (hz : 0 < z) : 1 ≤ c := by
  nlinarith

theorem shiftedPair (hc : c ≤ 1) (hr : 0 ≤ r)
    (ha : r * (1-c) ≤ x) : r*(1-c) ≤ x ∧ 0 ≤ x := by
  exact ⟨ha, (mul_nonneg hr (sub_nonneg.mpr hc)).trans ha⟩

theorem prefixPair (hr : 0 ≤ r) (hc : c ≤ m) (hp : r * (1-c) ≤ t) :
    r*(1-m) ≤ t := by nlinarith

theorem weakNorm (ha : a ≤ b) (hb : b ≤ c) (hl : 1 ≤ a)
    (hi : c ≤ 1) : c = 1 := by linarith

theorem tailNorm (ha : 0 < h) (hp : h*s ≤ v) (hn : a ≤ s) :
    a ≤ v/h := by
  rw [le_div_iff₀ ha]
  nlinarith

theorem finiteTail (ha : a^2 ≤ x^2 * b)
    (ht : b ≤ c) : a^2 ≤ x^2*c :=
  ha.trans (mul_le_mul_of_nonneg_left ht (sq_nonneg x))

theorem endpointTV (ha : 0 < b) (hl : q*a ≤ x)
    (hu : (1-q)*a ≤ b-x) (hq : 0 ≤ q)
    (hq' : q ≤ 1) (hs : a ≤ b) :
    |x/b-q| ≤ 1-a/b := by
  rw [abs_le]
  constructor <;> field_simp <;>
    nlinarith [mul_nonneg hq (sub_nonneg.mpr hs),
      mul_nonneg (sub_nonneg.mpr hq') (sub_nonneg.mpr hs)]

theorem momentSurplus (hx : 0 ≤ x) (hx' : x ≤ 1) (hr : 1-x ≤ e) :
    (1-x)^2 ≤ e := by nlinarith

theorem posDeficit (h : 0 ≤ x) (hj : a ≤ b) :
    x*(c-b) ≤ x*(c-a) := by nlinarith

theorem absSurplus (ht : a ≤ b) (hp : b ≤ c) :
    (b-a)^2 ≤ (c-a)^2 := by nlinarith

theorem translationMeet :
    |a - min a (min b c)| ≤ |a-b|+|a-c| := by
  rcases le_total b c with l|l
  · rw [min_eq_left l]
    rcases le_total a b with k|k
    · rw [min_eq_left k]; simp; positivity
    · rw [min_eq_right k]; linarith [abs_nonneg (a-c)]
  · rw [min_eq_right l]
    rcases le_total a c with k|k
    · rw [min_eq_left k]; simp; positivity
    · rw [min_eq_right k]; linarith [abs_nonneg (a-b)]


/- Finite-sum instances of nonnegative kernel convergence and the shifted sum. -/
theorem weightError {ι : Type*} (S : Finset ι) (p X Y : ι → ℝ)
    (hp : ∀ k ∈ S, 0 ≤ p k)
    (h : ∀ k ∈ S, |X k - Y k| ≤ r) :
    |∑ k ∈ S, p k * (X k - Y k)| ≤ (∑ k ∈ S, p k) * r := by
  refine (Finset.abs_sum_le_sum_abs _ _).trans ?_
  rw [Finset.sum_mul]
  apply Finset.sum_le_sum
  intro k hk
  rw [abs_mul, abs_of_nonneg (hp k hk)]
  exact mul_le_mul_of_nonneg_left (h k hk) (hp k hk)

theorem sumCover {ι : Type*} (S : Finset ι) (p X Y : ι → ℝ)
    (hp : ∀ k ∈ S, 0 ≤ p k)
    (h : ∀ k ∈ S, q*X k ≤ Y k) :
    q * (∑ k ∈ S, p k * X k) ≤ ∑ k ∈ S, p k * Y k := by
  rw [Finset.mul_sum]
  apply Finset.sum_le_sum
  intro k hk
  rw [mul_left_comm]
  exact mul_le_mul_of_nonneg_left (h k hk) (hp k hk)

theorem prefixShift (F : ℕ → ℝ) (hF : ∀ i, 0 ≤ F i) (d N : ℕ) :
    (∑ i ∈ Finset.range N, F i) - ∑ i ∈ Finset.range d, F i ≤
      ∑ i ∈ Finset.range N, F (d+i) := by
  rw [sub_le_iff_le_add', ← Finset.sum_range_add]
  exact Finset.sum_le_sum_of_subset_of_nonneg
    (Finset.range_mono (Nat.le_add_left N d)) (fun i _ _ => hF i)

theorem belowThreshold (h : 2 < a) : a ≤ 2*|a-1| := by
  linarith [le_abs_self (a-1)]

theorem twoSideDrop (hl : a ≤ 2*x) (hr : b ≤ 2*y) (ho : c ≤ a+b) :
    c ≤ 2*(x+y) := by linarith

theorem squaredDensity (hr : 0 ≤ r) (hh : |x-y| ≤ r) (hd : |x|+|y| ≤ 2+r) :
    |x^2-y^2| ≤ r*(2+r) := by
  rw [sq_sub_sq, abs_mul, mul_comm]
  exact mul_le_mul hh ((abs_add_le x y).trans hd) (abs_nonneg _) hr

theorem roundDirection (a b c : ℝ) :
    a^2+b^2+2*a*b*c = (a+b)^2-2*a*b*(1-c) := by ring

theorem mergedGridError (hx : 0 ≤ x) (hs : r ≤ s)
    (hm : z ≤ e+x*r) : z ≤ e+x*s := by nlinarith

theorem twoTests (hm : m ≤ 1) (hn : 0 ≤ m) (he : 0 ≤ e)
    (hv : p ≤ e) (hu : r ≤ m*p) : r ≤ e := by
  nlinarith [mul_le_mul_of_nonneg_left hv hn]

theorem normNet (hh : b ≤ (1+e)*a) (hs : a ≤ 1+e) (hn : 0 ≤ e) :
    b ≤ (1+e)^2 := by nlinarith

theorem tentSqueeze (h : a ≤ x) (k : x ≤ b) (c₀ : c ≤ a) (c₁ : b ≤ c) :
    x = c := by linarith

#print axioms splitKernel
#print axioms splitTotal
#print axioms clipLow
#print axioms clipHigh
#print axioms productFailure
#print axioms disjointFilter
#print axioms averagedTents
#print axioms residualFilter
#print axioms nearConstant
#print axioms conditionalSieve
#print axioms jointRemainder
#print axioms smoothLoss
#print axioms smoothIter
#print axioms compareRate
#print axioms powerError
#print axioms strictPower
#print axioms gramCross
#print axioms rateGap
#print axioms noLoss
#print axioms shiftedPair
#print axioms prefixPair
#print axioms weakNorm
#print axioms tailNorm
#print axioms finiteTail
#print axioms endpointTV
#print axioms momentSurplus
#print axioms posDeficit
#print axioms absSurplus
#print axioms translationMeet
#print axioms weightError
#print axioms sumCover
#print axioms prefixShift
#print axioms belowThreshold
#print axioms twoSideDrop
#print axioms squaredDensity
#print axioms roundDirection
#print axioms mergedGridError
#print axioms twoTests
#print axioms normNet
#print axioms tentSqueeze

end Alcove269
