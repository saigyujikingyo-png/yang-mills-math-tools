import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/- Scalars and finite sums. The two Wilson cuts and the limiting arguments are in README. -/
noncomputable section
namespace Seam205
open Finset
variable {ι κ : Type*}

theorem crossedRoots (a b c d : ℝ)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c) :
    Real.sqrt (a*b) * Real.sqrt (c*d) =
      Real.sqrt (a*d) * Real.sqrt (c*b) := by
  rw [Real.sqrt_mul ha, Real.sqrt_mul ha, mul_comm c b, Real.sqrt_mul hb, Real.sqrt_mul hc]
  ring

theorem positiveCross (a b c d : ℝ)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c) (hd : 0 ≤ d) :
    2 * (Real.sqrt (a*b) * Real.sqrt (c*d)) ≤ a*d + c*b := by
  rw [crossedRoots a b c d ha hb hc]
  nlinarith [Real.sq_sqrt (mul_nonneg ha hd), Real.sq_sqrt (mul_nonneg hc hb),
    sq_nonneg (Real.sqrt (a*d) - Real.sqrt (c*b))]

theorem crossIntegral (s : Finset ι) (f g h w : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i)
    (hfg : ∀ i ∈ s, 2 * f i ≤ g i + h i) :
    2 * ∑ i ∈ s, w i * f i ≤
      (∑ i ∈ s, w i * g i) + ∑ i ∈ s, w i * h i := by
  rw [mul_sum, ← sum_add_distrib]
  apply sum_le_sum
  intro i hi
  convert mul_le_mul_of_nonneg_left (hfg i hi) (hw i hi) using 1 <;> ring

theorem rankOnePair (s : Finset ι) (t : Finset κ) (f p : ι → ℝ) (g q : κ → ℝ) :
    (∑ i ∈ s, ∑ j ∈ t, (f i * g j)*(p i*q j)) =
    (∑ i ∈ s, f i*p i) * ∑ j ∈ t, g j*q j := by
  rw [sum_mul]
  apply sum_congr rfl
  intro i _
  rw [mul_sum]
  exact sum_congr rfl fun j _ => by ring

theorem rankOneCost (s : Finset ι) (a b : ι → ℝ)
    (h : ∑ i ∈ s, (b i)^2 ≤ 1) :
    (∑ i ∈ s, a i * b i)^2 ≤ ∑ i ∈ s, (a i)^2 := by
  apply le_trans (Finset.sum_mul_sq_le_sq_mul_sq s a b)
  exact mul_le_of_le_one_right (sum_nonneg fun i _ => sq_nonneg _) h

theorem fibreBound (s : Finset ι) (t : Finset κ) (x y : ι → κ → ℝ)
    (h : ∀ i ∈ s, ∑ j ∈ t, (x i j)^2 ≤ ∑ j ∈ t, (y i j)^2) :
    ∑ i ∈ s, ∑ j ∈ t, (x i j)^2 ≤ ∑ i ∈ s, ∑ j ∈ t, (y i j)^2 :=
  sum_le_sum h

theorem pairedBound (s : Finset ι) (a b : ι → ℝ) (c d : ℝ)
    (ha : ∑ i ∈ s, (a i)^2 ≤ c) (hb : ∑ i ∈ s, (b i)^2 ≤ d) :
    (∑ i ∈ s, a i*b i)^2 ≤ c*d := by
  apply le_trans (Finset.sum_mul_sq_le_sq_mul_sq s a b)
  exact mul_le_mul ha hb (sum_nonneg fun i _ => sq_nonneg _) ((sum_nonneg fun i _ => sq_nonneg _).trans ha)

theorem thermalSquare (s : Finset ι) (a : ι → ℝ) (h : ∀ i ∈ s, 0 ≤ a i) :
    ∑ i ∈ s, (a i)^2 ≤ (∑ i ∈ s, a i)^2 := by
  rw [sq, sum_mul]
  apply sum_le_sum
  intro i hi
  rw [sq]
  exact mul_le_mul_of_nonneg_left (single_le_sum h hi) (h i hi)

theorem traceContract (s : Finset ι) (a m : ι → ℝ) (h : ∀ i ∈ s, 0 ≤ a i)
    (k : ∀ i ∈ s, m i ≤ 1) :
    ∑ i ∈ s, a i*m i ≤ ∑ i ∈ s, a i :=
  sum_le_sum fun i hi => mul_le_of_le_one_right (h i hi) (k i hi)

theorem cycleCost (s : Finset ι) (a k : ι → ℝ) (c e : ℝ)
    (h : ∀ i ∈ s, a i ≤ c * k i + e) :
    ∑ i ∈ s, a i ≤ c * (∑ i ∈ s, k i) + (s.card : ℝ)*e := by
  have u := sum_le_sum h
  rwa [sum_add_distrib, ← mul_sum, sum_const, nsmul_eq_mul] at u

theorem linearCancel (a k b g T q d A : ℝ) (h : T = q*(b+g)) (hA : A = a*k+d) :
    q*g*A + b*(a*k*q) - T*A = -(q*b)*d := by rw [h,hA]; ring

theorem sparseDefect (r n c b e : ℝ) (h : r ≤ e*n)
    (hb : 0 ≤ b) (hc : 0 ≤ c) : b * r * c ≤ b * e * n * c := by
  nlinarith [mul_le_mul_of_nonneg_right h (mul_nonneg hb hc)]

theorem cycleCountBudget (s : Finset ι) (w : ι → ℝ) (z : ℝ) (h : ∀ i ∈ s, z ≤ w i) :
    (s.card : ℝ) * z ≤ ∑ i ∈ s, w i := by
  simpa using sum_le_sum h

theorem insertionRecurrence (u t n : ℝ) : t*u+n*u=(t+n)*u := by ring

theorem mlError (x y : ℝ) (hx : 0 ≤ x) (hxy : x ≤ y) :
    x ≤ Real.sqrt (x*y) := by
  have h := mul_le_mul_of_nonneg_left hxy hx
  nlinarith [Real.sq_sqrt (mul_nonneg hx (hx.trans hxy)), Real.sqrt_nonneg (x*y)]

theorem priorLoss (w a b d : ℝ) (h : a ≤ b+d) (hw : 0 ≤ w) :
    w*a ≤ w*b+w*d := by nlinarith [mul_le_mul_of_nonneg_left h hw]

theorem overlapFloor (x y z a b u : ℝ)
    (hx : z ≤ x) (hy : z ≤ y) (hz : 0 ≤ z)
    (ha : u ≤ a) (hb : u ≤ b) (hu : 0 ≤ u) :
    z*u^2 ≤ Real.sqrt (x*y) * (a*b) := by
  have he := mul_le_mul hx hy hz (hz.trans hx)
  have hl : z ≤ Real.sqrt (x*y) := by
    nlinarith [Real.sq_sqrt (mul_nonneg (hz.trans hx) (hz.trans hy)),
      Real.sqrt_nonneg (x*y)]
  rw [sq]
  exact mul_le_mul hl (mul_le_mul ha hb hu (hu.trans ha)) (mul_nonneg hu hu)
    (Real.sqrt_nonneg _)

theorem minLoss (m x y : ℝ) : m ≤ min x y + |m-x| + |m-y| := by
  rcases le_total x y with h | h
  · rw [min_eq_left h]; linarith [le_abs_self (m-x), abs_nonneg (m-y)]
  · rw [min_eq_right h]; linarith [le_abs_self (m-y), abs_nonneg (m-x)]

theorem manyHits (n : ℕ) : (n : ℝ) ≤ 1 + (n : ℝ)*((n : ℝ)-1)/2 := by
  rcases n with _|n
  · norm_num
  rcases n with _|n
  · norm_num
  simp only [Nat.cast_succ]
  nlinarith [show (0:ℝ) ≤ n by positivity]

theorem averageHits (m b x : ℝ) (hm : 0 < m)
    (h : m*x ≤ 1 + m*m*b) : x ≤ 1/m + m*b := by
  apply (le_of_mul_le_mul_left _ hm)
  field_simp
  nlinarith

theorem likelihoodLoss (p q u : ℝ) (hp : 0 ≤ p) (hq : 0 ≤ q)
    (hu : 0 < u) (h : p ≤ u^2*q) : p ≤ u * Real.sqrt (p*q) := by
  nlinarith [Real.sq_sqrt (mul_nonneg hp hq), Real.sqrt_nonneg (p*q),
    mul_le_mul_of_nonneg_left h hp, mul_nonneg hu.le (Real.sqrt_nonneg (p*q)),
    congrArg (fun a : ℝ => u^2 * a) (Real.sq_sqrt (mul_nonneg hp hq))]

theorem lowRankCost (x k a : ℝ) (hk : 0 ≤ k) (h : x ≤ k*a) (ha : a ≤ 1) :
    x ≤ k := h.trans (mul_le_of_le_one_right hk ha)

theorem gapSplit (x y r s : ℝ) (h : |x-y| ≤ r) (h' : |y| ≤ s) :
    |x| ≤ r+s := by rw [abs_le] at h h' ⊢; constructor <;> linarith

theorem markerDomination (a b m : ℝ) (hm : 0 < m)
    (h : a ≤ m*b) : a/m ≤ b := by
  rwa [div_le_iff₀ hm, mul_comm]

theorem residualOnce (s : Finset ι) (f g : ι → ℝ) (a b c : ℝ)
    (h : ∀ i ∈ s, f i ≤ g i + a) (h' : b ≤ ∑ i ∈ s, f i + c) :
    b ≤ (∑ i ∈ s, g i) + (s.card:ℝ)*a + c := by
  have u := sum_le_sum h
  rw [sum_add_distrib, sum_const, nsmul_eq_mul] at u
  linarith

theorem markerCollision (s : Finset ι) (p m : ι → ℝ)
    (h : ∀ i ∈ s, 0 ≤ p i) (k : ∀ i ∈ s, p i ≤ m i) :
    ∑ i ∈ s, (p i)^2 ≤ ∑ i ∈ s, (m i)^2 :=
  sum_le_sum fun i hi => pow_le_pow_left₀ (h i hi) (k i hi) 2

theorem clockScale (n v e : ℝ) (hv : 0 ≤ v) (he : 0 ≤ e)
    (h : n^2*v ≤ e^2) : n * Real.sqrt v ≤ e := by
  have u := congrArg (fun x : ℝ => n^2 * x) (Real.sq_sqrt hv)
  nlinarith

theorem varianceUnion (m b k z : ℝ) (hk : 0 < k)
    (h : m*b ≤ z*k^2) : m*(b/k^2) ≤ z := by
  rw [← mul_div_assoc, div_le_iff₀ (by positivity : 0 < k^2)]
  exact h

#print axioms crossedRoots
#print axioms positiveCross
#print axioms crossIntegral
#print axioms rankOnePair
#print axioms rankOneCost
#print axioms fibreBound
#print axioms pairedBound
#print axioms thermalSquare
#print axioms traceContract
#print axioms cycleCost
#print axioms linearCancel
#print axioms sparseDefect
#print axioms cycleCountBudget
#print axioms insertionRecurrence
#print axioms mlError
#print axioms priorLoss
#print axioms overlapFloor
#print axioms minLoss
#print axioms manyHits
#print axioms averageHits
#print axioms likelihoodLoss
#print axioms lowRankCost
#print axioms gapSplit
#print axioms markerDomination
#print axioms residualOnce
#print axioms markerCollision
#print axioms clockScale
#print axioms varianceUnion

end Seam205
