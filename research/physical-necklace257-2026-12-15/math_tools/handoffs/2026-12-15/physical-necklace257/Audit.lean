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
namespace Necklace257

/- No model of the Wilson integrals in this file. -/


variable {a b c d e f g h i j k l m n p q r s t u v w x y z : ℝ}



/- Propagating a real interval of errors from the two arms. -/
theorem armProduct (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c)
    (hx : |x| ≤ Real.sqrt a * Real.sqrt b)
    (hy : a ≤ c) (hz : b ≤ d) :
    |x| ^ 2 ≤ c * d := by
  refine le_trans (pow_le_pow_left₀ (abs_nonneg x) hx 2) ?_
  rw [mul_pow, Real.sq_sqrt ha, Real.sq_sqrt hb]
  exact mul_le_mul hy hz hb hc

theorem twoTraceErrors (ha : |a - b| ≤ x) (hb : |b - c| ≤ y) :
    |a - c| ≤ x + y := by
  rw [abs_le] at *
  constructor <;> linarith

theorem harmonicShare 
    (hs : 0 ≤ s) (hh : s * (c + 2*k + 1) ≤ k) :
    (1 - s) * (-2*k) + s*c ≤ -k := by
  linarith

theorem controlRoot (hx : 0 ≤ x) (h : x ^ 2 ≤ 0) : x = 0 := by
  nlinarith

theorem stepRecurrence (hb : 0 ≤ b) (hd : 0 ≤ d)
    (h : |x| ≤ b*d) (h₁ : b ≤ a) (h₂ : d ≤ c) : |x| ≤ a*c :=
  le_trans h (mul_le_mul h₁ h₂ hd (hb.trans h₁))

theorem noLossUnderSum {ι : Type*} (s : Finset ι)
    (m n : ι → ℝ) (h : ∀ i ∈ s, m i ≤ n i) :
    (∑ i ∈ s, m i) ≤ ∑ i ∈ s, n i :=
  Finset.sum_le_sum h

theorem jointSeparation (hb : 0 ≤ b)
    (hd : 0 ≤ d)
    (ha' : a ≤ 1) (hc' : c ≤ 1) :
    a*b + c*d ≤ b + d := by
  nlinarith [mul_le_mul_of_nonneg_right ha' hb, mul_le_mul_of_nonneg_right hc' hd]

theorem thresholdTrue (hx : x ≤ 1/2) : 1 ≤ 4*(x-1)^2 := by
  nlinarith

theorem thresholdFalse (hx : 1/2 ≤ x) : 1 ≤ 4*x^2 := by
  nlinarith

theorem summedThreshold (h : x + y ≤ a) (h₂ : b ≤ 2*x)
    (h₃ : c ≤ 2*y) : b + c ≤ 2*a := by
  linarith

theorem twoHalfReductions 
    (h₄ : a*c ≤ x) (h₅ : b*d ≤ y)
    (h₆ : z ≤ a*c+b*d) : z ≤ x+y := by
  linarith

/- Conditional contractions and domination of low density. -/
theorem smallMultiplier (ha : 0 ≤ a) (hb : 0 ≤ b)
    (h : a ≤ b*c^2) (hc : 0 ≤ c) :
    a ≤ Real.sqrt b * c * Real.sqrt a := by
  have h₁ : Real.sqrt a ≤ Real.sqrt b * c := by
    have h₂ : 0 ≤ Real.sqrt b * c := by positivity
    nlinarith [Real.sq_sqrt ha, Real.sqrt_nonneg a,
        show (Real.sqrt b * c)^2 = b*c^2 by rw [mul_pow, Real.sq_sqrt hb]]
  nlinarith [mul_le_mul_of_nonneg_right h₁ (Real.sqrt_nonneg a), Real.sq_sqrt ha]

theorem overlapEstimate (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hs : a ≤ c) (ht : b ≤ d) : a*b ≤ c*d :=
  mul_le_mul hs ht hb (ha.trans hs)

theorem fromSquareRoot (ha : 0 ≤ a)
    (hc : a ≤ b) : a ≤ Real.sqrt a * Real.sqrt b := by
  have h := mul_le_mul_of_nonneg_left (Real.sqrt_le_sqrt hc)
      (Real.sqrt_nonneg a)
  nlinarith [Real.sq_sqrt ha]

theorem boundLow (hx : 0 ≤ x) (hle : x ≤ y) :
    x ≤ Real.sqrt (x*y) := by
  have h := fromSquareRoot hx hle
  rwa [Real.sqrt_mul hx]

theorem lowTie (hx : 0 ≤ x) (hy : x ≤ y) (h : x*y ≤ e) : x^2 ≤ e := by
  nlinarith [mul_le_mul_of_nonneg_left hy hx]

theorem twoLow (hx : x ≤ 1) (hy : y ≤ 1) : x+y ≤ 1+x*y := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hx) (sub_nonneg.mpr hy)]

theorem multipleLow (hx : x ≤ 1) (hy : y ≤ 1) (hz : z ≤ 1) (hz' : 0 ≤ z)
    (hx' : 0 ≤ x) (hy' : 0 ≤ y) :
    x+y+z ≤ 1+x*y+x*z+y*z := by
  nlinarith [mul_nonneg (sub_nonneg.mpr (twoLow hx hy)) (sub_nonneg.mpr hz),
    mul_nonneg (mul_nonneg hx' hy') hz']

theorem twoPrice (hx : 2*y < x) (h : x ≤ y+z) : x ≤ 2*z := by
  linarith

theorem lossSmall (ha : 0 ≤ a) (h : x ≤ a*y) (h₁ : y ≤ 1) : x ≤ a := by
  nlinarith [mul_le_mul_of_nonneg_left h₁ ha]


/- When a joint sample is tilted only on the outer variable. -/
theorem sharedMinimum (ha : 0 ≤ x) (hb : x ≤ a) (hc : x ≤ b)
    (hp : 0 ≤ p) (hq : 0 ≤ q) :
    x * |p-q| ≤ |a*p-b*q| + (a-x)*p + (b-x)*q := by
  rw [← abs_of_nonneg ha, ← abs_mul]
  have h := mul_nonneg (sub_nonneg.mpr hb) hp
  have g := mul_nonneg (sub_nonneg.mpr hc) hq
  rw [abs_le, abs_of_nonneg ha]
  constructor <;> linarith [le_abs_self (a*p-b*q),neg_le_abs (a*p-b*q)]

theorem pairDuplicates (n : ℕ) :
    2*n ≤ 2 + n*(n-1) := by
  cases n with
  | zero => decide
  | succ m =>
    cases m with
    | zero => decide
    | succ k =>
      simp only [Nat.succ_sub_one]
      nlinarith

theorem packTwo (hx : x ≤ a) (hy : y ≤ b)
    (ha : 0 ≤ a) (hz : u+v ≤ 1)
    (hu : 0 ≤ u) (hv : 0 ≤ v) :
    x*u+y*v ≤ max a b := by
  have h := mul_le_mul_of_nonneg_right (hx.trans (le_max_left a b)) hu
  have g := mul_le_mul_of_nonneg_right (hy.trans (le_max_right a b)) hv
  have h' := mul_le_mul_of_nonneg_left hz (ha.trans (le_max_left a b))
  linarith

theorem countHigh (hs : x+y ≤ d) (hx : a ≤ b+x+y)
    (h : b ≤ c) : a-d ≤ c := by
  linarith

theorem twoSeam (hx : x + y > z) : z/2 < x ∨ z/2 < y := by
  by_cases h : z/2 < x
  · exact Or.inl h
  · exact Or.inr (by linarith)

theorem thresholdTotal (hi : 1 ≤ r - n)
    (hi' : r-n ≤ z*p) (hp : z*p < 1) : False := by
  linarith

theorem packFinite {ι : Type*} (s : Finset ι) (a b : ι → ℝ)
    (h : ∀ i ∈ s, a i ≤ m)
    (hb : ∀ i ∈ s, 0 ≤ b i) (hm : 0 ≤ m)
    (hs : (∑ i ∈ s, b i) ≤ 1) :
    (∑ i ∈ s, a i * b i) ≤ m := by
  have t : (∑ i ∈ s, a i * b i) ≤ ∑ i ∈ s, m * b i :=
    Finset.sum_le_sum (fun i hi => mul_le_mul_of_nonneg_right (h i hi) (hb i hi))
  rw [← Finset.mul_sum] at t
  exact t.trans (by nlinarith)

theorem overlapGraph (h : x+y ≤ 1) (h' : z+t ≤ 1) :
    x+y+z+t ≤ 2 := by
  linarith

theorem overlapNearest (hz : z ≤ 1)
    (hp : x+y ≤ 1) : x+y+z ≤ 2 := by
  linarith

theorem properOpen (hw : w+d < 4)
    (hb : a < d) : w+a < 4 := by
  linarith


/- NCC4, NCC6-13. Logarithms are real inputs to these finite steps. -/
theorem twoSides (hx : x^2 ≤ t) (ht : t ≤ a*b) (ha : 0 ≤ a)
    (hb : b ≤ c) : x^2 ≤ a*c :=
  hx.trans (ht.trans (mul_le_mul_of_nonneg_left hb ha))

theorem dualize (hx : x - 2*d + 2*r ≤ y + z) :
    x - y ≤ 2*d - 2*r + z := by linarith

theorem linkedPairs (ha : a = n*d+(n-1)*b)
    (hb : c = n*j+(n-1)*b) :
    c-2*a = n*(j-2*d)-(n-1)*b := by
  rw [ha,hb]; ring

theorem cycleEdge (hr : |x-y| ≤ z) :
    |(n-1)*x+y-n*x| ≤ z := by
  rw [show (n-1)*x+y-n*x = -(x-y) by ring, abs_neg]
  exact hr

theorem endpointSubtract (he : -i ≤ b) (hc : c = n*j+(n-1)*i+(n-1)*(d-i)+b) :
    n*j+(n-1)*d-i ≤ c := by
  rw [hc]; linarith

theorem finiteChain (h : n*j+(n-1)*b-i ≤ 2*(n*d+(n-1)*i)-2*r+n*c)
    (hr : -r ≤ a) (hi : 0 ≤ i) :
    n*(j+b-2*i-2*d-c) ≤ b+2*a := by
  linarith

theorem vanishingEdge (h : ∀ n : ℕ, (n:ℝ) * x ≤ a) : x ≤ 0 := by
  by_contra! hx
  obtain ⟨n, hn⟩ := exists_nat_gt (a / x)
  have ht := (div_lt_iff₀ hx).mp hn
  exact (not_lt.mpr (h n)) ht

theorem tailFive (hj : j-2*i ≤ 2*d+c)
    (ha : a ≤ d) (hb : b ≤ d) (hu : u ≤ d) (hv : 0 ≤ v) (hw : 0 ≤ w) :
    j-2*i-d+a+b+2*u-2*v-2*w ≤ c+5*d := by
  linarith

theorem entropySegment (hj : j+b ≤ 2*i+2*d+c) (hb : 0 ≤ b) (hd : d=0) :
    j ≤ 2*i+c := by linarith

theorem nonzeroTilt (ha : 0 ≤ a) (hb : 1 ≤ b) : a ≤ b * a := by
  nlinarith

theorem pairClip (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hr : 0 ≤ r) (hs : 0 ≤ s) (h : r*s = 1) :
    min a b ≤ a * min 1 r + b * min 1 s := by
  by_cases hx : 1 ≤ r
  · rw [min_eq_left hx, mul_one]
    exact le_trans (min_le_left a b) (le_add_of_nonneg_right
      (mul_nonneg hb (le_min zero_le_one hs)))
  · have hy : 1 ≤ s := by nlinarith
    rw [min_eq_left hy, mul_one]
    exact le_trans (min_le_right a b) (le_add_of_nonneg_left
      (mul_nonneg ha (le_min zero_le_one hr)))

#print axioms armProduct
#print axioms twoTraceErrors
#print axioms harmonicShare
#print axioms controlRoot
#print axioms stepRecurrence
#print axioms noLossUnderSum
#print axioms jointSeparation
#print axioms thresholdTrue
#print axioms thresholdFalse
#print axioms summedThreshold
#print axioms twoHalfReductions
#print axioms smallMultiplier
#print axioms overlapEstimate
#print axioms fromSquareRoot
#print axioms boundLow
#print axioms lowTie
#print axioms twoLow
#print axioms multipleLow
#print axioms twoPrice
#print axioms lossSmall
#print axioms sharedMinimum
#print axioms pairDuplicates
#print axioms packTwo
#print axioms countHigh
#print axioms twoSeam
#print axioms thresholdTotal
#print axioms packFinite
#print axioms overlapGraph
#print axioms overlapNearest
#print axioms properOpen
#print axioms twoSides
#print axioms dualize
#print axioms linkedPairs
#print axioms cycleEdge
#print axioms endpointSubtract
#print axioms finiteChain
#print axioms vanishingEdge
#print axioms tailFive
#print axioms entropySegment
#print axioms nonzeroTilt
#print axioms pairClip

end Necklace257
