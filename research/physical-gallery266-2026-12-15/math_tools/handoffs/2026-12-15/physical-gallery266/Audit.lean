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
namespace Gallery266

/- No model of the Wilson integrals in this file. -/


variable {a b c d e f g h i j k l m n p q r s t u v w x y z : ℝ}



theorem totalRank {ι : Type*} (I : Finset ι) (F : ι → ℝ)
    (hf : ∀ i ∈ I, F i ≤ n) :
    ∑ i ∈ I, F i ≤ (I.card : ℝ) * n := by
  simpa using (Finset.sum_le_sum hf : ∑ i ∈ I, F i ≤ ∑ _i ∈ I, n)

theorem weightedBudget {ι : Type*} (I : Finset ι) (p F w : ι → ℝ)
    (hp : ∀ i ∈ I, 0 ≤ p i) (hw : ∀ i ∈ I, w i ≤ 1)
    (hF : ∀ i ∈ I, 0 ≤ F i) (hb : ∀ i ∈ I, F i ≤ n) :
    ∑ i ∈ I, p i * (w i * F i) ≤ (∑ i ∈ I, p i) * n := by
  rw [Finset.sum_mul]
  refine Finset.sum_le_sum ?_
  intro i hi
  exact mul_le_mul_of_nonneg_left
    ((mul_le_of_le_one_left (hF i hi) (hw i hi)).trans (hb i hi)) (hp i hi)

theorem residualTower (ha : a ≤ b + c) (hb : b ≤ d) (hc : c ≤ e) :
    a ≤ d + e := ha.trans (add_le_add hb hc)

theorem compressedNorm (hb : b ^ 2 ≤ e * k) (hc : c ^ 2 ≤ r * n)
    (hx : x ^ 2 ≤ (b+c)^2) : x^2 ≤ 2 * (e * k + r * n) := by
  nlinarith [sq_nonneg (b - c)]

theorem glued (ha : 0 ≤ a) (hb : b ≤ 1) : a*b ≤ a :=
  mul_le_of_le_one_right ha hb

theorem twoArms (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : b ≤ 1) :
    0 ≤ a*b ∧ a*b ≤ a := ⟨mul_nonneg ha hb, glued ha hc⟩

theorem doubledSquare : 2 * a * b ≤ a^2 + b^2 := by nlinarith [sq_nonneg (a-b)]

theorem signedSquare : -(a^2+b^2) ≤ 2*a*b ∧ 2*a*b ≤ a^2+b^2 := by
  constructor <;> nlinarith [sq_nonneg (a+b), sq_nonneg (a-b)]

theorem testAtEnergy (h : p*x ≤ s) (hp : 0 < p) : x ≤ s/p := by
  rw [le_div_iff₀ hp]
  rwa [mul_comm]

theorem noPositiveRemainder (h : ∀ ε : ℝ, 0 < ε → x ≤ ε) : x ≤ 0 := by
  by_contra! hpos
  linarith [h (x/2) (by linarith)]

theorem rowDomination (_ha : 0 ≤ a) (h : a ^ 2 ≤ n^2 * (x*y)^2)
    (hn : 0 ≤ n) (hx : 0 ≤ x) (hy : 0 ≤ y) :
    a ≤ n * (x*y) := by
  rw [← mul_pow] at h
  have h0 : 0 ≤ n * (x*y) := by positivity
  nlinarith

theorem orderClosure (h0 : 0 ≤ a) (h : a ≤ n * z) (hz : z = 0) :
    a = 0 := by simp [hz] at h; linarith

theorem diagonalKill {ι : Type*} (I : Finset ι) (F : ι → ℝ)
    (hp : ∀ i ∈ I, 0 ≤ F i) (h : ∑ i ∈ I, F i ≤ 0) :
    ∀ i ∈ I, F i = 0 := by
  intro i hi
  exact le_antisymm ((Finset.single_le_sum hp hi).trans h) (hp i hi)

theorem noRankFactor (_hx : 0 ≤ x) (hd : 0 ≤ d)
    (hs : x^2 ≤ z*d) (hz : z ≤ x) : x ≤ d := by
  by_contra! h
  nlinarith [mul_le_mul_of_nonneg_right hz hd]

theorem massRatio (hz : 0 < z) (h : z*x ≤ z*y) : x ≤ y :=
  le_of_mul_le_mul_left h hz

theorem weightedTail (ha : a ≤ c) (hb : b ≤ d) : a+b ≤ c+d := add_le_add ha hb

theorem cutoffSmallPart (h : 0 ≤ p) (hx : x ≤ q) (h1 : p ≤ 1) (hq : 0 ≤ q) :
    p*x ≤ q := (mul_le_mul_of_nonneg_left hx h).trans (mul_le_of_le_one_left hq h1)

theorem twoReadings (hx : x = y) (h : x ≤ s) : y ≤ s := hx ▸ h

theorem finiteMenu (hp : 0 ≤ p) (h : 1-d ≤ z) :
    (1-d)*p ≤ z*p := mul_le_mul_of_nonneg_right h hp

theorem traceWithSigns (h : x = y+z) (hy : 0 ≤ y) (hz : 0 ≤ z) :
    y ≤ x ∧ z ≤ x := by constructor <;> linarith

theorem nonemptyRow (hx : x ≥ 1) (h : x ≤ a) (ha : a < 1) : False := by linarith

theorem doubledError {δ : ℝ} (h : a^2 ≤ δ^2) (hd : 0 ≤ δ) : a ≤ δ := by nlinarith

theorem residualTrace (hd : d ≤ x) (hx : x ≤ e) : d ≤ e := hd.trans hx

theorem positiveTable (h : n ≤ a*b) (ha : 0 ≤ a) (hb : b ≤ c) : n ≤ a*c :=
  h.trans (mul_le_mul_of_nonneg_left hb ha)

theorem sqrtLoss (_hx : 0 ≤ x) (hy : 0 ≤ y) (hc : x^2 ≤ y) :
    x ≤ Real.sqrt y := by nlinarith [Real.sq_sqrt hy, Real.sqrt_nonneg y]

theorem ratioTest (hp : 0 < p) (h : p*x ≤ p - r) : x ≤ 1-r/p := by
  rw [le_sub_iff_add_le, ← le_sub_iff_add_le', div_le_iff₀ hp]
  nlinarith

theorem orderedTotal (hs : a ≤ c+d) (he : c ≤ b) : a ≤ b+d := by linarith

theorem twoWallLoss (h1 : a ≤ b+c) (h2 : d ≤ e+f)
    (h3 : b ≤ d+g) : a ≤ e+f+g+c := by linarith

theorem trialApprox (_hx : 0 ≤ x) (hy : 0 ≤ y) (hl : y ≤ x) :
    (x-y)^2 ≤ x^2-x*y := by nlinarith

theorem weightedApprox {ι : Type*} (I : Finset ι) (K D : ι → ℝ)
    (hp : ∀ i ∈ I, 0 ≤ K i) (hq : ∀ i ∈ I, 0 ≤ D i)
    (h : ∀ i ∈ I, D i ≤ K i) :
    ∑ i ∈ I, (K i-D i)^2 ≤ ∑ i ∈ I, (K i^2-K i*D i) :=
  Finset.sum_le_sum (fun i hi => trialApprox (hp i hi) (hq i hi) (h i hi))

theorem truncation (hx : 0 < x) (hc : x ≤ c) (_hc0 : 0 ≤ c) :
    min x (c^2/x) = x := by
  apply min_eq_left
  rw [le_div_iff₀ hx]
  nlinarith

theorem truncDual (hx : 0 < x) (hc : c ≤ x) (hc0 : 0 ≤ c) :
    min x (c^2/x) = c^2/x := by
  apply min_eq_right
  rw [div_le_iff₀ hx]
  nlinarith

theorem finiteCapture (h : 1 - s ≤ 1-x+e) : x ≤ s+e := by linarith

theorem errorSum (h : x ≤ d + a) (hd : d ≤ s+b) (hb : b = a) :
    x ≤ s+2*a := by linarith

theorem mirrorLower (h : p^2 ≤ u) (hu : u ≤ c+d+e) : p^2 ≤ c+d+e := h.trans hu

theorem densityChain (h : a+b = s+i) (ha : a ≤ m) (hb : b ≤ m)
    (hi : -v ≤ i) : s ≤ 2*m+v := by linarith

theorem nonnegativePair (ha : 0 ≤ a) (hb : 0 ≤ b) (h : a+b ≤ 0) :
    a = 0 ∧ b = 0 := by constructor <;> linarith

theorem subtest (hz : 0 < z) (h : x ≤ z-r) : x/z ≤ 1-r/z := by
  rw [le_sub_iff_add_le, ← add_div, div_le_iff₀ hz]
  linarith

theorem tailTest (hp : x+y = 1) (hx : x ≤ e) : 1-e ≤ y := by linarith

theorem thresholdContradiction (h : p ≤ e) (hq : e ≤ q) (ht : q < p) :
    False := by linarith

#print axioms totalRank
#print axioms weightedBudget
#print axioms residualTower
#print axioms compressedNorm
#print axioms glued
#print axioms twoArms
#print axioms doubledSquare
#print axioms signedSquare
#print axioms testAtEnergy
#print axioms noPositiveRemainder
#print axioms rowDomination
#print axioms orderClosure
#print axioms diagonalKill
#print axioms noRankFactor
#print axioms massRatio
#print axioms weightedTail
#print axioms cutoffSmallPart
#print axioms twoReadings
#print axioms finiteMenu
#print axioms traceWithSigns
#print axioms nonemptyRow
#print axioms doubledError
#print axioms residualTrace
#print axioms positiveTable
#print axioms sqrtLoss
#print axioms ratioTest
#print axioms orderedTotal
#print axioms twoWallLoss
#print axioms trialApprox
#print axioms weightedApprox
#print axioms truncation
#print axioms truncDual
#print axioms finiteCapture
#print axioms errorSum
#print axioms mirrorLower
#print axioms densityChain
#print axioms nonnegativePair
#print axioms subtest
#print axioms tailTest
#print axioms thresholdContradiction

end Gallery266
