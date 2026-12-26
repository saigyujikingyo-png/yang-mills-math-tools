import Mathlib.Analysis.MeanInequalities
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Real scalar and finite-kernel checks. Counting measure, with any density
   of the base included in the sums. -/
noncomputable section
namespace Instrument217
open Finset
variable {ι κ μ : Type*}

-- Conditional likelihood comparison and a one-sided product bound.
theorem returnFactor (a b k r z m : ℝ) (ha : 0 < a) (hb : 0 < b)
    (hk : 0 < k) (hz : 0 < z) (hm : 0 < m) :
    (k*r/z) / (a*k*b/m) = m/z * (r/(a*b)) := by
  field_simp

theorem envelope (x y q r : ℝ) (hx : 0 < x) (hy : 0 < y)
    (hq : 0 ≤ q) (hr : r^2 ≤ x^2*y^2) :
    q*r ≤ q*(x*y) := by
  apply mul_le_mul_of_nonneg_left _ hq
  nlinarith [sq_nonneg (r-x*y), mul_pos hx hy]

theorem infoRatio (p px py pf q qx qy qf : ℝ)
    (hpx : 0 < px) (hpy : 0 < py) (hq : 0 < q)
    (hqx : 0 < qx) (hqy : 0 < qy) (hqf : 0 < qf) :
    (p*pf/(px*py)) / (q*qf/(qx*qy)) =
      (p/q)*(pf/qf)/((px/qx)*(py/qy)) := by
  field_simp

theorem finiteCauchy {α : Type*} (s : Finset α) (a b c : α → ℝ)
    (ha : ∀ i ∈ s, 0 ≤ a i) (hb : ∀ i ∈ s, 0 ≤ b i)
    (hc : ∀ i ∈ s, (c i)^2 ≤ a i*b i) :
    (∑ i ∈ s, c i)^2 ≤ (∑ i ∈ s, a i)*(∑ i ∈ s, b i) :=
  sum_sq_le_sum_mul_sum_of_sq_le_mul s ha hb hc

theorem directRatioCell (p w a b c : ℝ) (ha : 0 < a) (hb : 0 < b)
    (hw : w ≤ c) :
    p^2*(w/(a*b)) ≤ c*(p/a)*(p/b) := by
  field_simp
  nlinarith [mul_le_mul_of_nonneg_left hw (sq_nonneg p)]

theorem reverseRatioCell (q w a b : ℝ) (hw : 0 < w) :
    (q*w)^2*(a*b/w) = (q*a)*(q*w*b) := by
  field_simp

theorem removeCell (p q px py a b : ℝ)
    (hpx : 0 < px) (hpy : 0 < py) (hp : 0 ≤ p)
    (hq : 0 ≤ q) (hpq : q ≤ p) (hdom : q ≤ a*b) :
    q^2*(p/(px*py)) ≤ (p*(a/px))*(p*(b/py)) := by
  have h : q*q ≤ p*(a*b) := mul_le_mul hpq hdom hq hp
  field_simp
  nlinarith [mul_le_mul_of_nonneg_left h hp]

theorem marginalCancel (s : Finset ι) (p : ι → ℝ) (a x : ℝ)
    (hx : 0 < x) (h : ∑ i ∈ s, p i = x) :
    ∑ i ∈ s, p i*(a/x) = a := by
  rw [← sum_mul, h]
  field_simp

theorem finiteRemoval (s : Finset ι) (t : Finset κ)
    (p q j : ι → κ → ℝ) (px a : ι → ℝ) (py b : κ → ℝ)
    (hp : ∀ i ∈ s, ∀ l ∈ t, 0 ≤ p i l)
    (hq : ∀ i ∈ s, ∀ l ∈ t, 0 ≤ q i l)
    (ha : ∀ i ∈ s, 0 ≤ a i) (hb : ∀ l ∈ t, 0 ≤ b l)
    (hx : ∀ i ∈ s, 0 < px i) (hy : ∀ l ∈ t, 0 < py l)
    (hrow : ∀ i ∈ s, ∑ l ∈ t, p i l = px i)
    (hcol : ∀ l ∈ t, ∑ i ∈ s, p i l = py l)
    (hpq : ∀ i ∈ s, ∀ l ∈ t, q i l ≤ p i l)
    (hdom : ∀ i ∈ s, ∀ l ∈ t, q i l ≤ a i*b l)
    (hj : ∀ i ∈ s, ∀ l ∈ t, (j i l)^2 = p i l/(px i*py l)) :
    (∑ i ∈ s, ∑ l ∈ t, q i l*j i l)^2 ≤
        (∑ i ∈ s, a i)*(∑ l ∈ t, b l) := by
  let A := fun i l => p i l*(a i/px i)
  let B := fun i l => p i l*(b l/py l)
  have hA : ∀ i ∈ s, ∀ l ∈ t, 0 ≤ A i l := fun i hi l hl =>
    mul_nonneg (hp i hi l hl) (div_nonneg (ha i hi) (hx i hi).le)
  have hB : ∀ i ∈ s, ∀ l ∈ t, 0 ≤ B i l := fun i hi l hl =>
    mul_nonneg (hp i hi l hl) (div_nonneg (hb l hl) (hy l hl).le)
  have r : ∑ i ∈ s, ∑ l ∈ t, A i l = ∑ i ∈ s, a i := by
    exact sum_congr rfl fun i hi => marginalCancel t (p i) _ _ (hx i hi) (hrow i hi)
  have c : ∑ i ∈ s, ∑ l ∈ t, B i l = ∑ l ∈ t, b l := by
    rw [sum_comm]
    exact sum_congr rfl fun l hl =>
      marginalCancel s (fun i => p i l) _ _ (hy l hl) (hcol l hl)
  rw [← r, ← c]
  refine finiteCauchy s _ _ _
    (fun i hi => sum_nonneg (hA i hi)) (fun i hi => sum_nonneg (hB i hi)) ?_
  intro i hi
  refine finiteCauchy t _ _ _ (hA i hi) (hB i hi) ?_
  intro l hl
  rw [mul_pow, hj i hi l hl]
  exact removeCell _ _ _ _ _ _ (hx i hi) (hy l hl) (hp i hi l hl)
    (hq i hi l hl) (hpq i hi l hl) (hdom i hi l hl)

theorem averageRemoval (s : Finset ι) (p a x : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (ha : ∀ i ∈ s, 0 ≤ a i)
    (hn : ∑ i ∈ s, p i = 1)
    (hx : ∀ i ∈ s, (x i)^2 ≤ a i) :
    (∑ i ∈ s, p i*x i)^2 ≤ ∑ i ∈ s, p i*a i := by
  have h := finiteCauchy s p (fun i => p i*a i) (fun i => p i*x i) hp
    (fun i hi => mul_nonneg (hp i hi) (ha i hi)) (fun i hi => by
      rw [mul_pow]
      exact (mul_le_mul_of_nonneg_left (hx i hi) (sq_nonneg (p i))).trans_eq (by ring))
  rwa [hn, one_mul] at h

theorem meanChange (p a b d : ℝ) (ha : a ≤ p) (hb : b ≤ p)
    (hda : d ≤ a) (hdb : d ≤ b) : |p+d-a-b| ≤ p-d := by
  rw [abs_le]
  constructor <;> linarith

-- Common positive heat kernel, with diagonal normalization.
theorem overlapArithmetic (a b w : ℝ) (hw : 0 ≤ w)
    (hw2 : w*w = a*b) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    2*(a*b) ≤ w*(a+b) := by
  have h : 2*w ≤ a+b := by nlinarith [sq_nonneg (a-b)]
  nlinarith [mul_le_mul_of_nonneg_left h hw]

theorem overlapSwap (a b c d w z : ℝ) (hw : w*w = a*b)
    (hz : z*z = c*d) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hc : 0 ≤ c) (hd : 0 ≤ d) :
    2*(w*z) ≤ a*d+b*c := by
  have h : (w*z)^2 = a*d*(b*c) := by
    calc
      _ = (w*w)*(z*z) := by ring
      _ = _ := by rw [hw, hz]; ring
  nlinarith [sq_nonneg (a*d-b*c), mul_nonneg ha hd, mul_nonneg hb hc]

theorem overlapKernel (s : Finset ι) (u v w : ι → ℝ) (k : ι → ι → ℝ)
    (hu : ∀ i ∈ s, 0 ≤ u i) (hv : ∀ i ∈ s, 0 ≤ v i)
    (hw : ∀ i ∈ s, w i*w i = u i*v i)
    (hk : ∀ i ∈ s, ∀ j ∈ s, 0 ≤ k i j)
    (hs : ∀ i ∈ s, ∀ j ∈ s, k i j = k j i) :
    (∑ i ∈ s, ∑ j ∈ s, w i*k i j*w j) ≤
      ∑ i ∈ s, ∑ j ∈ s, u i*k i j*v j := by
  have e : (∑ i ∈ s, ∑ j ∈ s, v i*k i j*u j) =
      ∑ i ∈ s, ∑ j ∈ s, u i*k i j*v j := by
    rw [sum_comm]
    exact sum_congr rfl fun i hi => sum_congr rfl fun j hj => by
      rw [hs j hj i hi]; ring
  have h : 2*(∑ i ∈ s, ∑ j ∈ s, w i*k i j*w j) ≤
      (∑ i ∈ s, ∑ j ∈ s, u i*k i j*v j) +
      ∑ i ∈ s, ∑ j ∈ s, v i*k i j*u j := by
    rw [mul_sum, ← sum_add_distrib]
    refine sum_le_sum (fun i hi => ?_)
    rw [mul_sum, ← sum_add_distrib]
    refine sum_le_sum (fun j hj => ?_)
    have hh := overlapSwap _ _ _ _ _ _ (hw i hi) (hw j hj)
      (hu i hi) (hv i hi) (hu j hj) (hv j hj)
    linarith [mul_le_mul_of_nonneg_left hh (hk i hi j hj)]
  linarith

theorem overlapSmoothing (s : Finset ι) (u v w : ι → ℝ)
    (hu : ∀ i ∈ s, 0 ≤ u i) (hv : ∀ i ∈ s, 0 ≤ v i)
    (hw : ∀ i ∈ s, 0 ≤ w i)
    (he : ∀ i ∈ s, w i*w i = u i*v i)
    (a b : ℝ) (ha : ∑ i ∈ s, w i*u i ≤ a)
    (hb : ∑ i ∈ s, w i*v i ≤ b) :
    2*(∑ i ∈ s, u i*v i) ≤ a+b := by
  have h : 2*(∑ i ∈ s, u i*v i) ≤
      (∑ i ∈ s, w i*u i)+(∑ i ∈ s, w i*v i) := by
    rw [mul_sum, ← sum_add_distrib]
    exact sum_le_sum fun i hi =>
      (overlapArithmetic _ _ _ (hw i hi) (he i hi) (hu i hi) (hv i hi)).trans_eq
        (by ring)
  linarith

theorem smoothingSquare (x a b z : ℝ) (hx : 0 ≤ x)
    (h : 2*x ≤ a+b) (ha : a^2 ≤ z) (hb : b^2 ≤ z) :
    x^2 ≤ z := by nlinarith [sq_nonneg (a-b)]

theorem doubleTime (s : Finset ι) (p x : ι → ℝ) (hp : ∀ i ∈ s, 0 ≤ p i)
    (z : ℝ) (hz : ∑ i ∈ s, p i = z) (h : 0 ≤ z)
    (hh : z^2 ≤ ∑ i ∈ s, p i*x i) :
    z^3 ≤ ∑ i ∈ s, p i*(x i)^2 := by
  have h1 := finiteCauchy s p (fun i => p i*(x i)^2) (fun i => p i*x i)
    hp (fun i hi => mul_nonneg (hp i hi) (sq_nonneg _))
    (fun i _ => le_of_eq (by ring))
  rw [hz] at h1
  rcases h.eq_or_lt with h0|h0
  · have h2 : 0 ≤ ∑ i ∈ s, p i*(x i)^2 :=
      sum_nonneg fun i hi => mul_nonneg (hp i hi) (sq_nonneg _)
    rw [← h0]
    simpa using h2
  apply le_of_mul_le_mul_left _ h0
  calc
    _ = (z^2)^2 := by ring
    _ ≤ _ := pow_le_pow_left₀ (sq_nonneg _) hh 2
    _ ≤ _ := h1

theorem shiftedRecurrence (x y z h : ℝ)
    (hh : 0 ≤ h) (h1 : x ≤ h) (h2 : y ≤ 7*h) (h3 : z ≤ 6*y+x) :
    z ≤ 7*(7*h) := by linarith

theorem binomialTailScale (l n s t : ℝ) (hl : 0 < l) (hs : 0 < s)
    (ht : 0 < t) (hn : 0 < n) (hh : l ≤ 16*n*s/t) :
    n*t/(16*s) ≤ n^2/l := by
  rw [le_div_iff₀ hl, div_mul_eq_mul_div, div_le_iff₀ (by positivity)]
  rw [le_div_iff₀ ht] at hh
  nlinarith [mul_le_mul_of_nonneg_left hh hn.le]

theorem binomialNode (t r g : ℝ) (ht : 24 ≤ t)
    (hr : t/2 ≤ r) (hg : r-t/8-1 ≤ g) : t-r ≤ 2*g := by linarith

theorem splitEvent (p q a x ε : ℝ) (he : 0 < ε) (h : q ≤ x+a)
    (hx : ε*x ≤ p) : q ≤ p/ε+a := by
  have h1 : x ≤ p/ε := (le_div_iff₀ he).mpr (by linarith)
  linarith

-- Causal kernels and the positive-part recurrence.
theorem doobStep (a b c d x y : ℝ) (hb : 0 < b) (hc : 0 < c) :
    (x*b/(a:ℝ))*(y*c/b)*(d/c) = x*y*d/a := by
  simp only [div_eq_mul_inv]
  field_simp

theorem normalKernel (s : Finset ι) (u k : ι → ℝ) (p q : ℝ)
    (hp : 0 < p) (hq : 0 < q) (h : ∑ i ∈ s, u i*k i = p*q) :
    ∑ i ∈ s, u i*k i/(p*q) = 1 := by
  rw [← sum_div, h, div_self (by positivity)]

theorem forwardMass (s : Finset ι) (t : Finset κ) (u g : ι → ℝ)
    (k : ι → κ → ℝ) (r : κ → ℝ)
    (h : ∀ j ∈ t, ∑ i ∈ s, u i*g i*k i j = r j) :
    ∑ j ∈ t, r j = ∑ i ∈ s, u i*g i*(∑ j ∈ t, k i j) := by
  simp_rw [mul_sum]
  rw [sum_comm]
  exact sum_congr rfl fun j hj => (h j hj).symm

theorem filterRatio (p q r t : ℝ) (hp : 0 < p) (hq : 0 < q)
    (ht : 0 < t) : (r/(p*q))/(t/p) = r/t/q := by
  field_simp

theorem ratioProduct (x p q z : ℝ) (hp : 0 < p) :
    p*(x/p-q)*z = (x-p*q)*z := by
  field_simp

theorem positiveSubtract (x y a b : ℝ) (h : y ≤ x) (hy : 0 ≤ y)
    (hb : 0 ≤ b) (hh : x ≤ y+a) :
    0 ≤ max (y-b) 0 ∧ max (y-b) 0 ≤ x ∧ x ≤ max (y-b) 0 + (a+b) := by
  have h1 : y-b ≤ max (y-b) 0 := le_max_left _ _
  exact ⟨le_max_right _ _, max_le (by linarith) (by linarith), by linarith⟩

theorem positiveTransport (s : Finset ι) (l x y : ι → ℝ)
    (a : ℝ) (hl : ∀ i ∈ s, 0 ≤ l i) (hn : ∑ i ∈ s, l i = 1)
    (h : ∀ i ∈ s, x i ≤ y i+a) :
    ∑ i ∈ s, l i*x i ≤ (∑ i ∈ s, l i*y i)+a := by
  calc
    _ ≤ ∑ i ∈ s, l i*(y i+a) :=
      sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (h i hi) (hl i hi)
    _ = _ := by simp only [mul_add, sum_add_distrib, ← sum_mul, hn, one_mul]

theorem clippedInduction (s : Finset ι) (l x y : ι → ℝ)
    (a b : ℝ) (hb : 0 ≤ b)
    (hl : ∀ i ∈ s, 0 ≤ l i) (hn : ∑ i ∈ s, l i = 1)
    (hy : ∀ i ∈ s, 0 ≤ y i) (h : ∀ i ∈ s, y i ≤ x i)
    (hh : ∀ i ∈ s, x i ≤ y i+a) :
    0 ≤ max ((∑ i ∈ s, l i*y i)-b) 0 ∧
    max ((∑ i ∈ s, l i*y i)-b) 0 ≤ ∑ i ∈ s, l i*x i ∧
    (∑ i ∈ s, l i*x i) ≤ max ((∑ i ∈ s, l i*y i)-b) 0 + (a+b) :=
  positiveSubtract _ _ _ _
    (sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (h i hi) (hl i hi))
    (sum_nonneg fun i hi => mul_nonneg (hl i hi) (hy i hi)) hb
    (positiveTransport s l x y a hl hn hh)

theorem surviveRatio (x b : ℝ) (hx : 0 < x) :
    x*max (1-b/x) 0 = max (x-b) 0 := by
  rcases le_total x b with h|h
  · rw [max_eq_right (show 1-b/x ≤ 0 by
      have : 1 ≤ b/x := (le_div_iff₀ hx).mpr (by linarith)
      linarith), max_eq_right (by linarith : x-b ≤ 0), mul_zero]
  · rw [max_eq_left (show 0 ≤ 1-b/x by
      have : b/x ≤ 1 := (div_le_iff₀ hx).mpr (by linarith)
      linarith), max_eq_left (by linarith : 0 ≤ x-b)]
    field_simp

theorem surviveBound (x g b : ℝ) (hx : 0 < x) (h : x ≤ g)
    (hb : 0 ≤ b) : max (1-b/x) 0 ≤ max (1-b/g) 0 := by
  exact max_le_max (sub_le_sub_left
    (div_le_div_of_nonneg_left hb hx h) 1) le_rfl

theorem terminalCut (l r b : ℝ) (hl : 0 < l) (hr : 0 < r) :
    max (l*r-b*l) 0/(l*r) = max (1-b/r) 0 := by
  rw [← surviveRatio (l*r) (b*l) (by positivity)]
  have h1 : b*l/(l*r) = b/r := by field_simp
  rw [h1, mul_comm, mul_div_cancel_right₀ _ (by positivity)]

theorem terminalSurvival (x b r : ℝ) (hx : x ≤ r+b) :
    max (x-b) 0 ≤ max r 0 :=
  max_le_max (by linarith) le_rfl

theorem foldBudget (s : Finset ι) (x b : ι → ℝ)
    (c : ℝ) (h : ∀ i ∈ s, x i ≤ c*b i) (hb : ∑ i ∈ s, b i = 1) :
    ∑ i ∈ s, x i ≤ c := by
  apply (sum_le_sum h).trans
  rw [← mul_sum, hb, mul_one]

theorem oneTest (x y a h : ℝ) (hh : 0 ≤ h) (hl : h ≤ 1)
    (hy : 0 ≤ y) (hx : x ≤ y+a) : x*h ≤ y+a*h := by
  linarith [mul_le_mul_of_nonneg_right hx hh, mul_le_mul_of_nonneg_left hl hy]

theorem clippedTest (s : Finset ι) (p x y h : ι → ℝ) (a t : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hy : ∀ i ∈ s, 0 ≤ y i)
    (hh : ∀ i ∈ s, 0 ≤ h i) (hl : ∀ i ∈ s, h i ≤ 1)
    (hx : ∀ i ∈ s, x i ≤ y i+a) (ha : 0 ≤ a)
    (ht : ∑ i ∈ s, p i*h i ≤ t) :
    ∑ i ∈ s, p i*x i*h i ≤ (∑ i ∈ s, p i*y i)+t*a := by
  calc
    _ ≤ ∑ i ∈ s, p i*(y i+a*h i) := by
      refine sum_le_sum (fun i hi => ?_)
      rw [mul_assoc]
      exact mul_le_mul_of_nonneg_left
        (oneTest _ _ _ _ (hh i hi) (hl i hi) (hy i hi) (hx i hi)) (hp i hi)
    _ = (∑ i ∈ s, p i*y i)+(∑ i ∈ s, p i*h i)*a := by
      rw [sum_mul, ← sum_add_distrib]
      exact sum_congr rfl fun _ _ => by ring
    _ ≤ _ := by gcongr

theorem optimumValue (s : Finset ι) (p x h : ι → ℝ) (a t : ℝ)
    (ht : ∑ i ∈ s, p i*h i = t)
    (hx : ∀ i ∈ s, (x i-a)*h i = max (x i-a) 0) :
    ∑ i ∈ s, p i*x i*h i = (∑ i ∈ s, p i*max (x i-a) 0)+t*a := by
  rw [← ht, sum_mul, ← sum_add_distrib]
  exact sum_congr rfl fun i hi => by rw [← hx i hi]; ring

theorem levelSet (x a : ℝ) (h : a < x) :
    (x-a)*1 = max (x-a) 0 := by rw [max_eq_left (by linarith), mul_one]

theorem levelTie (a h : ℝ) : (a-a)*h = max (a-a) 0 := by simp

theorem levelComplement (x a : ℝ) (h : x < a) :
    (x-a)*0 = max (x-a) 0 := by rw [max_eq_right (by linarith), mul_zero]

theorem quantileFraction (x y t : ℝ) (hx : x ≤ t) (hy : t ≤ x+y)
    (h : 0 < y) : 0 ≤ (t-x)/y ∧ (t-x)/y ≤ 1 ∧ x+y*((t-x)/y) = t := by
  refine ⟨div_nonneg (by linarith) h.le, (div_le_iff₀ h).mpr (by linarith), ?_⟩
  field_simp
  ring

theorem dualHigh (s : Finset ι) (p x : ι → ℝ) (b : ℝ)
    (hb : 0 < b) (hp : ∀ i ∈ s, 0 ≤ p i) (hx : ∀ i ∈ s, b ≤ x i)
    (hn : ∑ i ∈ s, p i*x i ≤ 1) :
    ∑ i ∈ s, p i ≤ 1/b := by
  apply (le_div_iff₀ hb).mpr
  rw [sum_mul]
  exact (sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (hx i hi) (hp i hi)).trans hn

theorem tailSqueeze (a b t p r : ℝ) (ha : 0 < a)
    (h : a*p ≤ b) (hq : r ≤ t+p) : r ≤ t+b/a := by
  have h1 : p ≤ b/a := (le_div_iff₀ ha).mpr (by linarith)
  linarith

theorem conditionalBudget (s : Finset ι) (z l a : ι → ℝ)
    (p : ℝ) (hl : ∀ i ∈ s, z i*l i = p*a i) :
    ∑ i ∈ s, z i*l i = p*(∑ i ∈ s, a i) := by
  rw [mul_sum]
  exact sum_congr rfl hl

theorem survivalMeasure (x g u b : ℝ) (h : g*u = x)
    (hg : 0 < g) (hu : 0 < u) :
    g*u * max (1-b/x) 0 = max (x-b) 0 := by
  rw [h]
  exact surviveRatio _ _ (h ▸ mul_pos hg hu)

theorem survivalProbability (x a : ℝ) (ha : 0 ≤ a) (hx : 0 < x) :
    0 ≤ max (1-a/x) 0 ∧ max (1-a/x) 0 ≤ 1 :=
  ⟨le_max_right _ _, max_le (by linarith [div_nonneg ha hx.le]) (by norm_num)⟩

theorem adaptiveScale (l x a : ℝ) (hl : 0 < l) (hx : 0 < x) :
    a*l/(l*x) = a/x := by field_simp

theorem overlapCut (u v a : ℝ) (hu : 0 ≤ u)
    (ha : 0 ≤ a) (h1 : a ≤ 1) :
    a*min u v ≤ min u (a*v) := by
  apply le_min
  · exact (mul_le_mul_of_nonneg_left (min_le_left u v) ha).trans
      (by nlinarith)
  · exact mul_le_mul_of_nonneg_left (min_le_right u v) ha

theorem massSplit (u a : ℝ) :
    max (u-a) 0 = u-min u a := by
  rcases le_total u a with h|h
  · rw [min_eq_left h, max_eq_right (by linarith)]; ring
  · rw [min_eq_right h, max_eq_left (by linarith)]

theorem survivalLoss (m u v a : ℝ) (h : 0 ≤ m) (ha : 0 ≤ a)
    (hh : a ≤ 1) (hu : 0 ≤ u) :
    m*max (u-a*v) 0 ≤ m*(u-a*min u v) := by
  rw [massSplit]
  exact mul_le_mul_of_nonneg_left (sub_le_sub_left (overlapCut _ _ _ hu ha hh) u) h

theorem overlapAverage (m r d a : ℝ) (hm : 0 < m)
    (h : a*d ≤ m-r) : r ≤ m*(1-a*(d/m)) := by
  field_simp
  linarith

theorem exponentialLoss (x a : ℝ) (ha : 0 ≤ a) :
    a*(1-x) ≤ a*Real.exp (-x) := by
  apply mul_le_mul_of_nonneg_left _ ha
  linarith [Real.add_one_le_exp (-x)]

theorem harmonicCost (x u a : ℝ) : max (1-u*a/x) 0 ≤ Real.exp (-(u*(a/x))) := by
  have he := Real.add_one_le_exp (-(u*(a/x)))
  have hh := Real.exp_pos (-(u*(a/x)))
  rw [mul_div_assoc]
  exact max_le (by linarith) hh.le

-- The centred transfer on reports and residual walls.
theorem centeredUpdate (x a w : ℝ) (ha : 0 < a) (h : a = 1+w) :
    a*((1+x)/a-1) = x-w := by
  field_simp
  linarith

theorem centeredMean (s : Finset ι) (p g : ι → ℝ) (w : ℝ)
    (hn : ∑ i ∈ s, p i = 1) (hw : ∑ i ∈ s, p i*g i = w) :
    ∑ i ∈ s, p i*(g i-w) = 0 := by
  simp only [mul_sub, sum_sub_distrib, hw, ← sum_mul, hn]
  ring

theorem residualVariance (s : Finset ι) (p g : ι → ℝ) (w : ℝ)
    (hn : ∑ i ∈ s, p i = 1) (hw : ∑ i ∈ s, p i*g i = w) :
    ∑ i ∈ s, p i*(g i-w)^2 = (∑ i ∈ s, p i*(g i)^2)-w^2 := by
  calc
    _ = ∑ i ∈ s, (p i*(g i)^2-2*w*(p i*g i)+p i*w^2) :=
      sum_congr rfl fun _ _ => by ring
    _ = _ := by
      rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, ← sum_mul, hn, hw]
      ring

theorem weightedSquare (s : Finset ι) (p g : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hn : ∑ i ∈ s, p i = 1) :
    (∑ i ∈ s, p i*g i)^2 ≤ ∑ i ∈ s, p i*(g i)^2 :=
  averageRemoval s p (fun i => (g i)^2) g hp (fun _ _ => sq_nonneg _) hn
    (fun _ _ => le_rfl)

theorem centeredLoss (s : Finset ι) (p g v : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hn : ∑ i ∈ s, p i = 1)
    (h : ∀ i ∈ s, (g i)^2 ≤ v i) :
    (∑ i ∈ s, p i*g i)^2 ≤ ∑ i ∈ s, p i*v i :=
  averageRemoval s p v g hp (fun i hi => (sq_nonneg _).trans (h i hi)) hn h

theorem normalizeInnovation (p l a : ℝ) (hl : 0 < l) :
    p*l*(a/l) = p*a := by field_simp

theorem cancelledCost (s : Finset ι) (p a l : ι → ℝ)
    (hl : ∀ i ∈ s, 0 < l i) :
    ∑ i ∈ s, (p i*l i)*(a i/l i) = ∑ i ∈ s, p i*a i :=
  sum_congr rfl fun _ hi => normalizeInnovation _ _ _ (hl _ hi)

theorem weightedMetric (s : Finset ι) (p b a : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hb : ∀ i ∈ s, 0 < b i)
    (hn : ∑ i ∈ s, p i*b i = 1) :
    (∑ i ∈ s, p i*a i)^2 ≤ ∑ i ∈ s, p i*((a i)^2/b i) := by
  have h := finiteCauchy s (fun i => p i*b i) (fun i => p i*((a i)^2/b i))
      (fun i => p i*a i) (fun i hi => mul_nonneg (hp i hi) (hb i hi).le)
      (fun i hi => mul_nonneg (hp i hi) (div_nonneg (sq_nonneg _) (hb i hi).le))
      (fun i hi => by
        have hpos := hb i hi
        apply le_of_eq
        field_simp)
  rwa [hn, one_mul] at h

theorem normalizedIncrement (p h a b k : ℝ) (hk : 0 < k)
    (ha : 0 < a) (hba : b ≤ a*h) (hp : 0 ≤ p) :
    p*b/(k*a) ≤ p*h/k := by
  field_simp
  nlinarith [mul_le_mul_of_nonneg_left hba hp]

theorem singularTailCell (x t : ℝ) (ht : 1 < t) (hx : t ≤ x) :
    x*(t-1)^2 ≤ t*(x-1)^2 := by
  have h : 1 ≤ x*t := by nlinarith
  nlinarith [mul_nonneg (sub_nonneg.mpr hx) (sub_nonneg.mpr h)]

theorem terminalTail (r t b : ℝ) (hr : 0 ≤ r) (hr1 : r ≤ 1)
    (hb : r*(t-1)^2 ≤ t*b^2) :
    (r*(t-1))^2 ≤ t*b^2 := by
  rw [mul_pow]
  exact (mul_le_mul_of_nonneg_right (by nlinarith : r^2 ≤ r) (sq_nonneg _)).trans hb

theorem twoNormCentre (s : Finset ι) (p x : ι → ℝ)
    (hn : ∑ i ∈ s, p i = 1) (hh : ∑ i ∈ s, p i*x i = 1) :
    (∑ i ∈ s, p i*(x i-1)^2) = (∑ i ∈ s, p i*(x i)^2)-1 := by
  simpa using residualVariance s p x 1 hn hh

-- Ordered products, overlaps and local powers.
theorem traceTelescoping (a b c d x y : ℝ)
    (hb : 0 < b) (hc : 0 < c) :
    (a*x/b)*(b*y/c)*(c/d) = a*(x*y)/d := by
  simp only [div_eq_mul_inv]
  field_simp

theorem ratioDensity (p x y : ℝ) (hx : 0 < x) (hy : 0 < y) :
    p*(p/(x*y)) = p^2/(x*y) := by field_simp

theorem overlapSchmidt (s : Finset ι) (t : Finset κ)
    (x : ι → ℝ) (y : κ → ℝ) (r : ι → κ → ℝ) :
    (∑ i ∈ s, ∑ j ∈ t, x i*y j*(r i j)^2) =
      ∑ j ∈ t, ∑ i ∈ s, y j*x i*(r i j)^2 := by
  rw [sum_comm]
  exact sum_congr rfl fun _ _ => sum_congr rfl fun _ _ => by ring

theorem overlapAMGM (a b : ℝ) : 2*a*b ≤ a^2+b^2 :=
  by nlinarith [sq_nonneg (a-b)]

theorem localChoice (s : Finset ι) (n : ℝ) (h : ι → ℝ)
    (h1 : ∀ i ∈ s, 0 ≤ h i) (h2 : ∀ i ∈ s, h i ≤ n) :
    ∏ i ∈ s, h i ≤ ∏ _i ∈ s, n :=
  prod_le_prod h1 h2

theorem hingeBound (a b t u : ℝ) (h : a-t ≤ b-u) (h1 : 0 ≤ b-u) :
    max (a-t) 0 ≤ b-u := max_le h h1

-- Scope checks for scales.
theorem inverseMassScale (a m : ℝ) (ha : 0 < a) :
    (m/a)^2*a^2 = m^2 := by field_simp

theorem oscillatorMultiplicity (x : ℝ) : (x^2)^3 = x^6 := by ring

theorem twoScaleSlope (a b x y : ℝ) :
    (a+b)*(a*x^2+b*y^2)-(a*x+b*y)^2 = a*b*(x-y)^2 := by ring

theorem criticalLength (z u : ℝ) (hu : 0 < u) : z/u*u = z := by field_simp

-- Arbitrarily long iteration and finite real duality.
theorem allSteps (s : Finset ι) (x y : ℕ → ι → ℝ) (l : ℕ → ι → ι → ℝ)
    (b : ℕ → ℝ) (hb : ∀ n, 0 ≤ b n)
    (h0 : ∀ i ∈ s, y 0 i = x 0 i) (hpos : ∀ i ∈ s, 0 ≤ x 0 i)
    (hL : ∀ n j, j ∈ s → ∀ i ∈ s, 0 ≤ l n j i)
    (h1 : ∀ n j, j ∈ s → ∑ i ∈ s, l n j i = 1)
    (hx : ∀ n j, j ∈ s → x (n+1) j = ∑ i ∈ s, l n j i*x n i)
    (hy : ∀ n j, j ∈ s → y (n+1) j = max ((∑ i ∈ s, l n j i*y n i)-b n) 0) :
    ∀ n j, j ∈ s → 0 ≤ y n j ∧ y n j ≤ x n j ∧
      x n j ≤ y n j+(∑ i ∈ range n, b i) := by
  intro n
  induction n with
  | zero =>
    intro j hj
    simpa [h0 j hj] using hpos j hj
  | succ n ih =>
    intro j hj
    rw [hx n j hj, hy n j hj, sum_range_succ]
    exact clippedInduction s (l n j) (x n) (y n) _ (b n) (hb n) (hL n j hj)
      (h1 n j hj) (fun i hi => (ih i hi).1) (fun i hi => (ih i hi).2.1)
      (fun i hi => (ih i hi).2.2)

theorem endOptimal (s : Finset ι) (p x h y : ι → ℝ) (t a b : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hy : ∀ i ∈ s, 0 ≤ y i)
    (hh : ∀ i ∈ s, 0 ≤ h i) (hl : ∀ i ∈ s, h i ≤ 1)
    (hx : ∀ i ∈ s, x i ≤ y i+b) (hb : 0 ≤ b)
    (ht : ∑ i ∈ s, p i*h i = t)
    (hm : ∀ i ∈ s, (x i-a)*h i = max (x i-a) 0) :
    (∑ i ∈ s, p i*max (x i-a) 0)+t*a ≤ (∑ i ∈ s, p i*y i)+t*b := by
  rw [← optimumValue s p x h a t ht hm]
  exact clippedTest s p x y h b t hp hy hh hl hx hb ht.le

theorem sumComparison (s : Finset ι) (q x r : ι → ℝ) (a b : ℝ)
    (hq : ∀ i ∈ s, 0 ≤ q i) (hr : ∀ i ∈ s, x i ≤ a*r i+b) :
    ∑ i ∈ s, q i*x i ≤ a*(∑ i ∈ s, q i*r i)+b*(∑ i ∈ s, q i) := by
  rw [mul_sum, mul_sum, ← sum_add_distrib]
  exact sum_le_sum fun i hi =>
    (mul_le_mul_of_nonneg_left (hr i hi) (hq i hi)).trans_eq (by ring)

theorem clipMassUnderReport (s : Finset ι) (t : Finset κ)
    (u : ι → ℝ) (k : ι → κ → ℝ) (m q : κ → ℝ)
    (hn : ∀ i ∈ s, ∑ j ∈ t, k i j = 1)
    (hm : ∀ j ∈ t, ∑ i ∈ s, u i*k i j = q j*m j) :
    ∑ j ∈ t, q j*m j = ∑ i ∈ s, u i := by
  calc
    _ = ∑ j ∈ t, ∑ i ∈ s, u i*k i j := sum_congr rfl fun j hj => (hm j hj).symm
    _ = ∑ i ∈ s, u i := by
      rw [sum_comm]
      exact sum_congr rfl fun i hi => by rw [← mul_sum, hn i hi, mul_one]

theorem reportWeight (s : Finset ι) (z w m : ι → ℝ)
    (hz : ∀ i ∈ s, 0 ≤ z i)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hm : ∀ i ∈ s, m i ≤ 1)
    (hn : ∑ i ∈ s, z i*w i ≤ 1) : ∑ i ∈ s, z i*w i*m i ≤ 1 := by
  apply le_trans _ hn
  exact sum_le_sum fun i hi => mul_le_of_le_one_right
    (mul_nonneg (hz i hi) (hw i hi)) (hm i hi)

theorem positivePartBudget (s : Finset ι) (p u v : ι → ℝ)
    (a : ℝ) (ha : 0 ≤ a) (hh : a ≤ 1) (hp : ∀ i ∈ s, 0 ≤ p i)
    (hu : ∀ i ∈ s, 0 ≤ u i) (hn : ∑ i ∈ s, p i*u i = 1) :
    ∑ i ∈ s, p i*max (u i-a*v i) 0 ≤
      1-a*(∑ i ∈ s, p i*min (u i) (v i)) := by
  rw [← hn, mul_sum, ← sum_sub_distrib]
  exact sum_le_sum fun i hi =>
    (survivalLoss _ _ _ _ (hp i hi) ha hh (hu i hi)).trans_eq (by ring)

theorem productExponential (s : Finset ι) (x y : ι → ℝ)
    (hx : ∀ i ∈ s, 0 ≤ x i) (hy : ∀ i ∈ s, x i ≤ Real.exp (-(y i))) :
    ∏ i ∈ s, x i ≤ Real.exp (-(∑ i ∈ s, y i)) := by
  rw [← sum_neg_distrib, Real.exp_sum]
  exact prod_le_prod hx hy

theorem telescopingLoss (m a : ℕ → ℝ)
    (hm : ∀ i, 0 ≤ m i) (h0 : m 0 = 1)
    (hh : ∀ i, m (i+1) ≤ m i*(1-a i)) :
    ∀ n, m n ≤ Real.exp (-(∑ i ∈ range n, a i)) := by
  intro n
  induction n with
  | zero => simp [h0]
  | succ n ih =>
    rw [sum_range_succ, neg_add, Real.exp_add]
    exact (hh n).trans ((exponentialLoss _ _ (hm n)).trans
      (mul_le_mul_of_nonneg_right ih (Real.exp_pos _).le))

theorem harmonicAverage (s : Finset ι) (p a h : ι → ℝ) (m : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i)
    (ha : ∀ i ∈ s, p i ≤ max (1-m*a i/h i) 0) :
    ∏ i ∈ s, p i ≤ Real.exp (-(m*(∑ i ∈ s, a i/h i))) := by
  rw [mul_sum]
  exact productExponential s p _ hp (fun i hi => (ha i hi).trans (harmonicCost _ _ _))

-- Polynomial truncation with no complex evaluation of matrix entries.
theorem shiftedBound (x y z l : ℝ) (hx : |x| ≤ l) (hy : |y| ≤ 7*l)
    (hz : |z| ≤ 6*|y|+|x|) : |z| ≤ 7*(7*l) :=
  shiftedRecurrence _ _ _ _ ((abs_nonneg _).trans hx) hx hy hz

theorem scalarExtrapolation (s : Finset ι) (p r : ι → ℝ)
    (a b v : ℝ) (hb : 0 ≤ b) (hp : ∑ i ∈ s, |p i| ≤ a)
    (hr : ∀ i ∈ s, |r i| ≤ b) (y : ℝ)
    (hv : |y-(∑ i ∈ s, p i*r i)| ≤ v) : y ≤ a*b+v := by
  have e : ∑ i ∈ s, p i*r i ≤ a*b := by
    apply le_trans _ (mul_le_mul_of_nonneg_right hp hb)
    rw [sum_mul]
    refine sum_le_sum fun i hi => ?_
    calc
      _ ≤ |p i*r i| := le_abs_self _
      _ ≤ _ := by rw [abs_mul]; exact mul_le_mul_of_nonneg_left (hr i hi) (abs_nonneg _)
  linarith [(abs_le.mp hv).2]

theorem overlapStatic (s : Finset ι) (t : Finset κ)
    (p : ι → κ → ℝ) (x : ι → ℝ) (y : κ → ℝ)
    (hp : ∀ i ∈ s, ∀ j ∈ t, 0 ≤ p i j)
    (hr : ∀ i ∈ s, ∑ j ∈ t, p i j ≤ 1)
    (hc : ∀ j ∈ t, ∑ i ∈ s, p i j ≤ 1) :
    2*(∑ i ∈ s, ∑ j ∈ t, x i*y j*p i j) ≤
       (∑ i ∈ s, (x i)^2)+(∑ j ∈ t, (y j)^2) := by
  calc
    _ ≤ (∑ i ∈ s, ∑ j ∈ t, (x i)^2*p i j)+
         (∑ i ∈ s, ∑ j ∈ t, (y j)^2*p i j) := by
      rw [mul_sum, ← sum_add_distrib]
      refine sum_le_sum (fun i hi => ?_)
      rw [mul_sum, ← sum_add_distrib]
      exact sum_le_sum fun j hj =>
        (le_of_eq (by ring : 2*(x i*y j*p i j) = 2*x i*y j*p i j)).trans
          ((mul_le_mul_of_nonneg_right (overlapAMGM _ _) (hp i hi j hj)).trans_eq (by ring))
    _ ≤ _ := by
      apply add_le_add
      · exact sum_le_sum fun i hi => by
          rw [← mul_sum]
          exact mul_le_of_le_one_right (sq_nonneg _) (hr i hi)
      · rw [sum_comm]
        exact sum_le_sum fun j hj => by
          rw [← mul_sum]
          exact mul_le_of_le_one_right (sq_nonneg _) (hc j hj)

theorem finiteOverlapPower (s : Finset ι) (t : Finset κ)
    (p : ι → κ → ℝ) (x : ι → ℝ) (y : κ → ℝ)
    (hp : ∀ i ∈ s, ∀ j ∈ t, 0 ≤ p i j)
    (hr : ∀ i ∈ s, ∑ j ∈ t, p i j ≤ 1)
    (hc : ∀ j ∈ t, ∑ i ∈ s, p i j ≤ 1) :
    (∑ i ∈ s, ∑ j ∈ t, x i*y j*p i j)^2 ≤
       (∑ i ∈ s, (x i)^2)*(∑ j ∈ t, (y j)^2) := by
  let a := fun i => ∑ j ∈ t, (x i)^2*p i j
  let b := fun i => ∑ j ∈ t, (y j)^2*p i j
  have ha : ∀ i ∈ s, 0 ≤ a i := fun i hi =>
    sum_nonneg fun j hj => mul_nonneg (sq_nonneg _) (hp i hi j hj)
  have hb : ∀ i ∈ s, 0 ≤ b i := fun i hi =>
    sum_nonneg fun j hj => mul_nonneg (sq_nonneg _) (hp i hi j hj)
  have h1 : ∑ i ∈ s, a i ≤ ∑ i ∈ s, (x i)^2 := by
    exact sum_le_sum fun i hi => by
      unfold a
      rw [← mul_sum]
      exact mul_le_of_le_one_right (sq_nonneg _) (hr i hi)
  have h2 : ∑ i ∈ s, b i ≤ ∑ j ∈ t, (y j)^2 := by
    unfold b
    rw [sum_comm]
    exact sum_le_sum fun j hj => by
      rw [← mul_sum]
      exact mul_le_of_le_one_right (sq_nonneg _) (hc j hj)
  apply le_trans _ (mul_le_mul h1 h2 (sum_nonneg hb) (sum_nonneg fun _ _ => sq_nonneg _))
  refine finiteCauchy s a b _ ha hb ?_
  intro i hi
  unfold a b
  exact finiteCauchy t _ _ _
    (fun j hj => mul_nonneg (sq_nonneg _) (hp i hi j hj))
    (fun j hj => mul_nonneg (sq_nonneg _) (hp i hi j hj)) (fun _ _ => le_of_eq (by ring))

theorem alignmentTrace (s : Finset ι) (t : Finset κ)
    (p : ι → κ → ℝ) (x : ι → ℝ) (y : κ → ℝ)
    (hr : ∀ i ∈ s, ∑ j ∈ t, p i j = 1)
    (hc : ∀ j ∈ t, ∑ i ∈ s, p i j = 1) :
    (∑ i ∈ s, (x i)^2)+(∑ j ∈ t, (y j)^2) -
      2*(∑ i ∈ s, ∑ j ∈ t, x i*y j*p i j) =
    ∑ i ∈ s, ∑ j ∈ t, (x i-y j)^2*p i j := by
  have r : (∑ i ∈ s, ∑ j ∈ t, (x i)^2*p i j) = ∑ i ∈ s, (x i)^2 :=
    sum_congr rfl fun i hi => by rw [← mul_sum, hr i hi, mul_one]
  have c : (∑ i ∈ s, ∑ j ∈ t, (y j)^2*p i j) = ∑ j ∈ t, (y j)^2 := by
    rw [sum_comm]
    exact sum_congr rfl fun j hj => by rw [← mul_sum, hc j hj, mul_one]
  rw [← r, ← c, mul_sum, ← sum_add_distrib, ← sum_sub_distrib]
  exact sum_congr rfl fun i _ => by
    rw [mul_sum, ← sum_add_distrib, ← sum_sub_distrib]
    exact sum_congr rfl fun j _ => by ring

-- Private corner removal, square-root bounds, and two-arc exchange.
theorem cornerFactor (p p0 l r q q0 u v : ℝ)
    (hp : 0 < p0) (hl : 0 < l) (hr : 0 < r)
    (hu : 0 < u) (hv : 0 < v)
    (h0 : 0 < q0) (hq : q = q0*u*v) :
    p/(p0*l*r) = ((p/q)/(p0/q0))*(u/l)*(v/r) := by
  rw [hq]
  field_simp

theorem tripleAMGM (a b c : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c) :
    3*a*b*c ≤ a^3+b^3+c^3 := by
  have h := mul_nonneg (show 0 ≤ a+b+c by positivity)
    (show 0 ≤ (a-b)^2+(b-c)^2+(c-a)^2 by positivity)
  linarith

theorem tripleAverage (s : Finset ι) (p a b c : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (ha : ∀ i ∈ s, 0 ≤ a i)
    (hb : ∀ i ∈ s, 0 ≤ b i) (hc : ∀ i ∈ s, 0 ≤ c i)
    (h1 : ∑ i ∈ s, p i*(a i)^3 ≤ 1)
    (h2 : ∑ i ∈ s, p i*(b i)^3 ≤ 1)
    (h3 : ∑ i ∈ s, p i*(c i)^3 ≤ 1) :
    ∑ i ∈ s, p i*a i*b i*c i ≤ 1 := by
  have h : 3*(∑ i ∈ s, p i*a i*b i*c i) ≤
      (∑ i ∈ s, p i*(a i)^3)+(∑ i ∈ s, p i*(b i)^3)+(∑ i ∈ s, p i*(c i)^3) := by
    rw [mul_sum, ← sum_add_distrib, ← sum_add_distrib]
    refine sum_le_sum fun i hi => ?_
    linarith [mul_le_mul_of_nonneg_left (tripleAMGM _ _ _
      (ha i hi) (hb i hi) (hc i hi)) (hp i hi)]
  linarith

theorem twoArcSwap (s : Finset ι) (t : Finset κ) (p : ι → κ → ℝ)
    (x : ι) (y : κ) (h : 0 < p x y)
    (hp : ∀ i ∈ s, ∀ j ∈ t, 0 < p i j) :
    (∑ i ∈ s, ∑ j ∈ t,
      p i j*min 1 (p i y*p x j/(p x y*p i j))) * p x y ≤
      (∑ i ∈ s, p i y)*(∑ j ∈ t, p x j) := by
  rw [sum_mul, sum_mul]
  refine sum_le_sum fun i hi => ?_
  rw [sum_mul, mul_sum]
  refine sum_le_sum fun j hj => ?_
  have hh := hp i hi j hj
  calc
    _ ≤ (p i j*(p i y*p x j/(p x y*p i j)))*p x y :=
      mul_le_mul_of_nonneg_right
        (mul_le_mul_of_nonneg_left (min_le_right _ _) hh.le) h.le
    _ = _ := by field_simp

theorem markProduct (x y z : ℝ) (hz : z ≤ 1)
    (hx : 0 ≤ x) (hx1 : x ≤ 1) (hy : y ≤ 1) :
    x*y+z-1 ≤ x*y*z := by
  have h1 : x*y ≤ 1 := by nlinarith [mul_le_mul_of_nonneg_left hy hx]
  nlinarith [mul_nonneg (sub_nonneg.mpr hz) (sub_nonneg.mpr h1)]

theorem purityCalibration (z z2 r : ℝ) (hz : 0 < z) (h : z2 ≤ z)
    (hr : 1 ≤ r) : z2/z^2 ≤ r/z := by
  field_simp
  nlinarith [mul_le_mul_of_nonneg_right hr hz.le]

-- Metric balancing and the real Gaussian blocks.
theorem metricBalance (a b g : ℝ) (hg : 0 < g)
    (h : g*b*g = a) : a/g = g*b := by
  rw [← h]
  field_simp

theorem metricScalarBound (a b g : ℝ) (hg : 0 < g) :
    2*a*b ≤ (a/g)^2+(g*b)^2 := by
  have h := overlapAMGM (a/g) (g*b)
  convert h using 1
  field_simp

theorem metricRayleigh (x r t u : ℝ) (hx : 0 ≤ x) (hr : 0 ≤ r) (ht : 0 ≤ t)
    (h : r ≤ u) (he : (x*u)^2 ≤ t^2) : x*r ≤ t := by
  have h1 := mul_le_mul_of_nonneg_left h hx
  have h2 : 0 ≤ u := hr.trans h
  nlinarith [mul_nonneg hx h2]

theorem spectralProductLower (s : Finset ι) (u x : ι → ℝ) (a : ℝ)
    (ha : 0 ≤ a) (hu : ∀ i ∈ s, 0 ≤ u i)
    (h : ∀ i ∈ s, a*u i ≤ x i) :
    a^s.card*(∏ i ∈ s, u i) ≤ ∏ i ∈ s, x i := by
  rw [← prod_const, ← prod_mul_distrib]
  exact prod_le_prod (fun i hi => mul_nonneg ha (hu i hi)) h

theorem edgeElimination (u z d s : ℝ) (hs : 0 < s) :
    u^2+(z-d*u)^2/s =
      z^2/(s+d^2)+(s+d^2)/s*(u-d*z/(s+d^2))^2 := by
  have hd : 0 < s+d^2 := by positivity
  field_simp
  ring

theorem scalarDerivative (x y k c v a d : ℝ) (hd : 0 < d)
    (h : a = d*v-c) :
    k*v*x-k*((a*x+y)/d) = k*c*x/d-k*y/d := by
  rw [h]
  field_simp
  ring

theorem scalarRatio (o k a c d : ℝ)
    (hk : 0 < k) (hd : 0 < d) (hc : 0 < c)
    (ho : 0 < o) (h : a = k*o*c/d) : (k*o/d)/a = 1/c := by
  rw [h]
  field_simp

theorem gaussianDet (p : ℝ) (hl : -1 < p) (hr : p < 1) :
    (2/(1+p)-1)*(2/(1-p)-1) = 1 := by
  have h1 : 0 < 1+p := by linarith
  have h2 : 0 < 1-p := by linarith
  field_simp
  ring

theorem constantControl (x y k b : ℝ) (hk : 0 < k) (hb : 0 < b) :
    x^2/b ≤ (2/b)*max 1 (1/k)*((x-y)^2+k*y^2) := by
  have h1 := le_max_left (1:ℝ) (1/k)
  have h2 := le_max_right (1:ℝ) (1/k)
  have h3 := (div_le_iff₀ hk).mp h2
  have h4 := mul_le_mul_of_nonneg_right h1 (sq_nonneg (x-y))
  have h5 := mul_le_mul_of_nonneg_right h3 (sq_nonneg y)
  rw [div_mul_eq_mul_div, div_mul_eq_mul_div, div_le_div_iff_of_pos_right hb]
  nlinarith [sq_nonneg (x-2*y)]

theorem zeroModeGap (x y c p : ℝ) (hc : 0 ≤ c) (hp : p ≤ 1)
    (h : x+y = 1) (hh : x ≤ c*y) :
    x+p*y ≤ 1-(1-p)/(1+c) := by
  have h1 : 1/(1+c) ≤ y := (div_le_iff₀ (by positivity)).mpr (by linarith)
  have h2 := mul_le_mul_of_nonneg_left h1 (sub_nonneg.mpr hp)
  rw [← mul_div_assoc, mul_one] at h2
  linarith

theorem referenceBridge (x y n : ℝ)
    (hx : 0 < x) (hy : 0 < y) (hn : 0 < n) :
    (x*y/(n+x+y))^2 / ((x*(n+y)/(n+x+y))*(y*(n+x)/(n+x+y))) =
        x*y/((n+x)*(n+y)) := by
  field_simp

theorem referenceTight (x y n : ℝ) (hx : 0 < x) (hy : 0 < y)
    (ha : x ≤ n) : x*y/((n+x)*(n+y)) ≤ 1/2 := by
  have hn := hx.trans_le ha
  field_simp
  nlinarith [mul_le_mul_of_nonneg_right ha hy.le]

-- Root kernel. The entrywise order and the L² operator inequality
-- are distinct constraints. The latter is tested on product vectors.
theorem rootBox (u v a : ℝ) (hv : 0 ≤ v) (h : v ≤ u) :
    (u-a)*v ≤ u*max (u-a) 0 := by
  by_cases he : 0 ≤ u-a
  · rw [max_eq_left he, mul_comm u]
    exact mul_le_mul_of_nonneg_left h he
  · rw [max_eq_right (le_of_not_ge he), mul_zero]
    exact mul_nonpos_of_nonpos_of_nonneg (le_of_not_ge he) hv

theorem rootEnvelope (s : Finset ι) (u v x y : ι → ℝ) (c t : ℝ)
    (hc : 0 ≤ c) (hv : ∀ i ∈ s, 0 ≤ v i)
    (hu : ∀ i ∈ s, v i ≤ u i)
    (ht : ∑ i ∈ s, x i*y i*v i ≤ t) :
    ∑ i ∈ s, u i*v i ≤ (∑ i ∈ s, u i*max (u i-c*x i*y i) 0)+t*c := by
  calc
    _ ≤ (∑ i ∈ s, u i*max (u i-c*x i*y i) 0)+
            (∑ i ∈ s, x i*y i*v i)*c := by
      rw [sum_mul, ← sum_add_distrib]
      refine sum_le_sum fun i hi => ?_
      linarith [rootBox (u i) (v i) (c*x i*y i) (hv i hi) (hu i hi)]
    _ ≤ _ := add_le_add_right (mul_le_mul_of_nonneg_right ht hc) _

theorem rootConvexMix (s : Finset ι) (w a b z : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (ha : ∀ i ∈ s, 0 ≤ a i)
    (hb : ∀ i ∈ s, 0 ≤ b i) (hz : ∀ i ∈ s, (z i)^2 ≤ a i*b i) :
    (∑ i ∈ s, w i*z i)^2 ≤
      (∑ i ∈ s, w i*a i)*(∑ i ∈ s, w i*b i) := by
  apply finiteCauchy
  · exact fun i hi => mul_nonneg (hw i hi) (ha i hi)
  · exact fun i hi => mul_nonneg (hw i hi) (hb i hi)
  · intro i hi
    nlinarith [mul_le_mul_of_nonneg_left (hz i hi) (sq_nonneg (w i))]

theorem rootBalancedCost (x y t : ℝ) (ht : 0 ≤ t) :
    t*(x*y) ≤ t/2*(x^2+y^2) := by
  nlinarith [mul_nonneg ht (sq_nonneg (x-y))]

theorem rootScaledCost (v t a : ℝ) :
    -a*v+t/2*(a+a) = a*(t-v) := by ring

theorem rootStrictScale (v t u : ℝ) (h : t < v) :
    (u+1)/(v-t)*(t-v) = -(u+1) := by
  have hv : 0 < v-t := sub_pos.mpr h
  field_simp
  ring

theorem rootTransferredCell (p k l : ℝ)
    (hk : 0 < k) (hl : 0 < l) (h : p ≤ k*l^2) :
    p/(k*l) ≤ l := by
  apply (div_le_iff₀ (by positivity)).mpr
  linarith

theorem rootTransferredMass (p k l : ℝ)
    (hk : 0 < k) (hl : 0 < l) :
    k*(l*(p/(k*l))) = p := by field_simp

theorem rootThreshold (p k l s t : ℝ)
    (hp : 0 < p) (hs : 0 < s) (hl : 0 < l)
    (hk : 1 ≤ k) (ht : 0 ≤ t) (h : p ≤ k*l^2)
    (hh : s^2 ≤ t^2*p) :
    p/(k*l) ≤ t*(p/s) := by
  have hk0 : 0 < k := by linarith
  have hc : s ≤ t*(k*l) := by
    have h1 : p ≤ (k*l)^2 := by
      nlinarith [mul_le_mul_of_nonneg_right hk (show 0 ≤ k*l^2 by positivity)]
    nlinarith [mul_le_mul_of_nonneg_left h1 (sq_nonneg t), show 0 ≤ t*(k*l) by positivity]
  field_simp
  linarith [mul_le_mul_of_nonneg_right hc hp.le]

theorem rootTailUpper (l u a v : ℝ)
    (h : l ≤ a*u) (hv : 0 ≤ v) : l*v ≤ a*(u*v) := by
  rw [← mul_assoc]
  exact mul_le_mul_of_nonneg_right h hv

theorem rootRankOne (u v : ℝ) :
    (u*v)^2 = u^2*v^2 := by ring

theorem rootCirculant (s : Finset ι) (l b : ι → ℝ) (h t : ℝ)
    (he : ∀ i ∈ s, (l i-h)*b i = l i*max (l i-h) 0)
    (ht : h*(∑ i ∈ s, b i) = h*t) :
    (∑ i ∈ s, l i*b i) = (∑ i ∈ s, l i*max (l i-h) 0)+h*t := by
  rw [← ht, mul_sum, ← sum_add_distrib]
  refine sum_congr rfl fun i hi => ?_
  linarith [he i hi]

theorem doubleReportBound (x y z b d g : ℝ)
    (h : x ≤ y+z) (hy : y ≤ g*b) (hz : z ≤ d) :
    x-d ≤ g*b := by linarith

theorem bridgeProduct (f g r x : ℝ) (hg : 0 ≤ g)
    (hr : 0 ≤ r) (h : x ≤ f) :
    x*g*r ≤ f*g*r :=
  mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_right h hg) hr

#print axioms returnFactor
#print axioms envelope
#print axioms infoRatio
#print axioms finiteCauchy
#print axioms directRatioCell
#print axioms reverseRatioCell
#print axioms removeCell
#print axioms marginalCancel
#print axioms finiteRemoval
#print axioms averageRemoval
#print axioms meanChange
#print axioms overlapArithmetic
#print axioms overlapSwap
#print axioms overlapKernel
#print axioms overlapSmoothing
#print axioms smoothingSquare
#print axioms doubleTime
#print axioms shiftedRecurrence
#print axioms binomialTailScale
#print axioms binomialNode
#print axioms splitEvent
#print axioms doobStep
#print axioms normalKernel
#print axioms forwardMass
#print axioms filterRatio
#print axioms ratioProduct
#print axioms positiveSubtract
#print axioms positiveTransport
#print axioms clippedInduction
#print axioms surviveRatio
#print axioms surviveBound
#print axioms terminalCut
#print axioms terminalSurvival
#print axioms foldBudget
#print axioms oneTest
#print axioms clippedTest
#print axioms optimumValue
#print axioms levelSet
#print axioms levelTie
#print axioms levelComplement
#print axioms quantileFraction
#print axioms dualHigh
#print axioms tailSqueeze
#print axioms conditionalBudget
#print axioms survivalMeasure
#print axioms survivalProbability
#print axioms adaptiveScale
#print axioms overlapCut
#print axioms massSplit
#print axioms survivalLoss
#print axioms overlapAverage
#print axioms exponentialLoss
#print axioms harmonicCost
#print axioms centeredUpdate
#print axioms centeredMean
#print axioms residualVariance
#print axioms weightedSquare
#print axioms centeredLoss
#print axioms normalizeInnovation
#print axioms cancelledCost
#print axioms weightedMetric
#print axioms normalizedIncrement
#print axioms singularTailCell
#print axioms terminalTail
#print axioms twoNormCentre
#print axioms traceTelescoping
#print axioms ratioDensity
#print axioms overlapSchmidt
#print axioms overlapAMGM
#print axioms localChoice
#print axioms hingeBound
#print axioms inverseMassScale
#print axioms oscillatorMultiplicity
#print axioms twoScaleSlope
#print axioms criticalLength
#print axioms allSteps
#print axioms endOptimal
#print axioms sumComparison
#print axioms clipMassUnderReport
#print axioms reportWeight
#print axioms positivePartBudget
#print axioms productExponential
#print axioms telescopingLoss
#print axioms harmonicAverage
#print axioms shiftedBound
#print axioms scalarExtrapolation
#print axioms overlapStatic
#print axioms finiteOverlapPower
#print axioms alignmentTrace
#print axioms cornerFactor
#print axioms tripleAMGM
#print axioms tripleAverage
#print axioms twoArcSwap
#print axioms markProduct
#print axioms purityCalibration
#print axioms metricBalance
#print axioms metricScalarBound
#print axioms metricRayleigh
#print axioms spectralProductLower
#print axioms edgeElimination
#print axioms scalarDerivative
#print axioms scalarRatio
#print axioms gaussianDet
#print axioms constantControl
#print axioms zeroModeGap
#print axioms referenceBridge
#print axioms referenceTight
#print axioms rootBox
#print axioms rootEnvelope
#print axioms rootConvexMix
#print axioms rootBalancedCost
#print axioms rootScaledCost
#print axioms rootStrictScale
#print axioms rootTransferredCell
#print axioms rootTransferredMass
#print axioms rootThreshold
#print axioms rootTailUpper
#print axioms rootRankOne
#print axioms rootCirculant
#print axioms doubleReportBound
#print axioms bridgeProduct

end Instrument217
