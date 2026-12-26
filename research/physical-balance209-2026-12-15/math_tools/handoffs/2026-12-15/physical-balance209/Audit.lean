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
namespace Balance209

open Finset

variable {ι κ : Type*} [Fintype ι] [Fintype κ]

theorem addShift (s l r v : ℝ) :
    (s+l+r)+(v-r)=s+v+l := by ring

theorem reprice (t v p q : ℝ) (hp : 0 < p) (hq : 0 < q) :
    t * (v * (p/q)) * q = t*v*p := by field_simp

theorem adverseMass (p h b : ℝ) (hb : 0 < b) (hh : h*b ≤ p) :
    h ≤ p/b := (le_div_iff₀ hb).mpr hh

theorem simultaneous (a b s : ℝ) (ha : 0 ≤ a) (hb : b ≤ 1) (hs : 0 ≤ s) :
    a*b-s ≤ a := by nlinarith

theorem fixedTransfer (x y z a : ℝ) (hx : 0 ≤ x) (hy : y ≤ x)
    (hz : 0 ≤ y) (hc : x^2 ≤ a*z) : y^2 ≤ a*z := by nlinarith

theorem capBranch (b r x : ℝ) (hr : 0 ≤ r) (hr' : r ≤ 1) :
    min b x ≤ (1-r)*b+r*x := by
  rcases le_total b x with h|h
  · rw [min_eq_left h]
    nlinarith
  · rw [min_eq_right h]
    nlinarith

theorem capOptimal (b x : ℝ) :
    ∃ r : ℝ, 0 ≤ r ∧ r ≤ 1 ∧ min b x = (1-r)*b+r*x := by
  rcases le_total b x with h|h
  · exact ⟨0, le_rfl, by norm_num, by rw [min_eq_left h]; ring⟩
  · exact ⟨1, by norm_num, le_rfl, by rw [min_eq_right h]; ring⟩

theorem chooseEvent (b x : ℝ) :
    ∃ r : ℝ, (r=0 ∨ r=1) ∧ max 0 (min b x)=r*min b x := by
  rcases le_total 0 (min b x) with h|h
  · exact ⟨1,Or.inr rfl,by rw [max_eq_right h, one_mul]⟩
  · exact ⟨0,Or.inl rfl,by rw [max_eq_left h, zero_mul]⟩

theorem fixedRow (t s : ι → κ → ℝ) (l : ι → ℝ)
    (h : ∀ i, ∑ j, t i j = ∑ j, s i j) :
    ∑ i, ∑ j, (s i j - t i j)*l i = 0 := by
  apply sum_eq_zero
  intro i _
  rw [← sum_mul, sum_sub_distrib, h, sub_self, zero_mul]

theorem fixedCol (t s : ι → κ → ℝ) (l : κ → ℝ)
    (h : ∀ j, ∑ i, t i j = ∑ i, s i j) :
    ∑ i, ∑ j, (s i j-t i j)*l j = 0 := by
  rw [sum_comm]
  apply sum_eq_zero
  intro j _
  rw [← sum_mul, sum_sub_distrib, h, sub_self, zero_mul]

theorem fixedBoth (t s : ι → κ → ℝ) (l : ι → ℝ) (r : κ → ℝ)
    (h : ∀ i, ∑ j, t i j = ∑ j, s i j) (k : ∀ j, ∑ i, t i j = ∑ i, s i j) :
    ∑ i, ∑ j, (s i j - t i j)*(l i+r j) = 0 := by
  simp only [mul_add,sum_add_distrib, fixedRow t s l h, fixedCol t s r k, add_zero]

theorem primalGap (p q a b c d t : ℝ) :
    p*a + q*b + t*((p-q)*c - (p-q)*d) - (p-q)*(a + t*c - t*d) =
      q*(a+b) := by ring

theorem zeroEvent (p b : ℝ) : b*(p-0)+0=b*p := by ring

theorem crossNorm (x y r : ℝ) (hx : x^2 ≤ r) (hy : y^2 ≤ r) :
    x*y ≤ r := by nlinarith [sq_nonneg (x-y)]

theorem crossCentered (r u v : ℝ) (hu : u^2 ≤ r-r^2) (hv : v^2 ≤ r-r^2)
    (hr : 0 < r) : u*v/r ≤ 1-r := by
  rw [div_le_iff₀ hr]
  nlinarith [sq_nonneg (u-v)]

theorem massVariance (p g : ι → ℝ) (h : ∀ i, 0 ≤ p i)
    (hc : ∀ i, 0 ≤ g i ∧ g i ≤ 1) : ∑ i, p i*g i^2 ≤ ∑ i, p i*g i := by
  apply sum_le_sum
  intro i _
  apply mul_le_mul_of_nonneg_left _ (h i)
  nlinarith [(hc i).1,(hc i).2]

theorem rearranged (r s d b x : ℝ) (hs : 0 < s)
    (h₁ : b*r ≤ d+(b-s)*r) (h₂ : x ≤ r+d) :
    x ≤ d+d/s := by
  have hw : r ≤ d/s := by rw [le_div_iff₀ hs]; nlinarith
  linarith

theorem swapSum (x y l r : ℝ) :
    (x+l)+(y+r)=(x+r)+(y+l) := by ring

theorem twoAccepted (a b c d s : ℝ) (h : a+b=c+d)
    (h₁ : s ≤ a) (h₂ : s ≤ b) : s ≤ c ∨ s ≤ d := by
  rcases le_total s c with hh|hh
  · exact Or.inl hh
  · exact Or.inr (by linarith)

theorem splitCharge (r f s : ℝ) (h : s ≤ r-f) :
    s/2 ≤ r ∨ f < -s/2 := by
  by_cases hh : s/2 ≤ r
  · exact Or.inl hh
  · exact Or.inr (by linarith)

theorem twoPrices (a c t b : ℝ) (hx : t ≤ b+a) (ha : a^2 ≤ 2*c) :
    t ≤ b+Real.sqrt (2*c) := by
  have : a ≤ Real.sqrt (2*c) := (Real.le_sqrt_of_sq_le ha)
  linarith

theorem cycled (s u : ι → ℝ) (b : ℝ) (hs : ∀ i, 2*b ≤ s i) (hu : ∀ i, u i ≤ b) :
    Fintype.card ι * b ≤ ∑ i, (s i-u i) := by
  have h : ∑ _i : ι, b ≤ ∑ i, (s i-u i) := by
    exact sum_le_sum (fun i _ => by linarith [hs i,hu i])
  simpa only [sum_const, card_univ, nsmul_eq_mul] using h

theorem normalizeBridge (r z t : ℝ) (hr : 0 < r) (hz : 0 < z) :
    (t*r/z)*(1/r) = t/z := by field_simp

theorem ratioBridge (r s z t : ℝ) (hr : 0 < r) (hz : 0 < z) :
    (t*r/z)*(s/r) = t*s/z := by field_simp

theorem sumRatio (r s t : ι → ℝ) (z : ℝ) (hr : ∀ i, 0 < r i)
    (hz : 0 < z) :
    ∑ i, (t i*r i/z)*(s i/r i) = (∑ i, t i*s i)/z := by
  simp only [ratioBridge _ _ z _ (hr _) hz]
  simp only [div_eq_mul_inv, sum_mul]

theorem stepStop (p g h : ι → ℝ) (hp : ∀ i, 0 ≤ p i)
    (hu : ∀ i, h i ≤ g i) (x : ℝ) (ha : ∑ i, p i*g i ≤ x) :
    ∑ i, p i*h i ≤ x :=
  (sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (hu i) (hp i)).trans ha

theorem firstHit (x y v d : ℝ) (hd : 0 < d) (hy : y ≤ v)
    (hx : x*d ≤ y) : x ≤ v/d := (le_div_iff₀ hd).mpr (hx.trans hy)

theorem mixBridge (x y z p : ℝ) (h : x ≤ p*y+z) :
    x-z ≤ p*y := by linarith

theorem centerOptimize (x : ℝ) (h : 0 < x) :
    (2/x)*x^2+2/(2/x)=3*x := by field_simp; ring

theorem scoreThreshold (r s v : ℝ) (h : r ≥ s) (hs : s-v > 0) :
    0 < r-v := by linarith

theorem partialInverse (x y : ℝ) (hx : 0 < x) (hy : 0 < y) :
    (x*y)⁻¹*x = y⁻¹ := by field_simp

theorem tightLoss (s t a b p : ℝ) (h : a ≤ b+s) (h' : b ≤ p+t) :
    a ≤ p+s+t := by linarith

#print axioms addShift
#print axioms reprice
#print axioms adverseMass
#print axioms simultaneous
#print axioms fixedTransfer
#print axioms capBranch
#print axioms capOptimal
#print axioms chooseEvent
#print axioms fixedRow
#print axioms fixedCol
#print axioms fixedBoth
#print axioms primalGap
#print axioms zeroEvent
#print axioms crossNorm
#print axioms crossCentered
#print axioms massVariance
#print axioms rearranged
#print axioms swapSum
#print axioms twoAccepted
#print axioms splitCharge
#print axioms twoPrices
#print axioms cycled
#print axioms normalizeBridge
#print axioms ratioBridge
#print axioms sumRatio
#print axioms stepStop
#print axioms firstHit
#print axioms mixBridge
#print axioms centerOptimize
#print axioms scoreThreshold
#print axioms partialInverse
#print axioms tightLoss

end Balance209
