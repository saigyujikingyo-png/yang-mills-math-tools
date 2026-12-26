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
namespace Port206

open Finset

theorem overlapScales (l m n d e : ℝ) (hn : n ≠ 0) (hm : m ≠ 0) :
    (l*d/m)*(m*e/n)=l*(d*e)/n := by field_simp

theorem middleBridge {a b c t : ℝ} (ha : a ≠ 0) (hc : c ≠ 0) :
    (a*b/c)*(c/a)*t=b*t := by field_simp

theorem secondBridge {a b c q : ℝ} (hb : b ≠ 0) (hc : c ≠ 0) :
    (a*b/c)*(q/b)=a*q/c := by field_simp

theorem chargeCap {a b c g : ℝ} (ha : a ≠ 0) (hb : b ≠ 0) (hc : c ≠ 0) :
    a^2/(a*g/b)* (c/b)*g = a*c ∨ g=0 := by
  by_cases hg : g=0
  · exact Or.inr hg
  · left; field_simp

theorem capStep (l d d' c c' s t : ℝ)
    (hl : 0 ≤ l) (hd : d ≤ d') (hc : 0 < c) (hc' : 0 < c')
    (ht : 0 ≤ t) (hh : s*c' ≤ t*(l*d/c)*c) :
    s ≤ t*(l*d'/c') := by
  rw [← mul_div_assoc, le_div_iff₀ hc']
  calc
    _ ≤ _ := hh
    _ = t*(l*d) := by field_simp
    _ ≤ _ := mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left hd hl) ht

theorem positiveLink {x y z t : ℝ} (hy : 0 < y) (hz : 0 < z)
    (h : x/y ≥ t) (h' : y ≥ z) (ht : 0 ≤ t) : x/z ≥ t :=
  (le_div_iff₀ hz).2 ((mul_le_mul_of_nonneg_left h' ht).trans ((le_div_iff₀ hy).1 h))

theorem offMean (N U z : ℝ) (hU : 0 < U) (hz : 0 < z)
    (hn : N ≤ U*z^3) : N/(U*z) ≤ z^2 := by
  rw [div_le_iff₀ (by positivity : 0 < U*z)]
  nlinarith only [hn]

theorem totalBad (a b c m s : ℝ) (ha : a ≤ m)
    (hb : b ≤ s) (hc : c ≤ s) : a+b+c ≤ m+2*s := by linarith

theorem offSchur (g x y : ℝ) (hg : 0 ≤ g) :
    2*g*x*y ≤ g*x^2 + g*y^2 := by
  nlinarith [mul_nonneg hg (sq_nonneg (x-y))]

theorem rowRatio (x d t : ℝ) (hd : 0 < d) (h : x ≤ t*d) :
    x/d ≤ t := (div_le_iff₀ hd).2 h

theorem lowerNorm (a b c d e : ℝ) (h : a+b ≥ c)
    (hb : b ≤ d) (hc : c ≥ e) : a ≥ e-d := by linarith

theorem diags (l₁ l₂ r₁ r₂ d₁ d₂ d₃ d₄ : ℝ) :
    (l₁*d₁*r₁)*(l₂*d₂*r₂)*(d₃*d₄)=
    (l₁*d₃*r₂)*(l₂*d₄*r₁)*(d₁*d₂) := by ring

theorem rectangle (n p c s u : ℝ) (hn : 0 < n)
    (h₁ : p^2 ≤ c) (h₂ : n*c ≤ s^2+n*u) :
    p^2 ≤ s^2/n+u := by
  rw [← sub_le_iff_le_add, le_div_iff₀ hn]
  nlinarith [mul_le_mul_of_nonneg_left h₁ hn.le]

theorem rectSum {ι : Type*} (f : ι → ℝ) (s : Finset ι) :
    ∑ i ∈ s, ∑ j ∈ s, f i * f j = (∑ i ∈ s, f i)^2 := by
  rw [sq, Finset.sum_mul]
  apply Finset.sum_congr rfl
  intro i _
  rw [Finset.mul_sum]

theorem rankRate (h L a b : ℝ) (hh : 0 < h)
    (ha : h*a ≥ (h-1)*L/2-b*h) : a ≥ (h-1)*L/(2*h)-b := by
  rw [ge_iff_le, sub_le_iff_le_add, div_le_iff₀ (by positivity : 0 < 2*h)]
  linarith

theorem insertion (K b u v : ℝ) (hb : 0 ≤ b)
    (h : u ≤ K*v) : b*u ≤ b*K*v := by
  simpa [mul_assoc] using mul_le_mul_of_nonneg_left h hb

theorem momentLower (a b c v : ℝ) (h : a ≥ c-b) (h' : b ≤ v) : a ≥ c-v := by linarith

theorem pureMinor (u v p m s : ℝ) (hm : 0 < m)
    (hu : u*m ≥ v*p) (hp : m ≤ p) (hv : 0 ≤ v) (hs : u ≤ s) :
    v ≤ s := by
  nlinarith [mul_le_mul_of_nonneg_left hp hv]

theorem cappedScore (q p u : ℝ) (hp : 0 ≤ p) (hq : 0 ≤ q)
    (h : u ≤ max p q) : u ≤ p+q := by
  exact h.trans (max_le (by linarith) (by linarith))

theorem fallback {ι : Type*} (p q z : ι → ℝ) (s : Finset ι)
    (hp : ∑ i ∈ s, p i = 1) (hq : ∑ i ∈ s, q i = 1)
    (h : ∀ i ∈ s, z i ≤ p i+q i) : ∑ i ∈ s, z i ≤ 2 := by
  calc
    _ ≤ _ := Finset.sum_le_sum h
    _ = 2 := by rw [Finset.sum_add_distrib, hp, hq]; norm_num

theorem repeatedScore (h : ℕ) (a b : ℝ) (ha : a ≤ 2*b)
    (hb : b ≤ 2^h) : a ≤ 2^(h+1) := by rw [pow_succ]; linarith

theorem scoreAfterLoss (a h l m x y : ℝ)
    (hl : 0 ≤ l) (hx : x ≤ a*h) (hy : y ≤ m) :
    ((1-a)*h-m)*l ≤ (h-x-y)*l := by gcongr; linarith

theorem chainFailure (a h l m x y : ℝ)
    (hl : 0 ≤ l) (hx : x ≤ a*(h-1)) (hy : y ≤ m) :
    ((1-a)*(h-1)-m)*l ≤ (h-1-x-y)*l := by gcongr; linarith

theorem changeBase (f g x y : ℝ) (h : f ≤ 1) (e : g ≤ x*y) :
    f+g ≤ 1+x*y := add_le_add h e

theorem projectDensity (a b : ℝ) : (a+b)^2 ≤ 2*a^2+2*b^2 := by
  nlinarith [sq_nonneg (a-b)]

theorem listBound (r n v q : ℝ) (hr : r ≤ n*q) (hv : q ≤ v) (hn : 0 ≤ n) :
    r ≤ n*v := hr.trans (mul_le_mul_of_nonneg_left hv hn)

theorem chainIdentity {u v w x y z : ℝ} (hu : u ≠ 0)
    (hv : v ≠ 0) (hw : w ≠ 0) (hy : y ≠ 0) (hz : z ≠ 0) :
    ((u*v)/(w*x))/(y/z)=u*v*z/(w*x*y) := by
  by_cases hx : x=0
  · simp [hx]
  field_simp

theorem firstMoment {a b c d x y : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hx : x^2 ≤ a*b) (hy : y^2 ≤ c*d) :
    (x*y)^2 ≤ a*b*(c*d) := by
  rw [mul_pow]; exact mul_le_mul hx hy (sq_nonneg y) (mul_nonneg ha hb)

theorem traceLoss (p b r z : ℝ) (hp : p^2 ≤ b) (hb : b ≤ r+z) :
    p^2 ≤ r+z := hp.trans hb

theorem probabilitySquare (a b : ℝ) (ha : 0 ≤ a) (hb : a ≤ b) :
    a^2 ≤ b^2 := by nlinarith

theorem meanSquare {ι : Type*} (p : ι → ℝ) (s : Finset ι) (m : ℝ) :
    ∑ i ∈ s, (p i-m)^2 =
      (∑ i ∈ s, (p i)^2)-2*m*(∑ i ∈ s, p i)+s.card*m^2 := by
  have mid (i : ι) : 2*p i*m = 2*m*p i := by ring
  simp only [sub_sq, mid, Finset.sum_add_distrib, Finset.sum_sub_distrib, Finset.mul_sum,
    Finset.sum_const, nsmul_eq_mul]

theorem residualRisk (p b a c : ℝ) (hp : p ≤ b+a) (ha : a^2 ≤ 1-c) :
    p-b ≤ Real.sqrt (1-c) := by
  have h : a ≤ Real.sqrt (1-c) :=
    (le_abs_self _).trans (by rw [← Real.sqrt_sq_eq_abs]; exact Real.sqrt_le_sqrt ha)
  linarith

#print axioms overlapScales
#print axioms middleBridge
#print axioms secondBridge
#print axioms chargeCap
#print axioms capStep
#print axioms positiveLink
#print axioms offMean
#print axioms totalBad
#print axioms offSchur
#print axioms rowRatio
#print axioms lowerNorm
#print axioms diags
#print axioms rectangle
#print axioms rectSum
#print axioms rankRate
#print axioms insertion
#print axioms momentLower
#print axioms pureMinor
#print axioms cappedScore
#print axioms fallback
#print axioms repeatedScore
#print axioms scoreAfterLoss
#print axioms chainFailure
#print axioms changeBase
#print axioms projectDensity
#print axioms listBound
#print axioms chainIdentity
#print axioms firstMoment
#print axioms traceLoss
#print axioms probabilitySquare
#print axioms meanSquare
#print axioms residualRisk

end Port206
