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
namespace Orbit283
open Finset
variable {ι : Type} {a b c d e f g l m n p q r t u v x y z : ℝ}

-- SU(2) angular variables and true two-ended decisions
theorem angleIdentity (h₁ : a^2 + b^2 = 1) (h₂ : c^2 + d^2 = 1) :
    2 - 2*a*c = b^2 + d^2 + (a-c)^2 := by
  linear_combination -h₁ - h₂

theorem signNonzero (h : a*b ≤ 0) : 2 ≤ 2-2*a*b := by linarith

theorem signSame (h₁ : a^2 ≤ 1) (h₂ : b^2 ≤ 1) (hp : 0 ≤ a*b) :
    (a-b)^2 ≤ (1-a^2)+(1-b^2) := by
  have ha : a^2+b^2 ≤ 1+(a*b)^2 := by nlinarith [mul_nonneg (sub_nonneg.mpr h₁) (sub_nonneg.mpr h₂)]
  have h : (a*b)^2 ≤ 1 := by
    nlinarith [mul_le_mul_of_nonneg_right h₁ (sq_nonneg b)]
  have hl : a*b ≤ 1 := by nlinarith
  nlinarith [mul_nonneg hp (sub_nonneg.mpr hl)]

theorem signMass (h : 16*b < a) (hl : a-8*b ≤ u) : a/2 < u := by linarith

theorem signPrice (h : a/2 ≤ x) (hl : x ≤ 8*y) (hm : 2*y ≤ b) : a ≤ 8*b := by
  linarith

theorem pathPrefix (h : 0 ≤ b) (h₁ : a ≤ 4*b) (h₂ : 0 ≤ a) (hu : b^2 ≤ u) :
    a^2 ≤ 16*u := by nlinarith

theorem costSum (h₁ : y ≤ 2*r*x) (h₂ : x ≤ 32*r*b) (hr : 0 ≤ r) :
    y ≤ 64*r^2*b := by nlinarith [mul_le_mul_of_nonneg_left h₂ hr]

theorem stoppedPart (h₁ : |y| ≤ 1) (h₂ : 0 ≤ b) (h₃ : b ≤ a/4)
    (ha : 0 ≤ a) : |a*b*y| ≤ a^2/4 := by
  rw [abs_mul, abs_of_nonneg (mul_nonneg ha h₂)]
  nlinarith [mul_le_mul_of_nonneg_left h₁ (mul_nonneg ha h₂)]

theorem readOriginal (h : z = a-b-x) (he : z ≤ a/2)
    (hb : b ≤ a/4) : a/4 ≤ x := by linarith

theorem readMoved (h : z = -x+y+t) (he : a/2 ≤ z)
    (ht : t ≤ a/4) : a/8 ≤ -x ∨ a/8 ≤ y := by
  by_contra! h₁
  linarith [h₁.1,h₁.2]

theorem rowSum (h : q^2 ≤ x*y) (hx : 0 ≤ x)
    (hy : y ≤ 3*a*x) : q^2 ≤ 3*a*x^2 := by nlinarith [mul_le_mul_of_nonneg_left hy hx]

theorem twoPowers (hr : 0 < r)
    (hu : r*x ≤ 2) (hl : 1 ≤ r*x) :
    r^2*x^4 + 1/r^2 ≤ 5*x^2 := by
  have h₀ : (r*x)^2 ≤ 4 := by nlinarith
  have h₁ : r^2*x^4 ≤ 4*x^2 := by nlinarith [mul_le_mul_of_nonneg_right h₀ (sq_nonneg x)]
  have h₂ : 1/r^2 ≤ x^2 := by
    rw [div_le_iff₀ (by positivity : 0 < r^2)]
    nlinarith [show 1 ≤ (r*x)^2 by nlinarith]
  linarith

theorem capped (hr : 0 < r) (hx : 0 ≤ x)
    (hu : r*x ≤ 1) : r^2*x^4 + 1/r^2 ≤ 2/r^2 := by
  have hu' : (r*x)^2 ≤ 1 := by nlinarith [mul_nonneg hr.le hx]
  have hh : (r*x)^4 ≤ 1 := by nlinarith [sq_nonneg (r*x)]
  field_simp
  nlinarith

theorem signGram (h : x^2+y^2 ≤ a) : (x+y)^2 ≤ 2*a := by
  nlinarith [sq_nonneg (x-y)]

theorem pathMarkov (h : a/8 ≤ |b|) (ha : 0 ≤ a) :
    a^2 ≤ 64*b^2 := by nlinarith [sq_abs b]

theorem twoEndSum (h : x ≤ y+z) (hx : 0 ≤ x) : x^2 ≤ 2*(y^2+z^2) := by
  nlinarith [sq_nonneg (y-z)]

theorem fourCorners (hn : t ≤ x+y+z) (ht : 0 ≤ t) :
    t^2 ≤ 3*(x^2+y^2+z^2) := by
  nlinarith [sq_nonneg (x-y), sq_nonneg (x-z), sq_nonneg (y-z)]

theorem sumEnvelope (s : Finset ι) (w f g : ι → ℝ) (hw : ∀ i ∈ s, 0 ≤ w i)
    (h : ∀ i ∈ s, f i ≤ g i) :
    ∑ i ∈ s, w i * f i ≤ ∑ i ∈ s, w i * g i := by
  exact Finset.sum_le_sum (fun i hi ↦ mul_le_mul_of_nonneg_left (h i hi) (hw i hi))

theorem sumZero (s : Finset ι) (f g : ι → ℝ) (h : ∀ i ∈ s, f i + g i = 0) :
    ∑ i ∈ s, f i = -(∑ i ∈ s, g i) := by
  rw [← Finset.sum_neg_distrib]
  exact Finset.sum_congr rfl (fun i hi ↦ eq_neg_of_add_eq_zero_left (h i hi))

theorem meanSquare (a b : ℝ) :
    a^2 + b^2 - 2*((a+b)/2)^2 = (a-b)^2/2 := by ring

theorem scalarTail (h : x^2 ≤ 8*(x*y)) (hx : 0 < x) :
    x ≤ 8*y := by nlinarith

theorem uniformStart (h : a+b ≤ 1) (h₁ : 0 ≤ p) (h₂ : x ≤ a*p)
    (h₃ : y ≤ b*p) : x+y ≤ p := by nlinarith

theorem productGuard (h₁ : 0 ≤ a) (h₂ : b ≤ x)
    (h₃ : a ≤ y) (h₄ : 0 ≤ x) : a*b ≤ x*y := by
  nlinarith [mul_le_mul_of_nonneg_left h₂ h₁,mul_le_mul_of_nonneg_right h₃ h₄]


-- A few costs for matching, compression and tails
theorem noncenterDiff (ha : a^2 + b^2 = 1) (hc : c^2+d^2=1) :
    2-2*a*c = (a-c)^2 + (b-d)^2 + 2*b*d := by
  linear_combination -ha - hc

theorem realVariation (ha : a^2 ≤ 1) (hb : b^2 ≤ 1) :
    |a-b| ≤ 1-a*b := by
  have h₁ : 0 ≤ 1-a := by nlinarith
  have h₂ : 0 ≤ 1+a := by nlinarith
  have h₃ : 0 ≤ 1-b := by nlinarith
  have h₄ : 0 ≤ 1+b := by nlinarith
  rw [abs_le]
  constructor <;> nlinarith [mul_nonneg h₁ h₄, mul_nonneg h₂ h₃]

theorem averageDefect (l h : ℝ)
    (hl : (1+h)/2 ≤ l) (hm : l ≤ h*(1-p)+2*p)
    (hh : 0 ≤ h) (hw : 0 ≤ p) : (1-h)/4 ≤ p := by nlinarith

theorem largeSignal (l : ℝ) (h₁ : l ≤ (1+h)/2) (hu : 0 ≤ u) :
    -u*(1-l)/2 ≤ -(1-h)*u/4 := by nlinarith

theorem capEstimate (hs : 0 ≤ x) (ht : x ≤ 2) (hv : 0 ≤ v) :
    x^2*v/2 ≤ x*v := by
  have : x^2/2 ≤ x := by nlinarith
  nlinarith [mul_le_mul_of_nonneg_right this hv]

theorem headMass {s w : ℝ} (h : 0 ≤ s) (hw : 0 ≤ w) (hl : s^2 ≤ w*(s+w)) :
    s ≤ 2*w := by nlinarith

theorem smallGate (h₀ : x^2 ≤ y) (h : 0 ≤ t)
    (h₂ : y ≤ t) : x^4 ≤ t^2 := by
  nlinarith [sq_nonneg (x^2), mul_le_mul_of_nonneg_left h₀ (sq_nonneg x)]

theorem cappedInverse (ha : 0 < a) (hb : 0 < b)
    (h : a ≤ b) : 1/b ≤ 1/a := by
  rw [div_le_div_iff₀ hb ha]
  linarith

theorem localTV (hx : x ≤ z+a) (hy : y ≤ z+b)
    (hb : 0 ≤ b) (hz : 0 ≤ z) (hx₀ : 0 ≤ x) :
    x*y ≤ 2*z^2 + a^2 + b^2 := by
  have h : x*y ≤ (z+a)*(z+b) :=
    mul_le_mul_of_nonneg_left hy hx₀ |>.trans
      (mul_le_mul_of_nonneg_right hx (by linarith))
  nlinarith [sq_nonneg (a-z),sq_nonneg (b-z),sq_nonneg (a-b)]

theorem tailChoice (ht : 0 ≤ y) (hp : x ≤ a*y)
    (hb : a ≤ b) : x ≤ b*y := by
  exact hp.trans (mul_le_mul_of_nonneg_right hb ht)

theorem lowOrder (h₁ : x+y ≤ a) (h₂ : z+t ≤ b)
    (h₃ : 0 ≤ p) (h₄ : 0 ≤ q) :
    p*x + p*y + q*z + q*t ≤ p*a+q*b := by nlinarith

theorem detectorNorm (ha : a^2+b^2 = 1) (hc : c^2+d^2 = 1)
    (hx : -1 ≤ x) (hy : x ≤ 1) (hb : 0 ≤ b) (hd : 0 ≤ d) :
    0 ≤ 2 - 2*(a*c+b*d*x) ∧ 2 - 2*(a*c+b*d*x) ≤ 2*(2-2*a*c) := by
  have t₁ := mul_nonneg (mul_nonneg hb hd) (show 0 ≤ 1-x by linarith)
  have t₂ := mul_nonneg (mul_nonneg hb hd) (show 0 ≤ 1+x by linarith)
  constructor <;> nlinarith [sq_nonneg (a-c),sq_nonneg (b-d)]

theorem logBudget (h : x ≤ y) (hu : 0 ≤ u) (hp : p+u*y ≤ t) :
    p+u*x ≤ t := by nlinarith

theorem sumWay (s : Finset ι) (f : ι → ℝ) (h : ∀ i ∈ s, f i ≤ a) :
    ∑ i ∈ s, f i ≤ s.card*a := by
  calc
    _ ≤ ∑ _i ∈ s, a := Finset.sum_le_sum h
    _ = _ := by simp

theorem signedBudget (h : a^2+b^2 ≤ x^2) : (p*a+q*b)^2 ≤ (p^2+q^2)*x^2 := by
  nlinarith [sq_nonneg (p*b-q*a),
    mul_le_mul_of_nonneg_left h (show 0 ≤ p^2+q^2 by positivity)]

#print axioms angleIdentity
#print axioms signNonzero
#print axioms signSame
#print axioms signMass
#print axioms signPrice
#print axioms pathPrefix
#print axioms costSum
#print axioms stoppedPart
#print axioms readOriginal
#print axioms readMoved
#print axioms rowSum
#print axioms twoPowers
#print axioms capped
#print axioms signGram
#print axioms pathMarkov
#print axioms twoEndSum
#print axioms fourCorners
#print axioms sumEnvelope
#print axioms sumZero
#print axioms meanSquare
#print axioms scalarTail
#print axioms uniformStart
#print axioms productGuard
#print axioms noncenterDiff
#print axioms realVariation
#print axioms averageDefect
#print axioms largeSignal
#print axioms capEstimate
#print axioms headMass
#print axioms smallGate
#print axioms cappedInverse
#print axioms localTV
#print axioms tailChoice
#print axioms lowOrder
#print axioms detectorNorm
#print axioms logBudget
#print axioms sumWay
#print axioms signedBudget

end Orbit283
