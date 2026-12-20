import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic

/- Scalar checks only. The positive-operator and conditioning arguments are in the text. -/
noncomputable section
namespace Window192

/- Likelihood, toggles and the special pair in CP5–20. -/
theorem signs : (1 + 15 + 50 + 60 + 24 : ℕ) = 150 := by norm_num

theorem tiltedBounds (a b l u : ℝ) (hb : 0 < b)
    (ha : l * b ≤ a) (hc : a ≤ u * b) : l ≤ a / b ∧ a / b ≤ u :=
  ⟨(le_div_iff₀ hb).mpr ha, (div_le_iff₀ hb).mpr hc⟩

theorem cp7 (c r err W s : ℝ) (hc : c = r + err)
    (hr : W - s ≤ r) (he : -s ≤ err) : W - 2 * s ≤ c := by linarith

theorem cp8 (p q r y : ℝ) (hp : 0 < p) (hq : 0 < q) (hr : 0 < r) (hy : 0 < y) :
    (p / (q*y)) / (r/y) = p / (q*r) := by
  field_simp

theorem switchNorm (p q : ℝ) (hp : 0 < p) (hq : 0 < q) :
    (p / q) / (1 + p / q) = p / (q + p) := by
  have h : 0 < q + p := by positivity
  have h' : 0 < 1 + p / q := by positivity
  field_simp

theorem switchSmall (x : ℝ) (hx : 0 ≤ x) : x / (1+x) ≤ x := by
  rw [div_le_iff₀ (by positivity : 0 < 1+x)]
  nlinarith

theorem switchLarge (x : ℝ) (hx : 0 < x) : 1 - x / (1 + x) ≤ 1 / x := by
  field_simp
  linarith

theorem slopeQuarter (x : ℝ) (hx : 0 ≤ x) : x / (1+x)^2 ≤ 1/4 := by
  rw [div_le_iff₀ (by positivity : 0 < (1+x)^2)]
  nlinarith [sq_nonneg (x-1)]

theorem toggle7 (x y z v e : ℝ) (hx : |x-1| ≤ e) (hy : |y| ≤ v)
    (hz : |z| ≤ 7*v/2) : |(x-y+z)-1| ≤ e+v+7*v/2 := by
  rw [abs_le] at *
  constructor <;> linarith

theorem cp19 (x xp y yp a : ℝ) :
    (xp-x) - (yp-y) = (xp-yp-a) - (x-y-a) := by ring

theorem signedToggle (p q r s : ℝ) :
    p - q + r - s = p + r - (s + q) := by ring

theorem sortedPair (a b x y : ℝ) (hab : a ≤ b) (hxy : x ≤ y) :
    |a-x| + |b-y| ≤ |a-y| + |b-x| := by
  rcases le_total x a with h|h <;> rcases le_total y b with i|i
  · rw [abs_of_nonneg (by linarith : 0 ≤ a-x), abs_of_nonneg (by linarith : 0 ≤ b-y)]
    linarith [le_abs_self (a-y), le_abs_self (b-x)]
  · rw [abs_of_nonneg (by linarith : 0 ≤ a-x), abs_of_nonpos (by linarith : b-y ≤ 0)]
    linarith [neg_le_abs (a-y), le_abs_self (b-x)]
  · rw [abs_of_nonpos (by linarith : a-x ≤ 0), abs_of_nonneg (by linarith : 0 ≤ b-y)]
    linarith [neg_le_abs (a-y), le_abs_self (b-x)]
  · rw [abs_of_nonpos (by linarith : a-x ≤ 0), abs_of_nonpos (by linarith : b-y ≤ 0)]
    linarith [neg_le_abs (a-y), neg_le_abs (b-x)]

theorem cpextract (w d c b : ℝ) (hd : 0 < d) (h : d*w ≤ c+b) :
    w ≤ (c+b)/d := by rw [le_div_iff₀ hd]; linarith

/- Grid accounting with dependent public information. -/
theorem tvTransfer (a b e : ℝ) (ha : a ≤ e) (hb : b ≤ a) : a + b ≤ 2*e := by linarith

theorem entropyMultiplicities (m p a b ra rb rc h loss j : ℝ) :
    j+h+a+b+loss+(p-1)*(a+ra+loss)+(m-1)*(b+rb+loss)+(m-1)*(p-1)*(rc+loss)
    = j+h+p*a+m*b+(p-1)*ra+(m-1)*rb+(m-1)*(p-1)*rc+m*p*loss := by ring

theorem entropyAverage (m p all zl zr z x y q a b ra rb rc h j : ℝ)
    (hm : 1 ≤ m) (hp : 1 ≤ p) (h1 : x ≤ y)
    (h2 : y ≤ all+(p-1)*zl+(m-1)*zr+(m-1)*(p-1)*z)
    (ha : all ≤ j+h+a+b+q)
    (hl : zl ≤ a+ra+q) (hr : zr ≤ b+rb+q) (hz : z ≤ rc+q) :
    x ≤ j+h+p*a+m*b+(p-1)*ra+(m-1)*rb+(m-1)*(p-1)*rc+m*p*q := by
  rw [← entropyMultiplicities]
  have l := sub_nonneg.mpr hm
  have r := sub_nonneg.mpr hp
  linarith [mul_le_mul_of_nonneg_left hl r, mul_le_mul_of_nonneg_left hr l,
    mul_le_mul_of_nonneg_left hz (mul_nonneg l r)]

theorem strictTail (D q s x j : ℝ) (hD : 0 < D) (hq : q ≤ s)
    (hx : x ≤ j + D*q) : ¬ j < x-D*s := by
  nlinarith

theorem correction (m p ra rb rc h j : ℝ) :
    j+h+(p-1)*ra+(m-1)*rb+(m-1)*(p-1)*rc =
    (j+h-ra-rb+rc) + p*ra + m*rb + (m*p-m-p)*rc := by ring

theorem anchor (d x y v h s : ℝ) (hu : x ≥ h+(d-1)*v) (hl : y+h ≥ x-d*s) :
    y ≥ (d-1)*v-d*s := by linarith

theorem cp26b (d x y v s : ℝ) (hu : x ≥ d*(v-2*s)) (hl : y ≥ x-d*s) :
    y ≥ d*(v-3*s) := by linarith

theorem cp28 (u v w r : ℝ) (hu : 0 < u) (hv : 0 < v) (hw : 0 < w) (hr : 0 < r) :
    (u / (v*w)) * r = (u*r) / (v*w) := by
  field_simp

theorem cp29 (h j ra rb rc s t : ℝ)
    (hh : t-2*s ≤ h) (hj : -s ≤ j)
    (ha : ra ≤ s) (hb : rb ≤ s) (hc : -s ≤ rc) :
    t-6*s ≤ j+h-ra-rb+rc := by linarith

theorem twoSides (m p t : ℝ) :
    p*((m-1)*t) + m*((p-1)*t) - (m*p-1)*t = (m-1)*(p-1)*t := by ring

theorem gapCounterexample (m p t : ℝ) (hm : 1 ≤ m) (hp : 1 ≤ p) (ht : 0 ≤ t) :
    (m*p-1)*t ≤ p*((m-1)*t) + m*((p-1)*t) := by
  have h := mul_nonneg (mul_nonneg (sub_nonneg.mpr hm) (sub_nonneg.mpr hp)) ht
  linarith [twoSides m p t]

theorem rankBudget (a b e r k : ℝ) (hk : 0 < k) (ha : a ≤ b) (hb : b ≤ e + r/k) :
    (a-e)*k ≤ r := by
  rw [← le_div_iff₀ hk]
  linarith

#print axioms signs
#print axioms tiltedBounds
#print axioms cp7
#print axioms cp8
#print axioms switchNorm
#print axioms switchSmall
#print axioms switchLarge
#print axioms slopeQuarter
#print axioms toggle7
#print axioms cp19
#print axioms signedToggle
#print axioms sortedPair
#print axioms cpextract
#print axioms tvTransfer
#print axioms entropyMultiplicities
#print axioms entropyAverage
#print axioms strictTail
#print axioms correction
#print axioms anchor
#print axioms cp26b
#print axioms cp28
#print axioms cp29
#print axioms twoSides
#print axioms gapCounterexample
#print axioms rankBudget

end Window192
