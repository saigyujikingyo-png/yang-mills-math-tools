import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Group
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Real finite certificates for BRD28–71. The analytic inputs are in README.md. -/
namespace Braid264
noncomputable section
open Finset

section Words
variable {G : Type*} [Group G]

def face (a b ba ab : G) : G := a * ba * ab⁻¹ * b⁻¹
def carry (a x : G) : G := a * x * a⁻¹

/-- BRD42, with positive edges ba at the tip of a, etc. -/
theorem cube (a b c ba ca ab cb ac bc cab bac abc : G) :
    face a b ba ab * carry b (face ab cb cab abc) * face b c cb bc =
    carry a (face ba ca cab bac) * face a c ca ac * carry c (face ac bc bac abc) := by
  unfold face carry
  group

/-- BRD32, BRD54. The paths into the two ends are kept fixed. -/
theorem seam (p q v a b t e f : G) :
    let u := v * b * t⁻¹ * a⁻¹
    let m := p * v * q⁻¹
    carry p (v * (carry q⁻¹ f * b) * t⁻¹ * (carry p⁻¹ e * a)⁻¹) =
        carry m f * carry p u * e⁻¹ := by
  dsimp [carry]
  group

theorem gauge (p h k g : G) :
    carry ((h * p * k⁻¹)⁻¹) (carry h g) = carry k (carry p⁻¹ g) := by
  unfold carry
  group

theorem pathChange (j p g : G) :
    carry (j * p) (carry p⁻¹ g) = carry j g := by
  unfold carry
  group

theorem merge (p q v : G) :
    (p * v * q⁻¹) * (q * v⁻¹ * p⁻¹) = 1 := by group

/-- BRD65. A reversed edge contributes on the right, conjugated by the full prefix. -/
theorem moveExponentials (a b c d x y z t : G) :
    (x * a) * (y * b) * (z * c)⁻¹ * (t * d)⁻¹ =
      (x * carry a y * carry (a*b*c⁻¹) z⁻¹ * carry (a*b*c⁻¹*d⁻¹) t⁻¹) *
      (a*b*c⁻¹*d⁻¹) := by
  unfold carry
  group

end Words

/-- BRD33, BRD47 on one spectral component. -/
theorem lazyKernel (h : ℝ) (n : ℕ) :
    (1-h) * ∑ j ∈ range n, h ^ j = 1-h^n := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [sum_range_succ, mul_add, ih, pow_succ]
    ring

theorem truncation (v s t : ℝ) (hv : 0 ≤ v) (ht : 0 ≤ t)
    (h : v - s = v * t) (h1 : t ≤ 1) : 0 ≤ s ∧ s ≤ v := by
  constructor <;> nlinarith

theorem lazyAxis : (2 : ℝ) * (7/8)^8 < 1 := by norm_num

theorem rectangle (d c w t : ℝ) (hc : 0 < c) (hd : c ≤ d)
    (hw : w ≤ c*t) (ht : 0 ≤ t) :
    (d/c)^2 * w ≤ (d + d^2/c)*t := by
  have h₁ := mul_le_mul_of_nonneg_left hw (sq_nonneg (d/c))
  have h₂ : (d/c)^2 * (c*t) = d^2/c*t := by field_simp
  rw [h₂] at h₁
  nlinarith [mul_nonneg (le_trans hc.le hd) ht]

/-- BRD38. Summing the averaged error at each possible first common box. -/
theorem dyadicCost {ι : Type*} [Fintype ι] (p d a : ι → ℝ) (r : ℝ)
    (hd : ∀ i, 0 < d i) (ha : ∀ i, 0 ≤ a i)
    (h : ∀ i, p i * d i ≤ 2*r) :
    ∑ i, p i * a i ≤ 2*r * ∑ i, a i / d i := by
  rw [mul_sum]
  apply sum_le_sum
  intro i _
  rw [← mul_div_assoc, le_div_iff₀ (hd i)]
  nlinarith [mul_le_mul_of_nonneg_right (h i) (ha i)]

/-- One diagonal derivative of x/(a + |x|²), with the other two coordinates fixed. -/
theorem partialRadial (x y z a : ℝ) (ha : 0 < a) :
    HasDerivAt (fun t : ℝ => t / (a + (t*t + y*y + z*z)))
      ((a + (x*x + y*y + z*z) - 2*x*x)/(a + (x*x + y*y + z*z))^2) x := by
  have hx := hasDerivAt_id' x
  have hd := ((((hx.mul hx).add_const (y*y)).add_const (z*z)).const_add a)
  have hz : a + (x*x + y*y + z*z) ≠ 0 := by
    nlinarith [sq_nonneg x, sq_nonneg y, sq_nonneg z]
  simpa only [Pi.div_def, Pi.mul_def, one_mul, mul_one, two_mul, add_mul, mul_add]
    using hx.div hd hz

theorem radialDiv (a x y z : ℝ) (ha : 0 < a) :
    let d := a + (x*x + y*y + z*z)
    1/d ≤ (d-2*x*x)/d^2 + (d-2*y*y)/d^2 + (d-2*z*z)/d^2 := by
  intro d
  have hd : 0 < d := by
    dsimp [d]
    nlinarith [sq_nonneg x, sq_nonneg y, sq_nonneg z]
  field_simp
  dsimp [d]
  linarith

theorem radialSquare (a u : ℝ) (ha : 0 < a) (hu : 0 ≤ u) :
    u / (a+u)^2 ≤ 1/(a+u) ∧ u/(a+u) ≤ 1 := by
  constructor <;> field_simp <;> linarith

theorem radialEntry (a s x : ℝ) (ha : 0 < a) (hs : x^2 ≤ s) :
    |(a+s-2*x*x)/(a+s)^2| ≤ 1/a := by
  have hs₀ : 0 ≤ s := le_trans (sq_nonneg x) hs
  have h := mul_le_mul_of_nonneg_left hs ha.le
  rw [abs_le]
  constructor <;> field_simp <;> nlinarith [mul_nonneg ha.le (sq_nonneg x)]

/-- The corresponding one-color derivative can be negative. -/
theorem oneColorFails (a x : ℝ) (ha : 0 < a) (hx : a < x*x) :
    (a+x*x-2*x*x)/(a+x*x)^2 < 0 := by
  apply div_neg_of_neg_of_pos
  · linarith
  · exact sq_pos_of_pos (by linarith)

theorem secondMoment (s x a e : ℝ) (h : x^2 ≤ 3*s+a*x+e) :
    x^2 ≤ 6*s+a^2+2*e := by nlinarith [sq_nonneg (x-a)]

/-- BRD46. s is the projection variance and b is the mean inverse denominator. -/
theorem absorb (s b t a e : ℝ) (hs : 0 < s)
    (ht : t*t ≤ b) (h : s*b ≤ 1+a*t+e) :
    s*b ≤ 2 + 2*e + a^2/s := by
  have h₁ := mul_le_mul_of_nonneg_left ht (sq_nonneg s)
  have h₂ := mul_le_mul_of_nonneg_left h hs.le
  field_simp
  nlinarith [sq_nonneg (s*t-a)]

section Finite
variable {ι : Type*} [Fintype ι]

theorem weightedSquare (p x : ι → ℝ) (hp : ∀ i, 0 ≤ p i) (h1 : ∑ i, p i = 1) :
    (∑ i, p i*x i)^2 ≤ ∑ i, p i*x i^2 := by
  have h := sum_sq_le_sum_mul_sum_of_sq_le_mul (R := ℝ) univ
      (f := p) (g := fun i => p i*x i^2) (r := fun i => p i*x i)
      (fun i _ => hp i) (fun i _ => mul_nonneg (hp i) (sq_nonneg _))
      (fun _ _ => le_of_eq (by ring))
  rwa [h1, one_mul] at h

/-- u is squared radius and A is the square of the small-ball threshold. -/
theorem inverseTest (p u : ι → ℝ) (A : ℝ) (hA : 0 < A)
    (hp : ∀ i, 0 ≤ p i) (hu : ∀ i, 0 ≤ u i) :
    ∑ i, (if u i ≤ A then p i else 0) ≤ 2*A*∑ i, p i/(A+u i) := by
  rw [mul_sum]
  apply sum_le_sum
  intro i _
  rw [← mul_div_assoc, le_div_iff₀ (add_pos_of_pos_of_nonneg hA (hu i))]
  split
  · next h => nlinarith [mul_le_mul_of_nonneg_left h (hp i)]
  · nlinarith [mul_nonneg hA.le (hp i)]

theorem smallBall (s b t a e A p : ℝ) (hs : 0 < s) (hA : 0 < A)
    (ht : t*t ≤ b) (h : s*b ≤ 1+a*t+e/A) (hp : p ≤ 2*A*b) :
    s*p ≤ 4*A+4*e+2*A*(a^2/s) := by
  have h₁ := mul_le_mul_of_nonneg_left (absorb s b t a (e/A) hs ht h)
    (show 0 ≤ 2*A by positivity)
  have h₂ := mul_le_mul_of_nonneg_left hp hs.le
  have h₃ : A*(e/A) = e := by field_simp
  linarith

theorem halfGood (p bad : ι → ℝ) (hp : ∀ i, 0 ≤ p i)
    (hb : ∀ i, 0 ≤ bad i) (h : ∑ i, p i*bad i ≤ 1/4) :
    ∑ i, (if 1/2 < bad i then p i else 0) ≤ 1/2 := by
  have h₁ : ∑ i, (if 1/2 < bad i then p i else 0) ≤
      2 * ∑ i, p i * bad i := by
    rw [mul_sum]
    apply sum_le_sum
    intro i _
    split
    · next h => nlinarith [mul_le_mul_of_nonneg_left h.le (hp i)]
    · nlinarith [mul_nonneg (hp i) (hb i)]
  linarith

theorem seamSum (f g : ι → ℝ) (z : ℝ) :
    ∑ i, (g i-f i)*(g i*z-f i*z) = (∑ i, (g i-f i)^2)*z := by
  rw [sum_mul]
  apply sum_congr rfl
  intro i _
  ring

theorem threshold (s moved main err h : ℝ)
    (h₀ : moved = s + main + err)
    (h₁ : -h ≤ s) (h₂ : -h ≤ err) (h₃ : 3*h < main) : h < moved := by
  linarith

omit [Fintype ι] in
/-- Cauchy on one side of the event in BRD56–57. -/
theorem side (E : Finset ι) (f g : ι → ℝ) (t : ℝ)
    (hf : ∑ i ∈ E, f i^2 ≤ 1) (hg : ∑ i ∈ E, g i^2 ≤ t^2)
    (ht : 0 ≤ t) : ∑ i ∈ E, f i*g i ≤ t := by
  have h := sum_mul_sq_le_sq_mul_sq E f g
  have h₁ := mul_le_mul_of_nonneg_right hf
    (show 0 ≤ ∑ i ∈ E, g i^2 from sum_nonneg fun _ _ => sq_nonneg _)
  nlinarith

theorem separate [DecidableEq ι] (E : Finset ι) (f g : ι → ℝ) (u v : ℝ)
    (hf : ∑ i, f i^2 = 1) (hg : ∑ i, g i^2 = 1)
    (hu : 0 ≤ u) (hv : 0 ≤ v)
    (h₁ : ∑ i ∈ E, g i^2 ≤ u^2) (h₂ : ∑ i ∈ Eᶜ, f i^2 ≤ v^2) :
    ∑ i, f i*g i ≤ u+v := by
  have h₃ : ∑ i ∈ E, f i^2 ≤ 1 := by
    rw [← hf]
    exact sum_le_sum_of_subset_of_nonneg (subset_univ _) fun _ _ _ => sq_nonneg _
  have h₄ : ∑ i ∈ Eᶜ, g i^2 ≤ 1 := by
    rw [← hg]
    exact sum_le_sum_of_subset_of_nonneg (subset_univ _) fun _ _ _ => sq_nonneg _
  have h₅ := side E f g u h₃ h₁ hu
  have h₆ := side Eᶜ g f v h₄ h₂ hv
  rw [← sum_add_sum_compl E]
  have he : ∑ i ∈ Eᶜ, g i*f i = ∑ i ∈ Eᶜ, f i*g i :=
    sum_congr rfl fun _ _ => mul_comm _ _
  rw [he] at h₆
  exact add_le_add h₅ h₆

/-- Two densities f² and g², with second moments computed for the same statistic. -/
theorem affinityGap (f g s : ι → ℝ) (hf : ∑ i, f i^2 = 1) (hg : ∑ i, g i^2 = 1) :
    (∑ i, s i * (f i^2 - g i^2))^2 ≤
      4 * (1-∑ i, f i*g i) * (∑ i, s i^2*(f i^2+g i^2)) := by
  have he : ∑ i, s i * (f i^2 - g i^2) =
      ∑ i, (f i-g i) * (s i*(f i+g i)) := by
    apply sum_congr rfl
    intro i _
    ring
  have hd : ∑ i, (f i-g i)^2 = 2 * (1-∑ i, f i*g i) := by
    have h : ∑ i, (f i-g i)^2 =
        (∑ i, f i^2)+(∑ i, g i^2)-2*(∑ i, f i*g i) := by
      rw [← sum_add_distrib, mul_sum, ← sum_sub_distrib]
      apply sum_congr rfl
      intro i _
      ring
    rw [h, hf, hg]
    ring
  have hb : ∑ i, (s i*(f i+g i))^2 ≤ 2 * ∑ i, s i^2*(f i^2+g i^2) := by
    rw [mul_sum]
    apply sum_le_sum
    intro i _
    nlinarith [sq_nonneg (s i * (f i-g i))]
  rw [he]
  refine le_trans (sum_mul_sq_le_sq_mul_sq univ (fun i => f i-g i)
    (fun i => s i*(f i+g i))) ?_
  have h := mul_le_mul_of_nonneg_left hb
    (show 0 ≤ ∑ i, (f i-g i)^2 from sum_nonneg fun _ _ => sq_nonneg _)
  rw [hd] at h ⊢
  linarith

theorem fixedGap (h q c C : ℝ) (hq : 1 ≤ q) (hc : 0 ≤ C) (hh : h ≤ 1)
    (he : c^2*q^2 ≤ 4*(1-h)*C*(1+q^2)) : c^2 ≤ 8*C*(1-h) := by
  have hp : 0 < q^2 := by nlinarith
  have hn : 0 ≤ 4*(1-h)*C := by positivity
  apply le_of_mul_le_mul_right _ hp
  nlinarith [mul_le_mul_of_nonneg_left (show 1+q^2 ≤ 2*q^2 by nlinarith) hn]

theorem unitaryGap (f g : ι → ℝ) (hf : ∑ i, f i^2 = 1) (hg : ∑ i, g i^2 = 1) :
    ∑ i, (f i-g i)^2 = 2 - 2*∑ i, f i*g i := by
  have h : ∑ i, (f i-g i)^2 =
      (∑ i, f i^2)+(∑ i, g i^2)-2*(∑ i, f i*g i) := by
    rw [← sum_add_distrib, mul_sum, ← sum_sub_distrib]
    apply sum_congr rfl
    intro i _
    ring
  rw [h,hf,hg]
  ring

/-- BRD57a after dividing |Z| by the square root of its variance scale. -/
theorem regularized (a q x d v : ℝ) (ha : 0 < a) (hx : 0 ≤ x) (hq : 0 ≤ q)
    (hd : d^2 = a^2+x^2) (hs : q*a=1) (h : q*x ≤ v) :
    q*d ≤ 1+v := by
  have he : d ≤ a+x := by
    by_contra! h₁
    nlinarith [mul_pos (sub_pos.mpr h₁)
      (show 0 < d+(a+x) by linarith), mul_nonneg ha.le hx]
  nlinarith [mul_le_mul_of_nonneg_left he hq]

theorem pairCS (f g : ι → ℝ) (u v : ℝ) (hu : 0 ≤ u) (hv : 0 ≤ v)
    (hf : ∑ i, f i^2 ≤ u^2) (hg : ∑ i, g i^2 ≤ v^2) :
    ∑ i, f i*g i ≤ u*v := by
  have h := sum_mul_sq_le_sq_mul_sq univ f g
  have h₁ := mul_le_mul hf hg
    (sum_nonneg fun _ _ => sq_nonneg _) (sq_nonneg u)
  nlinarith [mul_nonneg hu hv]

/-- Finite two-sided regularized overlap, with the weight evaluated at the same point. -/
theorem weightedOverlap (f g w a b : ι → ℝ) (q M : ℝ)
    (hf : ∀ i, 0 ≤ f i) (hg : ∀ i, 0 ≤ g i) (hM : 0 ≤ M)
    (step : ∀ i, q ≤ w i * (a i+b i))
    (h₁ : ∑ i, (a i*f i)^2 ≤ M^2) (h₂ : ∑ i, (w i*g i)^2 ≤ M^2)
    (h₃ : ∑ i, (w i*f i)^2 ≤ M^2) (h₄ : ∑ i, (b i*g i)^2 ≤ M^2) :
    q * ∑ i, f i*g i ≤ 2*M^2 := by
  have h₅ := pairCS (fun i => a i*f i) (fun i => w i*g i) M M hM hM h₁ h₂
  have h₆ := pairCS (fun i => w i*f i) (fun i => b i*g i) M M hM hM h₃ h₄
  rw [mul_sum]
  calc
    _ ≤ ∑ i, ((a i*f i)*(w i*g i) + (w i*f i)*(b i*g i)) := by
      apply sum_le_sum
      intro i _
      nlinarith [mul_le_mul_of_nonneg_right (step i) (mul_nonneg (hf i) (hg i))]
    _ ≤ _ := by rw [sum_add_distrib]; linarith

/-- BRD59. A symmetric majorant for the off-diagonal blocks. -/
theorem powerRows (M : ι → ι → ℝ) (p : ι → ℝ) (B : ℝ)
    (hn : ∀ i j, 0 ≤ M i j) (hs : ∀ i j, M i j = M j i)
    (hr : ∀ i, ∑ j, M i j ≤ B) :
    ∑ i, ∑ j, M i j * p i * p j ≤ B * ∑ i, p i^2 := by
  have h : ∑ i, ∑ j, M i j*p i^2 ≤ B * ∑ i, p i^2 := by
    rw [mul_sum]
    apply sum_le_sum
    intro i _
    rw [← sum_mul]
    exact mul_le_mul_of_nonneg_right (hr i) (sq_nonneg _)
  have h' : ∑ i, ∑ j, M i j*p j^2 ≤ B * ∑ i, p i^2 := by
    rw [sum_comm]
    calc
      _ = ∑ i, ∑ j, M i j*p i^2 := by
        apply sum_congr rfl
        intro i _
        apply sum_congr rfl
        intro j _
        rw [hs j i]
      _ ≤ _ := h
  have h'' : 2*(∑ i, ∑ j, M i j * p i * p j) ≤
      (∑ i, ∑ j, M i j*p i^2) + ∑ i, ∑ j, M i j*p j^2 := by
    rw [mul_sum, ← sum_add_distrib]
    apply sum_le_sum
    intro i _
    rw [mul_sum, ← sum_add_distrib]
    apply sum_le_sum
    intro j _
    nlinarith [mul_nonneg (hn i j) (sq_nonneg (p i-p j))]
  linarith

/-- BRD63. Exchange the layer and edge sums before using the two bounds. -/
theorem angularCost {κ : Type*} [Fintype κ] (a : κ → ι → ℝ) (M : ι → ι → ℝ)
    (hm : ∀ i j, 0 ≤ M i j)
    (hb : ∀ i j, ∑ k, a k i*a k j ≤ M i j) :
    ∑ k, ∑ i, ∑ j, M i j * (a k i*a k j) ≤ ∑ i, ∑ j, M i j^2 := by
  rw [sum_comm]
  apply sum_le_sum
  intro i _
  rw [sum_comm]
  apply sum_le_sum
  intro j _
  rw [← mul_sum, sq]
  exact mul_le_mul_of_nonneg_left (hb i j) (hm i j)

/-- BRD65. Midpoint expansion in Euclidean chord coordinates. -/
theorem twoSides (u p m : ι → ℝ) :
    (∑ i, ((u i+p i)^2+(u i+m i)^2-2*(u i)^2)) =
      2*(∑ i, u i*(p i+m i)) + ∑ i, ((p i)^2+(m i)^2) := by
  rw [mul_sum, ← sum_add_distrib]
  apply sum_congr rfl
  intro i _
  ring

theorem firstOrderCancel (u a p m : ι → ℝ) :
    ∑ i, u i * ((a i+p i)+(-a i+m i)) = ∑ i, u i * (p i+m i) := by
  apply sum_congr rfl
  intro i _
  ring

theorem incrementSquare (u r d t h : ℝ)
    (hu : 0 ≤ u) (h₁ : u ≤ r*d/2+r*t*h+r^2*t^2/8) :
    u^2 ≤ r^2*d^2 + 4*r^2*t^2*h^2 + r^4*t^4 := by
  have h₂ := pow_le_pow_left₀ hu h₁ 2
  have h₃ (x y z : ℝ) : (x+y+z)^2 ≤ 3*(x^2+y^2+z^2) := by
    nlinarith [sq_nonneg (x-y), sq_nonneg (y-z), sq_nonneg (x-z)]
  nlinarith [h₃ (r*d/2) (r*t*h) (r^2*t^2/8),
    sq_nonneg (r*d), sq_nonneg (r*t*h), sq_nonneg (r^2*t^2)]

theorem matchedGap (c a p t : ℝ) (hc : 0 ≤ c)
    (h₀ : c*t ≤ 1-p) (h₁ : a ≤ p) (h₂ : 1-a ≤ t) :
    c*t ≤ 1-a ∧ 1-p ≤ t ∧ c*(1-p) ≤ 1-a := by
  have h : 1-p ≤ t := by linarith
  have := mul_le_mul_of_nonneg_left h hc
  constructor
  · linarith
  exact ⟨h, by linarith⟩

theorem smallGap (h q c C : ℝ) (hq : q^2 ≤ 1) (hc : 0 ≤ C) (hh : h ≤ 1)
    (he : c^2*q^2 ≤ 4*(1-h)*C*(1+q^2)) : c^2*q^2 ≤ 8*C*(1-h) := by
  have hn : 0 ≤ 4*(1-h)*C := by positivity
  nlinarith [mul_le_mul_of_nonneg_left (show 1+q^2 ≤ 2 by linarith) hn]

/-- BRD28, BRD53. Here b is the square root of the bare coefficient. -/
theorem independentPrice (b r n q L M : ℝ) (hn : 0 < n) (hL : 0 < L)
    (hq : q = n*r*b*L) :
    b^2*n*r^2*M = q^2*M/(n*L^2) := by
  rw [hq]
  field_simp

theorem stackedShift (x n b r q : ℝ) (hx : 0 < x) (hq : q = n*r*b*x^2) :
    n*r*b*x = q/x := by
  rw [hq]
  field_simp

/-- BRD54. Squared first term after the arbitrary layer-count normalization. -/
theorem shiftRemainder (q R M n L b : ℝ)
    (hR : 0 < R) (hn : 0 < n) (hL : 0 < L) (hb : 0 < b)
    (h : R^6 ≤ b^2) (hk : n*L ≤ R) :
    q^2*R^4*M^2/(b^2*L) ≤ (q^2*M/(n*L^2))*M/R := by
  have h₁ := mul_le_mul_of_nonneg_left hk (show 0 ≤ R^5 by positivity)
  have h₂ : R^5*n*L ≤ b^2 := by linarith
  have h₃ := mul_le_mul_of_nonneg_left h₂
     (show 0 ≤ q^2*M^2 by positivity)
  field_simp
  linarith

/-- BRD66. The quartic term is at most the square of the independent price. -/
theorem fourthPower (q R M n L b : ℝ)
    (hn : 0 < n) (hL : 0 < L) (hb : 0 < b)
    (h : R^6 ≤ b^2) :
    q^4*R^6*M^2/(n^2*b^2*L^4) ≤ (q^2*M/(n*L^2))^2 := by
  have h₁ := mul_le_mul_of_nonneg_left h
     (show 0 ≤ q^4*M^2 by positivity)
  field_simp
  linarith

theorem weightedRate (q R n M L : ℝ)
    (hR : 0 < R) (hn : 0 < n) (hL : 0 < L) (hM : 0 ≤ M) (hk : n*L ≤ R) :
    q^2*M/(R*L) ≤ q^2*M/(n*L^2) := by
  have h := mul_le_mul_of_nonneg_left hk (show 0 ≤ q^2*M by positivity)
  field_simp
  linarith

/-- Marginalization cannot decrease the overlap of nonnegative amplitudes. -/
theorem marginal {κ : Type*} [Fintype κ] (f g : ι → κ → ℝ) (u v : ι → ℝ)
    (hu : ∀ i, 0 ≤ u i) (hv : ∀ i, 0 ≤ v i)
    (hf : ∀ i, ∑ k, (f i k)^2 = u i^2)
    (hg : ∀ i, ∑ k, (g i k)^2 = v i^2) :
    ∑ i, ∑ k, f i k*g i k ≤ ∑ i, u i*v i := by
  apply sum_le_sum
  intro i _
  exact pairCS (f i) (g i) (u i) (v i) (hu i) (hv i) (hf i).le (hg i).le

/-- BRD68, the scalar cutoff version given the Stein error in one direction. -/
theorem scalarTest (p x f df : ι → ℝ) (a e : ℝ)
    (hp : ∀ i, 0 ≤ p i)
    (h₁ : ∀ i, (if |x i| ≤ a then (1 : ℝ) else 0) ≤ df i)
    (h₂ : ∀ i, |f i| ≤ 2*a)
    (hs : ∑ i, p i*df i ≤ (∑ i, p i*(x i*f i))+e) :
    ∑ i, (if |x i| ≤ a then p i else 0) ≤
      2*a * ∑ i, p i*|x i| + e := by
  have h₃ : ∑ i, (if |x i| ≤ a then p i else 0) ≤ ∑ i, p i*df i := by
    apply sum_le_sum
    intro i _
    simpa [mul_ite] using mul_le_mul_of_nonneg_left (h₁ i) (hp i)
  refine le_trans (le_trans h₃ hs) (add_le_add_left ?_ _)
  rw [mul_sum]
  apply sum_le_sum
  intro i _
  have h₄ : x i*f i ≤ |x i| * (2*a) := calc
    _ ≤ |x i*f i| := le_abs_self _
    _ = |x i| * |f i| := abs_mul _ _
    _ ≤ _ := mul_le_mul_of_nonneg_left (h₂ i) (abs_nonneg _)
  nlinarith [mul_le_mul_of_nonneg_left h₄ (hp i)]

/-- BRD68. Cauchy with a nonnegative input after the two opposite half steps. -/
theorem columnMiddle (p q r f : ι → ℝ)
    (hp : ∀ i, 0 ≤ p i) (hq : ∀ i, 0 ≤ q i) (hf : ∀ i, 0 ≤ f i)
    (hr : ∀ i, (r i)^2 ≤ p i*q i) :
    (∑ i, r i*f i)^2 ≤ (∑ i, p i*f i)*(∑ i, q i*f i) := by
  refine sum_sq_le_sum_mul_sum_of_sq_le_mul (R := ℝ) univ
    (f := fun i => p i*f i) (g := fun i => q i*f i) (r := fun i => r i*f i)
    (fun i _ => mul_nonneg (hp i) (hf i)) (fun i _ => mul_nonneg (hq i) (hf i)) ?_
  intro i _
  nlinarith [mul_le_mul_of_nonneg_right (hr i) (sq_nonneg (f i))]

theorem omittedCost (D : ℝ) (h b : ι → ℝ) (hb : ∀ i, 0 ≤ b i) :
    D * ∑ i, (if D < b i then h i else 0)^2 ≤ ∑ i, h i^2*b i := by
  rw [mul_sum]
  apply sum_le_sum
  intro i _
  split
  · next h₀ =>
      rw [mul_comm D]
      exact mul_le_mul_of_nonneg_left h₀.le (sq_nonneg _)
  · simpa using mul_nonneg (sq_nonneg (h i)) (hb i)

theorem hsBound {κ : Type*} [Fintype κ] (h : ι → κ → ℝ) (f : κ → ℝ)
    (hf : ∑ j, f j^2 = 1) :
    ∑ i, (∑ j, h i j*f j)^2 ≤ ∑ i, ∑ j, h i j^2 := by
  apply sum_le_sum
  intro i _
  simpa [hf] using sum_mul_sq_le_sq_mul_sq univ (h i) f

theorem columnLower (a h b w y : ℝ) (ha : 0 ≤ a) (hh : 0 ≤ h)
    (hb : b ≤ h/2) (hw : h ≤ w+b) (hy : a*w^2 ≤ y) :
    a*h^2/4 ≤ y := by
  have hw' : h/2 ≤ w := by linarith
  have hp := pow_le_pow_left₀ (show 0 ≤ h/2 by positivity) hw' 2
  nlinarith [mul_le_mul_of_nonneg_left hp ha]

end Finite
end
end Braid264

#print axioms Braid264.cube
#print axioms Braid264.seam
#print axioms Braid264.gauge
#print axioms Braid264.pathChange
#print axioms Braid264.merge
#print axioms Braid264.moveExponentials
#print axioms Braid264.lazyKernel
#print axioms Braid264.truncation
#print axioms Braid264.lazyAxis
#print axioms Braid264.rectangle
#print axioms Braid264.dyadicCost
#print axioms Braid264.partialRadial
#print axioms Braid264.radialDiv
#print axioms Braid264.radialSquare
#print axioms Braid264.radialEntry
#print axioms Braid264.oneColorFails
#print axioms Braid264.secondMoment
#print axioms Braid264.absorb
#print axioms Braid264.weightedSquare
#print axioms Braid264.inverseTest
#print axioms Braid264.smallBall
#print axioms Braid264.halfGood
#print axioms Braid264.seamSum
#print axioms Braid264.threshold
#print axioms Braid264.side
#print axioms Braid264.separate
#print axioms Braid264.affinityGap
#print axioms Braid264.fixedGap
#print axioms Braid264.unitaryGap
#print axioms Braid264.regularized
#print axioms Braid264.pairCS
#print axioms Braid264.weightedOverlap
#print axioms Braid264.powerRows
#print axioms Braid264.angularCost
#print axioms Braid264.twoSides
#print axioms Braid264.firstOrderCancel
#print axioms Braid264.incrementSquare
#print axioms Braid264.matchedGap
#print axioms Braid264.smallGap
#print axioms Braid264.independentPrice
#print axioms Braid264.stackedShift
#print axioms Braid264.shiftRemainder
#print axioms Braid264.fourthPower
#print axioms Braid264.weightedRate
#print axioms Braid264.marginal
#print axioms Braid264.scalarTest
#print axioms Braid264.columnMiddle
#print axioms Braid264.omittedCost
#print axioms Braid264.hsBound
#print axioms Braid264.columnLower
