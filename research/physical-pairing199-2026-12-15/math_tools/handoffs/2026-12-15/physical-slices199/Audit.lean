import Mathlib.Analysis.MeanInequalities
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- ESL. 有限和、不等式和归一因子，非整篇形式化。 -/
noncomputable section
namespace Slices199
open Finset

section Coupled
variable {ι κ : Type*}

theorem shrinkFrame (a b q : ℝ) (ha : a ≠ 0) :
    b/q = b/a*(a/q) := by
  by_cases h : q = 0
  · simp [h]
  field_simp

theorem swapOrder {α : Type*} [LinearOrder α] (a b c d : α)
    (h : a < b) (h' : c < d) : a < d ∨ c < b := by
  rcases le_or_gt a c with h₁|h₁
  · exact Or.inl (lt_of_le_of_lt h₁ h')
  · exact Or.inr (h₁.trans h)

def fail (a b : ℝ) : ℝ := if a < b then 1 else 0

theorem swapIndicators (a b c d : ℝ) :
    fail a b * fail c d ≤ fail a d + fail c b := by
  have h : ∀ x y, 0 ≤ fail x y := by
    intro x y
    unfold fail
    split <;> norm_num
  by_cases h₁ : a < b
  · by_cases h₂ : c < d
    · rcases swapOrder a b c d h₁ h₂ with hh|hh
      · simpa [fail, h₁, h₂, hh] using h c b
      · simpa [fail, h₁, h₂, hh] using h a d
    · simpa [fail, h₂] using add_nonneg (h a d) (h c b)
  · simpa [fail, h₁] using add_nonneg (h a d) (h c b)

theorem swappedSum (J : Finset ι) (p A B : ι → ℝ) (hp : ∀ i ∈ J, 0 ≤ p i) :
    (∑ i ∈ J, p i * fail (A i) (B i))^2
      ≤ 2 * ∑ i ∈ J, ∑ j ∈ J, p i*p j*fail (A i) (B j) := by
  rw [sq, sum_mul_sum, two_mul]
  conv_rhs =>
    rhs
    rw [sum_comm]
  rw [← sum_add_distrib]
  refine sum_le_sum fun i hi => ?_
  rw [← sum_add_distrib]
  refine sum_le_sum fun j hj => ?_
  have hk := mul_le_mul_of_nonneg_left (swapIndicators (A i) (B i) (A j) (B j))
      (mul_nonneg (hp i hi) (hp j hj))
  linarith only [hk]

theorem varianceId (J : Finset ι) (p f : ι → ℝ) (m : ℝ)
    (h : ∑ i ∈ J, p i = 1) (hm : ∑ i ∈ J, p i*f i = m) :
    ∑ i ∈ J, p i*(f i-m)^2 = (∑ i ∈ J, p i*(f i)^2) - m^2 := by
  calc
    _ = ∑ i ∈ J, (p i*f i^2 - 2*m*(p i*f i) + m^2*p i) := by
      exact sum_congr rfl fun _ _ => by ring
    _ = _ := by rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, ← mul_sum, h, hm]; ring

theorem averagedSquare (J : Finset ι) (p f : ι → ℝ)
    (hp : ∀ i ∈ J, 0 ≤ p i) (h : ∑ i ∈ J, p i = 1) :
    (∑ i ∈ J, p i*f i)^2 ≤ ∑ i ∈ J, p i*(f i)^2 := by
  apply sub_nonneg.mp
  rw [← varianceId J p f _ h rfl]
  exact sum_nonneg fun i hi => mul_nonneg (hp i hi) (sq_nonneg _)

theorem conditionalSwap (J : Finset ι) (p f q : ι → ℝ)
    (hp : ∀ i ∈ J, 0 ≤ p i) (h : ∑ i ∈ J, p i = 1)
    (hc : ∀ i ∈ J, (f i)^2 ≤ 2*q i) :
    (∑ i ∈ J, p i*f i)^2 ≤ 2 * ∑ i ∈ J, p i*q i := by
  refine (averagedSquare J p f hp h).trans ?_
  rw [mul_sum]
  refine sum_le_sum fun i hi => ?_
  linarith only [mul_le_mul_of_nonneg_left (hc i hi) (hp i hi)]

theorem fourFold (J : Finset ι) (p f : ι → ℝ)
    (hp : ∀ i ∈ J, 0 ≤ p i) (h : ∑ i ∈ J, p i = 1) :
    (∑ i ∈ J, p i*f i)^4 ≤ ∑ i ∈ J, p i*(f i)^4 := by
  have h₁ := pow_le_pow_left₀ (sq_nonneg _) (averagedSquare J p f hp h) 2
  have h₂ := averagedSquare J p (fun i => f i^2) hp h
  simpa only [← pow_mul] using h₁.trans h₂

theorem heavyList (J : Finset ι) (p : ι → ℝ) (w : ℝ)
    (h : ∀ i ∈ J, w ≤ p i) (hm : ∑ i ∈ J, p i ≤ 1) :
    (J.card : ℝ)*w ≤ 1 := by
  simpa using (sum_le_sum h).trans hm

theorem lightSquare (J : Finset ι) (p : ι → ℝ) (w : ℝ)
    (hw : 0 ≤ w) (hp : ∀ i ∈ J, 0 ≤ p i) (h : ∀ i ∈ J, p i ≤ w)
    (hm : ∑ i ∈ J, p i ≤ 1) : ∑ i ∈ J, p i^2 ≤ w := by
  calc
    _ ≤ ∑ i ∈ J, w*p i := by
      refine sum_le_sum fun i hi => ?_
      rw [sq]
      exact mul_le_mul_of_nonneg_right (h i hi) (hp i hi)
    _ ≤ w := by rw [← mul_sum]; simpa using mul_le_mul_of_nonneg_left hm hw

theorem listUnion (a d s t : ℝ) (ha : 0 < a) (ht : 0 < t)
    (hd : d ≤ t/4) (hs : s ≤ a*t/2) : a*d+s < a*t := by
  nlinarith only [mul_le_mul_of_nonneg_left hd ha.le, hs, mul_pos ha ht]

theorem listPower (a δ u : ℝ) (ha : 0 < a) : a*(δ*u/a) = δ*u := by field_simp

theorem weightedMeanOne (J : Finset ι) (p v : ι → ℝ)
    (h : (∑ i ∈ J, p i*v i) ≠ 0) :
    (∑ i ∈ J, p i * (v i/(∑ j ∈ J, p j*v j))) = 1 := by
  simp_rw [← mul_div_assoc]
  rw [← sum_div, div_self h]

theorem gramPair (J : Finset ι) (a b : ι → ℝ) (h : ∑ i ∈ J, b i^2 = 1) :
    (∑ i ∈ J, a i*b i)^2 ≤ ∑ i ∈ J, a i^2 := by
  simpa [h] using sum_mul_sq_le_sq_mul_sq J a b

theorem bothLow (x y d u : ℝ) (hu : 0 < u)
    (h : x < d/2-3*u) (h' : y < d/2-3*u) : x+y < d-5*u := by linarith

theorem pairCancellation (a b c d r s u v : ℝ) :
    (a-r-u)+(d-s-v)-(b-r-v)-(c-s-u) = a+d-b-c := by ring

theorem pairScore (a b c d D u : ℝ) (ha : D/2-3*u ≤ a) (hd : D/2-3*u ≤ d)
    (hb : b ≤ u) (hc : c ≤ u) : D-8*u ≤ a+d-b-c := by linarith

theorem doubleScore (a b c d t u : ℝ) (ha : t-u ≤ a) (hd : t-u ≤ d)
    (hb : b ≤ u) (hc : c ≤ u) : 2*t-4*u ≤ a+d-b-c := by linarith

theorem oneOrientation (a b t u : ℝ) (h : 2*t-4*u ≤ a+b) :
    t-2*u ≤ a ∨ t-2*u ≤ b := by
  rcases le_total a b with h'|h' <;> [right; left] <;> linarith

theorem reflectionCost (δ x y z : ℝ) (h : z ≤ x^2+δ) (h' : x ≤ y)
    (hx : 0 ≤ x) : z ≤ y^2+δ := by nlinarith

end Coupled

section Heat
variable {ι : Type*}

theorem vacuumTerm (X K v m : ℝ) (hm : 0 < m) (hX : 0 < X)
    (hk : K = X*m) (hv : (1-m)^2/K ≤ v) :
    (1-m)^2/m^3 ≤ X*v/m^2 := by
  have hp : 0 < K := by rw [hk]; positivity
  rw [div_le_iff₀ hp, hk] at hv
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  nlinarith only [mul_le_mul_of_nonneg_right hv (sq_nonneg m)]

theorem threeTimes (a b c : ℝ) (hb : 0 < b) (ha : 0 < a) :
    (c/a-(b/a)^2)/(b/a)^2 = a*c/b^2-1 := by field_simp

theorem effectiveRank (h w v : ℝ) (hv : 0 < h+v) :
    (h+w)^2/(h+v)-h = (2*h*w+w^2-h*v)/(h+v) := by field_simp; ring

theorem tailSubtract (X F P A B : ℝ) (hF : F ≤ X+A) (hP : X-B ≤ P) :
    F-P ≤ A+B := by linarith

theorem gramSum (I : Finset ι) (f g : ι → ℝ) :
    (∑ i ∈ I, f i*g i)^2 = ∑ i ∈ I, ∑ j ∈ I, (f i*f j)*(g i*g j) := by
  rw [sq, sum_mul_sum]
  exact sum_congr rfl fun _ _ => sum_congr rfl fun _ _ => by ring

theorem overlapPower (p q t : ℝ) (h : 0 ≤ t) :
    min (p*t) (q*t) ≤ (p+q)/2*t := by
  rcases le_total p q with h₁|h₁
  · exact (min_le_left _ _).trans (mul_le_mul_of_nonneg_right (by linarith) h)
  · exact (min_le_right _ _).trans (mul_le_mul_of_nonneg_right (by linarith) h)

theorem tailKernel (J : Finset ι) (f w : ι → ℝ) (s : ℝ)
    (hf : ∀ i ∈ J, 0 ≤ f i) (h : ∀ i ∈ J, f i ≤ s*w i) :
    ∑ i ∈ J, f i^2 ≤ s * ∑ i ∈ J, f i*w i := by
  rw [mul_sum]
  refine sum_le_sum fun i hi => ?_
  linarith only [mul_le_mul_of_nonneg_left (h i hi) (hf i hi)]

theorem tailEnergy (J : Finset ι) (f e : ι → ℝ) (s p : ℝ)
    (h : ∑ i ∈ J, f i^2 ≤ s*p) :
    (∑ i ∈ J, f i*e i)^2 ≤ s*p*(∑ i ∈ J, e i^2) := by
  exact (sum_mul_sq_le_sq_mul_sq J f e).trans
    (mul_le_mul_of_nonneg_right h (sum_nonneg fun _ _ => sq_nonneg _))

theorem tailYoung (p r q : ℝ) (hp : 0 ≤ p) (hq : 0 ≤ q)
    (h : r^2 ≤ p*q) : r ≤ p/4 + q := by
  by_contra! hh
  have h₁ : 0 < 4*r-p-4*q := by linarith
  have h₂ : 0 < 4*r+p+4*q := by linarith
  nlinarith only [h, sq_nonneg (p-4*q), mul_pos h₁ h₂]

theorem tailMass (s p d q r : ℝ) (hp : 0 ≤ p) (hs : s ≤ 1/4)
    (h : p ≤ s*p+d+r) (hr : r ≤ p/4+q) : p ≤ 2*d+2*q := by
  nlinarith only [mul_le_mul_of_nonneg_right hs hp, h, hr]

theorem projectionTail (p q b a r : ℝ) (hp : p ≤ b+a*q)
    (hq : a*q ≤ r) : p ≤ b+r := by linarith

theorem rnThree (a b c u v w z : ℝ) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c)
    (hu : 0 < u) (hv : 0 < v) (hw : 0 < w) (hz : 0 < z) :
    (a*u*v*w*z)/(a^2*b^2*c^2*z^2) =
      u/(a*b) * (v/(b*c)) * (w/(c*z)) := by field_simp

theorem jointProjection (p q r s : ℝ) (hp : 0 < p) (hq : 0 < q)
    (hr : 0 < r) (hs : 0 < s) : (p/r)/(q/s)=(p/q)*(s/r) := by field_simp

theorem crossTruncation (J : Finset ι) (f p q : ι → ℝ) (a : ℝ)
    (hf : ∀ i ∈ J, 0 ≤ f i) (h : ∀ i ∈ J, p i ≤ a*q i)
    (hm : ∑ i ∈ J, q i*f i = 1) :
    ∑ i ∈ J, p i*f i ≤ a := by
  calc
    _ ≤ ∑ i ∈ J, a*(q i*f i) := by
      refine sum_le_sum fun i hi => ?_
      rw [← mul_assoc]
      exact mul_le_mul_of_nonneg_right (h i hi) (hf i hi)
    _ = a := by rw [← mul_sum, hm, mul_one]

theorem positiveSupport (J : Finset ι) (f : ι → ℝ) :
    ∑ i ∈ J, max (f i) 0 = ∑ i ∈ J.filter (fun x => 0 < f x), f i := by
  rw [sum_filter]
  refine sum_congr rfl fun i _ => ?_
  split
  · exact max_eq_left (by assumption : 0 < f i).le
  · exact max_eq_right (by linarith)

end Heat

section Geometry
variable {ι : Type*}

theorem diagonalFloor (d n u b t : ℝ) (hn : 0 ≤ n) (h : (n-b)*(d/3)-b*u ≤ t)
    (hb : b ≤ n/16) (hu : 0 ≤ u) (hd : 0 ≤ d) (hs : n*u ≤ n*d/12) :
    29*n*d/96 ≤ t := by
  nlinarith only [h, mul_le_mul_of_nonneg_right hb hd, mul_le_mul_of_nonneg_right hb hu, hs,
    mul_nonneg hn hd]

theorem pairFloor (n d x y z : ℝ) (hn : 0 ≤ n*d)
    (hx : 29*n*d/96 ≤ x) (hy : 29*n*d/96 ≤ y) (hz : z ≤ n*d/200) :
    n*d/2 ≤ x+y-z := by linarith

theorem majorityFloor (n b₁ b₂ b₃ : ℝ) (hn : 0 ≤ n)
    (h₁ : b₁ ≤ n/16) (h₂ : b₂ ≤ n/16) (h₃ : b₃ ≤ 3*n/200) :
    3*n/4 ≤ n-b₁-b₂-b₃ := by linarith

theorem majorityScore (d x y b : ℝ) (hx : d/3 ≤ x) (hy : d/3 ≤ y)
    (hb : b ≤ d/3) : d/3 ≤ x+y-b := by linarith

theorem informationFloor (v x a u : ℝ) (hv : 0 ≤ v)
    (hx : 29*v/96 ≤ x) (ha : a ≤ v/2000) (hu : u ≤ v/100) :
    v/4 ≤ x-a-u := by linarith

theorem matrixGap (v a u : ℝ) (hv : 0 < v)
    (ha : a ≤ v/2000) (hu : u ≤ v/100) : v/5+a+2*u < v/4 := by linarith

theorem densityBudget (x y z v : ℝ) (hx : x ≤ v/6000) (hy : y ≤ v/6000)
    (hz : z ≤ v/6000) : x+y+z ≤ v/2000 := by linarith

theorem mapError (J : Finset ι) (p : ι → ℝ) (u : ℝ)
    (hp : ∀ i ∈ J, p i ≤ u) (hn : ∀ i ∈ J, 0 ≤ p i)
    (h : ∑ i ∈ J, p i = 1) : ∑ i ∈ J, p i^2 ≤ u := by
  have hu : 0 ≤ u := by
    by_contra! h'
    have ht := sum_nonpos (s := J) (f := p) (fun i hi => (hp i hi).trans h'.le)
    linarith
  exact lightSquare J p u hu hn hp h.le

theorem mapCoupling (p : ℝ) : 1-p^2 ≤ 2*(1-p) := by
  nlinarith [sq_nonneg (1-p)]

theorem productHellinger (J : Finset ι) (f g : ι → ℝ) :
    ∑ i ∈ J, ∑ j ∈ J, (f i*f j)*(g i*g j) = (∑ i ∈ J, f i*g i)^2 :=
  (gramSum J f g).symm

theorem heavyExponent (m u c : ℝ) (hm : m ≠ 0) :
    m/16*(c*u/m) = c*u/16 := by field_simp

theorem clippedExponent (u l : ℝ) (hl : l ≠ 0) :
    (u/l)*l/512 = u/512 := by field_simp

theorem sparseWidth (u m : ℝ) (hu : u ≠ 0) (hm : m ≠ 0) :
    m^3/(m*u^2) = (m/u)^2 := by field_simp

theorem denseCount (x : ℝ) : x^3*x^7 = x^10 := by ring
theorem denseScore (x : ℝ) : x^3*x^7*(x^9)^2 = x^28 := by ring
theorem denseCharge (x : ℝ) : x^7*(x^7)^3 = x^28 := by ring
theorem colorCount (x : ℝ) : x^6*x^3 = x^9 := by ring

theorem balancedExponent (r s : ℝ) (hr : r ≤ 1/3)
    (hs : 3*s ≤ 2+r) : 2+r+s ≤ 28/9 := by linarith

theorem widthRatio (x b h : ℝ) (hx : 0 < x) (hb : 0 < b) (hh : 0 < h) :
    (x^7/b)^3/((x^3/h)*(x^9)^2) = h/b^3 := by field_simp

theorem stepOrdering (x : ℝ) (hx : 1 ≤ x) : x^6 ≤ x^7 ∧ x^7 ≤ x^9 := by
  exact ⟨pow_le_pow_right₀ hx (by decide), pow_le_pow_right₀ hx (by decide)⟩

end Geometry

section Gaussian
variable {ι : Type*}

theorem temporalDifference (J : Finset ι) (a : ι → ℝ)
    (u t : ℝ) (h : ∑ i ∈ J, a i = t) :
    ∑ i ∈ J, (a i-u)^2 = (∑ i ∈ J, (a i)^2)-2*u*t+J.card*u^2 := by
  calc
    _ = ∑ i ∈ J, (a i^2-2*u*(a i)+u^2) := by exact sum_congr rfl fun _ _ => by ring
    _ = _ := by rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, h]; simp

theorem temporalScaling (n u t : ℝ) (hn : 0 < n) :
    -(2*(u/n)*t)+n*(u/n)^2 = -(2/n)*u*t+u^2/n := by field_simp

theorem eliminateX (v u k m l : ℝ) (hl : l=m^2+k^2) (hp : 0 < l) :
    (v-k*u)^2+m^2*u^2 = l*(u-k*v/l)^2+(m^2/l)*v^2 := by
  field_simp
  rw [hl]
  ring

theorem longitudinalMass (m l : ℝ) (h : 0 < l) : m^2/l*l=m^2 := by field_simp

theorem recurrence (q a b : ℝ) (hq : 0 < q) :
    (q+1/q)*(a-b) = (q*a-b/q)+(a/q-q*b) := by field_simp; ring

theorem chainJoin (p q a b x : ℝ) (h : 0 < p+q) :
    p*x^2+q*x^2-2*a*x-2*b*x =
      (p+q)*(x-(a+b)/(p+q))^2-(a+b)^2/(p+q) := by field_simp; ring

theorem endRatio (s c h a : ℝ) (hs : 0 < s) (hc : 0 < c)
    (hh : 0 < h) (ha : 0 ≤ a) :
    (s/h)/(s*c/h+a) ≤ 1/c := by
  have hp : 0 < s*c/h+a := by positivity
  rw [div_le_div_iff₀ hp hc]
  rw [div_mul_eq_mul_div, one_mul]
  linarith

theorem conjugateBlock (a b k u v : ℝ) :
    (a-k*u)^2+(b-k*v)^2 = a^2+b^2+k^2*(u^2+v^2)-2*k*(a*u+b*v) := by ring

theorem couplingEnergy (a b c t : ℝ) (hc : 0 ≤ c) (ht : c ≤ t) :
    (1-t)*(a^2+b^2) ≤ a^2+b^2-2*c*a*b := by
  nlinarith only [mul_nonneg hc (sq_nonneg (a-b)),
    mul_le_mul_of_nonneg_right ht (add_nonneg (sq_nonneg a) (sq_nonneg b))]

theorem blockFloor (J : Finset ι) (a b c : ι → ℝ) (t : ℝ)
    (hc : ∀ i ∈ J, 0 ≤ c i) (ht : ∀ i ∈ J, c i ≤ t) :
    (1-t)*(∑ i ∈ J, (a i^2+b i^2))
      ≤ ∑ i ∈ J, (a i^2+b i^2-2*c i*a i*b i) := by
  rw [mul_sum]
  exact sum_le_sum fun i hi => couplingEnergy _ _ _ _ (hc i hi) (ht i hi)

theorem openFloor (t q a b f w : ℝ) (ht : 0 ≤ t) (hu : t ≤ 1)
    (hq : 0 ≤ q) (h : (1-t)*(a+b) ≤ f) (hw : w ≤ q+a) :
    (1-t)*(w+b) ≤ q+f := by
  nlinarith only [mul_le_mul_of_nonneg_left hw (sub_nonneg.mpr hu), h, mul_nonneg ht hq]

theorem bilinearPair (a b x y c : ℝ) :
    a*c*x+b*c*y-a*c*y-b*c*x = (a-b)*c*(x-y) := by ring

theorem responseSquare (c a u v : ℝ) :
    (a*u+c*v)^2-(a*u-c*v)^2=4*a*c*u*v := by ring

theorem covarianceBound (a b c : ℝ) (ha : a^2 ≤ c) (hb : b^2 ≤ c) :
    |a*b| ≤ c := by
  rw [abs_le]
  constructor <;> nlinarith [sq_nonneg (a+b), sq_nonneg (a-b)]

theorem weightedTrace (J : Finset ι) (a c : ι → ℝ) (v : ℝ)
    (ha : ∀ i ∈ J, |a i| ≤ v) (hc : ∀ i ∈ J, 0 ≤ c i) :
    |∑ i ∈ J, c i*a i| ≤ v * ∑ i ∈ J, c i := by
  refine (abs_sum_le_sum_abs _ _).trans ?_
  rw [mul_sum]
  refine sum_le_sum fun i hi => ?_
  rw [abs_mul, abs_of_nonneg (hc i hi), mul_comm v]
  exact mul_le_mul_of_nonneg_left (ha i hi) (hc i hi)

theorem inverseCosh (x : ℝ) (hx : 0 < x) :
    1/((x+1/x)/2) ≤ 2/x := by
  rw [div_le_div_iff₀ (by positivity) hx]
  have h : 0 < 1/x := by positivity
  linarith

theorem massNorm (a b c : ℝ) :
    (a+b+c)^2 ≤ 3*(a^2+b^2+c^2) := by
  nlinarith only [sq_nonneg (a-b), sq_nonneg (b-c), sq_nonneg (a-c)]

theorem zeroLongitudinal (v k : ℝ) (hk : k ≠ 0) : v-k*(v/k)=0 := by field_simp; ring

end Gaussian

section Strips
variable {ι κ : Type*}

theorem bridgePath (P M Q V N b B C m : ℝ)
    (hM : 0 < M) (hv : 0 < V) (hn : 0 < N) (hb : 0 < b)
    (hB : 0 < B) (hC : 0 < C) (hm : 0 < m) :
    (P*M*Q/V)*(V/(N*b)/(B*M/(m*C)))=(P*m/(N*B))*(C*Q/b) := by
  field_simp

theorem bridgeSum (I : Finset ι) (J : Finset κ) (P m B : ι → ℝ)
    (C Q : κ → ℝ) (M : ι → κ → ℝ) (V N b : ℝ)
    (hM : ∀ i ∈ I, ∀ j ∈ J, 0 < M i j)
    (hv : 0 < V) (hn : 0 < N) (hb : 0 < b) (hB : ∀ i ∈ I, 0 < B i)
    (hC : ∀ j ∈ J, 0 < C j) (hm : ∀ i ∈ I, 0 < m i)
    (hz : ∑ j ∈ J, C j*Q j = b) :
    (∑ i ∈ I, ∑ j ∈ J, (P i*M i j*Q j/V)*(V/(N*b)/(B i*M i j/(m i*C j)))) =
      ∑ i ∈ I, P i*m i/(N*B i) := by
  refine sum_congr rfl fun i hi => ?_
  calc
    _ = ∑ j ∈ J, (P i*m i/(N*B i))*(C j*Q j/b) := by
      exact sum_congr rfl fun j hj =>
        bridgePath _ _ _ _ _ _ _ _ _ (hM i hi j hj) hv hn hb (hB i hi) (hC j hj) (hm i hi)
    _ = _ := by rw [← mul_sum, ← sum_div, hz, div_self hb.ne', mul_one]

theorem bridgeMean (I : Finset ι) (J : Finset κ) (P : ι → κ → ℝ)
    (N p : ι → ℝ) (m B : κ → ℝ)
    (hp : ∀ j ∈ J, ∑ i ∈ I, p i*(P i j/N i) = B j)
    (hB : ∀ j ∈ J, 0 < B j) (hm : ∑ j ∈ J, m j = 1) :
    ∑ i ∈ I, p i * ∑ j ∈ J, P i j*m j/(N i*B j) = 1 := by
  simp_rw [mul_sum]
  rw [sum_comm, ← hm]
  refine sum_congr rfl fun j hj => ?_
  calc
    _ = ∑ i ∈ I, p i*(P i j/N i)*(m j/B j) := by
      refine sum_congr rfl fun i _ => ?_
      simp only [div_eq_mul_inv, mul_inv]
      ring
    _ = m j := by rw [← sum_mul, hp j hj, mul_div_cancel₀ _ (hB j hj).ne']

theorem stripColumn (I : Finset ι) (B M m : ι → ℝ) (C : ℝ)
    (hc : 0 < C) (hm : ∀ i ∈ I, 0 < m i) (hz : ∑ i ∈ I, B i*M i = C) :
    (∑ i ∈ I, m i*(B i*M i/(m i*C))) = 1 := by
  calc
    _ = ∑ i ∈ I, B i*M i/C := by
      refine sum_congr rfl fun i hi => ?_
      have hh := hm i hi
      field_simp
    _ = 1 := by rw [← sum_div, hz, div_self hc.ne']

theorem markovChain (xy x xz z gz g : ℝ)
    (hxy : 0 < xy) (hx : 0 < x) (hxz : 0 < xz) (hz : 0 < z)
    (hgz : 0 < gz) (hg : 0 < g) :
    (xy/x)/(gz/g)=(xy/xz)*((xz*z/x)/(gz*z/g)) := by field_simp

theorem informationTransfer (j k a b t u : ℝ) (h : j-k=a+b)
    (hk : t-3*u ≤ k) (ha : -u ≤ a) (hb : -u ≤ b) : t-5*u ≤ j := by linarith

theorem stripProduct (a b c d w x y z : ℝ) (ha : |a| ≤ w) (hb : |b| ≤ x)
    (hc : |c| ≤ y) (hd : |d| ≤ z) : |a*b*c*d| ≤ w*x*y*z := by
  rw [abs_mul, abs_mul, abs_mul]
  have hw := (abs_nonneg _).trans ha
  have hx := (abs_nonneg _).trans hb
  have hy := (abs_nonneg _).trans hc
  exact mul_le_mul (mul_le_mul (mul_le_mul ha hb (abs_nonneg _) hw)
    hc (abs_nonneg _) (mul_nonneg hw hx)) hd (abs_nonneg _) (mul_nonneg (mul_nonneg hw hx) hy)

theorem tensorRankOne (I : Finset ι) (J : Finset κ) (u v : ι → ℝ) (a b : κ → ℝ) :
    (∑ i ∈ I, u i*v i)*(∑ j ∈ J, a j*b j) =
      ∑ i ∈ I, ∑ j ∈ J, (u i*a j)*(v i*b j) := by
  rw [sum_mul_sum]
  exact sum_congr rfl fun _ _ => sum_congr rfl fun _ _ => by ring

theorem basisBound (I : Finset ι) (u a : ι → ℝ)
    (h : ∀ i ∈ I, |a i| ≤ 1) : |∑ i ∈ I, a i*u i| ≤ ∑ i ∈ I, |u i| := by
  refine (abs_sum_le_sum_abs _ _).trans ?_
  refine sum_le_sum fun i hi => ?_
  rw [abs_mul]
  simpa using mul_le_mul_of_nonneg_right (h i hi) (abs_nonneg (u i))

theorem basisMean (I : Finset ι) (J : Finset κ) (u : ι → κ → ℝ)
    (m : κ → ℝ) (h : ∀ i ∈ I, ∑ j ∈ J, m j*|u i j| = 1) :
    ∑ j ∈ J, m j*(∑ i ∈ I, |u i j|) = (I.card : ℝ) := by
  simp_rw [mul_sum]
  rw [sum_comm]
  simpa using sum_congr (rfl : I = I) h

theorem rankMarkov (I : Finset ι) (p f : ι → ℝ) (t n : ℝ)
    (hp : ∀ i ∈ I, 0 ≤ p i) (ht : 0 < t) (hf : ∀ i ∈ I, t ≤ f i)
    (h : ∑ i ∈ I, p i*f i ≤ n) : ∑ i ∈ I, p i ≤ n/t := by
  rw [le_div_iff₀ ht, sum_mul]
  exact (sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (hf i hi) (hp i hi)).trans h

theorem stripLoss (a b c d q t : ℝ) (ha : t ≤ a) (hb : t ≤ b)
    (hc : t ≤ c) (hd : t ≤ d) : 4*t+q ≤ a+b+c+d+q := by linarith

theorem rankMargin (a u t d : ℝ) (ha : 0 < a) (ht : 20*u ≤ t)
    (hd : 16*d ≤ a*t) : 8*d-a*(t-5*u) ≤ -(a*t)/4 := by
  nlinarith only [mul_le_mul_of_nonneg_left ht ha.le, hd]

theorem envelopeDomination (h m q : ℝ) (hh : 0 < h) (hq : q ≤ m/h) :
    h*q ≤ m := by
  rw [le_div_iff₀ hh] at hq
  linarith

theorem referenceRow (a b c d : ℝ) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) :
    (a/c)/(b/d)=a*d/(b*c) := by field_simp

theorem weightedOverlap (a b x y : ℝ) :
    2*(a*x)*(b*y) ≤ a^2*x^2+b^2*y^2 := by
  nlinarith only [sq_nonneg (a*x-b*y)]

theorem thermalTwoLevel (m n u v : ℝ) :
    (m*u+n*v)*(m*u^3+n*v^3)-(m*u^2+n*v^2)^2=m*n*u*v*(u-v)^2 := by ring

theorem maxwellFlux : (2:ℝ)^6/3^3 = 64/27 := by norm_num
theorem formalZero : (2:ℝ)-40*(1/20)=0 := by norm_num

end Strips

section Middle
variable {ι κ : Type*}

theorem bridgeDenominator (I : Finset ι) (J : Finset κ) (a : ι → ℝ) (b : κ → ℝ) :
    (∑ x ∈ I, ∑ y ∈ J, a x*b y) = (∑ x ∈ I, a x)*(∑ y ∈ J, b y) := by
  rw [sum_mul_sum]

theorem freeMiddle (I : Finset ι) (a b : ι → ℝ)
    (h : 0 < ∑ i ∈ I, a i*b i) :
    ∑ i ∈ I, a i*b i/(∑ j ∈ I, a j*b j) = 1 := by
  rw [← sum_div]
  exact div_self h.ne'

theorem entropyChain (r x y p q n : ℝ) (hr : 0 < r) (hx : 0 < x) (hy : 0 < y)
    (hp : 0 < p) (hq : 0 < q) (hn : 0 < n) :
    ((p*q/r)/n)/r = (n/(x*y))*(((p*q/r)*y)/(q*n))*(((p*q/r)*x)/(p*n)) := by
  field_simp

theorem informationAddition (d h x y t u : ℝ) (hd : d=h+x+y)
    (hh : t-5*u ≤ h) (hx : -u ≤ x) (hy : -u ≤ y) : t-7*u ≤ d := by linarith

theorem middleSum (a b c d t u : ℝ) (hu : 40*u < t)
    (ha : a < t/5) (hb : b < t/5) (hc : c < t/5) (hd : d < t/5) :
    a+b+c+d < t-8*u := by linarith

theorem middlePair (l r a b c d t u : ℝ) (he : l+r=a+d-b-c)
    (ha : t/5 ≤ a) (hd : t/5 ≤ d) (hb : b ≤ u) (hc : c ≤ u) :
    2*t/5-2*u ≤ l+r := by linarith

theorem middleQuadratic (u x y s : ℝ) :
    x^2+2*u^2+y^2-2*s*u*(x+y) =
      (x-s*u)^2+(y-s*u)^2+2*(1-s^2)*u^2 := by ring

theorem conditionalQuadratic (u x y s : ℝ) :
    x^2+2*u^2+y^2-2*s*u*(x+y) =
      2*(u-s*(x+y)/2)^2+x^2+y^2-s^2*(x+y)^2/2 := by ring

theorem varianceRatio (D s : ℝ) (hD : 0 < D) (hs : s^2 < 1) :
    (1/(2*D*(1-s^2)))/(1/(2*D))=1/(1-s^2) := by
  have hp := sub_pos.mpr hs
  field_simp

theorem logLoss (q : ℝ) (hq : 0 ≤ q) (hu : q ≤ 1/2) :
    -Real.log (1-q) ≤ 2*q := by
  have hp : 0 < 1-q := by linarith
  rw [← Real.log_inv]
  refine (Real.log_le_sub_one_of_pos (inv_pos.mpr hp)).trans ?_
  rw [sub_le_iff_le_add, inv_eq_one_div, div_le_iff₀ hp]
  nlinarith only [mul_nonneg hq (sub_nonneg.mpr hu)]

theorem binaryRemainder (p : ℝ) (h : p < 1) :
    -p ≤ (1-p)*Real.log (1-p) := by
  have hp : 0 < 1-p := by linarith
  have ht := Real.log_le_sub_one_of_pos (inv_pos.mpr hp)
  rw [Real.log_inv] at ht
  have hm := mul_le_mul_of_nonneg_left ht hp.le
  rw [mul_sub, mul_inv_cancel₀ hp.ne'] at hm
  linarith

theorem binaryTail (p t r h : ℝ) (hh : p*t+r ≤ h)
    (hr : -p ≤ r) : p*(t-1) ≤ h := by linarith

end Middle

section TemporalGauge
variable {G : Type*} [Group G] {ι κ : Type*}

theorem timeOrder (h u : G) : h*u*(h*u)⁻¹=1 := by simp

theorem spatialInverse (h k a : G) :
    h⁻¹*(h*a*k⁻¹)*k=a := by simp [mul_assoc]

theorem spatialComposition (h k l a b : G) :
    (h*a*k⁻¹)*(k*b*l⁻¹)=h*(a*b)*l⁻¹ := by simp [mul_assoc]

theorem temporalPlaquette (h k u v a b : G) :
    ((h*u)*b*(k*v)⁻¹)*(h*a*k⁻¹)⁻¹=h*(u*b*v⁻¹*a⁻¹)*h⁻¹ := by
  simp [mul_assoc]

theorem verticalSegment (h k l a b : G) :
    (h*a*k⁻¹)*(k*b*l⁻¹)*(h*(a*b)*l⁻¹)⁻¹=1 := by
  rw [spatialComposition]
  exact mul_inv_cancel _

theorem gaugeExtend (h k a : G) : h*(h⁻¹*a*k)*k⁻¹=a := by simp [mul_assoc]

theorem markovMass (I : Finset ι) (J : Finset κ) (p : ι → ℝ) (K : ι → κ → ℝ)
    (hk : ∀ i ∈ I, ∑ j ∈ J, K i j = 1) :
    (∑ j ∈ J, ∑ i ∈ I, p i*K i j) = ∑ i ∈ I, p i := by
  rw [sum_comm]
  refine sum_congr rfl fun i hi => ?_
  rw [← mul_sum, hk i hi, mul_one]

theorem markovDistance (I : Finset ι) (J : Finset κ) (p q : ι → ℝ) (K : ι → κ → ℝ)
    (hn : ∀ i ∈ I, ∀ j ∈ J, 0 ≤ K i j)
    (hk : ∀ i ∈ I, ∑ j ∈ J, K i j = 1) :
    (∑ j ∈ J, |(∑ i ∈ I, p i*K i j)-(∑ i ∈ I, q i*K i j)|)
       ≤ ∑ i ∈ I, |p i-q i| := by
  refine le_trans ?_ (markovMass I J (fun i => |p i-q i|) K hk).le
  refine sum_le_sum fun j hj => ?_
  rw [← sum_sub_distrib]
  refine (abs_sum_le_sum_abs _ _).trans ?_
  refine sum_le_sum fun i hi => ?_
  rw [← sub_mul, abs_mul, abs_of_nonneg (hn i hi j hj)]

theorem mixtureDistance (I : Finset ι) (J : Finset κ) (w : ι → ℝ)
    (p q : ι → κ → ℝ) (hw : ∀ i ∈ I, 0 ≤ w i) :
    ∑ j ∈ J, |(∑ i ∈ I, w i*p i j)-(∑ i ∈ I, w i*q i j)|
       ≤ ∑ i ∈ I, w i*(∑ j ∈ J, |p i j-q i j|) := by
  simp_rw [mul_sum]
  conv_rhs => rw [sum_comm]
  refine sum_le_sum fun j hj => ?_
  rw [← sum_sub_distrib]
  refine (abs_sum_le_sum_abs _ _).trans ?_
  refine sum_le_sum fun i hi => ?_
  rw [← mul_sub, abs_mul, abs_of_nonneg (hw i hi)]

end TemporalGauge

#print axioms shrinkFrame
#print axioms swapOrder
#print axioms swapIndicators
#print axioms swappedSum
#print axioms varianceId
#print axioms averagedSquare
#print axioms conditionalSwap
#print axioms fourFold
#print axioms heavyList
#print axioms lightSquare
#print axioms listUnion
#print axioms listPower
#print axioms weightedMeanOne
#print axioms gramPair
#print axioms bothLow
#print axioms pairCancellation
#print axioms pairScore
#print axioms doubleScore
#print axioms oneOrientation
#print axioms reflectionCost
#print axioms vacuumTerm
#print axioms threeTimes
#print axioms effectiveRank
#print axioms tailSubtract
#print axioms gramSum
#print axioms overlapPower
#print axioms tailKernel
#print axioms tailEnergy
#print axioms tailYoung
#print axioms tailMass
#print axioms projectionTail
#print axioms rnThree
#print axioms jointProjection
#print axioms crossTruncation
#print axioms positiveSupport
#print axioms diagonalFloor
#print axioms pairFloor
#print axioms majorityFloor
#print axioms majorityScore
#print axioms informationFloor
#print axioms matrixGap
#print axioms densityBudget
#print axioms mapError
#print axioms mapCoupling
#print axioms productHellinger
#print axioms heavyExponent
#print axioms clippedExponent
#print axioms sparseWidth
#print axioms denseCount
#print axioms denseScore
#print axioms denseCharge
#print axioms colorCount
#print axioms balancedExponent
#print axioms widthRatio
#print axioms stepOrdering
#print axioms temporalDifference
#print axioms temporalScaling
#print axioms eliminateX
#print axioms longitudinalMass
#print axioms recurrence
#print axioms chainJoin
#print axioms endRatio
#print axioms conjugateBlock
#print axioms couplingEnergy
#print axioms blockFloor
#print axioms openFloor
#print axioms bilinearPair
#print axioms responseSquare
#print axioms covarianceBound
#print axioms weightedTrace
#print axioms inverseCosh
#print axioms massNorm
#print axioms zeroLongitudinal
#print axioms bridgePath
#print axioms bridgeSum
#print axioms bridgeMean
#print axioms stripColumn
#print axioms markovChain
#print axioms informationTransfer
#print axioms stripProduct
#print axioms tensorRankOne
#print axioms basisBound
#print axioms basisMean
#print axioms rankMarkov
#print axioms stripLoss
#print axioms rankMargin
#print axioms envelopeDomination
#print axioms referenceRow
#print axioms weightedOverlap
#print axioms thermalTwoLevel
#print axioms maxwellFlux
#print axioms formalZero
#print axioms bridgeDenominator
#print axioms freeMiddle
#print axioms entropyChain
#print axioms informationAddition
#print axioms middleSum
#print axioms middlePair
#print axioms middleQuadratic
#print axioms conditionalQuadratic
#print axioms varianceRatio
#print axioms logLoss
#print axioms binaryRemainder
#print axioms binaryTail
#print axioms timeOrder
#print axioms spatialInverse
#print axioms spatialComposition
#print axioms temporalPlaquette
#print axioms verticalSegment
#print axioms gaugeExtend
#print axioms markovMass
#print axioms markovDistance
#print axioms mixtureDistance

end Slices199
