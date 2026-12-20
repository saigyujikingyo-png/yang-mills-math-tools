import Mathlib.Analysis.MeanInequalities
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite sums and scalar steps of ESP. No continuum, spectral or Wilson axioms. -/
noncomputable section
namespace Spine195
open Finset

/- The finite common-event argument. Arbitrary real arrays suffice. -/
theorem cauchy {ι : Type*} (s : Finset ι) (a b : ι → ℝ)
    (x y : ℝ) (ha : ∑ i ∈ s, (a i)^2 ≤ x) (hb : ∑ i ∈ s, (b i)^2 ≤ y) :
    (∑ i ∈ s, a i*b i)^2 ≤ x*y := by
  have hx := sum_nonneg (s := s) (f := fun i => (a i)^2) fun _ _ => sq_nonneg _
  have hy := sum_nonneg (s := s) (f := fun i => (b i)^2) fun _ _ => sq_nonneg _
  exact (sum_mul_sq_le_sq_mul_sq s a b).trans (mul_le_mul ha hb hy (hx.trans ha))

theorem cauchyCard {ι : Type*} (s : Finset ι) (b : ι → ℝ) (y : ℝ)
    (hb : ∑ i ∈ s, (b i)^2 ≤ y) :
    (∑ i ∈ s, b i)^2 ≤ (s.card : ℝ)*y := by
  have h := cauchy s (fun _ => 1) b s.card y (by simp) hb
  simpa using h

theorem squareRootBound (x u : ℝ) (hu : 0 ≤ u) (hx : x^2 ≤ u^2) :
    x ≤ u := by
  by_contra! h
  nlinarith [mul_pos (sub_pos.mpr h) (by linarith : 0 < x+u)]

theorem summedUpper {ι : Type*} (s : Finset ι) (b : ι → ℝ) (B z : ℝ)
    (hz : 0 ≤ z) (hb : ∑ i ∈ s, (b i)^2 ≤ B)
    (hc : B ≤ s.card * z^2) :
    (∑ i ∈ s, b i) ≤ s.card*z := by
  apply squareRootBound _ _ (by positivity)
  calc
    _ ≤ (s.card : ℝ) * B := cauchyCard _ _ _ hb
    _ ≤ (s.card : ℝ) * (s.card * z^2) :=
      mul_le_mul_of_nonneg_left hc (by positivity)
    _ = _ := by ring

theorem diagonalProduct {ι : Type*} (s : Finset ι) (a b : ι → ℝ)
    (ha : ∀ i ∈ s, 0 ≤ a i) (hb : ∀ i ∈ s, 0 ≤ b i) :
    (∑ i ∈ s, a i*b i) ≤ (∑ i ∈ s, a i) * ∑ i ∈ s, b i := by
  rw [sum_mul]
  apply sum_le_sum
  intro i hi
  exact mul_le_mul_of_nonneg_left (single_le_sum hb hi) (ha i hi)

theorem productAverage {ι : Type*} (s : Finset ι) (a b : ι → ℝ)
    (ha : ∀ i ∈ s, 0 ≤ a i) (hb : ∀ i ∈ s, 0 ≤ b i)
    (k : ℝ) (hk : 0 < k) :
    (∑ i ∈ s, a i*b i)/k ≤ k*((∑ i ∈ s, a i)/k)*((∑ i ∈ s, b i)/k) := by
  have h := diagonalProduct s a b ha hb
  field_simp
  exact h

theorem clippingLoss {ι : Type*} (s : Finset ι) (p q : ι → ℝ) (L : ℝ)
    (hL : 0 < L) (hq : ∑ i ∈ s, q i ≤ 1)
    (h : ∀ i ∈ s, L*p i ≤ q i) :
    (∑ i ∈ s, p i) ≤ 1/L := by
  apply (le_div_iff₀ hL).mpr
  rw [mul_comm, mul_sum]
  exact (sum_le_sum h).trans hq

theorem clippingProduct (a b c d L : ℝ) (hb : 0 ≤ b) (hc : 0 ≤ c)
    (hL : 0 ≤ L) (ha : a ≤ L*c) (hd : b ≤ L*d) :
    a*b ≤ L^2*(c*d) := by
  calc
    _ ≤ (L*c)*(L*d) := mul_le_mul ha hd hb (mul_nonneg hL hc)
    _ = _ := by ring

theorem rareUnderProduct {ι : Type*} (s : Finset ι) (p q : ι → ℝ)
    (A L : ℝ) (hA : 0 < A) (hp : ∑ i ∈ s, p i ≤ 1)
    (h : ∀ i ∈ s, A*q i ≤ L^2*p i) :
    (∑ i ∈ s, q i) ≤ L^2/A := by
  apply (le_div_iff₀ hA).mpr
  rw [mul_comm, mul_sum]
  refine (sum_le_sum h).trans ?_
  rw [← mul_sum]
  simpa using mul_le_mul_of_nonneg_left hp (sq_nonneg L)

theorem eventUnion {ι : Type*} (s : Finset ι) (p : ι → ℝ) (u k : ℝ)
    (hp : ∀ i ∈ s, p i ≤ k) (hu : u ≤ ∑ i ∈ s, p i) :
    u ≤ (s.card : ℝ)*k := by
  have h := hu.trans (sum_le_sum hp)
  simpa using h

theorem commonEvent {ι : Type*} (s : Finset ι) (p u m : ι → ℝ)
    (L t B z : ℝ) (hz : 0 ≤ z) (hB : B ≤ s.card*z^2)
    (hclip : ∀ i ∈ s, p i ≤ 2/L+u i)
    (hprod : ∑ i ∈ s, m i ≤ s.card*(s.card^2*L^2*t))
    (hsq : ∑ i ∈ s, (u i-m i)^2 ≤ B) :
    (∑ i ∈ s, p i) ≤ s.card*(2/L + s.card^2*L^2*t + z) := by
  have h := summedUpper s (fun i => u i-m i) B z hz hsq hB
  rw [sum_sub_distrib] at h
  have h' := sum_le_sum hclip
  rw [sum_add_distrib, sum_const, nsmul_eq_mul] at h'
  linarith

theorem commonMean (x k L t z : ℝ) (hk : 0 < k)
    (h : x ≤ k*(2/L+k^2*L^2*t+z)) :
    x/k ≤ 2/L+k^2*L^2*t+z := by
  apply (div_le_iff₀ hk).mpr
  linarith

theorem paidHead {ι : Type*} (s : Finset ι) (a p : ι → ℝ)
    (B : ℝ) (ha : ∑ i ∈ s, (a i)^2 ≤ B)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hp' : ∀ i ∈ s, p i ≤ 1) :
    (∑ i ∈ s, a i * p i)^2 ≤ B * s.card := by
  apply cauchy s a p _ _ ha
  calc
    _ ≤ ∑ _i ∈ s, (1:ℝ) := by
      apply sum_le_sum
      intro i hi
      nlinarith [hp i hi, hp' i hi]
    _ = _ := by simp

theorem paidTail {ι : Type*} (s : Finset ι) (a p : ι → ℝ)
    (u : ℝ) (hu : 0 ≤ u) (ha : ∀ i ∈ s, 0 ≤ a i)
    (hm : ∑ i ∈ s, a i ≤ 1) (hp : ∀ i ∈ s, p i ≤ u) :
    (∑ i ∈ s, a i * p i) ≤ u := by
  calc
    _ ≤ ∑ i ∈ s, a i*u :=
      sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (hp i hi) (ha i hi)
    _ = (∑ i ∈ s, a i) * u := by rw [sum_mul]
    _ ≤ u := by simpa using mul_le_mul_of_nonneg_right hm hu

theorem sortedTail {ι : Type*} (s : Finset ι) (p : ι → ℝ) (u z : ℝ)
    (hs : 0 < (s.card : ℝ)) (hp : ∀ i ∈ s, u ≤ p i)
    (hz : ∑ i ∈ s, p i ≤ s.card*z) : u ≤ z := by
  have h := (sum_le_sum hp).trans hz
  rw [sum_const, nsmul_eq_mul] at h
  exact (mul_le_mul_iff_right₀ hs).mp h

theorem exponentBudget (s k L B : ℝ) (hk : k = s/4) (hl : L = s/8)
    (hb : B ≤ s/16) (hs : 0 ≤ s) :
    2*k+2*L-s ≤ -s/4 ∧ (B-k)/2 ≤ -s/16 := by
  constructor <;> linarith

theorem conditionedUpper (i j k s : ℝ) (hu : i+j+k ≤ s)
    (hi : -s ≤ i) (hj : -s ≤ j) : k ≤ 3*s := by linarith

/- The geometry and the unnormalized square. -/
theorem slotSeparation (w a x y : ℝ) (hw : w ≥ 2) (ha : a = w+1)
    (hx : 0 ≤ x) (hy : y ≤ 2*a) :
    12*a+x-8*a-w ≥ a ∧ ((-4*a-y)-(-8*a))-w ≥ a ∧ 48*a/2-14*a-w ≥ a := by
  exact ⟨by linarith, by linarith, by linarith⟩

theorem firstGap (w a : ℝ) (ha : a = w+1) :
    2*a-w = 1+(w+1) := by linarith

theorem secondHeat (t u v X B : ℝ) (ht : |t-X| ≤ B)
    (hu : |u-X| ≤ B) (hv : |v-X| ≤ B) : t-2*u+v ≤ 4*B := by
  rw [abs_le] at ht hu hv
  linarith

theorem gramDifference (t x y z B : ℝ)
    (hx : |x-t| ≤ B) (hy : |y-t| ≤ B) (hz : |z-t| ≤ B) :
    t-x-y+z ≤ 4*B := by
  rw [abs_le] at hx hy hz
  linarith

theorem diagonalHS {ι : Type*} (s : Finset ι) (f : ι → ι → ℝ) :
    (∑ i ∈ s, (f i i)^2) ≤ ∑ i ∈ s, ∑ j ∈ s, (f i j)^2 := by
  apply sum_le_sum
  intro i hi
  exact single_le_sum (f := fun j => (f i j)^2) (fun _ _ => sq_nonneg _) hi

theorem openMass (x n : ℝ) (hn : 0 < n) :
    x/n - x = (x/n)*(1-n) := by field_simp

theorem doubleMass (n : ℝ) (hn : 0 ≤ n) : |n^2-1|=(1+n)*|n-1| := by
  rw [show n^2-1 = (1+n)*(n-1) by ring, abs_mul,
      abs_of_nonneg (show 0 ≤ 1+n by linarith)]

theorem twoClosures (a b c d : ℝ) :
    a*b - c*d = (a-c)*b + c*(b-d) := by ring

theorem centeredOdd (a b c d : ℝ) :
    a*(d-c)+b*(c-d)=-(a-b)*(c-d) := by ring

theorem positiveDeletion {ι : Type*} (s : Finset ι) (p w f : ι → ℝ)
    (h : ∀ i ∈ s, p i ≤ w i) :
    (∑ i ∈ s, p i * (f i)^2) ≤ ∑ i ∈ s, w i * (f i)^2 :=
  sum_le_sum fun i hi => mul_le_mul_of_nonneg_right (h i hi) (sq_nonneg _)

theorem gapNormalized (u a b w : ℝ) (hw : w+1 ≤ u) (ha : u ≤ a)
    (hb : 0 ≤ b) : b*(w+1) ≤ b*a :=
  mul_le_mul_of_nonneg_left (hw.trans ha) hb

/- Grouped chambers and the mixture trial. -/
theorem hellingerPoint (a b : ℝ) :
    (a^2-b^2)^2=(a-b)^2*(a+b)^2 := by ring

theorem affinityUpper (x h : ℝ) (ha : 4*x^2 ≤ (2-2*h)*(2+2*h)) :
    h^2 ≤ 1-x^2 := by linarith

theorem affinityLower (x y : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) :
    min (x^2) (y^2) ≤ x*y := by
  rcases le_total x y with h|h
  · exact (min_le_left _ _).trans (by nlinarith)
  · exact (min_le_right _ _).trans (by nlinarith)

theorem affinityPower (x y : ℝ) (hx : 0 ≤ x) (h : x ≤ y) (n : ℕ) :
    x^n ≤ y^n := pow_le_pow_left₀ hx h n

theorem truncate (d r p : ℝ) (h : 2*d ≤ r+2*p) :
    d-r/2 ≤ p := by linarith

theorem normalizeTrial {ι : Type*} (s : Finset ι) (p q : ι → ℝ)
    (hp : ∑ i ∈ s, p i = 1) (hq : ∑ i ∈ s, q i = 1) :
    (∑ i ∈ s, (p i + q i)/2)=1 := by
  rw [← sum_div, sum_add_distrib, hp, hq]
  norm_num

theorem trialMean {ι : Type*} (s : Finset ι) (k q : ι → ℝ)
    (hk : ∀ i ∈ s, 0 < k i) (hq : ∑ i ∈ s, q i = 1) :
    (∑ i ∈ s, k i*(q i / k i))=1 := by
  calc
    _ = ∑ i ∈ s, q i := by
      apply sum_congr rfl
      intro i hi
      exact mul_div_cancel₀ _ (hk i hi).ne'
    _ = 1 := hq

theorem highFactor (k q L : ℝ) (hq : 0 < q) (hk : L*q < k) :
    L/2 ≤ ((k+q)/2)/q := by
  apply (le_div_iff₀ hq).mpr
  linarith

theorem lowFactor (k q : ℝ) (hq : 0 < q) (hk : 0 ≤ k) :
    1/2 ≤ ((k+q)/2)/q := by
  apply (le_div_iff₀ hq).mpr
  linarith

theorem trialProduct {ι : Type*} (s : Finset ι) (p q : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hq : ∀ i ∈ s, p i ≤ q i) :
    (∏ i ∈ s, p i) ≤ ∏ i ∈ s, q i := prod_le_prod hp hq

theorem groupSize (r b l : ℝ) (h : r < (l+1)*b) (hl : 1 ≤ l) (hb : 0 ≤ b) :
    r ≤ 2*l*b := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hl) hb]

theorem countHigh (d r n p : ℝ) (hd : 0 < d) (hr : 0 < r)
    (hn : 9*d*r/10 ≤ n) (hp : n ≤ d*r/2+p*r) : d/3 ≤ p := by
  apply le_of_mul_le_mul_right _ hr
  nlinarith [mul_pos hd hr]

theorem countMiss (d r n p e : ℝ) (hd : d ≤ 1) (hr : 0 < r)
    (hn : n ≤ e*r) (hp : p*(1-d/2)*r ≤ n) (h : 0 ≤ p) : p ≤ 2*e := by
  apply le_of_mul_le_mul_right _ hr
  have hl := mul_nonneg (mul_nonneg h (sub_nonneg.mpr hd)) hr.le
  linarith

theorem trialGain (x y z v n u s : ℝ) (ha : n*u-v ≤ x)
    (hb : x-y ≤ s) (hc : z ≤ 1) : n*u-v-s-1 ≤ y-z := by linarith

theorem groupGain (a b n L U s : ℝ) (h : a ≤ n) (hu : 0 ≤ U-s)
    (h₁ : b ≤ a*(U-s)-L-10*s-3) : b ≤ n*(U-s)-L-10*s-3 := by
  linarith [mul_le_mul_of_nonneg_right h hu]

theorem groupThreshold (d l r b U : ℝ) (hr : 0 ≤ r) (hb : 0 < b) (hd : 0 < d) (hu : 0 < U)
    (hl : r ≤ 2*l*b) : 16*(d*r*U/(512*b)) ≤ d*l*U/8 := by
  field_simp
  linarith

theorem highGroups (D U s e : ℝ) (hu : 2*s ≤ U) (hd : 0 ≤ D)
    (h : e+10*s+3 ≤ D*U/8) :
    D*U/8 ≤ D/2*(U-s)-e-10*s-3 := by
  linarith [mul_le_mul_of_nonneg_left hu hd]

theorem eventGroups (D U s e : ℝ) (hu : 4*s ≤ U) (hd : 0 ≤ D)
    (h : e+10*s+3 ≤ D*U/16) :
    D*U/8 ≤ D/4*(U-s)-e-10*s-3 := by
  linarith [mul_le_mul_of_nonneg_left hu hd]

/- Bayes signs and probability bookkeeping. -/
theorem conditionalPair (a b c d e f g h k : ℝ) :
    (a+b-c)-((d+e-f)+(g+h-k)) =
       (a-d-g)+(b-e-h)-(c-f-k) := by ring

theorem twinBound (J L u v h z w s : ℝ)
    (hh : z-s ≤ h) (hu : -s ≤ u) (hv : -s ≤ v) (hw : w ≤ s)
    (hl : L ≤ 1) (hleft : -s ≤ J+L-u-v-h+w) :
    z-5*s-1 ≤ J := by linarith

theorem capsBound (J J' z v u s : ℝ)
    (he : J' = J+u-v) (hu : -s ≤ u) (hv : v ≤ 1)
    (hj : z-5*s-1 ≤ J) : z-6*s-2 ≤ J' := by linarith

theorem localLogProduct (k j a b q g : ℝ)
    (h : 0 < a) (hb : 0 < b) (hq : 0 < q) (hk : 0 < k) (hg : 0 < g) :
    (k/q) * (j/(a/b)) * (a/g) * (q/b) * (g/k) = j := by
  field_simp

theorem sixteenBound (Z K J x y z s n u e : ℝ) (h : Z=J-x-y-z)
    (hx : x ≤ s) (hy : y ≤ s) (hz : z ≤ s) (hj : K-6*s-2 ≤ J)
    (hk : n*u-e-s-1 ≤ K) : n*u-e-10*s-3 ≤ Z := by linarith

theorem allBelow {ι : Type*} (s : Finset ι) (p : ι → ℝ)
    (t : ℝ) (hn : s.Nonempty) (h : ∀ i ∈ s, p i < t) :
    ∑ i ∈ s, p i < s.card*t := by
  simpa using sum_lt_sum_of_nonempty hn h

theorem centeredWitness (x y a b d : ℝ)
    (hd : d ≤ x-y) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    d*(a+b)/2 ≤ a*(x-(x+y)/2)-b*(y-(x+y)/2) := by
  linarith [mul_le_mul_of_nonneg_left hd (add_nonneg ha hb)]

theorem restrictedKernel (a b x y e f : ℝ) (ha : |a-x| ≤ e)
    (hb : |b-y| ≤ f) : |x-y| ≤ |a-b|+e+f := by
  rw [abs_le] at ha hb ⊢
  constructor
  · linarith [neg_le_abs (a-b)]
  · linarith [le_abs_self (a-b)]

theorem restrictedCount (x z e d : ℝ) (hd : 0 < d)
    (ha : d*x ≤ 2*z+e) (hb : z ≤ d*x/4+e) : x ≤ 6*e/d := by
  apply (le_div_iff₀ hd).mpr
  linarith

theorem meanPower {ι : Type*} (s : Finset ι) (p w : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hm : ∑ i ∈ s, w i ≤ 1) :
    (∑ i ∈ s, w i*p i)^2 ≤ ∑ i ∈ s, w i*(p i)^2 := by
  let a : ι → ℝ := fun i => Real.sqrt (w i)
  let b : ι → ℝ := fun i => a i*p i
  have h : (∑ i ∈ s, w i*p i) = ∑ i ∈ s, a i*b i := by
    apply sum_congr rfl
    intro i hi
    dsimp [a,b]
    rw [← mul_assoc, ← sq, Real.sq_sqrt (hw _ hi)]
  have h₁ : ∑ i ∈ s, (a i)^2 ≤ 1 := by
    convert hm using 1
    apply sum_congr rfl
    intro i hi
    exact Real.sq_sqrt (hw _ hi)
  have h₂ : (∑ i ∈ s, (b i)^2) ≤ ∑ i ∈ s, w i*(p i)^2 := by
    apply sum_le_sum
    intro i hi
    dsimp [a,b]
    rw [mul_pow, Real.sq_sqrt (hw _ hi)]
  rw [h]
  simpa using cauchy s a b _ _ h₁ h₂

theorem lowVariance (m v : ℝ) (h : 2 ≤ m) (h' : v*(m-1)^2 ≤ m) :
    v ≤ 4/m := by
  by_cases hv : v ≤ 0
  · exact hv.trans (by positivity)
  have hm : 0 < m := by linarith
  apply (le_div_iff₀ hm).mpr
  apply le_of_mul_le_mul_right _ hm
  have x := mul_le_mul_of_nonneg_left
      (show m^2 ≤ 4*(m-1)^2 by nlinarith) (le_of_not_ge hv)
  linarith

theorem meanBound (m d p : ℝ) (hm : 0 < m) (hd : 0 < d)
    (h₁ : 1-p ≤ 8/m) (h₂ : p ≤ 1-d/4) :
    m ≤ 32/d := by
  apply (le_div_iff₀ hd).mpr
  have h := (le_div_iff₀ hm).mp h₁
  linarith [mul_le_mul_of_nonneg_right h₂ hm.le]

theorem batchBound (m q : ℝ) (hm : 0 ≤ m) (hq : q*(1+m/3) ≤ 1) :
    m/(3+m) ≤ 1-q := by
  apply (div_le_iff₀ (by positivity : 0 < 3+m)).mpr
  linarith

theorem fourBatches (x p u : ℝ) (hx : 0 ≤ x)
    (h : x ≤ p) (hp' : p^4 ≤ u) : x^4 ≤ u :=
  (pow_le_pow_left₀ hx h 4).trans hp'

theorem candidateBound (p q v : ℝ) (hv : v ≤ 1/2) (hp : 0 ≤ p)
    (hq : 0 ≤ q) (h : (1-v)*(1+p*q) ≤ 1) :
    p*q ≤ 2*v := by
  have h₁ := mul_le_mul_of_nonneg_right hv (mul_nonneg hp hq)
  linarith

theorem deficitMass (a b t e l : ℝ) (ht : 0 < t)
    (ha : a ≤ e) (hb : b ≤ e*(1+l)) :
    a+b/t ≤ e*(1+(1+l)/t) := by
  field_simp
  linarith [mul_le_mul_of_nonneg_right ha ht.le]

/- Prefix disclosure and its entropy budget. -/
theorem conditionalProduct (a b p q : ℝ)
    (ha : 0 < a) (hb : 0 < b) (hq : 0 < q) :
    (a/b)*((p/a)/(q/b))=p/q := by field_simp

theorem posteriorTelescopes (a b p q : ℝ)
    (hp : 0 < p) (hq : 0 < q) :
    (a/p)*(b/(q/p))=a*b/q := by field_simp

theorem posteriorOne (x a p : ℝ) (hp : 0 < p)
    (ha : 0 < a) (h : a*x ≤ p) : x/p ≤ 1/a := by
  apply (div_le_div_iff₀ hp ha).mpr
  linarith

theorem lowerGain (k p q t : ℝ) (h₁ : t ≤ k-q) (h₂ : k-p < t/2) :
    t/2 < p-q := by linarith

theorem negativeMoment (x : ℝ) (hx : 0 ≤ x) :
    max 1 x ≤ 1+x := by
  exact max_le (by linarith) (by linarith)

theorem negativeLoss (x : ℝ) : -max 0 (-x) ≤ x := by
  linarith [le_max_right (0:ℝ) (-x)]

theorem prefixCount (n t k s z : ℝ) (hn : 1 ≤ n) (ht : 0 < t)
    (h : k+s < t/4) (h' : n*t/2-(k+s) ≤ z) : n ≤ 4*z/t := by
  apply (le_div_iff₀ ht).mpr
  linarith [mul_le_mul_of_nonneg_right hn ht.le]

theorem prefixThreshold (a b n t : ℝ) (ht : 0 < t) (hn : a ≤ n)
    (hb : b < a*t/4) : 4*b/t < n := by
  apply (div_lt_iff₀ ht).mpr
  linarith [mul_le_mul_of_nonneg_right hn ht.le]

theorem prefixMean (k t x H e : ℝ) (hk : 0 < k) (ht : 0 < t)
    (h : k*x ≤ 4*H/t + k*e) : x ≤ 4*H/(k*t)+e := by
  have h₁ := mul_le_mul_of_nonneg_right h ht.le
  field_simp at h₁ ⊢
  linarith

theorem codingBound (z q w t : ℝ) (h : z ≤ q+w)
    (hw : w ≤ t/4) (hz : t/2 ≤ z) : t/4 ≤ q := by linarith

theorem powerCost (p q : ℝ) (n : ℕ)
    (hq : 0 ≤ q) (hu : q ≤ p) (h : p ≤ 1) :
    p^n-q^n ≤ n*(p-q) := by
  induction n with
  | zero => simp
  | succ n ih =>
    have h₁ : 0 ≤ p^n-q^n := sub_nonneg.mpr (pow_le_pow_left₀ hq hu n)
    have h₂ : q^n ≤ 1 := pow_le_one₀ hq (hu.trans h)
    rw [pow_succ, pow_succ, Nat.cast_succ]
    linarith [mul_le_mul_of_nonneg_right h h₁,
      mul_le_mul_of_nonneg_right h₂ (sub_nonneg.mpr hu)]

/- Removing one wall slot and swapping empirical endpoints. -/
theorem chainLog (x y z : ℝ) : x-z = (x-y)+(y-z) := by ring

theorem switchIdentity (x y z u : ℝ) :
    x-y = (x-z)+(z-u)-(y-u) := by ring

theorem switchOuter (a b c d s : ℝ) (h : a=b+c-d)
    (hc : -s ≤ c) (hd : d ≤ 3*s) : b-4*s ≤ a := by linarith

theorem switchInner (a b c d z s : ℝ) (h : a=b+c-d) (hb : z-4*s ≤ b)
    (hc : -s ≤ c) (hd : d ≤ 3*s) : z-8*s ≤ a := by linarith

theorem sameRoot (s z t : ℝ) (hz : t ≤ z) (hs : 16*s ≤ t) :
    t/2 ≤ z-8*s := by linarith

theorem swapScalar (a b c d : ℝ) (ha : 0 < a) (hd : 0 < d) :
    d*((b*c)/(a*d))=b*c/a := by field_simp

theorem swapFinite {ι κ : Type*} (s : Finset ι) (t : Finset κ)
    (K : ι → κ → ℝ) (x : ι) (y : κ)
    (hk : ∀ u v, 0 < K u v) :
    (∑ u ∈ s, ∑ v ∈ t, K u v * ((K x v * K u y) / (K x y * K u v))) =
        (∑ v ∈ t, K x v) * (∑ u ∈ s, K u y) / K x y := by
  calc
    _ = ∑ u ∈ s, ∑ v ∈ t, K x v * K u y / K x y := by
      apply sum_congr rfl
      intro u _
      apply sum_congr rfl
      intro v _
      exact swapScalar _ _ _ _ (hk x y) (hk u v)
    _ = _ := by
      simp_rw [← sum_div, ← sum_mul]
      rw [← mul_sum]

theorem swapCancel (a b c d x y v w : ℝ)
    (hx : 0 < x) (hy : 0 < y) (hv : 0 < v) (hw : 0 < w)
    (ha : 0 < a) (hd : 0 < d) :
    (x*v*b)*(y*w*c)/((x*w*a)*(y*v*d))=b*c/(a*d) := by
  field_simp

theorem fakeRow {κ : Type*} (s : Finset κ) (p q : κ → ℝ) (m : ℝ)
    (hm : 0 < m) (hq : ∀ v ∈ s, 0 < q v) (hp : ∑ v ∈ s, p v = m) :
    ∑ v ∈ s, q v * (p v/(m*q v)) = 1 := by
  calc
    _ = ∑ v ∈ s, p v/m := by
      apply sum_congr rfl
      intro v hv
      have h := hq _ hv
      field_simp
    _ = 1 := by rw [← sum_div,hp,div_self hm.ne']

theorem swappedTail (e x y z : ℝ) (hy : 0 < y) (h : e*y ≤ x)
    (hz : x ≤ z*y) : e ≤ z :=
  le_of_mul_le_mul_right (h.trans hz) hy

theorem rowRatio (n q e : ℝ) (hn : n ≤ q) (he : 0 ≤ e) :
    (n-1)*e ≤ q*e :=
  mul_le_mul_of_nonneg_right (by linarith) he

theorem alignmentCost (z : ℝ) : z/2+z/4-z= -z/4 := by ring

theorem chebWindow (v s m : ℝ) (h : m ≤ 4*(1-v^2))
    (hs : 0 ≤ s) (hu : s ≤ v) : m ≤ 4*(1-s^2) := by
  linarith [mul_nonneg (sub_nonneg.mpr hu) (by linarith : 0 ≤ v+s)]

theorem mapLoss (x y : ℝ) (h : x^2 ≤ y) : 1-y ≤ 2*(1-x) := by
  linarith [sq_nonneg (1-x)]

theorem windowSum (n e x y : ℝ) (h : x ≤ 4*y) (h' : y ≤ 2*n*e) :
    x ≤ 8*n*e := by linarith

theorem martingaleLoss (q p t : ℝ) (ht : 0 < t) (h : q*t ≤ p) :
    q+p ≤ p*(1+1/t) := by
  field_simp
  linarith

theorem endpointTilt (x y z p : ℝ) (hy : 0 < y) (hz : 0 < z) :
    (p*y/z)*(x/y)=p*(x/z) := by field_simp

theorem endpointMass {ι : Type*} (s : Finset ι) (p : ι → ℝ)
    (x z : ℝ) (h : ∑ i ∈ s, p i = 1) :
    (∑ i ∈ s, p i*(x/z)) = x/z := by rw [← sum_mul,h,one_mul]

/- Two extra time slices, wall completions and true arm pressures. -/
theorem bridgeTv (p q r t : ℝ) (hr : 1 < r)
    (h : r*p ≤ q) (h' : q-p ≤ t) : p ≤ t/(r-1) := by
  rw [le_div_iff₀ (by linarith : 0 < r-1)]
  nlinarith

theorem bridgeLog (a b c d : ℝ) (ha : |a| ≤ 1) (hb : |b| ≤ 1)
    (hc : |c| ≤ 1) (hd : |d| ≤ 1) : |a+b-c-d| ≤ 4 := by
  rw [abs_le] at *
  constructor <;> linarith

theorem twoGaps (a b c d i s : ℝ) (h : a=b+c-d) (h' : |i-a| ≤ 4)
    (hc : -s ≤ c) (hd : d ≤ 3*s) : b-4*s-4 ≤ i := by
  rw [abs_le] at h'
  linarith

theorem completionExpected {ι : Type*} (s : Finset ι) (p k : ι → ℝ)
    (q x : ℝ) (h : ∑ i ∈ s, p i * k i = q) :
    ∑ i ∈ s, p i * (k i / x) = q / x := by
  simp_rw [← mul_div_assoc, ← sum_div, h]

theorem armPressure (a b c d e f g h x y : ℝ)
    (hx : 0 < x) (hy : 0 < y) (ha : 0 < a) (hd : 0 < d)
    (he : 0 < e) (hh : 0 < h) :
    (x*b*f)*(y*c*g)/((x*a*e)*(y*d*h)) =
       (b*c/(a*d))*(f*g/(e*h)) := by
  field_simp

theorem unchangedArm (a b : ℝ) (ha : 0 < a) (hb : 0 < b) :
    a*b/(b*a)=1 := by field_simp

theorem pressureOne (a b z : ℝ) (h : z/4 ≤ a+b) :
    z/8 ≤ a ∨ z/8 ≤ b := by
  by_contra! h'
  linarith

theorem pressureSum (a b z : ℝ) (h : z/4 ≤ a+b) :
    z/4 ≤ max a 0 + max b 0 :=
  h.trans (add_le_add (le_max_left _ _) (le_max_left _ _))

theorem pressureExpectation {ι : Type*} (s : Finset ι) (p a b : ι → ℝ)
    (z : ℝ) (hp : ∀ i ∈ s, 0 ≤ p i) (h : ∀ i ∈ s, z/4 ≤ a i+b i) :
    (∑ i ∈ s, p i)*(z/4) ≤ ∑ i ∈ s, p i * (max (a i) 0 + max (b i) 0) := by
  rw [sum_mul]
  exact sum_le_sum fun i hi =>
    mul_le_mul_of_nonneg_left (pressureSum _ _ _ (h i hi)) (hp i hi)

theorem redundancy (p x y v xy xv yv xyv : ℝ) :
    xy+p-x-y = (xyv+p-xy-v)-(xyv+y-xy-yv)-(xyv+x-xy-xv)+(xyv+v-xv-yv) := by
  ring

theorem redundantPair (i a b j k z s : ℝ) (h : j=i-a-b+k) (hi : z ≤ i)
    (ha : a < z/4) (hb : b < z/4) (hk : -s ≤ k) (hs : s ≤ z/6) :
    z/3 ≤ j := by linarith

theorem armAlternative (n u v : ℕ) :
    n ≤ 2*u ∨ n ≤ 2*v ∨ (n < 2*(n-u) ∧ n < 2*(n-v)) := by
  omega

/- Moving both ends of a bridge and Hilbert distances of positive kernels. -/
theorem scanDensity (k k' a a' b b' x y : ℝ)
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hx : 0 < x) (hy : 0 < y)
    (ha' : 0 < a') (hb' : 0 < b') :
    (x*y*k'/(a'*b'))/(x*y*k/(a*b)) = (k'/k)*(a*b/(a'*b')) := by
  field_simp

theorem scanOne (a b z h : ℝ) (ha : z/8 ≤ a) (hb : a-h ≤ b)
    (hh : h ≤ z/16) : z/16 ≤ b := by linarith

theorem scanTwo (a b x y z : ℝ) (ha : z/4 ≤ a+b)
    (hx : a-z/16 ≤ x) (hy : b-z/16 ≤ y) :
    z/16 ≤ x ∨ z/16 ≤ y := by
  by_contra! h
  linarith

theorem ratioUpper {ι : Type*} (s : Finset ι) (w p q : ι → ℝ) (u : ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hp : ∀ i ∈ s, p i ≤ u*q i) :
    ∑ i ∈ s, w i * p i ≤ u * ∑ i ∈ s, w i * q i := by
  rw [mul_sum]
  apply sum_le_sum
  intro i hi
  calc
    _ ≤ w i * (u*q i) := mul_le_mul_of_nonneg_left (hp i hi) (hw i hi)
    _ = _ := by ring

theorem ratioLower {ι : Type*} (s : Finset ι) (w p q : ι → ℝ) (u : ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hp : ∀ i ∈ s, u*q i ≤ p i) :
    u * ∑ i ∈ s, w i * q i ≤ ∑ i ∈ s, w i * p i := by
  rw [mul_sum]
  apply sum_le_sum
  intro i hi
  calc
    _ = w i * (u*q i) := by ring
    _ ≤ _ := mul_le_mul_of_nonneg_left (hp i hi) (hw i hi)

theorem hilbertOscillation (a b l u : ℝ) (ha : l ≤ a) (ha' : a ≤ u)
    (hb : l ≤ b) (hb' : b ≤ u) : |a-b| ≤ u-l := by
  rw [abs_le]
  constructor <;> linarith

theorem hilbertTriangle (a b c d e f r : ℝ)
    (h : |a-c-(b-d)| ≤ r) (h' : |e-c-(f-d)| ≤ r) :
    |a-e-(b-f)| ≤ 2*r := by
  rw [abs_le] at *
  constructor <;> linarith

theorem twoArmsCost (a b z : ℝ) (ha : a ≤ 2*(z/16))
    (hb : b ≤ 2*(z/16)) : a+b ≤ z/4 := by linarith

theorem codeMass (x y z : ℝ) (hx : 0 < x) (h : y*x ≤ z) :
    y ≤ z/x := (le_div_iff₀ hx).mpr h

theorem codeSum {ι : Type*} (s : Finset ι) (p : ι → ℝ)
    (h : ℝ) (hp : ∀ i ∈ s, p i ≤ h) :
    ∑ i ∈ s, p i ≤ s.card * h := by
  simpa using (sum_le_sum hp)

theorem codeExponent (z : ℝ) : 2*(z/8)-3*z/4= -z/2 := by ring

theorem twoArmTrials (p r k : ℝ) (hr : 0 ≤ r) (hk : 0 < k)
    (h : (k*p)^2 ≤ r^2) : p ≤ r/k := by
  apply (le_div_iff₀ hk).mpr
  rw [mul_comm]
  exact squareRootBound _ _ hr h

theorem smallBall (a b x y : ℝ) (hb : 0 < b) (h : a*b ≤ x) (hx : x ≤ y) :
    a ≤ y/b := (le_div_iff₀ hb).mpr (h.trans hx)

theorem tableHits (u m s : ℝ) (hm : 0 < m) (hs : 0 ≤ s)
    (h : u ≤ 1/m) : (m*s)*u ≤ s := by
  calc
    _ ≤ (m*s)*(1/m) := mul_le_mul_of_nonneg_left h (by positivity)
    _ = _ := by field_simp

theorem recordTail (e t u v : ℝ) (h : e ≤ t+u) (hu : u ≤ v) :
    e ≤ t+v := by linarith

theorem recordCost (a p e t l : ℝ) (ht : 0 ≤ t) (hp : p ≤ a+e)
    (hl : t*a-1 ≤ l) : t*(p-e)-1 ≤ l := by
  have h := mul_le_mul_of_nonneg_left (show p-e ≤ a by linarith) ht
  linarith

/- Physical comparison checks. -/
theorem heatTwo (a b p q : ℝ) :
    (p*a+q*b)*(p*a^3+q*b^3)-(p*a^2+q*b^2)^2=p*q*a*b*(a-b)^2 := by ring

theorem maxwellRatio : ((1:ℝ)*3/2^2)^(-3:ℤ)=64/27 := by norm_num

theorem adjointBeta : (2:ℝ)-40*(1/20)=0 := by norm_num

theorem auxiliaryUV : 4*(1-(-1:ℝ))=8 := by norm_num

theorem twoMode (a b x y v w : ℝ) :
    (a*x+b*y)*(a*v^2*x+b*w^2*y)-(a*v*x+b*w*y)^2 =
    a*b*x*y*(v-w)^2 := by ring

#print axioms cauchy
#print axioms cauchyCard
#print axioms squareRootBound
#print axioms summedUpper
#print axioms diagonalProduct
#print axioms productAverage
#print axioms clippingLoss
#print axioms clippingProduct
#print axioms rareUnderProduct
#print axioms eventUnion
#print axioms commonEvent
#print axioms commonMean
#print axioms paidHead
#print axioms paidTail
#print axioms sortedTail
#print axioms exponentBudget
#print axioms conditionedUpper
#print axioms slotSeparation
#print axioms firstGap
#print axioms secondHeat
#print axioms gramDifference
#print axioms diagonalHS
#print axioms openMass
#print axioms doubleMass
#print axioms twoClosures
#print axioms centeredOdd
#print axioms positiveDeletion
#print axioms gapNormalized
#print axioms hellingerPoint
#print axioms affinityUpper
#print axioms affinityLower
#print axioms affinityPower
#print axioms truncate
#print axioms normalizeTrial
#print axioms trialMean
#print axioms highFactor
#print axioms lowFactor
#print axioms trialProduct
#print axioms groupSize
#print axioms countHigh
#print axioms countMiss
#print axioms trialGain
#print axioms groupGain
#print axioms groupThreshold
#print axioms highGroups
#print axioms eventGroups
#print axioms conditionalPair
#print axioms twinBound
#print axioms capsBound
#print axioms localLogProduct
#print axioms sixteenBound
#print axioms allBelow
#print axioms centeredWitness
#print axioms restrictedKernel
#print axioms restrictedCount
#print axioms meanPower
#print axioms lowVariance
#print axioms meanBound
#print axioms batchBound
#print axioms fourBatches
#print axioms candidateBound
#print axioms deficitMass
#print axioms conditionalProduct
#print axioms posteriorTelescopes
#print axioms posteriorOne
#print axioms lowerGain
#print axioms negativeMoment
#print axioms negativeLoss
#print axioms prefixCount
#print axioms prefixThreshold
#print axioms prefixMean
#print axioms codingBound
#print axioms powerCost
#print axioms chainLog
#print axioms switchIdentity
#print axioms switchOuter
#print axioms switchInner
#print axioms sameRoot
#print axioms swapScalar
#print axioms swapFinite
#print axioms swapCancel
#print axioms fakeRow
#print axioms swappedTail
#print axioms rowRatio
#print axioms alignmentCost
#print axioms chebWindow
#print axioms mapLoss
#print axioms windowSum
#print axioms martingaleLoss
#print axioms endpointTilt
#print axioms endpointMass
#print axioms bridgeTv
#print axioms bridgeLog
#print axioms twoGaps
#print axioms completionExpected
#print axioms armPressure
#print axioms unchangedArm
#print axioms pressureOne
#print axioms pressureSum
#print axioms pressureExpectation
#print axioms redundancy
#print axioms redundantPair
#print axioms armAlternative
#print axioms scanDensity
#print axioms scanOne
#print axioms scanTwo
#print axioms ratioUpper
#print axioms ratioLower
#print axioms hilbertOscillation
#print axioms hilbertTriangle
#print axioms twoArmsCost
#print axioms codeMass
#print axioms codeSum
#print axioms codeExponent
#print axioms twoArmTrials
#print axioms smallBall
#print axioms tableHits
#print axioms recordTail
#print axioms recordCost
#print axioms heatTwo
#print axioms maxwellRatio
#print axioms adjointBeta
#print axioms auxiliaryUV
#print axioms twoMode

end Spine195
