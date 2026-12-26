import Mathlib.Analysis.MeanInequalities
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Group

/- Finite sums and scalar algebra for DH. The finite reflection estimate
   below includes both the change of measure and the low/high split. -/
noncomputable section
namespace Domain215
open Finset

-- Triangular wire rotation and plaquettes.
theorem recoverIncrement {G : Type*} [Group G] (p x : G) :
    p*(p⁻¹*x)=x := mul_inv_cancel_left p x

theorem recoverGauge {G : Type*} [Group G] (a x b : G) :
    a⁻¹*(a*x*b⁻¹)*b=x := by group

theorem clearWire {G : Type*} [Group G] (p u : G) :
    p*u*(p*u)⁻¹=1 := mul_inv_cancel _

theorem lastWire {G : Type*} [Group G] (p r : G) :
    p*(p⁻¹*r)*1⁻¹=r := by group

theorem updateChild {G : Type*} [Group G] (p q x : G) :
    p*(q*x)=(p*q*p⁻¹)*(p*x) := by group

theorem preserveIncrement {G : Type*} [Group G] (p v x : G) :
    (p*v)⁻¹*(p*x)=v⁻¹*x := by group

theorem doubleFace {G : Type*} [Group G] (p u v : G) :
    (p*u)*(p*v)⁻¹=p*(u*v⁻¹)*p⁻¹ := by group

theorem closeFace {G : Type*} [Group G] (m a x b y : G) :
    (m*a*x*b⁻¹)*(m*y)⁻¹=m*(a*x*b⁻¹*y⁻¹)*m⁻¹ := by group

theorem chordBudget {ι : Type*} (s : Finset ι) (d : ι → ℝ) :
    (∑ i ∈ s, d i)^2 ≤ s.card * ∑ i ∈ s, (d i)^2 := by
  simpa using sum_mul_sq_le_sq_mul_sq s (fun _ => (1 : ℝ)) d

theorem sixIncidences {ι : Type*} (s : Finset ι) (a : ι → ℝ) (b L : ℝ)
    (hb : 0 ≤ b) (hl : (s.card : ℝ) ≤ 6*L) (h : ∀ i ∈ s, a i ≤ b) :
    ∑ i ∈ s, a i ≤ 6*b*L := by
  calc
    _ ≤ ∑ _i ∈ s, b := sum_le_sum h
    _ = (s.card : ℝ) * b := by simp
    _ ≤ _ := by nlinarith [mul_le_mul_of_nonneg_right hl hb]

theorem tiltDerivative (d c k t : ℝ) (h : d= -t*c) (ht : 0 ≤ t)
    (hc : -k ≤ c) : d ≤ t*k := by
  nlinarith [mul_le_mul_of_nonneg_left hc ht]

theorem integratedTilt (b L t : ℝ) : (6*b*L)*t^2/2=3*b*L*t^2 := by ring

theorem weightedCS {ι : Type*} (s : Finset ι) (w f : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) :
    (∑ i ∈ s, w i*f i)^2 ≤ (∑ i ∈ s, w i)*(∑ i ∈ s, w i*(f i)^2) := by
  apply sum_sq_le_sum_mul_sum_of_sq_le_mul s hw
    (fun i hi => mul_nonneg (hw i hi) (sq_nonneg _))
  intro i _
  exact le_of_eq (by ring)

theorem weightedJensen {ι : Type*} (s : Finset ι) (w f : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hn : ∑ i ∈ s, w i = 1) :
    (∑ i ∈ s, w i*f i)^2 ≤ ∑ i ∈ s, w i*(f i)^2 := by
  simpa only [hn, one_mul] using weightedCS s w f hw

theorem radialDirection (c x y : ℝ) (hc : 0 ≤ c) (hx : 0 ≤ x)
    (hy : 0 ≤ y) (h : x^2+y^2=1) :
    1-c*x ≤ 1-c+c*y := by
  have e : 1 ≤ x+y := by nlinarith [mul_nonneg hx hy]
  nlinarith [mul_le_mul_of_nonneg_left e hc]

theorem shiftPositive (t r h : ℝ) (ht : 24*h ≤ t) (hr : t/2 ≤ r) :
    6*h ≤ r/2 := by linarith

theorem radialBound (r w : ℝ) (hr : 0 < r) (hw : r/2 ≤ w) :
    3/(2*w) ≤ 3/r := by
  have h : 0 < 2*w := by linarith
  exact (div_le_div_iff₀ h hr).mpr (by linarith)

theorem posteriorBound (s r d F : ℝ)
    (hs : 0 ≤ s) (hr : 0 < r) (hsr : s ≤ 2*r)
    (hd : d ≤ 3/r + 2*(F/r)) (hf : 0 ≤ F) : s*d ≤ 6+4*F := by
  have hh : d ≤ (3+2*F)/r := by
    rw [add_div, mul_div_assoc]
    exact hd
  have h1 := mul_le_mul_of_nonneg_right hsr
    (show 0 ≤ (3+2*F)/r by positivity)
  calc
    _ ≤ s*((3+2*F)/r) := mul_le_mul_of_nonneg_left hh hs
    _ ≤ 2*r*((3+2*F)/r) := h1
    _ = _ := by field_simp; ring

theorem scaleSmall (b L : ℝ) (hb : 0 < b) (hl : 0 < L) :
    (b/L^2)*(L^2/b)=1 := by field_simp

theorem scaleWidth (b L : ℝ) (hb : 0 < b) (hl : 0 < L) :
    24*b*L/(b/L^2)=24*L^3 := by field_simp

theorem scaleLarge (b L : ℝ) (hb : 0 < b) (hl : 0 < L) :
    b*L/(24*b*L)=1/24 := by field_simp

theorem badRadiusWeight (x p : ℝ) :
    (1-p)*x+p = x+(1-x)*p := by ring

theorem badCorrection (x p : ℝ) (hx : 0 ≤ x) (hp : 0 ≤ p) (hu : x ≤ 1) :
    0 ≤ (1-x)*p ∧ (1-x)*p ≤ p := by
  constructor
  · exact mul_nonneg (sub_nonneg.mpr hu) hp
  · nlinarith [mul_nonneg hx hp]

theorem logWidth (L : ℝ) (hl : 0 < L) :
    Real.log (24*L^3)=Real.log 24+3*Real.log L := by
  rw [Real.log_mul (by norm_num) (by positivity), Real.log_pow]
  norm_num

theorem scaleTotal {ι : Type*} (s : Finset ι) (v cost : ι → ℝ) (a b : ℝ)
    (hb : 0 ≤ b) (h : ∀ i ∈ s, cost i ≤ a + b*v i)
    (hv : ∑ i ∈ s, v i ≤ (s.card : ℝ)) :
    ∑ i ∈ s, cost i ≤ (a+b)*(s.card : ℝ) := by
  calc
    _ ≤ ∑ i ∈ s, (a+b*v i) := sum_le_sum h
    _ = (s.card : ℝ)*a+b*∑ i ∈ s, v i := by
      rw [sum_add_distrib, ← mul_sum, sum_const, nsmul_eq_mul]
    _ ≤ _ := by nlinarith [mul_le_mul_of_nonneg_left hv hb]

theorem volumeProduct (a b n m : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hu : a ≤ 7*n) (hv : b ≤ 7*m) : a*b ≤ 49*n*m := by
  have hn : 0 ≤ 7*n := ha.trans hu
  nlinarith [mul_le_mul hu hv hb hn]

-- Integrating the two conditional roots and changing their noise law.
theorem conditionalRoots {ι κ : Type*} (s : Finset ι) (t : Finset κ)
    (p x : ι → ℝ) (q y : κ → ℝ) :
    ∑ i ∈ s, ∑ j ∈ t, p i*q j*x i*y j =
      (∑ i ∈ s, p i*x i)*(∑ j ∈ t, q j*y j) := by
  rw [sum_mul]
  apply sum_congr rfl
  intro i _
  rw [mul_sum]
  exact sum_congr rfl (fun j _ => by ring)

theorem covCentered (x y xy a b : ℝ) :
    (xy-a*y-b*x+a*b)-(x-a)*(y-b)=xy-x*y := by ring

theorem normalizeCov (x y xy a b u v : ℝ) (hu : 0 < u) (hv : 0 < v) :
    u*v*((xy-a*y-b*x+a*b)/(u*v)-(x-a)/u*((y-b)/v))=xy-x*y := by
  field_simp
  ring

theorem cancelWeights (u v x y : ℝ) (h : u*v*x=y) :
    u^2*v^2*x^2=y^2 := by rw [← h]; ring

theorem measuredTilt (u v a b x : ℝ) (hu : 0 < u)
    (ha : 0 < a) (hb : 0 < b) :
    (a/b)*(u/a)*(v*x/u) = v*x/b := by field_simp

theorem densityAtObs (p z w : ℝ) (hw : 0 < w) (hz : 0 < z) :
    (p*w)/(z*w)=p/z := by field_simp

theorem twoNoiseCost (d u v a b : ℝ) (hu : 0 < u) (hv : 0 < v)
    (ha : 0 < a) (hb : 0 < b) :
    (a*b/2)*(u*v/(a*b))*(d/(u*v))=d/2 := by field_simp

theorem truncationWeight (e x : ℝ) (hx : 0 < x) (he : 0 ≤ e)
    (hu : e < 1) :
    x*(1/x-2*e/(1-e+e*x)+x*(e/(1-e+e*x))^2) =
      (1-e)^2/(1-e+e*x)^2 := by
  have hd : 0 < 1-e+e*x := by nlinarith
  generalize hz : 1-e+e*x=z at *
  field_simp
  rw [← hz]
  ring

theorem shellAccount (i j c d : ℝ) (hc : 0 ≤ c) (hd : 0 ≤ d)
    (h : j=i+c+d) : i ≤ j := by linarith


-- A pair of mirror reports is a mixture of independent equal laws.
theorem mixtureMean {ι κ : Type*} (s : Finset ι) (t : Finset κ)
    (p : ι → κ → ℝ) (w : ι → ℝ) (q u : κ → ℝ)
    (hq : ∀ j ∈ t, q j = ∑ i ∈ s, w i*p i j) :
    ∑ j ∈ t, q j*u j = ∑ i ∈ s, w i*∑ j ∈ t, p i j*u j := by
  calc
    _ = ∑ j ∈ t, ∑ i ∈ s, w i*p i j*u j := by
      exact sum_congr rfl (fun j hj => by rw [hq j hj, sum_mul])
    _ = _ := by rw [sum_comm]; simp only [mul_sum, mul_assoc]

theorem mixturePair {ι κ : Type*} (s : Finset ι) (t : Finset κ)
    (p : ι → κ → ℝ) (w : ι → ℝ) (r : κ → κ → ℝ) (u : κ → ℝ)
    (hr : ∀ j ∈ t, ∀ k ∈ t, r j k = ∑ i ∈ s, w i*p i j*p i k) :
    ∑ j ∈ t, ∑ k ∈ t, r j k*u j*u k =
        ∑ i ∈ s, w i*(∑ j ∈ t, p i j*u j)^2 := by
  calc
    _ = ∑ j ∈ t, ∑ k ∈ t, ∑ i ∈ s, w i*((p i j*u j)*(p i k*u k)) := by
      apply sum_congr rfl
      intro j hj
      apply sum_congr rfl
      intro k hk
      rw [hr j hj k hk, sum_mul, sum_mul]
      exact sum_congr rfl (fun i _ => by ring)
    _ = ∑ j ∈ t, ∑ i ∈ s, ∑ k ∈ t, w i*((p i j*u j)*(p i k*u k)) :=
      sum_congr rfl (fun _ _ => sum_comm)
    _ = _ := by
      rw [sum_comm]
      apply sum_congr rfl
      intro i _
      rw [sq, sum_mul]
      simp only [mul_sum]

theorem mirrorPSD {ι κ : Type*} (s : Finset ι) (t : Finset κ)
    (p : ι → κ → ℝ) (w : ι → ℝ) (q : κ → ℝ) (r : κ → κ → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ w i) (h1 : ∑ i ∈ s, w i = 1)
    (hq : ∀ j ∈ t, q j = ∑ i ∈ s, w i*p i j)
    (hr : ∀ j ∈ t, ∀ k ∈ t, r j k = ∑ i ∈ s, w i*p i j*p i k)
    (u : κ → ℝ) :
    (∑ j ∈ t, q j*u j)^2 ≤ ∑ j ∈ t, ∑ k ∈ t, r j k*u j*u k := by
  rw [mixtureMean s t p w q u hq, mixturePair s t p w r u hr]
  exact weightedJensen s w _ hp h1

theorem restrictCell (r u v a b k : ℝ) (hr : 0 ≤ r) (hu : 0 ≤ u)
    (hv : 0 ≤ v) (ha : 0 ≤ a) (hb : b ≤ 1) (hk : 0 < k) (h1 : k ≤ 1) :
    r*(a*u)*(b*v) ≤ r*u*v/k*a := by
  rw [div_mul_eq_mul_div, le_div_iff₀ hk]
  calc
    _ = r*u*v*a*(b*k) := by ring
    _ ≤ _ := mul_le_of_le_one_right (by positivity)
      ((mul_le_mul_of_nonneg_right hb hk.le).trans (by simpa using h1))

theorem lowPart {ι : Type*} (s : Finset ι) (q p f l : ι → ℝ) (r k : ι → ι → ℝ)
    (hpsd : ∀ u : ι → ℝ, (∑ i ∈ s, q i*u i)^2 ≤
        ∑ i ∈ s, ∑ j ∈ s, r i j*u i*u j)
    (hp : ∀ i ∈ s, p i = ∑ j ∈ s, r i j*f i*f j/k i j)
    (hr : ∀ i ∈ s, ∀ j ∈ s, 0 ≤ r i j)
    (hk : ∀ i ∈ s, ∀ j ∈ s, 0 < k i j ∧ k i j ≤ 1)
    (hf : ∀ i ∈ s, 0 ≤ f i) (hl : ∀ i ∈ s, 0 ≤ l i ∧ l i ≤ 1) :
    (∑ i ∈ s, q i*(l i*f i))^2 ≤ ∑ i ∈ s, p i*l i := by
  refine (hpsd (fun i => l i*f i)).trans ?_
  apply sum_le_sum
  intro i hi
  rw [hp i hi, sum_mul]
  exact sum_le_sum (fun j hj => restrictCell _ _ _ _ _ _ (hr i hi j hj)
    (hf i hi) (hf j hj) (hl i hi).1 (hl j hj).2 (hk i hi j hj).1 (hk i hi j hj).2)

theorem highPart {ι : Type*} (s : Finset ι) (q f l : ι → ℝ) (d : ℝ)
    (hq : ∀ i ∈ s, 0 ≤ q i) (hl : ∀ i ∈ s, 0 ≤ l i ∧ l i ≤ 1)
    (hd : ∑ i ∈ s, q i*(1-l i) ≤ d) :
    (∑ i ∈ s, q i*(1-l i)*f i)^2 ≤ d*∑ i ∈ s, q i*(f i)^2 := by
  have hp : ∀ i ∈ s, 0 ≤ q i*(1-l i) := fun i hi =>
    mul_nonneg (hq i hi) (sub_nonneg.mpr (hl i hi).2)
  refine (weightedCS s (fun i => q i*(1-l i)) f hp).trans ?_
  refine mul_le_mul hd ?_ (sum_nonneg (fun i hi => mul_nonneg (hp i hi) (sq_nonneg _)))
    ((sum_nonneg hp).trans hd)
  apply sum_le_sum
  intro i hi
  exact mul_le_mul_of_nonneg_right
    (mul_le_of_le_one_right (hq i hi) (by linarith [(hl i hi).1])) (sq_nonneg _)

theorem highMass {ι : Type*} (s : Finset ι) (q l p : ι → ℝ) (d : ℝ)
    (h : ∀ i ∈ s, q i*(1-l i) ≤ d*p i) (hn : ∑ i ∈ s, p i = 1) :
    ∑ i ∈ s, q i*(1-l i) ≤ d := by
  calc
    _ ≤ ∑ i ∈ s, d*p i := sum_le_sum h
    _ = d := by rw [← mul_sum, hn, mul_one]

theorem addNormBound {ι : Type*} (s : Finset ι) (f g : ι → ℝ) (a b : ℝ)
    (hf : ∑ i ∈ s, (f i)^2 ≤ a) (hg : ∑ i ∈ s, (g i)^2 ≤ b) :
    ∑ i ∈ s, (f i+g i)^2 ≤ (Real.sqrt a+Real.sqrt b)^2 := by
  have af : 0 ≤ ∑ i ∈ s, (f i)^2 := sum_nonneg fun _ _ => sq_nonneg _
  have ag : 0 ≤ ∑ i ∈ s, (g i)^2 := sum_nonneg fun _ _ => sq_nonneg _
  have ha := af.trans hf
  have hb := ag.trans hg
  have h := Real.sqrt_le_sqrt ((sum_mul_sq_le_sq_mul_sq s f g).trans
    (mul_le_mul hf hg ag ha))
  rw [Real.sqrt_sq_eq_abs, Real.sqrt_mul ha] at h
  have eq : ∑ i ∈ s, (f i+g i)^2 =
      (∑ i ∈ s, (f i)^2)+2*(∑ i ∈ s, f i*g i)+(∑ i ∈ s, (g i)^2) := by
    rw [mul_sum, ← sum_add_distrib, ← sum_add_distrib]
    exact sum_congr rfl (fun i _ => by ring)
  rw [eq, add_sq, Real.sq_sqrt ha, Real.sq_sqrt hb]
  linarith [(le_abs_self _).trans h]

theorem columnMass {ι κ : Type*} (s : Finset ι) (t : Finset κ)
    (f : ι → κ → ℝ) (q : κ → ℝ)
    (hq : ∑ i ∈ t, q i = 1) (hn : ∀ i ∈ t, ∑ x ∈ s, (f x i)^2 = 1) :
    ∑ x ∈ s, ∑ i ∈ t, q i*(f x i)^2 = 1 := by
  rw [sum_comm]
  refine Eq.trans ?_ hq
  exact sum_congr rfl (fun i hi => by rw [← mul_sum, hn i hi, mul_one])

-- DH22 on finite sets, with l the low-event indicator (a soft mask works too).
theorem finiteFold {ι κ : Type*} (s : Finset ι) (t : Finset κ)
    (p f l : ι → κ → ℝ) (q : κ → ℝ) (r k : κ → κ → ℝ) (d : ℝ)
    (hpsd : ∀ u : κ → ℝ, (∑ i ∈ t, q i*u i)^2 ≤
        ∑ i ∈ t, ∑ j ∈ t, r i j*u i*u j)
    (hp : ∀ x ∈ s, ∀ i ∈ t, p x i = ∑ j ∈ t, r i j*f x i*f x j/k i j)
    (hr : ∀ i ∈ t, ∀ j ∈ t, 0 ≤ r i j)
    (hk : ∀ i ∈ t, ∀ j ∈ t, 0 < k i j ∧ k i j ≤ 1)
    (hf : ∀ x ∈ s, ∀ i ∈ t, 0 ≤ f x i)
    (hl : ∀ x ∈ s, ∀ i ∈ t, 0 ≤ l x i ∧ l x i ≤ 1)
    (hq : ∀ i ∈ t, 0 ≤ q i) (h1 : ∑ i ∈ t, q i = 1)
    (hn : ∀ i ∈ t, ∑ x ∈ s, (f x i)^2 = 1)
    (hd : ∀ x ∈ s, ∑ i ∈ t, q i*(1-l x i) ≤ d) :
    ∑ x ∈ s, (∑ i ∈ t, q i*f x i)^2 ≤
      (Real.sqrt (∑ x ∈ s, ∑ i ∈ t, p x i*l x i)+Real.sqrt d)^2 := by
  let lo (x : ι) := ∑ i ∈ t, q i*(l x i*f x i)
  let hi (x : ι) := ∑ i ∈ t, q i*(1-l x i)*f x i
  have he : ∀ x : ι, ∑ i ∈ t, q i*f x i = lo x+hi x := by
    intro x
    dsimp [lo, hi]
    rw [← sum_add_distrib]
    exact sum_congr rfl (fun i _ => by ring)
  have a : ∑ x ∈ s, (lo x)^2 ≤ ∑ x ∈ s, ∑ i ∈ t, p x i*l x i := by
    exact sum_le_sum (fun x hx =>
      lowPart t q (p x) (f x) (l x) r k hpsd (hp x hx) hr hk (hf x hx) (hl x hx))
  have b : ∑ x ∈ s, (hi x)^2 ≤ d := by
    calc
      _ ≤ ∑ x ∈ s, d*∑ i ∈ t, q i*(f x i)^2 :=
        sum_le_sum (fun x hx => highPart t q (f x) (l x) d hq (hl x hx) (hd x hx))
      _ = d := by rw [← mul_sum, columnMass s t f q h1 hn, mul_one]
  simp_rw [he]
  exact addNormBound s lo hi _ _ a b


-- Finite kernel identities used in the rank and energy tests.
theorem gramAverage {ι κ : Type*} (s : Finset ι) (t : Finset κ)
    (q : κ → ℝ) (f : ι → κ → ℝ) :
    ∑ x ∈ s, (∑ i ∈ t, q i*f x i)^2 =
      ∑ i ∈ t, ∑ j ∈ t, q i*q j*(∑ x ∈ s, f x i*f x j) := by
  calc
    _ = ∑ x ∈ s, ∑ i ∈ t, ∑ j ∈ t, q i*q j*(f x i*f x j) := by
      apply sum_congr rfl
      intro x _
      rw [sq, sum_mul]
      apply sum_congr rfl
      intro i _
      rw [mul_sum]
      exact sum_congr rfl (fun j _ => by ring)
    _ = _ := by
      rw [sum_comm]
      apply sum_congr rfl
      intro i _
      rw [sum_comm]
      simp only [mul_sum]

theorem gramContract {ι : Type*} (s : Finset ι) (q : ι → ℝ) (K : ι → ι → ℝ)
    (hq : ∀ i ∈ s, 0 ≤ q i) (hk : ∀ i ∈ s, ∀ j ∈ s, 0 ≤ K i j ∧ K i j ≤ 1) :
    ∑ i ∈ s, ∑ j ∈ s, q i*q j*(K i j)^2 ≤
      ∑ i ∈ s, ∑ j ∈ s, q i*q j*K i j := by
  refine sum_le_sum (fun i hi => sum_le_sum (fun j hj => ?_))
  refine mul_le_mul_of_nonneg_left ?_ (mul_nonneg (hq i hi) (hq j hj))
  obtain ⟨h₀,h₁⟩ := hk i hi j hj
  nlinarith

theorem finitelyManyModes {ι : Type*} (s : Finset ι) (r : ι → ℝ) (lam : ℝ)
    (h : ∑ i ∈ s, (r i)^4 ≤ lam) :
    (∑ i ∈ s, (r i)^2)^2 ≤ (s.card : ℝ)*lam := by
  have b := chordBudget s (fun i => (r i)^2)
  simp only [← pow_mul, show 2 * 2 = 4 by decide] at b
  exact b.trans (mul_le_mul_of_nonneg_left h (by positivity))

theorem affinityLower {ι : Type*} (s : Finset ι) (m a : ι → ℝ)
    (p : ∀ i ∈ s, 0 ≤ m i) (h : ∀ i ∈ s, m i ≤ a i) :
    ∑ i ∈ s, (m i)^2 ≤ ∑ i ∈ s, a i*m i := by
  exact sum_le_sum (fun i hi => by
    simpa only [sq] using mul_le_mul_of_nonneg_right (h i hi) (p i hi))

theorem affinityUpper {ι : Type*} (s : Finset ι) (m a : ι → ℝ)
    (h : ∑ i ∈ s, (a i)^2 = 1) :
    (∑ i ∈ s, a i*m i)^2 ≤ ∑ i ∈ s, (m i)^2 := by
  simpa only [h, one_mul] using sum_mul_sq_le_sq_mul_sq s a m

theorem kernelSwapCost (x y p q r : ℝ)
    (hx : x ≤ y+p+q+r) (a : ℝ) (hp : p ≤ a) (hq : q ≤ 2*a)
    (hr : r ≤ 2*a) : x ≤ y+5*a := by linarith

theorem splitDensity {ι : Type*} (s : Finset ι) (p q f bad : ι → ℝ)
    (M : ℝ) (h : ∀ i ∈ s, p i*f i ≤ M*(q i*f i)+bad i) :
    ∑ i ∈ s, p i*f i ≤ M*∑ i ∈ s, q i*f i + ∑ i ∈ s, bad i := by
  rw [mul_sum, ← sum_add_distrib]
  exact sum_le_sum h

theorem splitGood (p q f M : ℝ) (hf : 0 ≤ f) (h : p ≤ M*q) :
    p*f ≤ M*(q*f) := by simpa [mul_assoc] using mul_le_mul_of_nonneg_right h hf

theorem splitBad (p f : ℝ) (hp : 0 ≤ p) (h : f ≤ 1) :
    p*f ≤ p := mul_le_of_le_one_right hp h

theorem visibleWeight (z c a x : ℝ) (hz : 0 < z) (hc : 0 ≤ c)
    (h : c*a ≤ x) (h₁ : z ≤ a) : c ≤ x/z := by
  exact (le_div_iff₀ hz).mpr ((mul_le_mul_of_nonneg_left h₁ hc).trans h)

theorem selectedEntryLoss {ι : Type*} [DecidableEq ι] (s : Finset ι)
    (r : ι → ℝ) (i : ι) (hi : i ∈ s)
    (hr : ∀ j ∈ s, 0 ≤ r j) (hu : ∀ j ∈ s, r j ≤ 1) :
    1-r i ≤ 1-∏ j ∈ s, r j := by
  rw [← mul_prod_erase s r hi]
  exact sub_le_sub_left (mul_le_of_le_one_right (hr i hi) (Finset.prod_le_one
    (fun j hj => hr j (mem_of_mem_erase hj))
    (fun j hj => hu j (mem_of_mem_erase hj)))) _

theorem traceLossCell (S n : ℝ) : S^2-(S*(1-n))^2=S^2*(2*n-n^2) := by ring

theorem traceLossSum {ι : Type*} (s : Finset ι) (a b : ι → ℝ) :
    (∑ i ∈ s, (a i)^2) - (∑ i ∈ s, (a i*(1-b i))^2) =
      ∑ i ∈ s, (a i)^2*(2*b i-(b i)^2) := by
  rw [← sum_sub_distrib]
  exact sum_congr rfl (fun i _ => traceLossCell _ _)

theorem traceQuotient (z w t a r : ℝ) (hz : 0 < z) (hr : 0 ≤ r)
    (h : w ≤ t*z) (h' : r*t ≤ a) : r*(w/z^2) ≤ a/z := by
  have b : r*w ≤ a*z := by
    nlinarith [mul_le_mul_of_nonneg_left h hr, mul_le_mul_of_nonneg_right h' hz.le]
  field_simp
  simpa only [mul_comm] using b

-- Normalization by the square root of the reflected mixture.
theorem commonMagneticCancellation {ι : Type*} (s : Finset ι) (w t : ι → ℝ)
    (b x : ℝ) (hw : ∑ i ∈ s, w i = 1) :
    (b+x)-(∑ i ∈ s, w i*(b+t i))=x-∑ i ∈ s, w i*t i := by
  simp only [mul_add, sum_add_distrib, ← sum_mul, hw, one_mul]
  ring

theorem conditionalScore (p m b t u : ℝ) (hp : 0 < p) (hm : 0 < m) :
    (p*(b+t))/p - (2*m*(b+u))/(2*m) = t-u := by field_simp; ring

theorem unitDensityCell (p m : ℝ) (hm : 0 < m) :
    m*(p/Real.sqrt m)^2=p^2 := by
  rw [div_pow, Real.sq_sqrt hm.le]
  field_simp

theorem dirichletCell (p m d g : ℝ) (hm : 0 < m) :
    m*d*((p/Real.sqrt m)*g)^2=p^2*d*g^2 := by
  rw [mul_pow, div_pow, Real.sq_sqrt hm.le]
  field_simp

theorem forceSpread {ι : Type*} (s : Finset ι) (w f : ι → ℝ)
    (hw : ∑ i ∈ s, w i = 1) (u : ℝ) (hu : ∑ i ∈ s, w i*f i = u) :
    ∑ i ∈ s, w i*(f i-u)^2=(∑ i ∈ s, w i*(f i)^2)-u^2 := by
  calc
    _ = ∑ i ∈ s, (w i*(f i)^2-2*u*(w i*f i)+w i*u^2) :=
      sum_congr rfl (fun _ _ => by ring)
    _ = _ := by
      rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, ← sum_mul, hw, hu]
      ring

theorem lowModesPay (r e low a : ℝ) (hr : 0 < r) (h : r*(1-low) ≤ e)
    (hl : low ≤ a) : 1-e/r ≤ a := by
  have b : 1-low ≤ e/r := by
    rw [le_div_iff₀ hr, mul_comm]; exact h
  linarith

theorem heatPair {ι : Type*} (s : Finset ι) (w a : ι → ℝ) (h l : ℝ)
    (hh : ∑ i ∈ s, (w i)^2 ≤ h) (hl : ∑ i ∈ s, (a i)^2 ≤ l) :
    (∑ i ∈ s, w i*a i)^2 ≤ h*l :=
  (sum_mul_sq_le_sq_mul_sq s w a).trans
    (mul_le_mul hh hl (sum_nonneg fun _ _ => sq_nonneg _)
      ((sum_nonneg fun _ _ => sq_nonneg _).trans hh))

theorem logAffinity (a u l : ℝ) (ha : 0 < a) (h : a^2 ≤ l)
    (h' : -u/2 ≤ Real.log a) : -Real.log l ≤ u := by
  have hp := Real.log_le_log (by positivity : 0 < a^2) h
  rw [Real.log_pow] at hp
  norm_num at hp
  linarith

theorem fisherRate (f h : ℝ) (hf : 0 ≤ h) : -2*(h+2*f) ≤ -4*f := by linarith

theorem entropyToArea (i r : ℝ) (h : i ≤ r/4) (g : ℝ)
    (h' : r = 4*g) : i ≤ g := by linarith

theorem pushedScore (a h r : ℝ) (hr : r ≠ 0) :
    r^2*(a*(h/r))^2=(a*h)^2 := by field_simp

theorem energyBarrier (lam I W C : ℝ) (hl : -Real.log lam ≤ I)
    (hi : I ≤ W) (hw : W ≤ C) (hp : 0 < lam) : Real.exp (-C) ≤ lam := by
  rw [← Real.le_log_iff_exp_le hp]
  linarith

-- The rank-one exterior counterexample is strictly positive.
theorem commonRow (n a d : ℝ) (hn : 0 < n) (ha : 0 < a)
    (hd : 0 < d) :
    n^2*a^2 / (n^2*a^2+n*d^2)=n*a^2/(n*a^2+d^2) := by field_simp

theorem commonRatio (n a d : ℝ) (hn : 0 < n) (ha : 0 < a) :
    1-n*a^2/(n*a^2+d^2)=d^2/(n*a^2+d^2) := by field_simp; ring


-- True one-arm score and the variance recovered by conditioning both arms.
theorem normalizeTwoScores (a b c : ℝ) :
    (a+b-c)^2 = ((a-c/2)+(b-c/2))^2 := by ring

theorem scoreGap (A B C : ℝ) :
    4*(A-(A+2*B+C)/4)=(2*A-2*B)+(A-C) := by ring

theorem scorePairBounds (A B C : ℝ) (hb : 0 ≤ B) (hc : 0 ≤ C)
    (h₁ : B ≤ A) (h₂ : C ≤ A) :
    A/4 ≤ (A+2*B+C)/4 ∧ (A+2*B+C)/4 ≤ A := by
  constructor <;> linarith

theorem commonForceDrop (b t v : ℝ) : (b+t)-2*(b+v)/2=t-v := by ring

theorem likelihoodSplit (p q m : ℝ) (hp : 0 < p) (hq : 0 < q) (hm : 0 < m) :
    Real.log (p/m)=Real.log (p/q)+Real.log (q/m) := by
  rw [Real.log_div hp.ne' hm.ne', Real.log_div hp.ne' hq.ne',
    Real.log_div hq.ne' hm.ne']
  ring

theorem lowEnergyTest (J d f V : ℝ) (hj : J+d ≤ f) (hf : f ≤ V) (hd : 0 ≤ d) :
    J ≤ V := by linarith

theorem projectionHigh {ι : Type*} (s : Finset ι) (p f u : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (h : ∑ i ∈ s, p i*(f i)^2 = 1) :
    (∑ i ∈ s, p i*f i*u i)^2 ≤ ∑ i ∈ s, p i*(u i)^2 := by
  have a := sum_sq_le_sum_mul_sum_of_sq_le_mul
    (r := fun i => p i*f i*u i) (f := fun i => p i*(f i)^2)
    (g := fun i => p i*(u i)^2) s
    (fun i hi => mul_nonneg (hp i hi) (sq_nonneg _))
    (fun i hi => mul_nonneg (hp i hi) (sq_nonneg _))
    (fun _ _ => le_of_eq (by ring))
  simpa only [h, one_mul] using a

theorem spectralTail (d u e m : ℝ) (hu : u ≤ 1) (he : 0 ≤ e)
    (h : d ≤ (u+e)^2) (hm : 1-d ≤ m) :
    1-u^2 ≤ m+2*e+e^2 := by nlinarith [mul_le_mul_of_nonneg_right hu he]

theorem entropyChain (a b c d : ℝ)
    (h : d=a+2*b-c) (hc : 0 ≤ c) (f : ℝ) (h₂ : a/2+b ≤ f) :
    d ≤ 2*f := by linarith

theorem scaleEquation (a b h v : ℝ) (ha : 0 < a) (hb : 0 < b)
    (hh : 0 < h) (hv : 0 < v) :
    (a*b*h)/(a*v)=b*h/v := by field_simp

-- DH49 at one pair (the density R may include any exterior normalization).
theorem pairedOdds (a c h m n v w k l r : ℝ)
    (ha : 0 < a) (hc : 0 < c) (hm : 0 < m) (hn : 0 < n)
    (hv : 0 < v) (hw : 0 < w) (hk : 0 < k) (hl : 0 < l) (hr : 0 < r) :
    (a*h*c/r)/((a*m/(v*k))*(c*n/(w*l)))=(v*h*w/r)*(k/m)*(l/n) := by
  field_simp

theorem auxiliarySquare {ι : Type*} (s : Finset ι) (u v : ι → ℝ)
    (hp : ∀ i ∈ s, 0 < u i) (h : ∑ i ∈ s, (v i)^2 = 1) :
    ∑ i ∈ s, (u i)^2*(v i/u i)^2=1 := by
  refine Eq.trans ?_ h
  exact sum_congr rfl (fun i hi => by have e := hp i hi; field_simp)

theorem rowProjection {ι κ : Type*} (s : Finset ι) (t : Finset κ)
    (p : ι → ℝ) (x : κ → ℝ) (k : ι → κ → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i)
    (hk : ∀ i ∈ s, ∀ j ∈ t, 0 ≤ k i j)
    (h : ∀ i ∈ s, ∑ j ∈ t, k i j=1)
    (hx : ∑ j ∈ t, (∑ i ∈ s, p i*k i j)*(x j)^2 = 1) :
    ∑ i ∈ s, p i*(∑ j ∈ t, k i j*x j)^2 ≤ 1 := by
  calc
    _ ≤ ∑ i ∈ s, p i*∑ j ∈ t, k i j*(x j)^2 := by
      refine sum_le_sum (fun i hi => mul_le_mul_of_nonneg_left ?_ (hp i hi))
      exact weightedJensen t (k i) x (hk i hi) (h i hi)
    _ = 1 := by
      simp only [mul_sum, ← mul_assoc]
      rw [sum_comm]
      simpa only [sum_mul] using hx

theorem mirrorProduct {ι : Type*} (s : Finset ι) (p : ι → ι → ℝ) (x : ι → ℝ)
    (hp : ∀ i ∈ s, ∀ j ∈ s, 0 ≤ p i j)
    (hs : ∀ i ∈ s, ∀ j ∈ s, p i j=p j i)
    (hx : ∑ i ∈ s, (∑ j ∈ s, p i j)*(x i)^2 ≤ 1) :
    ∑ i ∈ s, ∑ j ∈ s, p i j*x i*x j ≤ 1 := by
  have h₁ : ∑ i ∈ s, ∑ j ∈ s, p i j*(x i)^2 ≤ 1 := by
    simpa only [sum_mul] using hx
  have h₂ : ∑ i ∈ s, ∑ j ∈ s, p i j*(x j)^2 ≤ 1 := by
    rw [sum_comm]
    refine le_trans ?_ h₁
    exact le_of_eq (sum_congr rfl (fun i hi => sum_congr rfl
      (fun j hj => by rw [hs j hj i hi])))
  have e : 2*(∑ i ∈ s, ∑ j ∈ s, p i j*x i*x j) ≤
       (∑ i ∈ s, ∑ j ∈ s, p i j*(x i)^2)+(∑ i ∈ s, ∑ j ∈ s, p i j*(x j)^2) := by
    simp only [mul_sum, ← sum_add_distrib]
    refine sum_le_sum (fun i hi => sum_le_sum (fun j hj => ?_))
    nlinarith only [mul_nonneg (hp i hi j hj) (sq_nonneg (x i-x j))]
  linarith

theorem halfExponent {ι : Type*} (s : Finset ι) (p x y : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hx : ∀ i ∈ s, 0 ≤ x i) (hy : ∀ i ∈ s, 0 ≤ y i)
    (h₁ : ∑ i ∈ s, p i*x i = 1) (h₂ : ∑ i ∈ s, p i*y i ≤ 1) :
    ∑ i ∈ s, p i*Real.sqrt (x i*y i) ≤ 1 := by
  have b := sum_sq_le_sum_mul_sum_of_sq_le_mul
    (r := fun i => p i*Real.sqrt (x i*y i)) (f := fun i => p i*x i)
    (g := fun i => p i*y i) s
    (fun i hi => mul_nonneg (hp i hi) (hx i hi))
    (fun i hi => mul_nonneg (hp i hi) (hy i hi))
    (fun i hi => le_of_eq (by
      rw [mul_pow, Real.sq_sqrt (mul_nonneg (hx i hi) (hy i hi))]
      ring))
  rw [h₁, one_mul] at b
  nlinarith [b.trans h₂]

theorem twoArmsTail (x y d s j : ℝ)
    (hx : x ≤ d) (hy : y ≤ d) (h : (j-x-y)/2 ≤ s) : j ≤ 2*d+2*s := by linarith

theorem trialTail (x y z d s : ℝ) (h₁ : y-x ≥ -s) (h₂ : z-y ≥ -s)
    (h : z ≤ d) : x ≤ d+2*s := by linarith

theorem fittedSquare {ι : Type*} (s : Finset ι) (w f : ι → ℝ) (m a : ℝ)
    (hw : ∑ i ∈ s, w i = 1) (hm : ∑ i ∈ s, w i*f i=m) :
    ∑ i ∈ s, w i*(f i-a)^2 =
       (∑ i ∈ s, w i*(f i-m)^2)+(m-a)^2 := by
  rw [forceSpread s w f hw m hm]
  calc
    _ = ∑ i ∈ s, (w i*(f i)^2-2*a*(w i*f i)+w i*a^2) :=
      sum_congr rfl (fun _ _ => by ring)
    _ = _ := by
      rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, ← sum_mul, hw, hm]
      ring


-- DH55-61. The variable u is the positive cube root of b/s.
theorem precisionRectangle (i zeroA zeroB both cost : ℝ)
    (h : i-zeroA-zeroB+both=cost) (ha : both ≤ zeroA)
    (hb : 0 ≤ zeroB) (hc : 0 ≤ both) :
    i=cost+(zeroA+zeroB-both) ∧ 0 ≤ zeroA+zeroB-both ∧
      zeroA+zeroB-both ≤ zeroA+zeroB := by
  constructor
  · linarith
  · constructor <;> linarith

theorem overheadBound (a b c d e : ℝ)
    (ha : a ≤ d) (hb : b ≤ e) (hc : 0 ≤ c) : a+b-c ≤ d+e := by linarith

theorem transportedChord (d d' noise : ℝ)
    (hd : d ≤ d'+noise) (he : d' ≤ noise) : d ≤ 2*noise := by linarith

theorem ceilWindow (h u : ℝ) (hu : 1 ≤ u) (hceil : h ≤ u+1) :
    h ≤ 2*u := by linarith

theorem windowBias (h u b : ℝ) (hh : 0 ≤ h) (hub : h ≤ 2*u) (hb : 0 < b) :
    h^2/b ≤ 4*(u^2/b) := by
  rw [← mul_div_assoc]
  exact div_le_div_of_nonneg_right (by nlinarith) hb.le

theorem windowVariance (s b h u : ℝ) (hs : 0 < s) (hb : 0 < b)
    (hu : 1 ≤ u) (hh : u ≤ h) (he : b=s*u^3) :
    1/(s*h) ≤ u^2/b := by
  have hp : 0 < h := by linarith
  rw [div_le_div_iff₀ (by positivity) hb]
  nlinarith only [he, mul_le_mul_of_nonneg_left hh
    (show 0 ≤ s*u^2 by positivity)]

theorem wireVariance (s u b : ℝ) (hs : 0 ≤ s) (hu : 1 ≤ u) (hb : 0 < b) :
    1/(s+b) ≤ u^2/b := by
  rw [div_le_div_iff₀ (by positivity) hb]
  have e : 1 ≤ u^2 := by nlinarith
  nlinarith [mul_le_mul_of_nonneg_right e hb.le, mul_nonneg hs (sq_nonneg u)]

theorem smallPrecision (b u : ℝ) (hb : 0 < b) (h : b ≤ u^2) :
    1 ≤ u^2/b := (one_le_div hb).mpr h

theorem lowWeightMass (q b : ℝ) (hq : 0 < q) (hb : 0 < b) :
    (q^2/b)*(3*b/q^2)=3 := by field_simp

theorem costPerSide {ι : Type*} (s : Finset ι) (w : ι → ℝ)
    (h : ∀ i ∈ s, 6 ≤ w i ∧ w i ≤ 7) :
    6*(s.card : ℝ) ≤ ∑ i ∈ s, w i ∧
    ∑ i ∈ s, w i ≤ 7*(s.card : ℝ) := by
  have a := sum_le_sum (s:=s) (f:=fun _ => (6 : ℝ)) (g:=w) (fun i hi => (h i hi).1)
  have b := sum_le_sum (s:=s) (f:=w) (g:=fun _ => (7 : ℝ)) (fun i hi => (h i hi).2)
  constructor
  · simpa [mul_comm] using a
  · simpa [mul_comm] using b

theorem centeredProjection (p q c w : ℝ) : (p-c)*w-(q-c)*w = (p-q)*w := by ring

theorem shellProjection (p q r s : ℝ) (hp : p ≤ r) (hq : s ≤ q) :
    p-q ≤ r-s := by linarith


-- Positive arm swaps, with x,y the two evaluations at the first arm.
theorem exchangeSplit (x y r t q : ℝ)
    (hx : 0 < x) (hy : 0 < y) (ht : 0 < t) (hq : 0 < q) :
    x*r/q*(y/x)^2 = y*t/q*(x*r/(y*t)*(y/x)^2) := by
  field_simp

theorem exchangeSquare (x y r t : ℝ)
    (hx : 0 < x) (hy : 0 < y) (ht : 0 < t) :
    x*r*(x*r/(y*t)*(y/x)^2) = y*t*(r/t)^2 := by
  field_simp

theorem exchangeAverage {ι κ : Type*} (s : Finset ι) (t : Finset κ)
    (p : ι → κ → ℝ) (x : ι → κ → ℝ) (f : ι → ℝ) (g : κ → ℝ)
    (hp : ∀ i ∈ s, ∑ j ∈ t, p i j = 0) (hq : ∀ j ∈ t, ∑ i ∈ s, p i j = 0) :
    (∑ i ∈ s, ∑ j ∈ t, p i j*(x i j+f i+g j)) =
        ∑ i ∈ s, ∑ j ∈ t, p i j*x i j := by
  have hf : ∑ i ∈ s, ∑ j ∈ t, p i j*f i = 0 := by
    refine sum_eq_zero (fun i hi => ?_)
    rw [← sum_mul, hp i hi, zero_mul]
  have hg : ∑ i ∈ s, ∑ j ∈ t, p i j*g j = 0 := by
    rw [sum_comm]
    refine sum_eq_zero (fun j hj => ?_)
    rw [← sum_mul, hq j hj, zero_mul]
  simp only [mul_add, sum_add_distrib, hf, hg, add_zero]

theorem exchangeOverlap {ι : Type*} (s : Finset ι) (x y r t : ι → ℝ)
    (hx : ∀ i ∈ s, 0 ≤ x i) (hy : ∀ i ∈ s, 0 ≤ y i)
    (hr : ∀ i ∈ s, 0 ≤ r i) (ht : ∀ i ∈ s, 0 ≤ t i) :
    (∑ i ∈ s, Real.sqrt (x i*r i)*Real.sqrt (y i*t i))^2 ≤
    (∑ i ∈ s, Real.sqrt (x i*y i)*r i)*(∑ i ∈ s, Real.sqrt (x i*y i)*t i) := by
  refine sum_sq_le_sum_mul_sum_of_sq_le_mul s
    (fun i hi => mul_nonneg (Real.sqrt_nonneg _) (hr i hi))
    (fun i hi => mul_nonneg (Real.sqrt_nonneg _) (ht i hi)) ?_
  intro i hi
  apply le_of_eq
  rw [mul_pow, Real.sq_sqrt (mul_nonneg (hx i hi) (hr i hi)),
      Real.sq_sqrt (mul_nonneg (hy i hi) (ht i hi))]
  calc
    _ = (Real.sqrt (x i*y i))^2 * (r i*t i) := by
      rw [Real.sq_sqrt (mul_nonneg (hx i hi) (hy i hi))]
      ring
    _ = _ := by ring

theorem exchangeTail (x y d s : ℝ) (h : x/2-y ≤ s) (hy : y ≤ d) :
    x ≤ 2*d+2*s := by linarith

theorem exchangeClip (x : ℝ) :
    min 1 x ≤ x ∧ x ≤ min 1 x + (if 1 < x then x else 0) := by
  by_cases h : 1 < x
  · simp only [min_eq_left h.le, if_pos h]
    constructor <;> linarith
  · simp [min_eq_right (le_of_not_gt h), h]

#print axioms recoverIncrement
#print axioms recoverGauge
#print axioms clearWire
#print axioms lastWire
#print axioms updateChild
#print axioms preserveIncrement
#print axioms doubleFace
#print axioms closeFace
#print axioms chordBudget
#print axioms sixIncidences
#print axioms tiltDerivative
#print axioms integratedTilt
#print axioms weightedCS
#print axioms weightedJensen
#print axioms radialDirection
#print axioms shiftPositive
#print axioms radialBound
#print axioms posteriorBound
#print axioms scaleSmall
#print axioms scaleWidth
#print axioms scaleLarge
#print axioms badRadiusWeight
#print axioms badCorrection
#print axioms logWidth
#print axioms scaleTotal
#print axioms volumeProduct
#print axioms conditionalRoots
#print axioms covCentered
#print axioms normalizeCov
#print axioms cancelWeights
#print axioms measuredTilt
#print axioms densityAtObs
#print axioms twoNoiseCost
#print axioms truncationWeight
#print axioms shellAccount
#print axioms mixtureMean
#print axioms mixturePair
#print axioms mirrorPSD
#print axioms restrictCell
#print axioms lowPart
#print axioms highPart
#print axioms highMass
#print axioms addNormBound
#print axioms columnMass
#print axioms finiteFold
#print axioms gramAverage
#print axioms gramContract
#print axioms finitelyManyModes
#print axioms affinityLower
#print axioms affinityUpper
#print axioms kernelSwapCost
#print axioms splitDensity
#print axioms splitGood
#print axioms splitBad
#print axioms visibleWeight
#print axioms selectedEntryLoss
#print axioms traceLossCell
#print axioms traceLossSum
#print axioms traceQuotient
#print axioms commonMagneticCancellation
#print axioms conditionalScore
#print axioms unitDensityCell
#print axioms dirichletCell
#print axioms forceSpread
#print axioms lowModesPay
#print axioms heatPair
#print axioms logAffinity
#print axioms fisherRate
#print axioms entropyToArea
#print axioms pushedScore
#print axioms energyBarrier
#print axioms commonRow
#print axioms commonRatio
#print axioms normalizeTwoScores
#print axioms scoreGap
#print axioms scorePairBounds
#print axioms commonForceDrop
#print axioms likelihoodSplit
#print axioms lowEnergyTest
#print axioms projectionHigh
#print axioms spectralTail
#print axioms entropyChain
#print axioms scaleEquation
#print axioms pairedOdds
#print axioms auxiliarySquare
#print axioms rowProjection
#print axioms mirrorProduct
#print axioms halfExponent
#print axioms twoArmsTail
#print axioms trialTail
#print axioms fittedSquare
#print axioms precisionRectangle
#print axioms overheadBound
#print axioms transportedChord
#print axioms ceilWindow
#print axioms windowBias
#print axioms windowVariance
#print axioms wireVariance
#print axioms smallPrecision
#print axioms lowWeightMass
#print axioms costPerSide
#print axioms centeredProjection
#print axioms shellProjection

#print axioms exchangeSplit
#print axioms exchangeSquare
#print axioms exchangeAverage
#print axioms exchangeOverlap
#print axioms exchangeTail
#print axioms exchangeClip

end Domain215
