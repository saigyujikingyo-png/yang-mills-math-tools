import Mathlib.Analysis.MeanInequalities
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite inequalities for ordinary conditional channels and half-circle splices. -/
noncomputable section
namespace Incidence179
open Finset

theorem splitCollision (p : ℝ) :
    p - p^2/2 = p/2 + p*(1-p)/2 := by ring

theorem probabilityProduct {ι : Type*} (s : Finset ι) (x : ι → ℝ)
    (h : ∀ i ∈ s, 0 ≤ x i) (h' : ∀ i ∈ s, x i ≤ 1) :
    0 ≤ ∏ i ∈ s, x i ∧ ∏ i ∈ s, x i ≤ 1 :=
  ⟨prod_nonneg h, prod_le_one h h'⟩

theorem powerGap (a : ℝ) (h : 0 ≤ a) (h' : a ≤ 1) (n : ℕ) :
    1-a^n ≤ n*(1-a) := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [pow_succ, Nat.cast_succ]
    have k : a^n ≤ 1 := pow_le_one₀ h h'
    nlinarith [mul_nonneg (sub_nonneg.mpr k) (sub_nonneg.mpr h')]

theorem skippedSteps {ι : Type*} (s : Finset ι) (x : ι → ℝ)
    (hs : s.card ≠ 0) (hx : ∀ i ∈ s, 0 ≤ x i) (hu : ∀ i ∈ s, x i ≤ 1) (n : ℕ) :
    1 - (s.card : ℝ)⁻¹ * ∑ i ∈ s, (x i)^(n*s.card)
      ≤ n * (1-∏ i ∈ s, x i) := by
  have hn : (s.card : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr hs
  have hw : ∑ _i ∈ s, (s.card : ℝ)⁻¹ = 1 := by
    rw [sum_const, nsmul_eq_mul, mul_inv_cancel₀ hn]
  obtain ⟨hp,hq⟩ := probabilityProduct s x hx hu
  have am := Real.geom_mean_le_arith_mean_weighted s
    (fun _i => (s.card : ℝ)⁻¹) (fun i => ((x i)^n)^s.card)
    (fun _i _ => by positivity) hw (fun i hi => pow_nonneg (pow_nonneg (hx i hi) n) _)
  have hpow : (∏ i ∈ s, (((x i)^n)^s.card)^((s.card : ℝ)⁻¹))
      = (∏ i ∈ s, x i)^n := by
    rw [← prod_pow]
    exact prod_congr rfl fun i hi => Real.pow_rpow_inv_natCast (pow_nonneg (hx i hi) n) hs
  rw [hpow, ← mul_sum] at am
  simp_rw [pow_mul]
  linarith [powerGap _ hp hq n]

theorem signWeights (g : ℝ) (h : -1 ≤ g) (h' : g ≤ 1) :
    0 ≤ (1-g)/2 ∧ 0 ≤ (1+g)/2 ∧ (1-g)/2 + (1+g)/2 = 1 ∧
      (1+g)/2 - (1-g)/2 = g := by
  refine ⟨by linarith, by linarith, ?_, ?_⟩ <;> ring

theorem signVariance (a g : ℝ) :
    (1+g)/2 * (a-a*g)^2 + (1-g)/2 * (-a-a*g)^2 = a^2*(1-g^2) := by ring

theorem localCollision (p : ℝ) (hu : p ≤ 1) (r : ℕ) :
    (r+1 : ℝ)*p*(1-p)^r ≤ 1 := by
  induction r with
  | zero => simpa
  | succ r ih =>
    have hpow := pow_nonneg (sub_nonneg.mpr hu) r
    have aux : (r+1 : ℝ)*p*(1-p)^r + (1-p)^(r+1) ≤ 1 := by
      clear ih hpow
      induction r with
      | zero => simp
      | succ k hk =>
        rw [Nat.cast_succ, pow_succ (1-p) (k+1), pow_succ (1-p) k]
        rw [pow_succ] at hk
        have ht : 0 ≤ ((k : ℝ)+1)*p^2*(1-p)^k := by
          have := sub_nonneg.mpr hu
          positivity
        linarith
    rw [Nat.cast_succ, pow_succ]
    rw [pow_succ] at aux
    have hn : 0 ≤ ((r : ℝ)+1)*p^2*(1-p)^r := by positivity
    have hk := mul_nonneg hpow (sq_nonneg (1-p))
    linarith

theorem cellMass {ι : Type*} (s : Finset ι) (p : ι → ℝ) (m : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hm : ∀ i ∈ s, p i ≤ m) :
    ∑ i ∈ s, (p i)^2 ≤ (∑ i ∈ s, p i)*m := by
  rw [sum_mul]
  exact sum_le_sum fun i hi => by
    rw [sq]
    exact mul_le_mul_of_nonneg_left (hm i hi) (hp i hi)

theorem cellLoss (a m e : ℝ) (hm : 0 ≤ m) (h : a^2-a*m ≤ e) (he : 0 ≤ e) :
    (max (a-m) 0)^2 ≤ e := by
  rcases le_total m a with hma|hma
  · rw [max_eq_left (by linarith : 0 ≤ a-m)]
    nlinarith [mul_nonneg hm (sub_nonneg.mpr hma)]
  · rw [max_eq_right (by linarith : a-m ≤ 0)]
    simpa

theorem rootSeparation (q : ℕ) (a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hq : 0 < q) : a^q+b^q ≤ (a+b)^q := by
  induction q with
  | zero => omega
  | succ k ih =>
    by_cases h : k = 0
    · simp [h]
    have h₁ := mul_le_mul_of_nonneg_right (ih (by omega)) (add_nonneg ha hb)
    rw [pow_succ, pow_succ b, pow_succ (a+b)]
    linarith [mul_nonneg (pow_nonneg ha k) hb, mul_nonneg (pow_nonneg hb k) ha]

theorem truncatedMass (m t e : ℝ) (ht' : t^2 ≤ e) :
    1-m^2 ≤ 1-(max m t)^2+e := by
  rcases le_total t m with h|h
  · rw [max_eq_left h]
    nlinarith
  · rw [max_eq_right h]
    nlinarith

theorem orbitPrice (d count : ℝ) (h : (d = 0 ∧ count = 0) ∨
    (d = 1 ∧ count = 4) ∨ (d = 2 ∧ count = 6) ∨ (d = 3 ∧ count = 7)) :
    count/4 ≤ d ∧ d ≤ 3*count/7 := by
  rcases h with ⟨rfl,rfl⟩|⟨rfl,rfl⟩|⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> norm_num

theorem smallNormLoss (a m : ℝ) (h : a ≤ m/2) : m ≤ 2*|a-m| := by
  linarith [neg_le_abs (a-m)]

theorem angleLoss (a b m t : ℝ)
    (h : m ≤ 2*a*b) (ht : 0 ≤ t) :
    2*m*t ≤ a^2+b^2-2*a*b*(1-2*t) := by
  nlinarith [mul_le_mul_of_nonneg_right h ht, sq_nonneg (a-b)]

theorem weightedThreshold (m c δ : ℝ) (h : δ ≤ m) (hd : 0 ≤ δ)
    (hc : c ≤ 1-δ) : δ^2 ≤ m*(1-c) := by
  nlinarith [mul_le_mul_of_nonneg_left h hd,
    mul_le_mul_of_nonneg_left hc (show 0 ≤ m by linarith)]

theorem rectangleIdentity (a b c d : ℝ)
    (ha : a^2 = 1) (hb : b^2 = 1) (hc : c^2 = 1) (hd : d^2 = 1) :
    (a*d-b*c)^2 = 2*(1-a*b*c*d) := by
  rw [sub_sq, mul_pow, mul_pow, ha, hb, hc, hd]
  ring

theorem exactAnchor (a b c d : ℝ)
    (hd : d^2 = 1) (h : a*d = b*c) : a = b*c*d := by
  rw [← h, mul_assoc, ← sq, hd, mul_one]

theorem spectralCost {ι : Type*} (s : Finset ι) (p : ι → ℝ)
    (a : ι) (ha : a ∈ s) (hp : ∀ i ∈ s, 0 ≤ p i)
    (hu : ∀ i ∈ s, p i ≤ p a) (hn : ∑ i ∈ s, p i = 1) :
    1-p a ≤ 1-∑ i ∈ s, (p i)^2 ∧ 1-∑ i ∈ s, (p i)^2 ≤ 2*(1-p a) := by
  have h := cellMass s p (p a) hp hu
  rw [hn] at h
  have h' : (p a)^2 ≤ ∑ i ∈ s, (p i)^2 :=
    single_le_sum (fun i _ => sq_nonneg (p i)) ha
  constructor <;> nlinarith [sq_nonneg (p a-1)]

theorem distinctMax (a b : ℝ) (ha : 1/2 ≤ a) (hb : b ≤ 1/2) :
    a*b+(1-a)*(1-b) ≤ 1/2 := by
  nlinarith [mul_nonneg (sub_nonneg.mpr ha) (sub_nonneg.mpr hb)]

theorem smallAnchor (t d s : ℝ) (ht : 0 ≤ t) (hd : t^2 = d)
    (hs : s ≤ 3*t/2) (hk : d ≤ 1/36) :
    3*(d+s) ≤ 6*t := by
  nlinarith

theorem largeAnchor (t u v : ℝ) (ht : 0 ≤ t)
    (hu : 3*t/2 < u) (hv : 3*t/2 < v) :
    9*t^2 < 4*u*v := by
  nlinarith [mul_lt_mul_of_pos_right hv (by linarith : 0 < u),
    mul_le_mul_of_nonneg_right hu.le ht]

theorem reflectionLoss (t d w : ℝ) (ht : 0 ≤ t) (hd : 0 ≤ d)
    (h : -4*d ≤ 1-2*w) (f : w ≤ 2*t ∨ 1-t ≤ w) :
    w ≤ 2*t+4*d := by
  rcases f with h'|h' <;> linarith

theorem activeTail (m u t : ℝ) (h : m ≤ 2*t ∨ 1-u ≤ t)
    (ht : 0 ≤ t) : min m (1-u) ≤ 2*t := by
  rcases h with h'|h'
  · exact (min_le_left _ _).trans h'
  · exact (min_le_right _ _).trans (by linarith)

theorem twoLabelCollision (a b : ℝ) :
    (a+b)^2/2 ≤ a^2+b^2 := by nlinarith [sq_nonneg (a-b)]

theorem twoCutVariance (v b d c : ℝ) (h : 0 ≤ v-b-d+2*c) :
    v ≤ (v-b)+(v-d)+2*c := by linarith

theorem conditionalSquare {ι : Type*} (s : Finset ι) (p x : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hn : ∑ i ∈ s, p i = 1) :
    (∑ i ∈ s, p i*x i)^2 ≤ ∑ i ∈ s, p i*(x i)^2 := by
  let m := ∑ i ∈ s, p i*x i
  have h : 0 ≤ ∑ i ∈ s, p i * (x i - m)^2 :=
    sum_nonneg fun i hi => mul_nonneg (hp i hi) (sq_nonneg _)
  have eq : (∑ i ∈ s, p i * (x i - m)^2) =
      ∑ i ∈ s, p i*(x i)^2 - 2*m*(∑ i ∈ s, p i*x i) + m^2*(∑ i ∈ s, p i) := by
    rw [mul_sum _ _ (2*m), mul_sum _ _ (m^2), ← sum_sub_distrib, ← sum_add_distrib]
    exact sum_congr rfl fun _ _ => by ring
  rw [eq, hn] at h
  dsimp [m] at h
  linarith

theorem orientationCost (x : ℝ) (h : |x| ≤ 1) :
    1-|x| ≤ 1-x^2 := by
  nlinarith [abs_nonneg x, sq_abs x]

theorem signCycle (x y : ℝ) (hx : x^2 = 1) (hy : y^2 = 1) :
    x*y*(x*y) = 1 := by
  rw [← sq, mul_pow, hx, hy, one_mul]

theorem positiveProduct (a b c : ℝ) :
    0 ≤ a^2*b^2*c^2 := by positivity

theorem rootSignMoment (x y z : ℝ)
    (h : |x+y| ≤ 1+z) (h' : |x-y| ≤ 1-z) :
    |x|+|y| ≤ 1+|z| := by
  obtain ⟨ha,hb⟩ := abs_le.mp h
  obtain ⟨hc,hd⟩ := abs_le.mp h'
  rcases le_total 0 x with h₁|h₁ <;> rcases le_total 0 y with h₂|h₂ <;>
    first | rw [abs_of_nonneg h₁,abs_of_nonneg h₂]
          | rw [abs_of_nonneg h₁,abs_of_nonpos h₂]
          | rw [abs_of_nonpos h₁,abs_of_nonneg h₂]
          | rw [abs_of_nonpos h₁,abs_of_nonpos h₂]
  all_goals linarith [le_abs_self z, neg_le_abs z]

theorem twoClassPrice (x : ℝ) (h : x < 1) :
    (1+x)^2 < 2*(1+x^2) := by
  nlinarith [sq_pos_of_pos (show 0 < 1-x by linarith)]

theorem excludeZeroSecond (a b p : ℝ) (hp : p = a/2+2*b/3)
    (h : a ≤ 2*p*(1-p)) : 3*p^2/2 ≤ b := by linarith

theorem orXor (t : ℝ) :
    (1-(1-t)^2) - 2*t*(1-t) = t^2 := by ring

theorem rectangleOr (t : ℝ) :
    1-2*(2*t*(1-t))^2 = 1-8*t^2*(1-t)^2 := by ring

theorem thermalDifference (x : ℝ) :
    (1+3*x)*(1+3*x^3)-(1+3*x^2)^2 = 3*x*(1-x)^2 := by ring

theorem magneticRatio (a b : ℝ) (h : a ≠ b) :
    4*a*b < (a+b)^2 := by nlinarith [sq_pos_of_ne_zero (sub_ne_zero.mpr h)]


theorem weightedOrbit (p t : ℝ) :
    p^2*t = p - p*(1-t) - p*(1-p)*t := by ring

theorem fullPosterior {ι : Type*} (s : Finset ι) (p t : ι → ℝ)
    (hn : ∑ i ∈ s, p i = 1) :
    (∑ i ∈ s, (p i)^2*t i) =
       1-(∑ i ∈ s, p i*(1-t i))-(∑ i ∈ s, p i*(1-p i)*t i) := by
  simp_rw [weightedOrbit]
  rw [sum_sub_distrib, sum_sub_distrib, hn]

theorem weightedUncertainty (p t : ℝ) (hp : 0 ≤ p) (hu : p ≤ 1) (ht : t ≤ 1) :
    p*(1-p)*t ≤ p*(1-p) := by
  nlinarith [mul_nonneg (mul_nonneg hp (sub_nonneg.mpr hu)) (sub_nonneg.mpr ht)]

theorem ballCost {ι : Type*} (s : Finset ι) (p : ι → ℝ) (b r : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (h : ∀ i ∈ s, b*p i ≤ r)
    (hn : ∑ i ∈ s, p i = 1) : b * (∑ i ∈ s, (p i)^2) ≤ r := by
  calc
    _ ≤ ∑ i ∈ s, p i*r := by
      rw [mul_sum]
      apply sum_le_sum
      intro i hi
      nlinarith [mul_le_mul_of_nonneg_left (h i hi) (hp i hi)]
    _ = r := by rw [← sum_mul, hn, one_mul]

theorem positiveCompression (f r q h e : ℝ) (h₁ : 0 ≤ f - 2*r + q)
    (h₂ : h - e ≤ r) (h₃ : q ≤ h) :
    h-2*e ≤ f := by linarith

theorem orbitInformation (p g h k : ℝ) (hp : p ≤ g+k) (hk : 2*k ≤ h) :
    2*p ≤ h+2*g := by linarith

theorem sevenAll (p a : ℝ) (u : 1/4 < p) (h : 6*p ≤ 7*a) :
    3/14 < a := by linarith

theorem sevenFree (p a : ℝ) (u : 1/4 < p) (h : 12*p ≤ 7*a) :
    3/7 < a := by linarith

theorem threeAll (p a : ℝ) (u : 1/4 < p) (h : 2*(p-1/10) ≤ 3*a) :
    1/10 < a := by linarith

theorem threeFree (p a : ℝ) (u : 1/4 < p) (h : 4*p ≤ 3*a) :
    1/3 < a := by linarith


theorem characterLaw {ι : Type*} (s : Finset ι) (p f : ι → ℝ) :
    (∑ i ∈ s, p i*f i)^2 =
    ∑ i ∈ s, ∑ k ∈ s, (p i*p k)*(f i*f k) := by
  rw [sq, sum_mul]
  apply sum_congr rfl
  intro i _hi
  rw [mul_sum]
  apply sum_congr rfl
  intro k _hk
  ring

theorem tripleMoment {ι : Type*} (s : Finset ι) (p f g : ι → ℝ) :
    (∑ i ∈ s, p i*f i)*(∑ i ∈ s, p i*(f i*g i))*(∑ i ∈ s, p i*g i) =
    ∑ i ∈ s, ∑ j ∈ s, ∑ k ∈ s,
      (p i*p j*p k)*((f i*f j)*(g j*g k)) := by
  rw [sum_mul, sum_mul]
  apply sum_congr rfl
  intro i _hi
  conv_lhs =>
    lhs
    rw [mul_sum]
  rw [sum_mul]
  apply sum_congr rfl
  intro j _hj
  rw [mul_sum]
  apply sum_congr rfl
  intro k _hk
  ring

theorem supportProduct (a b c : ℝ) (ha : a ≠ 0) (hb : b ≠ 0)
    (h : a^2*b^2 ≤ c^2) : c ≠ 0 := by
  intro hzero
  rw [hzero] at h
  have hpos := mul_pos (sq_pos_of_ne_zero ha) (sq_pos_of_ne_zero hb)
  linarith

theorem threeBitMargin :
    ((1:ℝ)/2)^2*((1:ℝ)/2)^2 - ((1:ℝ)/5)^2 = 9/400 := by norm_num

theorem subgroupMoment {ι : Type*} (s : Finset ι) (p f g : ι → ℝ)
    (hn : ∑ i ∈ s, p i = 1) (hp : ∀ i ∈ s, 0 ≤ p i)
    (hf : ∀ i ∈ s, f i ≤ 1) (hg : ∀ i ∈ s, g i ≤ 1)
    (hfg : ∀ i ∈ s, f i*g i ≤ 1)
    (h₁ : ∑ i ∈ s, p i*f i = 1) (h₂ : ∑ i ∈ s, p i*g i = 1) :
    ∑ i ∈ s, p i*(f i*g i) = 1 := by
  apply le_antisymm
  · rw [← hn]
    apply sum_le_sum
    intro i hi
    simpa using mul_le_mul_of_nonneg_left (hfg i hi) (hp i hi)
  · calc
      (1 : ℝ) = ∑ i ∈ s, (p i*f i+p i*g i-p i) := by
        rw [sum_sub_distrib, sum_add_distrib, hn, h₁, h₂]
        norm_num
      _ ≤ _ := by
        apply sum_le_sum
        intro i hi
        nlinarith [mul_nonneg (hp i hi) (mul_nonneg
          (sub_nonneg.mpr (hf i hi)) (sub_nonneg.mpr (hg i hi)))]

theorem pairRateTest (a b c : ℝ) (h : 0 < a) (h' : 0 < b) :
    1 ≤ c/(a*b) ↔ a*b ≤ c := by
  rw [le_div_iff₀ (mul_pos h h'), one_mul]

theorem pairRateExcluded : ¬ (1 : ℝ) ≤ (1/5)/((1/2)*(1/2)) := by norm_num

theorem symmetricRates (u v : ℝ) (h : 0 < u) :
    1 ≤ v/u^2 ↔ u^2 ≤ v := by
  rw [le_div_iff₀ (sq_pos_of_pos h), one_mul]

end Incidence179
#print axioms Incidence179.splitCollision
#print axioms Incidence179.probabilityProduct
#print axioms Incidence179.powerGap
#print axioms Incidence179.skippedSteps
#print axioms Incidence179.signWeights
#print axioms Incidence179.signVariance
#print axioms Incidence179.localCollision
#print axioms Incidence179.cellMass
#print axioms Incidence179.cellLoss
#print axioms Incidence179.rootSeparation
#print axioms Incidence179.truncatedMass
#print axioms Incidence179.orbitPrice
#print axioms Incidence179.smallNormLoss
#print axioms Incidence179.angleLoss
#print axioms Incidence179.weightedThreshold
#print axioms Incidence179.rectangleIdentity
#print axioms Incidence179.exactAnchor
#print axioms Incidence179.spectralCost
#print axioms Incidence179.distinctMax
#print axioms Incidence179.smallAnchor
#print axioms Incidence179.largeAnchor
#print axioms Incidence179.reflectionLoss
#print axioms Incidence179.activeTail
#print axioms Incidence179.twoLabelCollision
#print axioms Incidence179.twoCutVariance
#print axioms Incidence179.conditionalSquare
#print axioms Incidence179.orientationCost
#print axioms Incidence179.signCycle
#print axioms Incidence179.positiveProduct
#print axioms Incidence179.rootSignMoment
#print axioms Incidence179.twoClassPrice
#print axioms Incidence179.excludeZeroSecond
#print axioms Incidence179.orXor
#print axioms Incidence179.rectangleOr
#print axioms Incidence179.thermalDifference
#print axioms Incidence179.magneticRatio
#print axioms Incidence179.weightedOrbit
#print axioms Incidence179.fullPosterior
#print axioms Incidence179.weightedUncertainty
#print axioms Incidence179.ballCost
#print axioms Incidence179.positiveCompression
#print axioms Incidence179.orbitInformation
#print axioms Incidence179.sevenAll
#print axioms Incidence179.sevenFree
#print axioms Incidence179.threeAll
#print axioms Incidence179.threeFree
#print axioms Incidence179.characterLaw
#print axioms Incidence179.tripleMoment
#print axioms Incidence179.supportProduct
#print axioms Incidence179.threeBitMargin
#print axioms Incidence179.subgroupMoment
#print axioms Incidence179.pairRateTest
#print axioms Incidence179.pairRateExcluded
#print axioms Incidence179.symmetricRates
