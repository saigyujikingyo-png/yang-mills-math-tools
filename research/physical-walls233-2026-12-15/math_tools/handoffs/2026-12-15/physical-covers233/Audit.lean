import Mathlib.Analysis.MeanInequalities
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- EXV 233. Finite identities and order estimates, with their hypotheses explicit. -/
noncomputable section
namespace Covers233
open Finset
variable {ι κ : Type*}

/- Geometry, the auxiliary maximization and two boundary replicas. -/
theorem columnCost (h r E : ℝ) (hh : 0 < h) (a : r^2 ≤ 2*h*E) :
    r^2/(2*h) ≤ E := by
  rw [div_le_iff₀ (by positivity : 0 < 2*h)]
  linarith

theorem absorbErrors (D e m E M : ℝ) (hd : 0 ≤ D)
    (he : e ≤ D/4) (hm : m ≤ D/4) (a : D-e ≤ E) (b : -m ≤ M) :
    D/2 ≤ E+M ∧ 0 ≤ E+M := by constructor <;> linarith

theorem dualComplete (P u : ℝ) :
    P^2/2 - (u*P-u^2/2) = (P-u)^2/2 := by ring

theorem dualNonneg (a s z E u : ℝ) (h : u*E ≤ a*s*z^2) :
    0 ≤ a*s*z^2-u*E := sub_nonneg.mpr h

theorem dualMajorant (P c B G : ℝ) (hc : 0 ≤ c) (hb : 0 ≤ B)
    (h : P*P-P^2/2+c*B ≤ G) : P^2/2 ≤ G := by
  linarith [mul_nonneg hc hb]

theorem splitWeight (F G : ℝ) (h : F ≤ G) :
    0 ≤ Real.exp (-F) - Real.exp (-G) ∧
    Real.exp (-F) = Real.exp (-G) + (Real.exp (-F) - Real.exp (-G)) := by
  exact ⟨sub_nonneg.mpr (Real.exp_le_exp.mpr (neg_le_neg h)), by ring⟩

theorem badColumnGate (C h b : ℝ) (hh : 0 < h) (hb : 2*C*h^4 ≤ b) :
    C*h - b/h^3 ≤ -b/(2*h^3) := by
  field_simp
  nlinarith

theorem mixedDifference (s₁₁ s₁₂ s₂₁ s₂₂ : ℝ) :
    (s₁₁+s₂₂) - (s₁₂+s₂₁) = (s₁₁-s₂₁) - (s₁₂-s₂₂) := by ring

theorem swapTest (a b x y : ℝ) :
    a*(x-y)+b*(y-x) = (a-b)*(x-y) := by ring

theorem directCircle (J K d₁ d₂ c₁ c₂ : ℝ)
    (h : J = K+d₁-c₁+d₂-c₂) (a : 0 ≤ c₁) (b : 0 ≤ c₂) :
    J ≤ K+d₁+d₂ := by linarith

/- d is the square root of a transfer diagonal. -/
theorem openCap (s d Γ : ℝ) (a : s ≤ d) (b : 0 < d) (c : 0 ≤ Γ) :
    Γ*s/d ≤ Γ := by
  rw [div_le_iff₀ b]
  exact mul_le_mul_of_nonneg_left a c

theorem inverseMoment (s d M Z : ℝ)
    (hs : 0 < s) (hd : 0 < d) (hm : 0 < M) (hz : 0 < Z) :
    (s^2/Z) / ((M/Z)*s/d)^2 = Z*d^2/M^2 := by field_simp

theorem inverseNormalization (t M Z : ℝ) (hm : 0 < M) (hz : 0 < Z) :
    Z*t^2/M^2 = (t^2/Z)/(M/Z)^2 := by field_simp

theorem inverseProjection (s : Finset ι) (p q : ι → ℝ)
    (hp : ∀ i ∈ s, 0 < p i) :
    (∑ i ∈ s, q i)^2 ≤ (∑ i ∈ s, p i) * (∑ i ∈ s, (q i)^2 / p i) := by
  have h := Finset.sum_mul_sq_le_sq_mul_sq s
    (fun i => Real.sqrt (p i)) (fun i => q i / Real.sqrt (p i))
  have a : (∑ i ∈ s, Real.sqrt (p i) * (q i / Real.sqrt (p i))) = ∑ i ∈ s, q i := by
    apply sum_congr rfl
    intro i hi
    have hx := Real.sqrt_pos.2 (hp i hi)
    field_simp
  have b : (∑ i ∈ s, Real.sqrt (p i)^2) = ∑ i ∈ s, p i := by
    exact sum_congr rfl (fun i hi => Real.sq_sqrt (hp i hi).le)
  have c : (∑ i ∈ s, (q i / Real.sqrt (p i))^2) = ∑ i ∈ s, q i^2 / p i := by
    apply sum_congr rfl
    intro i hi
    rw [div_pow, Real.sq_sqrt (hp i hi).le]
  rw [a,b,c] at h
  exact h

theorem endpointPair (a b : ℝ) : a*b ≤ (a^2+b^2)/2 := by nlinarith [sq_nonneg (a-b)]

/- Removing a bridge leaves a product of the two exterior kernels. -/
theorem bridgeCancel (K a b h : ℝ) (hk : 0 < K) (hb : 0 < b) (hh : 0 < h) :
    (a*K/h)/(K/b) = a*b/h := by field_simp

theorem bridgeProduct (s : Finset ι) (t : Finset κ) (a : ι → ℝ)
    (b : κ → ℝ) (ha : ∑ i ∈ s, a i = 1) (hb : ∑ j ∈ t, b j = 1) :
    (∑ i ∈ s, ∑ j ∈ t, a i * b j) = 1 := by
  simp_rw [← Finset.mul_sum, hb, mul_one]
  exact ha

theorem densityRatios (H K u v x y z t w : ℝ)
    (hk : 0 < K) (hv : 0 < v) (hx : 0 < x) (hy : 0 < y)
    (hz : 0 < z) (ht : 0 < t) (hw : 0 < w) :
    ((H*u*w)/(x*y)) / ((K*v*w)/(z*t)) = (H/K)*(u*z*t)/(v*x*y) := by
  field_simp

/- Bellman recursion. The inputs are conditional on the currently available history. -/
theorem exerciseOrContinue (g v b : ℝ) :
    max g v ≤ b ↔ g ≤ b ∧ v ≤ b := max_le_iff

theorem boundedExercise (g v : ℝ) (hg : 0 ≤ g) (hg' : g ≤ 1) (hv : v ≤ 1) :
    0 ≤ max g v ∧ max g v ≤ 1 := by
  exact ⟨hg.trans (le_max_left _ _), max_le hg' hv⟩

theorem privateCoin (a x y b : ℝ) (ha : 0 ≤ a) (ha' : a ≤ 1)
    (hx : x ≤ b) (hy : y ≤ b) : a*x+(1-a)*y ≤ b := by
  linarith [mul_le_mul_of_nonneg_left hx ha,
    mul_le_mul_of_nonneg_left hy (sub_nonneg.mpr ha')]

theorem conditionalChoice (s : Finset ι) (p V U : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (h : ∀ i ∈ s, V i ≤ U i) :
    ∑ i ∈ s, p i*V i ≤ ∑ i ∈ s, p i*U i := by
  exact sum_le_sum (fun i hi => mul_le_mul_of_nonneg_left (h i hi) (hp i hi))

theorem valueTransfer (a b x y t : ℝ) (h : a ≤ x+t) (g : b ≤ y+t) (u : x ≤ b)
    (v : y ≤ a) : |a-b| ≤ t := by rw [abs_le]; constructor <;> linarith

theorem firstHit (s : Finset ι) (p X : ι → ℝ) (c : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hx : ∀ i ∈ s, c ≤ X i) :
    c*(∑ i ∈ s, p i) ≤ ∑ i ∈ s, p i*X i := by
  rw [Finset.mul_sum]
  apply sum_le_sum
  intro i hi
  rw [mul_comm c]
  exact mul_le_mul_of_nonneg_left (hx i hi) (hp i hi)

/- Two changes of measure. epsPlus and epsMinus may be one-sided excesses. -/
theorem domination (p q a f : ℝ) (hf : 0 ≤ f) (hf' : f ≤ 1) :
    p*f ≤ a*(q*f) + max (p-a*q) 0 := by
  have h := mul_le_mul_of_nonneg_right (le_max_left (p-a*q) 0) hf
  have r := mul_le_mul_of_nonneg_left hf' (le_max_right (p-a*q) 0)
  linarith

theorem highCharge (p q a : ℝ) (h : 2*a*q ≤ p) :
    p ≤ 2*max (p-a*q) 0 := by linarith [le_max_left (p-a*q) 0]

theorem twoTransfers (p q r u a t s : ℝ) (ha : 0 ≤ a)
    (h : p ≤ a*q+t) (k : q ≤ r) (b : r ≤ a*u+s) :
    p ≤ a^2*u+t+a*s := by
  linarith [mul_le_mul_of_nonneg_left (k.trans b) ha]

theorem hingeCubic (z : ℝ) : z*(max (1-z) 0)^2 ≤ 4/27 := by
  rcases le_total z 1 with h | h
  · rw [max_eq_left (sub_nonneg.mpr h)]
    nlinarith [mul_nonneg (sq_nonneg (3*z-1)) (show 0 ≤ 4-3*z by linarith)]
  · rw [max_eq_right (sub_nonpos.mpr h)]
    norm_num

theorem hingeCut (z : ℝ) (h : z < 1/3) : 2/3 < max (1-z) 0 := by
  exact lt_of_lt_of_le (by linarith : 2/3 < 1-z) (le_max_left _ _)

def hingeCost (s t : ℝ) := t * (max (1-s/t) 0)^2

theorem hingeBelow (s t : ℝ) (ht : 0 < t) (h : t ≤ s) : hingeCost s t = 0 := by
  unfold hingeCost
  rw [max_eq_right (sub_nonpos.mpr ((one_le_div ht).mpr h))]
  ring

theorem hingeAbove (s t : ℝ) (ht : 0 < t) (h : s ≤ t) :
    hingeCost s t = t - 2*s + s^2/t := by
  unfold hingeCost
  rw [max_eq_left (sub_nonneg.mpr ((div_le_one ht).mpr h))]
  field_simp
  ring

theorem hingeOrdered (s t u : ℝ) (hs : 0 ≤ s) (ht : 0 < t) (h : t ≤ u) :
    hingeCost s t ≤ hingeCost s u ∧ hingeCost s u - hingeCost s t ≤ u-t := by
  have hu := ht.trans_le h
  rcases le_total u s with a | a
  · rw [hingeBelow s t ht (h.trans a), hingeBelow s u hu a]
    constructor <;> linarith
  rcases le_total t s with b | b
  · rw [hingeBelow s t ht b, hingeAbove s u hu a]
    have c : s^2/u ≤ s := (div_le_iff₀ hu).mpr (by nlinarith [ht.trans_le b])
    have d : 2*s-u ≤ s^2/u := (le_div_iff₀ hu).mpr (by nlinarith [sq_nonneg (s-u)])
    constructor <;> linarith
  rw [hingeAbove s t ht b, hingeAbove s u hu a]
  have c : s^2/u ≤ s^2/t := div_le_div_of_nonneg_left (sq_nonneg s) ht h
  have d : s^2/t - s^2/u ≤ u-t := by
    field_simp
    nlinarith [mul_nonneg (sub_nonneg.mpr h) (show 0 ≤ t*u-s^2 by
      nlinarith [mul_le_mul_of_nonneg_left h ht.le])]
  constructor <;> linarith

theorem hingeComparison (s t u : ℝ) (hs : 0 ≤ s) (ht : 0 < t) (hu : 0 < u) :
    hingeCost s t ≤ hingeCost s u + max (t-u) 0 := by
  rcases le_total t u with h | h
  · linarith [(hingeOrdered s t u hs ht h).1, le_max_right (t-u) 0]
  · linarith [(hingeOrdered s u t hs hu h).2, le_max_left (t-u) 0]

theorem doobTwice (x y z : ℝ) (a : y ≤ 4*x) (b : z ≤ 4*y) :
    z ≤ 16*x := by linarith

theorem costProjection (h c r s : ℝ)
    (hx : h ≤ (4/9)*c+s) (hc : r ≤ 36*h) : r ≤ 16*c + 36*s := by linarith

theorem totalError (e f a Γ u v x y z : ℝ)
    (hx : x ≤ 2*Γ*e)
    (hy : y ≤ u + Γ*e + a*Γ*f)
    (hz : z ≤ v + Γ*e + 36*a*Γ*f) :
    x+y+z ≤ u+v+Γ*(4*e+37*a*f) := by linarith

theorem costSameTV (a Γ e : ℝ) (h : a = 1) : Γ*(4*e+37*a*e) = 41*Γ*e := by
  rw [h]
  ring

theorem collapsePowers (a Γ t b A : ℝ) (hg : 0 < Γ) (ht : 0 < t) (hb : 0 < b)
    (ha : 0 < a) :
    a^2*(A/Γ^2)/(b*t/(2*a*Γ^3)) + Γ*a*(16*a^2*b*A/Γ^2) =
      a^3*A*(2*Γ/(b*t)+16*b/Γ) := by field_simp

theorem balanceCosts (Γ t s : ℝ) (hg : 0 < Γ) (ht : 0 < t) (hs : 0 < s)
    (h : s^2 = 8) :
    2*Γ/((Γ/(s*t))*t^2)+16*(Γ/(s*t))/Γ = 4*s/t := by
  field_simp
  nlinarith

theorem expoConstant : 4*Real.sqrt 8 = 8*Real.sqrt 2 := by
  have e := Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 8)
  have f := Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 2)
  nlinarith [Real.sqrt_nonneg 8, Real.sqrt_nonneg 2]

/- Stopping the sequential square-root likelihood. -/
theorem likelihoodStep (s t : ℝ) :
    (s*t-1)^2 - (s-1)^2 = s*(t-1)^2+(s^2-s)*(t^2-1) := by ring

theorem likelihoodExpected (S : Finset ι) (p r : ι → ℝ) (s : ℝ)
    (h : ∑ i ∈ S, p i*(r i^2-1) = 0) :
    (∑ i ∈ S, p i*((s*r i-1)^2 - (s-1)^2)) =
    s*(∑ i ∈ S, p i*(r i-1)^2) := by
  calc
    _ = s*(∑ i ∈ S, p i*(r i-1)^2)+(s^2-s)*(∑ i ∈ S, p i*(r i^2-1)) := by
      simp only [mul_sum, ← sum_add_distrib]
      apply sum_congr rfl
      intro i _
      rw [likelihoodStep]
      ring
    _ = _ := by rw [h]; ring

theorem rootLow (t : ℝ) (h : t ≤ 1/2) :
    1 ≤ 4*(t-1)^2 ∧ t^2 ≤ 4*(t-1)^2 := by
  constructor <;> nlinarith

theorem rootHigh (t : ℝ) (h : 2 ≤ t) :
    1 ≤ 4*(t-1)^2 ∧ t^2 ≤ 4*(t-1)^2 := by
  constructor <;> nlinarith

theorem stoppedExcess (x y z D : ℝ) (h : x ≤ 2*D) (a : y ≤ 4*x)
    (b : z ≤ 4*x) : 4*y+37*4*z ≤ 1216*D := by linarith

theorem rootTriangle (a b c : ℝ) :
    (a-c)^2 ≤ 2*(a-b)^2+2*(b-c)^2 := by nlinarith [sq_nonneg (a-2*b+c)]

theorem weakerDefect (u v w : ℝ) (h : u ≤ 2*v+2*w) (a : w ≤ v) :
    u ≤ 4*v := by linarith

theorem boundedReport (x y h l : ℝ) (hx : x ≤ h) (hy : y ≤ l) :
    x+y ≤ h+l := add_le_add hx hy

theorem markedEscape (v p bad : ℝ) (h : v+p ≤ 1+bad) :
    v ≤ 1-p+bad := by linarith

theorem thresholdShift (J K c d : ℝ) (h : c+d < J) (a : K ≤ c) : K+d < J := by
  linarith

/- Direct triangular-discrimination comparison for approximate Markov kernels. -/
def tri (w : ℝ) := (w-1)^2/(1+w)
def triSlope (w : ℝ) := 1-4/(1+w)^2

theorem triIdentity (w t : ℝ) (hw : 0 ≤ w) :
    tri (w*t^2) - tri w - triSlope w * (w*(t^2-1)) =
      4*w^2*(t^2-1)^2/((1+w)^2*(1+w*t^2)) := by
  unfold tri triSlope
  have h : 0 < 1+w*t^2 := by positivity
  field_simp
  ring

theorem triIncrement (w t : ℝ) (hw : 0 ≤ w) :
    tri (w*t^2) - tri w - triSlope w * (w*(t^2-1)) ≤ 4*(t-1)^2 := by
  rw [triIdentity w t hw]
  have h : 0 < 1+w*t^2 := by positivity
  have a : 0 ≤ w*(1-w*t)^2 := mul_nonneg hw (sq_nonneg _)
  have b : 0 ≤ (1+w)*(1+w*t^2) := by positivity
  have c : w^2*(t+1)^2 ≤ (1+w)^2*(1+w*t^2) := by linarith
  rw [div_le_iff₀ (by positivity : 0 < (1+w)^2*(1+w*t^2))]
  linarith [mul_le_mul_of_nonneg_left c (by positivity : 0 ≤ 4*(t-1)^2)]

theorem triRoot (t : ℝ) (ht : 0 ≤ t) : (t-1)^2 ≤ tri (t^2) := by
  unfold tri
  rw [le_div_iff₀ (by positivity : 0 < 1+t^2)]
  linarith [mul_nonneg ht (sq_nonneg (t-1))]

theorem triExcessPlus (w : ℝ) (hw : 0 ≤ w) : max (1-2*w) 0 ≤ (9/8)*tri w := by
  unfold tri
  rw [max_le_iff, ← mul_div_assoc]
  constructor
  · rw [le_div_iff₀ (by positivity : 0 < 1+w)]
    linarith [sq_nonneg (1-5*w)]
  · positivity

theorem triExcessMinus (w : ℝ) (hw : 0 ≤ w) : max (w-2) 0 ≤ (9/8)*tri w := by
  unfold tri
  rw [max_le_iff, ← mul_div_assoc]
  constructor
  · rw [le_div_iff₀ (by positivity : 0 < 1+w)]
    linarith [sq_nonneg (w-5)]
  · positivity

theorem triCost (x y z D : ℝ) (h : x ≤ 4*D) (a : y ≤ (9/8)*x)
    (b : z ≤ (9/8)*x) : 4*y+37*2*z ≤ 351*D := by linarith

theorem conditionalAffinity (r h v : ℝ) (a : v^2 ≤ 1-h^2) :
    v^2 ≤ 1+r^2-2*r*h := by nlinarith [sq_nonneg (r-h)]

theorem stoppedTest (p e v D : ℝ) (a : p*v^2 ≤ e) (b : e ≤ 4*D) :
    p*v^2 ≤ 4*D := a.trans b

theorem regret (x y u v z : ℝ) (a : x ≤ u+z) (b : v ≤ y+z) (h : u ≤ v) :
    x-y ≤ 2*z := by linarith

/- Billing the two open-law choices and their conditional transitions. -/
theorem openCostTV (e g x y z : ℝ) (a : x ≤ 4*g*e)
    (b : y ≤ 64*e) (c : z ≤ g*(y+e)) (hg : 0 ≤ g) :
    x+z ≤ 69*g*e := by
  linarith [mul_le_mul_of_nonneg_left b hg]

theorem proxyCostWeak (x y z D : ℝ) (h : x ≤ 4*D) (a : y ≤ (9/8)*x)
    (b : z ≤ (9/8)*x) : 3*y+2*z ≤ (45/2)*D := by linarith

theorem openCostWeak (t e D : ℝ) (h : t ≤ 4*D) (a : e ≤ (9/8)*t) :
    (45/2)*D + 256*t + e ≤ 1051*D := by linarith

theorem twoPolicyCharge (x y a z : ℝ) (h : x ≤ a/2+z) (k : y ≤ a/2+z) :
    x+y ≤ a+2*z := by linarith

theorem localDecoration (s : Finset ι) (P : ι → ℝ) (x y : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ P i) (h : ∑ i ∈ s, P i = 1) :
    (∑ i ∈ s, |x*P i - y*P i|) = |x-y| := by
  calc
    _ = ∑ i ∈ s, |x-y| * P i := by
      apply sum_congr rfl
      intro i hi
      rw [← sub_mul, abs_mul, abs_of_nonneg (hp i hi)]
    _ = _ := by rw [← mul_sum, h, mul_one]

theorem conditionalDecorations (s : Finset ι) (t : Finset κ)
    (P : ι → ℝ) (Q : ι → κ → ℝ) (e : ι → ℝ)
    (h : ∀ i ∈ s, ∑ j ∈ t, Q i j = 1) :
    (∑ i ∈ s, ∑ j ∈ t, P i * Q i j * e i) = ∑ i ∈ s, P i * e i := by
  apply sum_congr rfl
  intro i hi
  rw [← sum_mul, ← mul_sum, h i hi, mul_one]

end Covers233
#print axioms Covers233.columnCost
#print axioms Covers233.absorbErrors
#print axioms Covers233.dualComplete
#print axioms Covers233.dualNonneg
#print axioms Covers233.dualMajorant
#print axioms Covers233.splitWeight
#print axioms Covers233.badColumnGate
#print axioms Covers233.mixedDifference
#print axioms Covers233.swapTest
#print axioms Covers233.directCircle
#print axioms Covers233.openCap
#print axioms Covers233.inverseMoment
#print axioms Covers233.inverseNormalization
#print axioms Covers233.inverseProjection
#print axioms Covers233.endpointPair
#print axioms Covers233.bridgeCancel
#print axioms Covers233.bridgeProduct
#print axioms Covers233.densityRatios
#print axioms Covers233.exerciseOrContinue
#print axioms Covers233.boundedExercise
#print axioms Covers233.privateCoin
#print axioms Covers233.conditionalChoice
#print axioms Covers233.valueTransfer
#print axioms Covers233.firstHit
#print axioms Covers233.domination
#print axioms Covers233.highCharge
#print axioms Covers233.twoTransfers
#print axioms Covers233.hingeCubic
#print axioms Covers233.hingeCut
#print axioms Covers233.hingeBelow
#print axioms Covers233.hingeAbove
#print axioms Covers233.hingeOrdered
#print axioms Covers233.hingeComparison
#print axioms Covers233.doobTwice
#print axioms Covers233.costProjection
#print axioms Covers233.totalError
#print axioms Covers233.costSameTV
#print axioms Covers233.collapsePowers
#print axioms Covers233.balanceCosts
#print axioms Covers233.expoConstant
#print axioms Covers233.likelihoodStep
#print axioms Covers233.likelihoodExpected
#print axioms Covers233.rootLow
#print axioms Covers233.rootHigh
#print axioms Covers233.stoppedExcess
#print axioms Covers233.rootTriangle
#print axioms Covers233.weakerDefect
#print axioms Covers233.boundedReport
#print axioms Covers233.markedEscape
#print axioms Covers233.thresholdShift
#print axioms Covers233.triIdentity
#print axioms Covers233.triIncrement
#print axioms Covers233.triRoot
#print axioms Covers233.triExcessPlus
#print axioms Covers233.triExcessMinus
#print axioms Covers233.triCost
#print axioms Covers233.conditionalAffinity
#print axioms Covers233.stoppedTest
#print axioms Covers233.regret
#print axioms Covers233.openCostTV
#print axioms Covers233.proxyCostWeak
#print axioms Covers233.openCostWeak
#print axioms Covers233.twoPolicyCharge
#print axioms Covers233.localDecoration
#print axioms Covers233.conditionalDecorations
