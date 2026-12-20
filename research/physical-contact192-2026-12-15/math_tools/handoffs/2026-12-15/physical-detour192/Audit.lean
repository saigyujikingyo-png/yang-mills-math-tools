import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Data.Fintype.Prod
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- DD: finite sums and scalar implications. No continuum or operator assumptions
   are asserted by these arithmetic checks. -/
namespace Detour192
open Finset

theorem orbitDifference (p q x y : ℝ) :
    (p*x+q*y)-(p*y+q*x)=(p-q)*(x-y) := by ring

theorem transportedSign (a b c : ℝ) (hb : b^2=1) : a*b*(b*c)=a*c := by
  calc
   _ = a*b^2*c := by ring
   _ = _ := by rw [hb]; ring

theorem changeChart (x y z : ℝ) (hx : x^2=1) :
    (x*y)*(x*z)=y*z := by
  calc
    _ = x^2*(y*z) := by ring
    _ = _ := by rw [hx]; ring

theorem parity (f : Bool → Bool → Bool → Bool) (a b c : Bool)
    (h : ∀ x y z, f x y z = xor (xor x y) z) :
    xor (f a b c) (xor a c) = b := by
  rw [h]
  cases a <;> cases b <;> cases c <;> decide

theorem fluxBias (x y : ℝ) (hx : 0 < x) (hy : 0 < y) :
    x/(x+y)-y/(x+y)=(x-y)/(x+y) ∧
    x/(x+y)+y/(x+y)=1 := by
  have hp : 0 < x+y := by positivity
  exact ⟨(sub_div ..).symm, by rw [← add_div, div_self hp.ne']⟩

theorem fluxContraction (x y : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) :
    |x-y| ≤ x+y := by rw [abs_le]; constructor <;> linarith

theorem chosenSign (a b : ℝ) (h : a ≥ b) :
    2*a=(a+b)+|a-b| := by rw [abs_of_nonneg (sub_nonneg.mpr h)]; ring

theorem modePays (z : ℝ) (hz : z ≤ 1) : z ≤ (1+z)/2 := by linarith

theorem chainPays {ι : Type*} (s : Finset ι) (z : ι → ℝ)
    (ha : ∀ i ∈ s, 0 ≤ z i) (hb : ∀ i ∈ s, z i ≤ 1) :
    ∏ i ∈ s, z i ≤ ∏ i ∈ s, (1+z i)/2 :=
  prod_le_prod ha fun i hi => modePays _ (hb i hi)

theorem signError (p a d s : ℝ) (ha : d ≤ a) (hp : a ≤ p+s) : d-s ≤ p := by
  linarith

theorem stiffnessCount {ι : Type*} (s : Finset ι) (v : ι → ℝ)
    (a h : ℝ) (ha : ∀ i ∈ s, a ≤ v i) (hb : 2*∑ i ∈ s, v i ≤ h) :
    2*(s.card : ℝ)*a ≤ h := by
  have h₀ : (s.card : ℝ)*a ≤ ∑ i ∈ s, v i := by
    simpa only [sum_const, nsmul_eq_mul] using sum_le_sum ha
  linarith

theorem boundaryArea {ι : Type*} (s : Finset ι) (n : ι → ℕ)
    (h : ∀ i ∈ s, 1 ≤ n i) : s.card ≤ ∑ i ∈ s, n i := by
  simpa using sum_le_sum h

theorem orbitProduct (x y a b : ℝ) :
    (x*a+y*b)-(x*b+y*a)=(x-y)*(a-b) := by ring

theorem twoLayerBias (a b : ℝ) :
    (1+a)/2*((1+b)/2)+(1-a)/2*((1-b)/2)=(1+a*b)/2 := by ring

theorem schur (x y : ℝ) : 2*|x*y| ≤ x^2+y^2 := by
  rw [abs_mul]
  nlinarith [sq_nonneg (|x|-|y|), sq_abs x, sq_abs y]

theorem comparisonMeasure (p g C z : ℝ) (hc : 0 < C) (hg : 0 ≤ g) (hp : 0 ≤ p)
    (h : p+g/C ≤ 2*z) : p ≤ 2*z ∧ g ≤ 2*C*z := by
  have h₁ : g/C ≤ 2*z := by linarith
  constructor
  · linarith [div_nonneg hg hc.le]
  · linarith [(div_le_iff₀ hc).mp h₁]

theorem weightedSquare {ι : Type*} (s : Finset ι) (p f : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) :
    (∑ i ∈ s, p i*f i)^2 ≤ (∑ i ∈ s, p i)*(∑ i ∈ s, p i*(f i)^2) := by
  let g i := Real.sqrt (p i)
  have h (i : ι) (hi : i ∈ s) : (g i)^2=p i := Real.sq_sqrt (hp i hi)
  have h₁ : (∑ i ∈ s, g i*(g i*f i)) = ∑ i ∈ s, p i*f i :=
    sum_congr rfl (fun i hi => by rw [← mul_assoc, ← sq, h i hi])
  have h₂ : (∑ i ∈ s, (g i*f i)^2) = ∑ i ∈ s, p i*(f i)^2 :=
    sum_congr rfl (fun i hi => by rw [mul_pow, h i hi])
  have h₃ := sum_mul_sq_le_sq_mul_sq s g (fun i => g i*f i)
  rwa [h₁, h₂, sum_congr rfl h] at h₃

theorem posteriorCap {ι : Type*} (s : Finset ι) (a q : ι → ℝ) (b : ℝ)
    (hq : ∀ i ∈ s, 0 ≤ q i) (h : ∀ i ∈ s, a i*q i ≤ b) :
    (∑ i ∈ s, a i*(q i)^2) ≤ b*∑ i ∈ s, q i := by
  rw [mul_sum]
  refine sum_le_sum fun i hi => ?_
  rw [sq, ← mul_assoc]
  exact mul_le_mul_of_nonneg_right (h i hi) (hq i hi)

theorem posteriorPrior {ι : Type*} (s : Finset ι) (p q : ι → ℝ) (b : ℝ)
    (hq : ∀ i ∈ s, 0 ≤ q i) (h : ∀ i ∈ s, b ≤ p i)
    (ht : (∑ i ∈ s, p i*q i) ≤ 1) :
    b*(∑ i ∈ s, q i) ≤ 1 := by
  rw [mul_sum]
  exact (sum_le_sum fun i hi => mul_le_mul_of_nonneg_right (h i hi) (hq i hi)).trans ht

theorem hsLower {ι : Type*} (s : Finset ι) (p f : ι → ℝ) (d : ℝ)
    (hd : 0 ≤ d) (hp : ∀ i ∈ s, 0 ≤ p i) (hf : ∀ i ∈ s, d ≤ f i)
    (hn : ∑ i ∈ s, p i = 1) :
    d^2 ≤ ∑ i ∈ s, p i * (f i)^2 := by
  have h : (∑ i ∈ s, p i*d^2) ≤ ∑ i ∈ s, p i * (f i)^2 :=
    sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (pow_le_pow_left₀ hd (hf i hi) 2) (hp i hi)
  rwa [← sum_mul, hn, one_mul] at h

theorem rankLoss (total cut tail d : ℝ)
    (h : total=cut+tail) (hl : d^2 ≤ total) (hc : cut ≤ d^2/2) :
    d^2/2 ≤ tail := by linarith

theorem spectralLower (X w d C t : ℝ) (hw : 0 ≤ w)
    (h : w*(d^2/2) ≤ 2*C*X*t) : w*d^2 ≤ 4*C*X*t := by
  have h₀ : 0 ≤ w*d^2 := by positivity
  linarith

theorem spectralReconstruction (x y d e : ℝ)
    (hd : 0 ≤ d) (hx : d^2/2 ≤ x^2) (hxp : 0 ≤ x)
    (h : x ≤ y+e) (he : e ≤ d/4) : d/4 ≤ y := by
  have hu : d/2 ≤ x := by nlinarith
  linarith

theorem volumeLoss {ι : Type*} (s : Finset ι) (f g : ι → ℝ) (B : ℝ)
    (hf : ∀ i ∈ s, f i ≤ g i) (hb : (∑ i ∈ s, g i) ≤ B) :
    (∑ i ∈ s, f i) ≤ B := (sum_le_sum hf).trans hb

theorem badLayerCount (m n t h : ℝ) (ht : 0 < t)
    (hl : n*t ≤ h) (ha : h ≤ m*t) : n ≤ m := by
  exact le_of_mul_le_mul_right (by linarith : n*t ≤ m*t) ht

theorem twistedTrace (x y : ℝ) :
    (x^2+y^2-2*x*y)/2=((x-y)/2)^2+((y-x)/2)^2 := by ring

theorem truncatedHS (k L : ℝ) (hk : L ≤ |k|) : L*|k| ≤ k^2 := by
  have h := mul_le_mul_of_nonneg_right hk (abs_nonneg k)
  rwa [← sq, sq_abs] at h

theorem tailMass (d M s P e : ℝ) (hm : 0 < M)
    (h : d*M/2 ≤ s+M*P+e) (hs : s+e ≤ d*M/4) : d/4 ≤ P := by
  apply le_of_mul_le_mul_left _ hm
  linarith

theorem oddLikelihood (p q : ℝ) (hp : 0 < p) (hq : 0 < q) :
    |(p-q)/(p+q)| *((p+q)/2) = |(p-q)/2| := by
  have hs : 0 < p+q := by positivity
  rw [abs_div, abs_div, abs_of_pos hs, abs_of_pos (by norm_num : (0:ℝ)<2)]
  field_simp

theorem ordinaryHS (w X h c t : ℝ) (hw : 0 ≤ w) (hx : 0 ≤ X)
    (ht : c*w^2 ≤ X*t) (hl : w*t ≤ h) : c*w^3 ≤ X*h := by
  have h₁ := mul_le_mul_of_nonneg_left ht hw
  have h₂ := mul_le_mul_of_nonneg_left hl hx
  linarith

theorem commonEvent (b d p : ℝ) (hb : d/4 ≤ b) (hp : b-d/8 ≤ p) :
    d/8 ≤ p := by linarith

theorem chartDimension (V E B : ℝ) (he : E=3*V) :
    3*B+3*(E-V+B-2*B)=6*V := by linarith

theorem chartRatio (x y z : ℝ) (hx : x^2 ≤ 1) (hy : y^2 ≤ 1) (hz : z^2 ≤ 1) :
    (1+x^2+y^2+z^2)^2 ≤ 16 := by
  have h : 1+x^2+y^2+z^2 ≤ 4 := by linarith
  nlinarith [sq_nonneg x, sq_nonneg y, sq_nonneg z]

theorem squareChart (x y z c : ℝ) (hc : 0 < c) :
    (x/c)^2+(y/c)^2+(z/c)^2=(x^2+y^2+z^2)/c^2 := by
  field_simp

theorem fisherEdge (b r i : ℝ) (hb : 0 ≤ b) (hr : r ≤ 18)
    (h : i=b*r/4) : i ≤ 9*b/2 := by
  linarith [mul_le_mul_of_nonneg_left hr hb]

theorem boxVariance (a b v : ℝ) (ha : 0 ≤ a) (hb : b ≤ a*v) :
    a*b ≤ a^2*v := by linarith [mul_le_mul_of_nonneg_left hb ha]

theorem affinityBound (a b : ℝ) (ha : 0 ≤ a) (hab : a ≤ b) :
    2*(b^2-b*a) ≤ 2*(b^2-a^2) := by nlinarith

theorem fisherConstant (b n : ℝ) : 2*64*(9*b*n/2)=24^2*b*n := by ring

theorem jointVariation (e x y z : ℝ) (h : x ≤ y+z) (hy : y ≤ e) (hz : z ≤ e) :
    x ≤ 2*e := by linarith

theorem decisionLoss (p q x y e : ℝ) (hp : p ≤ x+e) (hq : y ≤ q+e)
    (h : x ≤ y) : p ≤ q+2*e := by linarith

theorem totalDecisionLoss (d q p e : ℝ) (hp : p ≤ q+2*(4*e)) (h : d ≤ p) :
    d-8*e ≤ q := by linarith

theorem measuredRelativeError (x y e : ℝ) (hx : x-y ≤ e*x) (hy : y-x ≤ e*x) :
    |x-y| ≤ e*x := by rw [abs_le]; constructor <;> linarith

theorem projectionSum {ι : Type*} (s : Finset ι) (f : ι → ℝ) (c : ℝ)
    (h : ∀ i ∈ s, f i ≤ c) :
    (∑ i ∈ s, f i) ≤ s.card*c := by simpa using sum_le_sum h

theorem gaussianOdds (x y r : ℝ) :
    (y+r*x)^2-(y-r*x)^2=4*r*x*y := by ring

theorem conformal (p q u v : ℝ) :
    (p*u+q*v)*(p*u^3+q*v^3)-(p*u^2+q*v^2)^2=p*q*u*v*(u-v)^2 := by ring


theorem annularRank (d e r t : ℝ) (ht : 0 < t)
    (hb : d/4 ≤ e+r/t) (he : e ≤ d/8) : d*t/8 ≤ r := by
  have h : d/8 ≤ r/t := by linarith
  linarith [(le_div_iff₀ ht).mp h]

theorem signedRow (x y z e q m : ℝ) (hq : 0 ≤ q)
    (hm : m ≤ 1) (he : x-q*m-(y-q*z) ≤ e) (hy : y-q*z = 0) :
    x ≤ e+q := by
  linarith [mul_le_mul_of_nonneg_left hm hq]

theorem positiveSemigroup (a b : ℝ) :
    a*(1-b)+(1-a)*b+(1-a)*(1-b)=1-a*b := by ring

theorem oppositeRows (x y z : ℝ) :
    (1+x)*y*z+(1-x)*(-y)*(-z)=2*y*z := by ring

theorem characterWeight (n : ℝ) (hn : 0 < n) :
    2*n^2*(1/(2*n))^2=1/2 := by
  field_simp

theorem pairedNormalizers {ι : Type*} (s : Finset ι) (a b : ℝ) (p q : ι → ℝ)
    (ha : 0 < a+b) (hp : ∀ i ∈ s, 0 < p i + q i) :
    0 < (a+b) * ∏ i ∈ s, (p i+q i) ∧
    (a * ∏ i ∈ s, p i) / ((a+b) * ∏ i ∈ s, (p i+q i)) =
      a/(a+b) * ∏ i ∈ s, (p i / (p i+q i)) := by
  refine ⟨mul_pos ha (prod_pos hp), ?_⟩
  rw [prod_div_distrib, div_mul_div_comm]

theorem twoCuts (y z : Bool) :
    xor y z = true ↔ (y = true ∧ z = false) ∨ (y = false ∧ z = true) := by
  cases y <;> cases z <;> decide

theorem distinctCrossings {α : Type*} (L h : ℕ) (s : Finset α)
    (pick : Fin L × Fin h → ↥s) (inj : Function.Injective pick) :
    L*h ≤ s.card := by
  simpa [Fintype.card_prod] using Fintype.card_le_of_injective pick inj

theorem posteriorBudget {ι : Type*} (s : Finset ι) (p a q : ι → ℝ) (b d C : ℝ)
    (hb : 0 ≤ b) (hc : 0 ≤ C) (hq : ∀ i ∈ s, 0 ≤ q i)
    (hp : ∀ i ∈ s, b ≤ p i) (h : ∀ i ∈ s, d^2*a i*q i ≤ C)
    (ht : (∑ i ∈ s, p i*q i) ≤ 1) :
    b*d^2*(∑ i ∈ s, a i*(q i)^2) ≤ C := by
  have h₁ := posteriorCap s (fun i => d^2*a i) q C hq h
  simp only [mul_assoc, ← mul_sum] at h₁
  have h₂ := posteriorPrior s p q b hq hp ht
  linarith [mul_le_mul_of_nonneg_left h₁ hb, mul_le_mul_of_nonneg_left h₂ hc]

theorem oddDensityMass (p q v : ℝ) (hv : 0 < v) :
    ((p/v - q/v)/2)^2*v = (p-q)^2/(4*v) := by
  field_simp
  ring

theorem angleMetric (s c u v g t : ℝ) (hs : s^2+c^2=1) (hu : u^2+v^2=1) :
    (-s*g)^2+(c*u*g-s*v*t)^2+(c*v*g+s*u*t)^2 = g^2+s^2*t^2 := by
  calc
    _ = (s^2+c^2*(u^2+v^2))*g^2+s^2*(u^2+v^2)*t^2 := by ring
    _ = _ := by rw [hu, mul_one, hs]; ring

#print axioms orbitDifference
#print axioms transportedSign
#print axioms changeChart
#print axioms parity
#print axioms fluxBias
#print axioms fluxContraction
#print axioms chosenSign
#print axioms modePays
#print axioms chainPays
#print axioms signError
#print axioms stiffnessCount
#print axioms boundaryArea
#print axioms orbitProduct
#print axioms twoLayerBias
#print axioms schur
#print axioms comparisonMeasure
#print axioms weightedSquare
#print axioms posteriorCap
#print axioms posteriorPrior
#print axioms hsLower
#print axioms rankLoss
#print axioms spectralLower
#print axioms spectralReconstruction
#print axioms volumeLoss
#print axioms badLayerCount
#print axioms twistedTrace
#print axioms truncatedHS
#print axioms tailMass
#print axioms oddLikelihood
#print axioms ordinaryHS
#print axioms commonEvent
#print axioms chartDimension
#print axioms chartRatio
#print axioms squareChart
#print axioms fisherEdge
#print axioms boxVariance
#print axioms affinityBound
#print axioms fisherConstant
#print axioms jointVariation
#print axioms decisionLoss
#print axioms totalDecisionLoss
#print axioms measuredRelativeError
#print axioms projectionSum
#print axioms gaussianOdds
#print axioms conformal
#print axioms annularRank
#print axioms signedRow
#print axioms positiveSemigroup
#print axioms oppositeRows
#print axioms characterWeight
#print axioms pairedNormalizers
#print axioms twoCuts
#print axioms distinctCrossings
#print axioms posteriorBudget
#print axioms oddDensityMass
#print axioms angleMetric
end Detour192
