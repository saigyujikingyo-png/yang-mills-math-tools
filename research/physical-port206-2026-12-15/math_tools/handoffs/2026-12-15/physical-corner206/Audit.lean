import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/- Finite identities for the one-arm score. See README for the Wilson cuts and limits. -/
noncomputable section
namespace Corner206
open Finset
variable {ι κ : Type*}

theorem unitScore (s : Finset ι) (a d : ι → ℝ) (A : ℝ)
    (h : ∑ i ∈ s, a i * d i = A) (hA : A ≠ 0) :
    ∑ i ∈ s, a i * d i / A = 1 := by
  simp_rw [div_eq_mul_inv]
  rw [← sum_mul, h, mul_inv_cancel₀ hA]

theorem unitSquare (s : Finset ι) (a : ι → ℝ) (p : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hu : ∑ i ∈ s, p i = 1)
    (ha : ∀ i ∈ s, a i = Real.sqrt (p i)) :
    ∑ i ∈ s, a i ^ 2 = 1 := by
  rw [← hu]
  exact sum_congr rfl fun i hi => by rw [ha i hi, Real.sq_sqrt (hp i hi)]

theorem weightDefect (m b u K : ℝ) (hm : m ≠ 0) :
    m*b/K * (u/m) = u*b/K := by field_simp

theorem integrateFactor (s : Finset ι) (t : Finset κ)
    (a : ι → ℝ) (d : ι → κ → ℝ) (f : κ → ℝ) :
    ∑ j ∈ t, (∑ i ∈ s, a i*d i j) * f j =
      ∑ i ∈ s, a i * ∑ j ∈ t, d i j*f j := by
  simp_rw [sum_mul, mul_sum, mul_assoc]
  exact sum_comm

theorem branchCost (a d h A f m : ℝ)
    (ha : 0 ≤ a) (hd : d ≤ h) (hh : 0 < h)
    (hA : 0 ≤ A) (hf : 0 ≤ f) (hm : 0 < m) :
    (d*f/m)*(a*A/h) ≤ (a/m)*(A*f) := by
  field_simp
  nlinarith [mul_le_mul_of_nonneg_right hd (mul_nonneg (mul_nonneg ha hA) hf)]

theorem armScoreBound (s : Finset ι) (t : Finset κ)
    (a : ι → ℝ) (D : ι → κ → ℝ) (d f : κ → ℝ) (u m : ℝ) (i₀ : ι)
    (ha : ∀ i ∈ s, 0 ≤ a i) (hD : ∀ i ∈ s, ∀ j ∈ t, 0 ≤ D i j)
    (h0 : ∀ j ∈ t, 0 < D i₀ j) (hd : ∀ j ∈ t, d j ≤ D i₀ j)
    (hu : 0 ≤ u) (hf : ∀ j ∈ t, 0 ≤ f j) (hm : 0 < m) :
    (∑ j ∈ t, (d j*f j/m)*(u*(∑ i ∈ s, a i*D i j)/D i₀ j)) ≤
       (u/m)*(∑ i ∈ s, a i * ∑ j ∈ t, D i j*f j) := by
  rw [← integrateFactor s t a D f, mul_sum]
  apply sum_le_sum
  intro j hj
  exact branchCost _ _ _ _ _ _ hu (hd j hj) (h0 j hj)
    (sum_nonneg fun i hi => mul_nonneg (ha i hi) (hD i hi j hj)) (hf j hj) hm

theorem ordinaryRatio (a d A f m : ℝ) (hd : d ≠ 0) :
    (d*f/m)*(a*A/d) = (a/m)*(A*f) := by field_simp

theorem contractTest (s : Finset ι) (a b : ι → ℝ) (c : ℝ)
    (ha : ∑ i ∈ s, (a i)^2 ≤ 1) (hb : ∑ i ∈ s, (b i)^2 ≤ c^2) :
    (∑ i ∈ s, a i * b i)^2 ≤ c^2 := by
  refine (sum_mul_sq_le_sq_mul_sq s a b).trans ?_
  exact (mul_le_of_le_one_left (sum_nonneg fun i _ => sq_nonneg _) ha).trans hb

theorem liftTail (p q e c z : ℝ)
    (hp : p ≤ c*q+e) (hq : q ≤ z) (hc : 0 ≤ c) : p ≤ c*z+e := by
  linarith [mul_le_mul_of_nonneg_left hq hc]

theorem scaledAverage (u m a y : ℝ) (hu : u ≠ 0) :
    (u/m) * (a*y/u) = (a/m)*y := by field_simp

theorem scoreBudget (x u y w k : ℝ)
    (h : x ≤ u*y) (hu : u ≤ w) (hy : y ≤ k) (hn : 0 ≤ y) (hw : 0 ≤ w) :
    x ≤ w*k := h.trans (mul_le_mul hu hy hn hw)

theorem scoreRatio (a D A : ℝ) (ha : a ≠ 0) :
    (a*D/A)/(a^2) = D/(a*A) := by field_simp

theorem scoreChange (a d A r : ℝ) (ha : a ≠ 0) :
    (d/(a*A)) / (r/a^2) = (a*d/A)/r := by field_simp

theorem posteriorIdentity (p q r j : ℝ) (hq : q ≠ 0) :
    (q/r)*(p/(q*j)) = (p/r)/j := by field_simp

theorem trueTail (p q u : ℝ) (h : p/q ≤ u) (hq : 0 < q) :
    p ≤ u*q := (div_le_iff₀ hq).mp h

theorem cancelSwap (a b A B d e f g : ℝ)
    (ha : a ≠ 0) (hb : b ≠ 0) (hA : A ≠ 0) (hB : B ≠ 0) :
    ((a*d/A)*(b*e/B))/((b*f/A)*(a*g/B)) = (d*e)/(f*g) := by field_simp

theorem twoSuccesses (x y z w D b : ℝ)
    (hx : D ≤ x) (hy : D ≤ y) (hz : z ≤ b) (hw : w ≤ b) :
    2*D-2*b ≤ x+y-z-w := by linarith

theorem twoLosses (d w c : ℝ) :
    2*(d-4*w-c)-2*w = 2*d-10*w-2*c := by ring

theorem meanDeficit (s : Finset ι) (x : ι → ℝ) (a : ℝ) :
    (s.card:ℝ)*a - ∑ i ∈ s, x i ≤ ∑ i ∈ s, max (a-x i) 0 := by
  have h := sum_le_sum (s:=s) fun i _ => le_max_left (a-x i) 0
  simpa [sum_sub_distrib] using h

theorem manyTests (s : Finset ι) (x : ι → ℝ) (a b : ℝ)
    (h : ∑ i ∈ s, x i ≤ (s.card:ℝ)*b) :
    (s.card:ℝ)*(a-b) ≤ ∑ i ∈ s, max (a-x i) 0 := by
  linarith [meanDeficit s x a]

theorem noCountLoss (q u r p : ℝ)
    (hq : 0 < q) (hu : 0 < u) (h : q*u*p ≤ q*r) :
    p ≤ r/u := by
  apply (le_div_iff₀ hu).mpr
  apply (le_of_mul_le_mul_left _ hq)
  linarith

theorem deficitOnBad (x d k : ℝ) (hk : 0 ≤ k) (hd : 0 ≤ d) (h : -k ≤ x) :
    max (d-x) 0 ≤ d+k := by
  rw [max_le_iff]; constructor <;> linarith

theorem assembledUnit (s : Finset ι) (t : Finset κ) (p : ι → ℝ) (a : ι → κ → ℝ)
    (hp : ∑ i ∈ s, p i = 1) (ha : ∀ i ∈ s, ∑ j ∈ t, (a i j)^2 = 1) :
    ∑ i ∈ s, ∑ j ∈ t, p i * (a i j)^2 = 1 := by
  refine Eq.trans ?_ hp
  exact sum_congr rfl fun i hi => by rw [← mul_sum, ha i hi, mul_one]

theorem likelihoodLowRank (s : Finset ι) (v e : ι → ℝ)
    (hv : ∑ i ∈ s, (v i)^2 ≤ 1) :
    (∑ i ∈ s, v i*e i)^2 ≤ ∑ i ∈ s, (e i)^2 := by
  refine (sum_mul_sq_le_sq_mul_sq s v e).trans ?_
  exact mul_le_of_le_one_left (sum_nonneg fun i _ => sq_nonneg _) hv

theorem rankTail (a A d r b n t : ℝ) (ha : 0 < a) (hd : 0 < d)
    (hn : 0 ≤ n)
    (h : a*b ≤ n*r*A) (hscore : r*A ≤ t*(a*d)) :
    b/d ≤ n*t := by
  apply (div_le_iff₀ hd).mpr
  apply le_of_mul_le_mul_left _ ha
  linarith [mul_le_mul_of_nonneg_left hscore hn]

theorem smallBoxMass (p f z : ℝ) (h : p^2 ≤ z*f) (hz : 0 < z) :
    p^2/z ≤ f := by rwa [div_le_iff₀ hz, mul_comm]

theorem conditionalSquare (s : Finset ι) (a b : ι → ℝ)
    (ha : ∑ i ∈ s, (a i)^2 = 1) :
    (∑ i ∈ s, a i*(a i*b i))^2 ≤ ∑ i ∈ s, (a i*b i)^2 :=
  likelihoodLowRank s a (fun i => a i*b i) ha.le

theorem sameMarkerSwap (s : Finset ι) (p u : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) :
    ∑ i ∈ s, p i - 2 * ∑ i ∈ s, p i*(1-u i) ≤
      ∑ i ∈ s, p i*(u i)^2 := by
  rw [mul_sum, ← sum_sub_distrib]
  apply sum_le_sum
  intro i hi
  nlinarith [mul_nonneg (hp i hi) (sq_nonneg (1-u i))]

theorem neutralPair (a b c d : ℝ) (h : a = d) (k : b = c) :
    a+b = c+d := by linarith

theorem twistBound (m a b : ℝ) (h : a ≤ m) (k : b ≤ m) :
    a+b ≤ 2*m := by linarith

theorem conditionalMean (s : Finset ι) (a h : ι → ℝ) (p : ℝ)
    (hp : p ≠ 0) (ha : ∀ i ∈ s, a i ≠ 0) :
    p^2 * (∑ i ∈ s, (a i)^2 * (h i / (p*a i))) =
    ∑ i ∈ s, p*a i*h i := by
  rw [mul_sum]
  apply sum_congr rfl
  intro i hi
  have hi' := ha i hi
  field_simp

theorem likelihoodBudget (s : Finset ι) (p a r : ι → ℝ)
    (hp : ∀ i ∈ s, 0 < p i) (ha : ∀ i ∈ s, 0 < a i)
    (h : ∑ i ∈ s, r i = 1) :
    ∑ i ∈ s, p i*((a i / p i)*(r i / a i)) = 1 := by
  refine Eq.trans ?_ h
  apply sum_congr rfl
  intro i hi
  have hi₁ := hp i hi
  have hi₂ := ha i hi
  field_simp

theorem integralBox (s : Finset ι) (w v a b f : ι → ℝ) (c : ℝ)
    (ha : ∀ i ∈ s, |a i| ≤ c*w i)
    (hb : ∀ i ∈ s, |b i| ≤ c*v i) (hf : ∀ i ∈ s, 0 ≤ f i) :
    ∑ i ∈ s, |a i| * |b i| * f i ≤ c^2 * ∑ i ∈ s, w i*v i*f i := by
  rw [mul_sum]
  apply sum_le_sum
  intro i hi
  have u := mul_le_mul (ha i hi) (hb i hi) (abs_nonneg _) ((abs_nonneg _).trans (ha i hi))
  convert mul_le_mul_of_nonneg_right u (hf i hi) using 1
  ring

theorem wallSchur (s : Finset ι) (u v w : ι → ℝ) :
    ∑ i ∈ s, (u i+v i)*w i =
      (∑ i ∈ s, u i*w i) + ∑ i ∈ s, v i*w i := by
  simp_rw [add_mul, sum_add_distrib]

theorem fixedRate (a d g T : ℝ) (h : a = g+d) :
    T*a-T*g = d*T := by rw [h]; ring

theorem railInteraction (z y j b : ℝ) :
    (b-j)-(y-z) = (b-y)-(j-z) := by ring

theorem addedInformation (z y j b a L w k : ℝ)
    (h₁ : L-5*w-k ≤ b-y) (h₂ : j ≤ a+w) (h₃ : a-w ≤ z) :
    L-7*w-k ≤ (b-j)-(y-z) := by linarith

theorem railError (r w e : ℝ) :
    ((4*r+3)*w+2*e)+((2*r+1)*w+e) = (6*r+4)*w+3*e := by ring

theorem selectedSwap (a b x y u v : ℝ)
    (hx : a ≤ x) (hy : -b ≤ y) (hu : u ≤ b) (hv : v ≤ b) :
    a-3*b ≤ (x+y)-(u+v) := by linarith

theorem selectedBudget (p q e c k : ℝ)
    (hk : 0 < k) (hp : p ≤ k*q) (he : q ≤ c+3*e) :
    p/k-3*e ≤ c := by
  have h := (div_le_iff₀ hk).mpr (show p ≤ q*k by linarith)
  linarith

#print axioms unitScore
#print axioms unitSquare
#print axioms weightDefect
#print axioms integrateFactor
#print axioms branchCost
#print axioms armScoreBound
#print axioms ordinaryRatio
#print axioms contractTest
#print axioms liftTail
#print axioms scaledAverage
#print axioms scoreBudget
#print axioms scoreRatio
#print axioms scoreChange
#print axioms posteriorIdentity
#print axioms trueTail
#print axioms cancelSwap
#print axioms twoSuccesses
#print axioms twoLosses
#print axioms meanDeficit
#print axioms manyTests
#print axioms noCountLoss
#print axioms deficitOnBad
#print axioms assembledUnit
#print axioms likelihoodLowRank
#print axioms rankTail
#print axioms smallBoxMass
#print axioms conditionalSquare
#print axioms sameMarkerSwap
#print axioms neutralPair
#print axioms twistBound
#print axioms conditionalMean
#print axioms likelihoodBudget
#print axioms integralBox
#print axioms wallSchur
#print axioms fixedRate
#print axioms railInteraction
#print axioms addedInformation
#print axioms railError
#print axioms selectedSwap
#print axioms selectedBudget

end Corner206
