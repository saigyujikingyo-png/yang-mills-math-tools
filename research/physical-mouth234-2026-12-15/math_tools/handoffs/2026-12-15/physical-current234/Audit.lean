import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! EXI finite flow identities. Disintegration, transfer geometry and the
iterated physical limit are treated in README.md. -/
noncomputable section
namespace Current234
open Finset
variable {ι κ : Type*}

theorem squareDual (w x y : ℝ) (hw : 0 ≤ w) :
    2*w*x*y - w*y^2 ≤ w*x^2 := by
  nlinarith only [mul_nonneg hw (sq_nonneg (x-y))]

theorem mixture (p r c : ℝ) (hp : 0 < p) (hr : 0 < r) (hc : 0 < c) :
    (p+c*r)*(p/(p+c*r))^2 = p*(p/(p+c*r)) := by
  have h : 0 < p+c*r := by positivity
  field_simp

theorem meet (p r c : ℝ) (hp : 0 < p) (hr : 0 < r) (hc : 0 < c) :
    p*(1-p/(p+c*r)) = c*r*(p/(p+c*r)) := by
  have h : 0 < p+c*r := by positivity
  field_simp
  ring

theorem affineCenter (p r c : ℝ) (hp : 0 < p) (hr : 0 < r) (hc : 0 < c) :
    p/(p+c*r) = 1/(1+c) + c/(1+c)*((p-r)/(p+c*r)) := by
  have h : 0 < p+c*r := by positivity
  field_simp
  ring

theorem anchorCharge (c p r g : ℝ) (hc : 0 < c) :
    (p-g)^2 + c*r^2 - ((p-g)-c*r)^2/(1+c) =
      c/(1+c)*((p-g)+r)^2 := by
  have h : 0 < 1+c := by positivity
  field_simp
  ring

theorem edgeMean (s : Finset ι) (w z : ι → ℝ) (a : ℝ)
    (hw : ∑ i ∈ s, w i = 1) :
    ∑ i ∈ s, w i*(z i-a) = (∑ i ∈ s, w i*z i)-a := by
  simp_rw [mul_sub, sum_sub_distrib, ← sum_mul, hw, one_mul]

theorem edgeSquare (s : Finset ι) (w z : ι → ℝ) (a : ℝ)
    (hw : ∑ i ∈ s, w i = 1) (ha : ∑ i ∈ s, w i*z i = a) :
    ∑ i ∈ s, w i*(z i-a)^2 = (∑ i ∈ s, w i*(z i)^2)-a^2 := by
  have e (i : ι) : w i*(z i-a)^2 = w i*(z i)^2 - 2*a*(w i*z i) + w i*a^2 := by ring
  simp_rw [e, sum_add_distrib, sum_sub_distrib, ← mul_sum, ← sum_mul, hw, ha]
  ring

theorem rowConservation (s : Finset ι) (k h : ι → ℝ) (u m : ℝ)
    (hk : ∑ i ∈ s, k i = 1) :
    ∑ i ∈ s, (u*k i - m*k i*h i) = u - m*∑ i ∈ s, k i*h i := by
  simp_rw [mul_assoc m, sum_sub_distrib, ← mul_sum, hk, mul_one]

theorem colConservation (s : Finset ι) (k p m : ι → ℝ) (h : ℝ) :
    ∑ i ∈ s, (p i*k i - m i*k i*h) =
      (∑ i ∈ s, p i*k i) - (∑ i ∈ s, m i*k i)*h := by
  rw [sum_sub_distrib, sum_mul]

theorem localBill (u m k f g : ℝ) :
    (u*k-m*k*g) - (u-m*f)*k = m*k*(f-g) := by ring

theorem flowPair (s : Finset ι) (k j f : ι → ℝ) (b a : ℝ)
    (hk : ∑ i ∈ s, k i = 1) (hj : ∑ i ∈ s, j i = b)
    (hf : ∑ i ∈ s, k i*f i = a) :
    ∑ i ∈ s, ((j i - b*k i)*(f i-a)) = (∑ i ∈ s, j i*f i) - b*a := by
  have e (i : ι) :
      (j i - b*k i)*(f i-a) = j i*f i - b*(k i*f i) - j i*a + (b*a)*k i := by ring
  simp_rw [e, sum_add_distrib, sum_sub_distrib, ← mul_sum, ← sum_mul, hf, hj, hk]
  ring

theorem balance (w x y : ℝ) :
    w*x^2 - w*y^2 = w*(x-y)^2 + 2*w*y*(x-y) := by ring

theorem seriesEdge (a b d k f : ℝ) :
    (b*d*k + (a-b)*f) - (a*d)*k = (a-b)*(f-d*k) := by ring

theorem seriesRow (a b d : ℝ) :
    b*d + (a-b)*d = a*d := by ring

theorem parallelCost (s : Finset ι) (r : ι → ℝ) (d : ℝ)
    (hr : ∀ i ∈ s, 0 < r i) (hd : 0 < d)
    (hs : ∑ i ∈ s, 1/r i = d) :
    ∑ i ∈ s, r i*(1/r i/d)^2 = 1/d := by
  calc
    _ = ∑ i ∈ s, (1/r i)/d^2 := by
      refine sum_congr rfl fun i hi => ?_
      have h := hr i hi
      field_simp
    _ = _ := by
      simp_rw [div_eq_mul_inv, ← sum_mul]
      simp_rw [div_eq_mul_inv] at hs
      rw [hs]
      field_simp

theorem parallelOptimal (s : Finset ι) (r a : ι → ℝ) (d : ℝ)
    (hr : ∀ i ∈ s, 0 < r i) (hd : 0 < d)
    (hs : ∑ i ∈ s, 1/r i = d) (ha : ∑ i ∈ s, a i = 1) :
    1/d ≤ ∑ i ∈ s, r i*(a i)^2 := by
  have h : 0 ≤ ∑ i ∈ s, r i*(a i - 1/r i/d)^2 :=
    sum_nonneg fun i hi => mul_nonneg (hr i hi).le (sq_nonneg _)
  have e : ∑ i ∈ s, r i*(a i - 1/r i/d)^2 =
      ∑ i ∈ s, (r i*(a i)^2 - (2/d)*a i + r i*(1/r i/d)^2) := by
    refine sum_congr rfl fun i hi => ?_
    have hri := hr i hi
    field_simp
    ring
  rw [e, sum_add_distrib, sum_sub_distrib, ← mul_sum, ha, parallelCost s r d hr hd hs] at h
  simp_rw [div_eq_mul_inv] at h ⊢
  linarith

theorem connectorShift (s : Finset ι) (r k : ι → ℝ) (v : ℝ)
    (hr : ∑ i ∈ s, r i = v) (hk : ∑ i ∈ s, k i = 1) :
    ∑ i ∈ s, (r i - v*k i) = 0 := by
  rw [sum_sub_distrib, ← mul_sum, hr, hk]
  ring

theorem extreme (s : Finset ι) (w x y : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (h : ∑ i ∈ s, w i*y i*(x i-y i)=0) :
    ∑ i ∈ s, w i*(y i)^2 ≤ ∑ i ∈ s, w i*(x i)^2 := by
  have e : ∑ i ∈ s, w i*(x i)^2 =
      ∑ i ∈ s, (w i*(y i)^2 + w i*(x i-y i)^2 + 2*(w i*y i*(x i-y i))) := by
    exact sum_congr rfl fun i _ => by ring
  rw [e, sum_add_distrib, sum_add_distrib, ← mul_sum, h]
  have h' : 0 ≤ ∑ i ∈ s, w i*(x i-y i)^2 :=
    sum_nonneg fun i hi => mul_nonneg (hw i hi) (sq_nonneg _)
  linarith

theorem contact (d c g : ℝ) (hc : 0 < c) (hg : 0 ≤ g)
    (hd : d ≤ 1/(c/(1+c)+g)) :
    1/(1+c)+(c/(1+c))^2*d ≤ (1+g/c)/(1+(1+1/c)*g) := by
  have h : 0 < 1+c := by positivity
  have h' : 0 < c/(1+c)+g := by positivity
  have h'' : 0 < 1+(1+1/c)*g := by positivity
  calc
    _ ≤ 1/(1+c)+(c/(1+c))^2*(1/(c/(1+c)+g)) :=
      add_le_add le_rfl (mul_le_mul_of_nonneg_left hd (sq_nonneg _))
    _ = _ := by field_simp; ring

theorem contactGap (c g : ℝ) (hc : 0 < c) (hg : 0 ≤ g) :
    1-(1+g/c)/(1+(1+1/c)*g) = c*g/(c+(1+c)*g) := by
  have h : 0 < 1+(1+1/c)*g := by positivity
  have h' : 0 < c+(1+c)*g := by positivity
  field_simp
  ring

theorem symmetricPole (d s : ℝ) (hd : 0 < d) (hs : 0 < s) (hu : s < 1) :
    1/(d*s) - 1/d = 1/(d*s/(1-s)) := by
  have h : 0 < 1-s := by linarith
  field_simp

theorem kernelBudget (n t : ℝ) (hn : 0 < n) (ht : 0 < t) :
    n^2/(t*n^2) = 1/t := by field_simp

theorem gradientCost (a b d g : ℝ) (h : d = a-b) :
    (a-g)^2 + (g-b)^2 ≥ d^2/2 := by
  rw [h]
  nlinarith [sq_nonneg (a+b-2*g)]

theorem resolventStep (s a b : ℝ) :
    (1-a)^2 + s*b^2 = 1-(2*a-a^2-s*b^2) := by ring

theorem resolventUpper (w x y : ℝ) (hw : 0 ≤ w) :
    w*(2*x*y-y^2) ≤ w*x^2 := by
  nlinarith only [mul_nonneg hw (sq_nonneg (x-y))]

theorem paidToFree (a b : ℝ) :
    (a+b)^2 ≤ 2*a^2+2*b^2 := by nlinarith [sq_nonneg (a-b)]

theorem linearBarrier (q h r s : ℝ) (hh : 0 < h)
    (h1 : q ≤ s/h^2) (h2 : s ≤ h*r) :
    q*h ≤ r := by
  rw [le_div_iff₀ (by positivity : 0 < h^2)] at h1
  apply le_of_mul_le_mul_right _ hh
  nlinarith


/- EXI5, EXI6. Summation of the signed row and column equations. -/
theorem telescopeFlow (s : Finset ι) (t : Finset κ) (k j : ι → κ → ℝ)
    (p q f : ι → ℝ) (r h : κ → ℝ)
    (hk : ∀ i ∈ s, ∑ a ∈ t, k i a = 1)
    (hp : ∀ i ∈ s, ∑ a ∈ t, j i a = p i)
    (hr : ∀ a ∈ t, ∑ i ∈ s, j i a = r a)
    (hf : ∀ i ∈ s, ∑ a ∈ t, k i a * h a = f i) :
    (∑ i ∈ s, (q i-p i)*f i) +
      (∑ i ∈ s, ∑ a ∈ t, (j i a-p i*k i a)*(f i-h a)) +
      (∑ a ∈ t, r a*h a) = ∑ i ∈ s, q i*f i := by
  have hx : (∑ i ∈ s, ∑ a ∈ t, (j i a-p i*k i a)*(f i-h a)) =
      ∑ i ∈ s, (p i*f i - ∑ a ∈ t, j i a*h a) := by
    refine sum_congr rfl fun i hi => ?_
    have e := flowPair t (k i) (j i) h (p i) (f i) (hk i hi) (hp i hi) (hf i hi)
    rw [← neg_sub (∑ a ∈ t, j i a*h a), ← e, ← sum_neg_distrib]
    refine sum_congr rfl fun a _ => ?_
    ring
  have hy : (∑ i ∈ s, ∑ a ∈ t, j i a*h a) = ∑ a ∈ t, r a*h a := by
    rw [sum_comm]
    refine sum_congr rfl fun a ha => ?_
    rw [← sum_mul, hr a ha]
  rw [hx, sum_sub_distrib, hy]
  simp_rw [sub_mul, sum_sub_distrib]
  ring

theorem telescopeSquare (s : Finset ι) (t : Finset κ) (k : ι → κ → ℝ)
    (p f : ι → ℝ) (r h : κ → ℝ)
    (hk : ∀ i ∈ s, ∑ a ∈ t, k i a = 1)
    (hr : ∀ a ∈ t, ∑ i ∈ s, p i*k i a = r a)
    (hf : ∀ i ∈ s, ∑ a ∈ t, k i a * h a = f i) :
    (∑ i ∈ s, p i*(f i)^2) +
      (∑ i ∈ s, ∑ a ∈ t, p i*k i a*(h a-f i)^2) =
      ∑ a ∈ t, r a*(h a)^2 := by
  have hx : (∑ i ∈ s, ∑ a ∈ t, p i*k i a*(h a-f i)^2) =
      ∑ i ∈ s, ((∑ a ∈ t, p i*k i a*(h a)^2) - p i*(f i)^2) := by
    refine sum_congr rfl fun i hi => ?_
    simp_rw [mul_assoc (p i), ← mul_sum, edgeSquare t (k i) h (f i) (hk i hi) (hf i hi)]
    ring
  rw [hx, sum_sub_distrib, add_sub_cancel, sum_comm]
  refine sum_congr rfl fun a ha => ?_
  rw [← sum_mul, hr a ha]

theorem twoStreams (p r a b : ℝ) (hp : 0 ≤ p) (hr : 0 ≤ r) (h : 0 < p+r) :
    (p*a-r*b)^2/(p+r) ≤ p*a^2 + r*b^2 := by
  apply (div_le_iff₀ h).mpr
  nlinarith only [mul_nonneg (mul_nonneg hp hr) (sq_nonneg (a+b))]

theorem residualFee (e v : ℝ) (hl : 0 ≤ v) (hu : v ≤ 1) :
    e*v ≤ max e 0 := by
  rcases le_total e 0 with h|h
  · exact (mul_nonpos_of_nonpos_of_nonneg h hl).trans (le_max_right _ _)
  · exact (mul_le_of_le_one_right h hu).trans (le_max_left _ _)

theorem localTrial (s : Finset ι) (w x g : ι → ℝ) (m : ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hs : ∑ i ∈ s, w i*g i = 0) :
    2*(∑ i ∈ s, w i*x i*g i) - (∑ i ∈ s, w i*(g i)^2) ≤
        ∑ i ∈ s, w i*(x i-m)^2 := by
  have h : ∑ i ∈ s, w i*(x i-m)*g i = ∑ i ∈ s, w i*x i*g i := by
    have e (i : ι) : w i*(x i-m)*g i = w i*x i*g i - m*(w i*g i) := by ring
    simp_rw [e, sum_sub_distrib, ← mul_sum, hs, mul_zero, sub_zero]
  rw [← h, mul_sum, ← sum_sub_distrib]
  refine sum_le_sum fun i hi => ?_
  nlinarith only [mul_nonneg (hw i hi) (sq_nonneg (x i-m-g i))]

theorem orbitCollapse (p r x y : ℝ) (h : 0 < p+r) :
    p*((p*x-r*y)/(p+r))^2 + r*((r*y-p*x)/(p+r))^2 =
      (p*x-r*y)^2/(p+r) := by
  field_simp
  ring

theorem inverseVisit (p r x : ℝ) (hp : 0 < p) (hr : 0 < r) :
    p*(x*(r/p))^2 = r*(x^2/(p/r)) := by field_simp

theorem rarePole (a : ℝ) (ha : 0 < a) (hu : a ≤ 1/8) :
    1/(3*a) < (a*(1-2*a^3))^2/(2*a^3*(1-a^3)) := by
  have h1 : a^3 ≤ 1/64 := by
    have h2 : a^2 ≤ 1/64 := by nlinarith
    nlinarith
  have h2 : 0 < 1-a^3 := by linarith
  rw [div_lt_div_iff₀ (by positivity) (by positivity)]
  have e : 0 < 3*(1-2*a^3)^2 - 2*(1-a^3) := by nlinarith [sq_nonneg (a^3)]
  nlinarith only [mul_pos (show 0 < a^3 by positivity) e]
#print axioms squareDual
#print axioms mixture
#print axioms meet
#print axioms affineCenter
#print axioms anchorCharge
#print axioms edgeMean
#print axioms edgeSquare
#print axioms rowConservation
#print axioms colConservation
#print axioms localBill
#print axioms flowPair
#print axioms balance
#print axioms seriesEdge
#print axioms seriesRow
#print axioms parallelCost
#print axioms parallelOptimal
#print axioms connectorShift
#print axioms extreme
#print axioms contact
#print axioms contactGap
#print axioms symmetricPole
#print axioms kernelBudget
#print axioms gradientCost
#print axioms resolventStep
#print axioms resolventUpper
#print axioms paidToFree
#print axioms linearBarrier
#print axioms telescopeFlow
#print axioms telescopeSquare
#print axioms twoStreams
#print axioms residualFee
#print axioms localTrial
#print axioms orbitCollapse
#print axioms inverseVisit
#print axioms rarePole
end Current234
