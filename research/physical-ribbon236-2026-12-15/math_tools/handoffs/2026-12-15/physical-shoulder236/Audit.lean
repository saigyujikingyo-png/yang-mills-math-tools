import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! NSD. Finite algebra for the normalized catalogue, the signed return,
the harmonic correction, and the energy of averages over the two shoulders.
Probability, analysis, geometry and the spectral theorem are used on paper. -/
noncomputable section
namespace Shoulder236
open Finset
variable {ι : Type*}

theorem splitDensity (a b c : ℝ) : a-c = (b-c)+(a-b) := by ring

theorem splitThreshold (a b c u v : ℝ)
    (h : a-c ≤ v) (hl : -u ≤ b-c) : a-b ≤ v+u := by linarith

theorem bridgeRatio (a b h g : ℝ) (hg : g ≠ 0) :
    (a*g/h)*(b/g) = a*b/h := by
  rw [div_mul_div_comm, mul_assoc, mul_comm g b, ← mul_assoc,
    mul_div_mul_right _ _ hg]

theorem finiteSumDiv (s : Finset ι) (x : ι → ℝ) (z : ℝ) :
    (∑ i ∈ s, x i)/z = ∑ i ∈ s, x i/z := by
  simp_rw [div_eq_mul_inv, sum_mul]

theorem catalogueSum (s : Finset ι) (x : ι → ℝ) (z : ℝ)
    (hz : z ≠ 0) (hx : ∑ i ∈ s, x i = z) :
    ∑ i ∈ s, x i / z = 1 := by
  rw [← finiteSumDiv, hx, div_self hz]

theorem normalizedRow (s : Finset ι) (x : ι → ℝ) (a z : ℝ)
    (hz : z ≠ 0) (hx : ∑ i ∈ s, x i = z) :
    ∑ i ∈ s, a * x i / z = a := by
  rw [← finiteSumDiv, ← mul_sum, hx, mul_div_cancel_right₀ _ hz]

theorem gramPositive (s : Finset ι) (x c : ι → ℝ) (z : ℝ)
    (hz : 0 ≤ z) :
    0 ≤ ∑ i ∈ s, ∑ j ∈ s, (c i * x i) * (c j * x j) / z := by
  simp_rw [← finiteSumDiv, ← mul_sum, ← sum_mul]
  exact div_nonneg (mul_self_nonneg _) hz

theorem posteriorSquare (s : Finset ι) (x : ι → ℝ) (z : ℝ)
    (hx : ∑ i ∈ s, x i = 1) (hz : (s.card : ℝ)*z = 1) :
    ∑ i ∈ s, (x i-z)^2 = (∑ i ∈ s, (x i)^2)-z := by
  have h (i : ι) : (x i-z)^2 = (x i)^2-x i*(2*z)+z^2 := by ring
  simp_rw [h, sum_add_distrib, sum_sub_distrib, ← sum_mul, hx, sum_const, nsmul_eq_mul]
  linear_combination z * hz

theorem signedReturn (a b : ℝ) (h : a+b ≠ 0) :
    (a-b)^2/(2*(a+b)) = (a+b)/2-2*a*b/(a+b) := by
  field_simp
  ring

theorem pairLower (a b z : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hz : 0 < z) (hab : 0 < a+b) (h : a+b ≤ 2*z) :
    a*b/z ≤ 2*a*b/(a+b) := by
  rw [div_le_div_iff₀ hz hab]
  nlinarith only [mul_le_mul_of_nonneg_left h (mul_nonneg ha hb)]

theorem pairUpper (a b z : ℝ) (hb : 0 ≤ b) (hz : 0 < z)
    (h : z ≤ a+b) : b/(a+b) ≤ b/z := by
  exact div_le_div_of_nonneg_left hb hz h

theorem unionWeight (z : ℝ) : 1-(1-z)^2 = 2*z-z^2 := by ring

theorem squareJensen (s : Finset ι) (p x : ι → ℝ) (m : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (h1 : ∑ i ∈ s, p i = 1)
    (hm : ∑ i ∈ s, p i*x i = m) :
    m^2 ≤ ∑ i ∈ s, p i*(x i)^2 := by
  have h (i : ι) : p i*(x i-m)^2 =
      p i*(x i)^2 - p i*x i*(2*m) + p i*m^2 := by ring
  have hn := sum_nonneg (s := s) (fun i hi => mul_nonneg (hp i hi) (sq_nonneg (x i-m)))
  simp_rw [h, sum_add_distrib, sum_sub_distrib, ← sum_mul, hm, h1] at hn
  linarith

theorem markedDeficit (a b m : ℝ) (h : a ≤ b) (hm : 0 ≤ m) :
    m*(1-b) ≤ m*(1-a) := by
  exact mul_le_mul_of_nonneg_left (sub_le_sub_left h 1) hm

theorem removeConstant (a b z c : ℝ) :
    ((a-c)-(b-c))^2*z = (a-b)^2*z := by ring

theorem centeredSize (s : Finset ι) (x : ι → ℝ) (m n : ℝ)
    (h : ∑ i ∈ s, x i = n*m) (hn : (s.card : ℝ) = n) :
    (∑ i ∈ s, (x i-m)^2) = (∑ i ∈ s, (x i)^2) - n*m^2 := by
  have e (i : ι) : (x i-m)^2 = (x i)^2-x i*(2*m)+m^2 := by ring
  simp_rw [e, sum_add_distrib, sum_sub_distrib, ← sum_mul, h, sum_const, nsmul_eq_mul, hn]
  ring

theorem supportBound (x m n : ℝ) (h : (n*m)^2 ≤ (n-1)*x) :
    x ≤ n*(x-n*m^2) := by nlinarith

theorem markedUnit (x v d n r : ℝ) (hd : 0 ≤ d)
    (hv : x ≤ n*v) (he : r ≤ d*x) : r ≤ n*d*v := by
  nlinarith only [he, mul_le_mul_of_nonneg_left hv hd]

theorem baselineTelescope (n : ℝ) (hn : n ≠ 0) (ht : n-1 ≠ 0) :
    (1/n)/(n-1) = 1/(n-1)-1/n := by
  field_simp
  ring

theorem laplaceMass (s : Finset ι) (p x y : ι → ℝ)
    (hx : ∀ i ∈ s, x i ≠ 0) :
    ∑ i ∈ s, p i*x i*((1-y i)/x i) = ∑ i ∈ s, p i*(1-y i) := by
  refine sum_congr rfl (fun i hi => ?_)
  have h := hx i hi
  field_simp

theorem localResidual (r a c : ℝ) (hr : r ≠ 0) :
    r*(a/r-c)^2 = a^2/r - a*(2*c)+r*c^2 := by
  field_simp
  ring

theorem exactCorrection (s : Finset ι) (p r a : ι → ℝ) (f q : ℝ)
    (hr : ∀ i ∈ s, r i ≠ 0) (hf : f ≠ 0)
    (h1 : ∑ i ∈ s, p i*r i = f) (h2 : ∑ i ∈ s, p i*a i = q) :
    (∑ i ∈ s, p i*r i*(a i/r i-q/f)^2) =
      (∑ i ∈ s, p i*((a i)^2/r i)) - q^2/f := by
  have h : (∑ i ∈ s, p i*r i*(a i/r i-q/f)^2) =
      ∑ i ∈ s, (p i*((a i)^2/r i) - p i*a i*(2*(q/f)) + p i*r i*(q/f)^2) := by
    refine sum_congr rfl (fun i hi => ?_)
    rw [mul_assoc, localResidual _ _ _ (hr i hi)]
    ring
  rw [h, sum_add_distrib, sum_sub_distrib, ← sum_mul, ← sum_mul, h1, h2]
  field_simp
  ring

theorem correctionSign (s : Finset ι) (p r a : ι → ℝ) (c : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hr : ∀ i ∈ s, 0 ≤ r i) :
    0 ≤ ∑ i ∈ s, p i*r i*(a i/r i-c)^2 := by
  refine sum_nonneg (fun i hi => ?_)
  exact mul_nonneg (mul_nonneg (hp i hi) (hr i hi)) (sq_nonneg _)

theorem harmonicBracket (h j g c : ℝ) (hc : 0 ≤ c) (hl : h-j-1 = c)
    (hu : h-j ≤ g+1) : j ≤ h-1 ∧ h-1 ≤ j+g := by constructor <;> linarith

theorem inflation (l d t u v w : ℝ) (hd : l = d+t)
    (hu : -t ≤ u) (hv : w ≤ d+v) : w ≤ l+u+v := by linarith

theorem cutoffRemainder (y r a s : ℝ) (hs : r-a ≤ s) :
    y-s ≤ max 0 (y-r+a) := by linarith [le_max_right 0 (y-r+a)]

theorem endpointDrop (u v p : ℝ) (h : p = v) :
    u+v-2*p = u-v := by linarith

theorem totalDrop (d : ℕ → ℝ) (m : ℕ) :
    ∑ i ∈ range m, (d i-d (i+1)) = d 0 - d m := by
  induction m with
  | zero => simp
  | succ m ih => rw [sum_range_succ, ih]; ring

theorem triangularWeight (i : ℝ) : (i+1)^2-i^2 = 2*i+1 := by ring

theorem weightedStep (a b w : ℝ) : (w*a-w*b)^2 = w^2*(a-b)^2 := by ring

theorem optimalStep (d t c : ℝ) (hd : d ≠ 0) :
    d*(t-c/d)^2 = d*t^2 - t*(2*c) + c^2/d := by
  field_simp
  ring

theorem inverseCost (s : Finset ι) (d t : ι → ℝ) (c : ℝ)
    (hd : ∀ i ∈ s, 0 < d i) (ht : ∑ i ∈ s, t i = 1)
    (hc : c*(∑ i ∈ s, 1/d i) = 1) :
    c ≤ ∑ i ∈ s, d i*(t i)^2 := by
  have h : (∑ i ∈ s, d i*(t i-c/d i)^2) =
      ∑ i ∈ s, (d i*(t i)^2 - t i*(2*c) + (1/d i)*c^2) := by
    refine sum_congr rfl (fun i hi => ?_)
    rw [optimalStep _ _ _ (hd i hi).ne']
    ring
  have hn := sum_nonneg (s := s)
    (fun i hi => mul_nonneg (hd i hi).le (sq_nonneg (t i-c/d i)))
  rw [h, sum_add_distrib, sum_sub_distrib, ← sum_mul, ← sum_mul, ht] at hn
  nlinarith only [hn, congrArg (fun z : ℝ => z*c) hc]

theorem areaCancellation (u k b : ℝ) (hk : 0 < k) (h : u ≤ k^2*b) :
    2*u/k^2 ≤ 2*b := by
  rw [div_le_iff₀ (by positivity : 0 < k^2)]
  linarith

theorem sixProjections (u v w x e : ℝ)
    (hu : u ≤ e) (hv : v ≤ e) (hw : w ≤ e) (hx : x ≤ e) (he : 0 ≤ e) :
    (u+v+w+x+0+0)/6 ≤ e := by linarith

theorem timeStep (x : ℝ) (n : ℕ) (hx : 0 ≤ x) (h : x ≤ 1) :
    1-x^n ≤ n*(1-x) := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [pow_succ, Nat.cast_succ]
    have hp : x^n ≤ 1 := pow_le_one₀ hx h
    nlinarith only [ih, mul_nonneg (sub_nonneg.mpr hp) (sub_nonneg.mpr h)]

theorem decayBound (a b r d : ℝ) (ha : 0 ≤ a)
    (h : a ≤ b+r*b) (hd : b^2 = d) :
    a^2 ≤ (1+r)^2*d := by
  rw [← hd, ← mul_pow]
  exact pow_le_pow_left₀ ha (by linarith) _

theorem spectralTail (x t d : ℝ) (ht : 0 < t) (h : t*x ≤ d) :
    x ≤ d/t := by
  rw [le_div_iff₀ ht]
  linarith

theorem filterBound (x y m a v : ℝ) (hy : 0 ≤ y)
    (hm : m ≤ 1) (ha : 0 ≤ a) (h : x ≤ v+a*(m-y)) :
    x ≤ v+a := by nlinarith

theorem independentPrefix (s : Finset ι) (p x : ι → ℝ) :
    (∑ i ∈ s, ∑ j ∈ s, (p i*x i)*(p j*x j)) = (∑ i ∈ s, p i*x i)^2 := by
  simp_rw [← mul_sum, ← sum_mul, sq]

theorem clockCoefficient (q a b x : ℝ) (hx : 0 ≤ x)
    (hq : 99*x/100 ≤ q) (ha : q-a ≤ 30*x/128) (hb : b ≤ 3*x/40) :
    x/2 ≤ a-b := by linarith

end Shoulder236
#print axioms Shoulder236.splitDensity
#print axioms Shoulder236.splitThreshold
#print axioms Shoulder236.bridgeRatio
#print axioms Shoulder236.catalogueSum
#print axioms Shoulder236.normalizedRow
#print axioms Shoulder236.gramPositive
#print axioms Shoulder236.posteriorSquare
#print axioms Shoulder236.signedReturn
#print axioms Shoulder236.pairLower
#print axioms Shoulder236.pairUpper
#print axioms Shoulder236.unionWeight
#print axioms Shoulder236.squareJensen
#print axioms Shoulder236.markedDeficit
#print axioms Shoulder236.removeConstant
#print axioms Shoulder236.centeredSize
#print axioms Shoulder236.supportBound
#print axioms Shoulder236.markedUnit
#print axioms Shoulder236.baselineTelescope
#print axioms Shoulder236.laplaceMass
#print axioms Shoulder236.localResidual
#print axioms Shoulder236.exactCorrection
#print axioms Shoulder236.correctionSign
#print axioms Shoulder236.harmonicBracket
#print axioms Shoulder236.inflation
#print axioms Shoulder236.cutoffRemainder
#print axioms Shoulder236.endpointDrop
#print axioms Shoulder236.totalDrop
#print axioms Shoulder236.triangularWeight
#print axioms Shoulder236.weightedStep
#print axioms Shoulder236.optimalStep
#print axioms Shoulder236.inverseCost
#print axioms Shoulder236.areaCancellation
#print axioms Shoulder236.sixProjections
#print axioms Shoulder236.timeStep
#print axioms Shoulder236.decayBound
#print axioms Shoulder236.spectralTail
#print axioms Shoulder236.filterBound
#print axioms Shoulder236.finiteSumDiv
#print axioms Shoulder236.independentPrefix
#print axioms Shoulder236.clockCoefficient
