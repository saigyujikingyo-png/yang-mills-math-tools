import Mathlib.Analysis.MeanInequalities
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- EX200. 有限加权表、错配、停时增量、条件高斯的代数核。 -/
noncomputable section
namespace Slit200
open Finset
variable {ι κ σ : Type*}

section Norms

theorem avgVar (s : Finset ι) (p f : ι → ℝ) (m : ℝ)
    (hp : ∑ i ∈ s, p i = 1) (hm : ∑ i ∈ s, p i*f i = m) :
    ∑ i ∈ s, p i*(f i-m)^2 = (∑ i ∈ s, p i*(f i)^2) - m^2 := by
  calc
    _ = ∑ i ∈ s, (p i*f i^2 - 2*m*(p i*f i) + m^2*p i) := by
      exact sum_congr rfl fun _ _ => by ring
    _ = _ := by rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, ← mul_sum, hp, hm]; ring

theorem squareAvg (s : Finset ι) (p f : ι → ℝ)
    (hp : ∑ i ∈ s, p i = 1) (h : ∀ i ∈ s, 0 ≤ p i) :
    (∑ i ∈ s, p i*f i)^2 ≤ ∑ i ∈ s, p i*(f i)^2 := by
  apply sub_nonneg.mp
  rw [← avgVar s p f _ hp rfl]
  exact sum_nonneg fun i hi => mul_nonneg (h i hi) (sq_nonneg _)

theorem gramToOneArm (s : Finset ι) (p f b : ι → ℝ)
    (hp : ∑ i ∈ s, p i = 1) (h : ∀ i ∈ s, 0 ≤ p i)
    (hb : ∀ i ∈ s, (f i)^2 ≤ b i) :
    (∑ i ∈ s, p i*f i)^2 ≤ ∑ i ∈ s, p i*b i :=
  (squareAvg s p f hp h).trans
    (sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (hb i hi) (h i hi))

theorem reflectionLoss (x y e r : ℝ) (h : |x-y| ≤ e)
    (hb : y^2 ≤ r+e) : x ≤ e+Real.sqrt (r+e) := by
  have hr : 0 ≤ r+e := (sq_nonneg _).trans hb
  have hy := Real.sqrt_nonneg (r+e)
  have hy' := Real.sq_sqrt hr
  nlinarith [(abs_le.mp h).2]

theorem gramFiber (s : Finset ι) (a b : ι → ℝ) (hu : ∑ i ∈ s, b i^2 = 1) :
    (∑ i ∈ s, a i*b i)^2 ≤ ∑ i ∈ s, a i^2 := by
  simpa [hu] using sum_mul_sq_le_sq_mul_sq s a b

theorem evalBound (s : Finset ι) (v c : ι → ℝ) :
    (∑ i ∈ s, c i*v i)^2 ≤ (∑ i ∈ s, c i^2) * ∑ i ∈ s, v i^2 :=
  sum_mul_sq_le_sq_mul_sq s c v

theorem normSum (s : Finset ι) (t : Finset κ) (p : ι → ℝ) (v : ι → κ → ℝ)
    (h : ∀ j ∈ t, ∑ i ∈ s, p i*(v i j)^2 = 1) :
    ∑ i ∈ s, p i*(∑ j ∈ t, (v i j)^2) = (t.card : ℝ) := by
  simp_rw [mul_sum]
  rw [sum_comm]
  simp [sum_congr rfl h]

theorem tensorNormSq (s : Finset ι) (t : Finset κ) (a : ι → ℝ) (b : κ → ℝ) :
    ∑ i ∈ s, ∑ j ∈ t, (a i*b j)^2 =
      (∑ i ∈ s, a i^2) * (∑ j ∈ t, b j^2) := by
  simp_rw [mul_pow]
  rw [sum_mul_sum]

theorem armProduct (s : Finset ι) (p x y : ι → ℝ) (n : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i)
    (hx : ∑ i ∈ s, p i*(x i)^2 ≤ n) (hy : ∑ i ∈ s, p i*(y i)^2 ≤ n) :
    ∑ i ∈ s, p i*x i*y i ≤ n := by
  have h : ∑ i ∈ s, (p i*(x i)^2 + p i*(y i)^2 - 2*(p i*x i*y i)) ≥ 0 := by
    refine sum_nonneg fun i hi => ?_
    nlinarith only [mul_nonneg (hp i hi) (sq_nonneg (x i-y i))]
  rw [sum_sub_distrib, sum_add_distrib, ← mul_sum] at h
  linarith

theorem envelope (s : Finset ι) (a b : ι → ℝ)
    (ha : ∀ i ∈ s, |a i| ≤ 1) :
    |∑ i ∈ s, a i*b i| ≤ ∑ i ∈ s, |b i| := by
  refine (abs_sum_le_sum_abs _ _).trans (sum_le_sum fun i hi => ?_)
  rw [abs_mul]
  simpa using mul_le_mul_of_nonneg_right (ha i hi) (abs_nonneg (b i))

theorem envelopeMass (s : Finset ι) (t : Finset κ) (l : ι → ℝ)
    (a : κ → ι → ℝ) (h : ∀ j ∈ t, ∑ i ∈ s, l i*|a j i| = 1) :
    ∑ i ∈ s, l i * (∑ j ∈ t, |a j i|) = (t.card : ℝ) := by
  simp_rw [mul_sum]
  rw [sum_comm]
  simp [sum_congr rfl h]

theorem ratioCancel (l x y a b z : ℝ) (hx : x ≠ 0) (hy : y ≠ 0) :
    (l*x*y/z)*(a/x)*(b/y) = l*a*b/z := by
  by_cases hz : z = 0
  · simp [hz]
  field_simp

theorem ratioAverage (s : Finset ι) (l x y a b : ι → ℝ)
    (hx : ∀ i ∈ s, x i ≠ 0) (hy : ∀ i ∈ s, y i ≠ 0) (z : ℝ) :
    ∑ i ∈ s, (l i*x i*y i/z)*(a i/x i)*(b i/y i)
        = (∑ i ∈ s, l i*a i*b i)/z := by
  rw [sum_div]
  exact sum_congr rfl fun i hi => ratioCancel _ _ _ _ _ _ (hx i hi) (hy i hi)

theorem normalizedPenalty (q k n d a b : ℝ) (hn : 0 < n) (hq : 0 < q)
    (hd : 0 < d) (hk : k ≥ d*q) (h : k*a*b ≤ n*q) :
    a*b ≤ n/d := by
  by_cases hz : a*b ≤ 0
  · exact hz.trans (by positivity)
  rw [le_div_iff₀ hd]
  apply le_of_mul_le_mul_left _ hq
  nlinarith only [mul_le_mul_of_nonneg_right hk (le_of_not_ge hz), h]

theorem rankBudget (d u v m : ℝ) (hd : 0 ≤ d)
    (hu : u ≤ d/10) (hv : v ≤ d/10) (hm : m ≤ d/10) :
    3*v+u+2*m ≤ d := by linarith

theorem bothLow (x y r : ℝ) (hx : r ≤ x) (hy : r ≤ y) (hr : 0 ≤ r) :
    r^2 ≤ x*y := by nlinarith [mul_le_mul hx hy hr (hr.trans hx)]

theorem rareTail (s : Finset ι) (p z : ι → ℝ) (c : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hz : ∀ i ∈ s, c ≤ z i) :
    c*(∑ i ∈ s, p i) ≤ ∑ i ∈ s, p i*z i := by
  rw [mul_sum]
  refine sum_le_sum fun i hi => ?_
  simpa [mul_comm] using mul_le_mul_of_nonneg_left (hz i hi) (hp i hi)

theorem supportApprox (m a d : ℝ) (hm : 0 < m)
    (h : |m-a| ≤ d*m) : (1-d)*m ≤ |a| ∧ |a| ≤ (1+d)*m := by
  constructor
  · linarith [(abs_le.mp h).2, le_abs_self a]
  · rw [abs_le]
    constructor <;> nlinarith [(abs_le.mp h).1, (abs_le.mp h).2]

theorem widthNecessary (d ε : ℝ) (hd : 0 ≤ d)
    (h : 1-ε ≤ d*(1+ε)) : (1-d)/(1+d) ≤ ε := by
  rw [div_le_iff₀ (by positivity : 0 < 1+d)]
  linarith

theorem overlapMoment (s : Finset ι) (p v : ι → ℝ) (c : ℝ)
    (ht : ∑ i ∈ s, p i ≤ c) (hp : ∀ i ∈ s, 0 ≤ p i)
    (hu : ∑ i ∈ s, p i*(v i)^2 ≤ 1) :
    (∑ i ∈ s, p i * v i)^2 ≤ c := by
  have h : ∑ i ∈ s, (Real.sqrt (p i))^2 = ∑ i ∈ s, p i :=
    sum_congr rfl fun i hi => Real.sq_sqrt (hp i hi)
  have h' : ∑ i ∈ s, (Real.sqrt (p i)*v i)^2 = ∑ i ∈ s, p i*(v i)^2 := by
    refine sum_congr rfl fun i hi => ?_
    rw [mul_pow, Real.sq_sqrt (hp i hi)]
  have h'' : ∑ i ∈ s, Real.sqrt (p i)*(Real.sqrt (p i)*v i) =
      ∑ i ∈ s, p i*v i := by
    refine sum_congr rfl fun i hi => ?_
    rw [← mul_assoc, ← sq, Real.sq_sqrt (hp i hi)]
  have a := sum_mul_sq_le_sq_mul_sq s (fun i => Real.sqrt (p i))
                                      (fun i => Real.sqrt (p i)*v i)
  rw [h, h', h''] at a
  have h₁ : 0 ≤ ∑ i ∈ s, p i := sum_nonneg hp
  exact a.trans ((mul_le_of_le_one_right h₁ hu).trans ht)

end Norms

section Posterior

theorem rootWeighted (s : Finset ι) (t : Finset κ) (u : ι → ℝ)
    (f : ι → κ → ℝ) :
    ∑ x ∈ t, (∑ i ∈ s, u i*f i x)^2 =
       ∑ i ∈ s, ∑ j ∈ s, u i*u j*(∑ x ∈ t, f i x*f j x) := by
  simp_rw [sq, sum_mul_sum]
  rw [sum_comm]
  refine sum_congr rfl fun i _ => ?_
  rw [sum_comm]
  refine sum_congr rfl fun j _ => ?_
  rw [mul_sum]
  exact sum_congr rfl fun _ _ => by ring

theorem rootPair (s : Finset ι) (t : Finset κ) (z : ι → κ → ℝ) (u : ι → ℝ)
    (hu : ∑ i ∈ s, (u i)^2 = 1) :
    (∑ i ∈ s, ∑ j ∈ s, (u i*u j)^2) *
      (∑ i ∈ s, ∑ x ∈ t, (z i x)^2) = ∑ i ∈ s, ∑ x ∈ t, (z i x)^2 := by
  rw [tensorNormSq, hu, one_mul, one_mul]

theorem posteriorSmall (s : Finset ι) (u : ι → ℝ) (e : ℝ)
    (hu : ∀ i ∈ s, 0 ≤ u i) (he : ∀ i ∈ s, u i ≤ e) :
    ∑ i ∈ s, u i^2 ≤ e*(∑ i ∈ s, u i) := by
  rw [mul_sum]
  exact sum_le_sum fun i hi => by rw [sq]; exact mul_le_mul_of_nonneg_right (he i hi) (hu i hi)

theorem posteriorMax (s : Finset ι) (u : ι → ℝ) (m : ℝ)
    (hu : ∀ i ∈ s, 0 ≤ u i) (hm : ∀ i ∈ s, u i ≤ m)
    (h : ∑ i ∈ s, u i^2 = 1) : 1 ≤ m * (∑ i ∈ s, u i) := by
  simpa [h] using posteriorSmall s u m hu hm

theorem posteriorCount (s : Finset ι) (p : ι → ℝ) (d : ℝ)
    (hp : ∀ i ∈ s, d ≤ p i) (hm : ∑ i ∈ s, p i ≤ 1) :
    (s.card : ℝ)*d ≤ 1 := by
  simpa using (sum_le_sum hp).trans hm

theorem residualCount (s : Finset ι) (p f : ι → ℝ)
    (hm : ∑ i ∈ s, p i = 1) :
    ∑ i ∈ s, p i*(1-f i) = 1 - ∑ i ∈ s, p i*f i := by
  simp_rw [mul_sub, mul_one, sum_sub_distrib, hm]

theorem bayesComplement (s : Finset ι) (p : ι → ℝ)
    (k : ι) (hk : k ∈ s) :
    1 - ∑ i ∈ s, p i ^ 2 ≤ 2*(1-p k) := by
  have hx : p k ^ 2 ≤ ∑ i ∈ s, p i ^ 2 :=
    single_le_sum (f := fun i => p i^2) (fun i _ => sq_nonneg (p i)) hk
  nlinarith only [hx, sq_nonneg (1-p k)]

theorem compareRows (p q a : ℝ) (hq : 0 ≤ q) (h : 2*q ≤ p) (ha : a ≥ 2) :
    p - a*q ≤ 2*|p-q| := by
  nlinarith [le_abs_self (p-q), mul_nonneg (sub_nonneg.mpr ha) hq]

theorem trimPair (p q : ℝ) (h : 2*q ≤ p) : p ≤ 2*|p-q| := by
  linarith [le_abs_self (p-q)]

theorem posteriorInfo (p a b k u v t : ℝ) (ha : 0 < a) (hb : 0 < b)
    (hu : 0 < u) (hv : 0 < v) (hk : k ≥ p*t) :
    (p*(t/(a*b)))*(a/u)*(b/v) ≤ k/(u*v) := by
  field_simp
  linarith

theorem wrongAvg (s : Finset ι) (p v : ι → ℝ) (h : (∑ i ∈ s, p i*v i) ≠ 0) :
    ∑ i ∈ s, p i*(v i/(∑ j ∈ s, p j*v j)) = 1 := by
  simp_rw [← mul_div_assoc]
  rw [← sum_div, div_self h]

theorem clippedAvg (s : Finset ι) (p q v : ι → ℝ) (c : ℝ) (hc : 0 ≤ c)
    (h : ∀ i ∈ s, p i ≤ c*q i) (hv : ∀ i ∈ s, 0 ≤ v i)
    (hn : ∑ i ∈ s, q i*v i ≤ 1) : ∑ i ∈ s, p i*v i ≤ c := by
  calc
    _ ≤ ∑ i ∈ s, c*(q i*v i) := by
      refine sum_le_sum fun i hi => ?_
      rw [← mul_assoc]
      exact mul_le_mul_of_nonneg_right (h i hi) (hv i hi)
    _ ≤ c := by rw [← mul_sum]; exact mul_le_of_le_one_right hc hn

theorem rowPayment (a b x y : ℝ) (ha : 0 < a) (hb : 0 < b)
    (hy : a ≤ y) (h : x ≤ b) : x/y ≤ b/a := by
  rw [div_le_div_iff₀ (ha.trans_le hy) ha]
  nlinarith [mul_le_mul_of_nonneg_right h ha.le, mul_le_mul_of_nonneg_left hy hb.le]

theorem cutoffBudget (d a u n : ℝ) (ha : 0 ≤ a) (hu : 0 ≤ u)
    (h : 32*(a+u+n) ≤ d) (hn : 0 ≤ n) :
    2*a+3*u+4*n ≤ d/4 := by linarith

theorem productNear (a b x y : ℝ) :
    a*b - x*y = (a-x)*b + x*(b-y) := by ring

theorem mixLoss (a b x y ε : ℝ) (he : a*x+b*y ≤ ε)
    (hb : 0 ≤ b*y) : a*x ≤ ε := by linarith

end Posterior

section Bridges

theorem bandRecurrence (s : Finset ι) (p m n : ι → ℝ)
    (hm : ∀ i ∈ s, m i ≠ 0) (h : (∑ i ∈ s, p i*m i) ≠ 0) :
    ∑ i ∈ s, (p i*m i/(∑ j ∈ s, p j*m j))*(n i/m i)
       = (∑ i ∈ s, p i*n i)/(∑ i ∈ s, p i*m i) := by
  rw [sum_div]
  refine sum_congr rfl fun i hi => ?_
  have hx := hm i hi
  field_simp

theorem stackedAlternative (s : Finset ι) (t : Finset κ)
    (p : ι → ℝ) (m : ι → κ → ℝ) (c : κ → ℝ) :
    ∑ i ∈ s, p i * (∑ j ∈ t, c j*m i j)
      = ∑ j ∈ t, c j * (∑ i ∈ s, p i*m i j) := by
  simp_rw [mul_sum]
  rw [sum_comm]
  exact sum_congr rfl fun j _ => sum_congr rfl fun i _ => by ring

theorem stoppedIncrement (x : ℝ) (s : Finset ι) (p m : ι → ℝ) (a : ℝ)
    (hp : ∑ i ∈ s, p i = 1) (hm : ∑ i ∈ s, p i*m i = x) :
    ∑ i ∈ s, p i*(x+a*(m i-x)) = x := by
  calc
    _ = ∑ i ∈ s, (p i*x + a*(p i*m i) - a*x*p i) :=
        sum_congr rfl fun _ _ => by ring
    _ = x := by
      rw [sum_sub_distrib, sum_add_distrib, ← sum_mul, ← mul_sum, ← mul_sum, hp, hm]
      ring

theorem stoppedLoss (p t u v : ℝ) (ht : 0 < t) (hv : 0 ≤ v) (h : p*t + v ≤ u) :
    p ≤ u/t := by rw [le_div_iff₀ ht]; linarith

theorem iteratedDelete (p q a b e : ℝ) (ha : 0 < a) (hb : 0 < b)
    (h : p*a ≤ q) (hq : q*b ≤ e) : p ≤ e/(a*b) := by
  rw [le_div_iff₀ (mul_pos ha hb), ← mul_assoc]
  exact (mul_le_mul_of_nonneg_right h hb.le).trans hq

theorem scoreRatio (v w x y z : ℝ) (hx : x ≠ 0) (hy : y ≠ 0) (hw : w ≠ 0) :
    (v*z/x)/(w*y/x) = v*z/(w*y) := by field_simp

theorem twoCycle (a b c d x y t : ℝ)
    (hc : 0 ≤ c) (hd : 0 ≤ d) (hx : 0 < x) (hy : 0 < y)
    (ha : y*c ≤ t*(x*a)) (hb : x*d ≤ t*(y*b)) :
    c*d ≤ t^2*(a*b) := by
  apply le_of_mul_le_mul_left _ (mul_pos hx hy)
  have h := mul_le_mul ha hb (mul_nonneg hx.le hd) ((mul_nonneg hy.le hc).trans ha)
  nlinarith only [h]

theorem relDrift (m n a b δ : ℝ) (hm : 0 < m) (hn : 0 < n)
    (ha : a ≤ δ*m) (hb : n ≤ δ*b) (hd : 0 ≤ δ) :
    a*n ≤ δ^2*(m*b) := by
  have h := mul_le_mul ha hb hn.le (mul_nonneg hd hm.le)
  nlinarith only [h]

theorem armGaugeRatio (m n a b c : ℝ) (hm : 0 < m) (hn : 0 < n)
    (hb : 0 < b) (hc : 0 < c)
    (hu : a ≤ c*m) (hl : n ≤ c*b) : a/b ≤ c^2*(m/n) := by
  rw [← mul_div_assoc, div_le_div_iff₀ hb hn]
  nlinarith only [relDrift m n a b c hm hn hu hl hc.le]

theorem rowDiag (d x m t : ℝ) (hd : 0 < d) (ht : t < 1)
    (h : 0 ≤ m) (hm : x ≤ t*d*m) (hp : d*m ≤ x) : m = 0 := by
  by_contra hn
  have h' := mul_lt_mul_of_pos_right ht (mul_pos hd (lt_of_le_of_ne h (Ne.symm hn)))
  nlinarith only [h', hm, hp]

end Bridges

section Discrimination

theorem classifierDisjoint (p q t : ℝ) (hp : 0 < p) (ht : 0 ≤ t) (hlt : t < 1)
    (h : q ≤ t*p) (h' : p ≤ t*q) : False := by
  have h₁ : t*p < p := by nlinarith only [mul_lt_mul_of_pos_right hlt hp]
  have h₂ : t*q ≤ t*p := mul_le_mul_of_nonneg_left (h.trans h₁.le) ht
  linarith only [h₁, h₂, h']

theorem normProjection (s : Finset ι) (p q : ι → ℝ) :
    |(∑ i ∈ s, p i) - (∑ i ∈ s, q i)| ≤ ∑ i ∈ s, |p i-q i| := by
  rw [← sum_sub_distrib]
  exact abs_sum_le_sum_abs _ _

theorem rowMass (s : Finset ι) (p : ι → ℝ) (a : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) : ∑ i ∈ s, |a*p i| = |a| *(∑ i ∈ s, p i) := by
  rw [mul_sum]
  exact sum_congr rfl fun i hi => by rw [abs_mul, abs_of_nonneg (hp i hi)]

theorem normOffDiagonal (s : Finset ι) (t : Finset κ) (p : ι → κ → ℝ)
    (a : ι → ℝ) (e : ℝ) (hp : ∀ i ∈ s, ∀ j ∈ t, 0 ≤ p i j)
    (hm : ∀ i ∈ s, ∑ j ∈ t, p i j ≤ e) :
    ∑ j ∈ t, |∑ i ∈ s, a i*p i j| ≤ e*(∑ i ∈ s, |a i|) := by
  calc
    _ ≤ ∑ j ∈ t, ∑ i ∈ s, |a i*p i j| :=
      sum_le_sum fun _ _ => abs_sum_le_sum_abs _ _
    _ ≤ _ := by
      rw [sum_comm, mul_sum]
      refine sum_le_sum fun i hi => ?_
      rw [rowMass t _ _ (hp i hi), mul_comm e]
      exact mul_le_mul_of_nonneg_left (hm i hi) (abs_nonneg _)

theorem nearIsometry (a v e d t : ℝ)
    (hd : (1-e)*a ≤ d) (ht : t ≤ e*a) (h : d-t ≤ v) :
    (1-2*e)*a ≤ v := by linarith

theorem hilbertTest (s : Finset ι) (v f : ι → ℝ) (δ : ℝ)
    (he : ∑ i ∈ s, v i^2 ≤ δ) (hf : ∑ i ∈ s, (f i)^2 ≤ 1) :
    (∑ i ∈ s, v i*f i)^2 ≤ δ := by
  have hz : 0 ≤ ∑ i ∈ s, (v i)^2 := sum_nonneg fun i _ => sq_nonneg _
  exact (sum_mul_sq_le_sq_mul_sq s v f).trans ((mul_le_of_le_one_right hz hf).trans he)

theorem gramDistance (x y : ℝ) (hy : y = x^2) :
    (x-1)^2 = y+1-2*x := by rw [hy]; ring

theorem gramEigen (y : ℝ) (hy : 0 < y) :
    y+1/y-2 = (y-1)^2/y := by field_simp; ring

theorem gramSumEigen (s : Finset ι) (y : ι → ℝ) (hy : ∀ i ∈ s, 0 < y i)
    (h : ∑ i ∈ s, y i = (s.card : ℝ)) :
    ∑ i ∈ s, (y i-1)^2/(y i) = (∑ i ∈ s, 1/y i) - s.card := by
  calc
    _ = ∑ i ∈ s, (y i+1/y i-2) := sum_congr rfl fun i hi => (gramEigen _ (hy i hi)).symm
    _ = _ := by rw [sum_sub_distrib, sum_add_distrib, h, sum_const, nsmul_eq_mul]; ring

theorem affinityError (a b c d : ℝ)
    (hc : a^2 ≤ c) (hd : b^2 ≤ d) : (a+b)^2 ≤ 2*(c+d) := by
  nlinarith [sq_nonneg (a-b)]

theorem inverseGram (n d e : ℝ) (hn : 0 ≤ n) (he : 0 ≤ e) (hf : e ≤ 1/2)
    (hd : d ≤ n/(1-e)) : d-n ≤ 2*n*e := by
  have he' : 0 < 1-e := by linarith
  have h₁ : n/(1-e) ≤ n*(1+2*e) := by
    rw [div_le_iff₀ he']
    nlinarith only [mul_nonneg hn (mul_nonneg he (show 0 ≤ 1-2*e by linarith))]
  linarith

theorem likelihoodTest (p q v d : ℝ) (hd : 0 < d)
    (h : d*q ≤ p) (hp : p ≤ v) : q ≤ v/d := by
  rw [le_div_iff₀ hd]; linarith

theorem entropyTwo (p a b t : ℝ) (h : p*t ≤ a) (hb : -p ≤ b) :
    p*(t-1) ≤ a+b := by linarith

theorem signedVariation (p q e : ℝ) (h : 1-e ≤ p) (hq : q ≤ e) :
    1-2*e ≤ p-q := by linarith

end Discrimination

section Gauge
variable {G : Type*} [Group G]

theorem timeUnit (h u : G) : h*u*(h*u)⁻¹ = 1 := mul_inv_cancel _

theorem reverseGauge (h k u : G) : h⁻¹*(h*u*k⁻¹)*k = u := by simp [mul_assoc]

theorem reverseEdge (h k u : G) : (h*u*k⁻¹)⁻¹ = k*u⁻¹*h⁻¹ := by simp [mul_assoc]

theorem timeFace (h k a b u v : G) :
    (h*a*k⁻¹)*((h*u)*b*(k*v)⁻¹)⁻¹ = h*(a*v*b⁻¹*u⁻¹)*h⁻¹ := by
  simp [mul_assoc]

theorem spaceFace (h k l m a b c d : G) :
    (h*a*k⁻¹)*(k*b*l⁻¹)*(l*c*m⁻¹)*(m*d*h⁻¹) = h*(a*b*c*d)*h⁻¹ := by
  simp [mul_assoc]

theorem spatialChain (h k l a b : G) :
    (h*a*k⁻¹)*(k*b*l⁻¹) = h*(a*b)*l⁻¹ := by simp [mul_assoc]

theorem keepColumn (u v h : G) : (u*h⁻¹)*(h*v) = u*v := by simp [mul_assoc]

theorem terminalGauge (u v h k : G) :
    (h*u)*(u⁻¹*v*k)*(h*k)⁻¹ = h*v*h⁻¹ := by simp [mul_assoc]

end Gauge

section Heat

theorem energySym (a b d k : ℝ) :
    d*(a^2+b^2)-2*k*a*b = (d-k)*(a^2+b^2)+k*(a-b)^2 := by ring

theorem timeEliminate (x y a b : ℝ) (ha : a ≠ 0) :
    a*x^2-2*b*x*y = a*(x-b*y/a)^2 - b^2*y^2/a := by field_simp; ring

theorem endEliminate (d s x y z : ℝ) :
    d*(x^2+2*y^2+z^2-2*s*y*(x+z)) =
      d*((x-s*y)^2+(z-s*y)^2+2*(1-s^2)*y^2) := by ring

theorem nodeRatio (d s : ℝ) (hd : 0 < d) (hs : s^2 < 1) :
    (1/(2*d*(1-s^2)))/(1/(2*d)) = 1/(1-s^2) := by
  have h1 : 0 < 1-s^2 := by linarith
  field_simp

theorem longerRatio (a b u v : ℝ) (ha : 0 < a)
    (h : a*u ≤ b*v) : u ≤ (b/a)*v := by field_simp; linarith

theorem harmonicComparison (a b c d e : ℝ) (ha : a ≤ e*b) (hc : c ≤ e*d) :
    a+c ≤ e*(b+d) := by linarith

theorem modeDomination (a b x c : ℝ) (ha : 0 < a) (hb : 0 < b)
    (h : b ≤ c*a) : x^2/a ≤ c*(x^2/b) := by
  field_simp
  nlinarith only [mul_le_mul_of_nonneg_left h (sq_nonneg x)]

theorem dataSplit (q r s t u v : ℝ)
    (h : q = r+s) (h' : t = u+v) (hr : r = u) : q-t = s-v := by linarith

theorem infoChain (p q r : ℝ) (hp : 0 < p) (hq : 0 < q) (hr : 0 < r) :
    Real.log (p/r) = Real.log (p/q)+Real.log (q/r) := by
  rw [Real.log_div hp.ne' hr.ne', Real.log_div hp.ne' hq.ne',
      Real.log_div hq.ne' hr.ne']
  ring

theorem logWeak (x : ℝ) (hx : 0 ≤ x) : Real.log (1+x) ≤ x := by
  simpa using Real.log_le_sub_one_of_pos (show 0 < 1+x by linarith)

theorem logLower (x : ℝ) (hx : 0 ≤ x) : x/(1+x) ≤ Real.log (1+x) := by
  have h := Real.log_le_sub_one_of_pos (show 0 < (1+x)⁻¹ by positivity)
  rw [Real.log_inv] at h
  have h' : x/(1+x) = 1-(1+x)⁻¹ := by field_simp; ring
  linarith

theorem logScale (x c : ℝ) (hx : 0 ≤ x) (hc : 1 ≤ c) :
    Real.log (1+c*x) ≤ c*Real.log (1+x) := by
  have h₁ : 0 < 1+c*x := by nlinarith
  have h₂ : 0 < 1+x := by positivity
  have h := Real.log_le_sub_one_of_pos (div_pos h₁ h₂)
  rw [Real.log_div h₁.ne' h₂.ne'] at h
  have k : (1+c*x)/(1+x)-1 = (c-1)*(x/(1+x)) := by field_simp; ring
  rw [k] at h
  nlinarith only [h, mul_le_mul_of_nonneg_left (logLower x hx) (sub_nonneg.mpr hc)]

theorem logScaleSum (s : Finset ι) (x : ι → ℝ) (c : ℝ)
    (hx : ∀ i ∈ s, 0 ≤ x i) (hc : 1 ≤ c) :
    ∑ i ∈ s, Real.log (1+c*x i) ≤ c * ∑ i ∈ s, Real.log (1+x i) := by
  rw [mul_sum]
  exact sum_le_sum fun i hi => logScale _ _ (hx i hi) hc

theorem logConvexPair (u v m n : ℝ) :
    (m*u+n*v)*(m*u^3+n*v^3)-(m*u^2+n*v^2)^2 = m*n*u*v*(u-v)^2 := by ring

theorem thermalFlux : ((2:ℝ)^2/3)^3 = 64/27 := by norm_num

theorem u1Less (x y : ℝ) (hx : 0 < x) (hy : 0 < y) (hne : x ≠ y) :
    4*x*y/(x+y)^2 < 1 := by
  rw [div_lt_iff₀ (by positivity : 0 < (x+y)^2)]
  nlinarith [sq_pos_of_ne_zero (sub_ne_zero.mpr hne)]

theorem uvSquare (s c a b : ℝ) (h : s^2+c^2=1) :
    (a*s+b*c)^2+(a*c-b*s)^2 = a^2+b^2 := by
  nlinarith only [congrArg (fun t : ℝ => (a^2+b^2)*t) h]

end Heat


section WholeSheets

theorem likelihoodPosterior (p a b v : ℝ) (hp : p ≠ 0) (hb : b ≠ 0) :
    p*((a/p)*v/b) = a*v/b := by field_simp

theorem allRowsMass (s : Finset ι) (p a v : ι → ℝ) (hp : ∀ i ∈ s, p i ≠ 0)
    (h : (∑ i ∈ s, a i*v i) ≠ 0) :
    ∑ i ∈ s, p i*((a i/p i)*v i/(∑ j ∈ s, a j*v j)) = 1 := by
  calc
    _ = ∑ i ∈ s, a i*v i/(∑ j ∈ s, a j*v j) :=
      sum_congr rfl fun i hi => likelihoodPosterior _ _ _ _ (hp i hi) h
    _ = 1 := by rw [← sum_div, div_self h]

theorem shiftRN (x a p v w : ℝ) (hx : x ≠ 0) (ha : a ≠ 0)
    (hp : p ≠ 0) (hw : w ≠ 0) :
    (x/a)*(a/p)*(v/w) = x*v/(p*w) := by field_simp

theorem squareRootTail (s : Finset ι) (p : ι → ℝ) (hp : ∀ i ∈ s, 0 ≤ p i)
    (d : ℝ) (hd : 0 ≤ d) (h : ∀ i ∈ s, p i ≤ d^2) :
    ∑ i ∈ s, p i ≤ d*(∑ i ∈ s, Real.sqrt (p i)) := by
  rw [mul_sum]
  refine sum_le_sum fun i hi => ?_
  have hx : Real.sqrt (p i) ≤ d := by nlinarith [Real.sq_sqrt (hp i hi), h i hi]
  have hx' := mul_le_mul_of_nonneg_right hx (Real.sqrt_nonneg (p i))
  nlinarith only [hx', Real.sq_sqrt (hp i hi)]

theorem tensorGramCost (s : Finset ι) (u g : ι → ℝ) (C : ℝ)
    (hu : ∑ i ∈ s, u i^2 ≤ 1) (hg : ∑ i ∈ s, g i^2 ≤ C) :
    (∑ i ∈ s, u i*g i)^2 ≤ C := by
  have h : 0 ≤ ∑ i ∈ s, g i^2 := sum_nonneg fun i _ => sq_nonneg _
  exact (sum_mul_sq_le_sq_mul_sq s u g).trans ((mul_le_of_le_one_left h hu).trans hg)

theorem pigeonholeTable (s : Finset ι) (n : ι → ℝ) (d k : ℝ)
    (h : ∀ i ∈ s, n i ≤ d) (hn : 0 ≤ d) (hk : (s.card : ℝ) ≤ k) :
    ∑ i ∈ s, n i ≤ k*d := by
  have h₁ : ∑ i ∈ s, n i ≤ (s.card : ℝ)*d := by simpa using sum_le_sum h
  exact h₁.trans (mul_le_mul_of_nonneg_right hk hn)

theorem listMultiplicity (s : Finset ι) (f : ι → ℝ) (m : ℝ)
    (h : (s.card : ℝ) ≤ m) :
    (∑ i ∈ s, f i)^2 ≤ m * ∑ i ∈ s, (f i)^2 := by
  have h₁ : 0 ≤ ∑ i ∈ s, (f i)^2 := sum_nonneg fun i _ => sq_nonneg _
  have h₂ := sum_mul_sq_le_sq_mul_sq s (fun _ => (1 : ℝ)) f
  simp only [one_mul, one_pow, sum_const, nsmul_eq_mul, mul_one] at h₂
  exact h₂.trans (mul_le_mul_of_nonneg_right h h₁)

theorem listOperator (s : Finset ι) (t : Finset κ) (f : ι → κ → ℝ)
    (m : ℝ) (a : ι → ℝ) (hm : 0 ≤ m)
    (h : ∀ x ∈ t, (∑ i ∈ s, a i*f i x)^2 ≤ m*(∑ i ∈ s, (a i*f i x)^2))
    (hv : ∀ i ∈ s, ∑ x ∈ t, (f i x)^2 ≤ 1) :
    ∑ x ∈ t, (∑ i ∈ s, a i*f i x)^2 ≤ m * ∑ i ∈ s, (a i)^2 := by
  refine (sum_le_sum h).trans ?_
  rw [← mul_sum, sum_comm]
  apply mul_le_mul_of_nonneg_left _ hm
  refine sum_le_sum fun i hi => ?_
  simp_rw [mul_pow]
  rw [← mul_sum]
  exact mul_le_of_le_one_right (sq_nonneg _) (hv i hi)

theorem traceBudget (p r k m d : ℝ) (h : p ≤ r+d)
    (hr : r^2 ≤ k*m) : p ≤ Real.sqrt (k*m) + d := by
  have hn := (sq_nonneg r).trans hr
  nlinarith [Real.sqrt_nonneg (k*m), Real.sq_sqrt hn]

theorem jointChannels (s : Finset ι) (t : Finset κ)
    (p : ι → ℝ) (v : ι → κ → ℝ)
    (hp : ∑ i ∈ s, p i = 1)
    (hv : ∀ i ∈ s, ∑ j ∈ t, v i j = 1) :
    ∑ j ∈ t, ∑ i ∈ s, p i*v i j = 1 := by
  rw [sum_comm]
  calc
    _ = ∑ i ∈ s, p i := by
      refine sum_congr rfl fun i hi => ?_
      rw [← mul_sum, hv i hi, mul_one]
    _ = 1 := hp

theorem sameKernelVariation (s : Finset ι) (t : Finset κ) (p q : ι → ℝ)
    (v : ι → κ → ℝ) (hv : ∀ i ∈ s, ∀ j ∈ t, 0 ≤ v i j)
    (hn : ∀ i ∈ s, ∑ j ∈ t, v i j = 1) :
    ∑ i ∈ s, ∑ j ∈ t, |p i*v i j - q i*v i j| = ∑ i ∈ s, |p i-q i| := by
  refine sum_congr rfl fun i hi => ?_
  simp_rw [← sub_mul]
  rw [rowMass t _ _ (hv i hi), hn i hi, mul_one]

theorem terminalPosterior (l v z a b : ℝ) (hz : 0 < z) (ha : 0 < a) (hb : 0 < b) :
    (l*v/z)/(a/b) = l*v*b/(z*a) := by field_simp

theorem postProcessTail (e δ x y : ℝ) (hd : 0 < δ)
    (h : x*δ ≤ y) (h' : y*δ ≤ e) : x*δ^2 ≤ e := by
  nlinarith only [mul_le_mul_of_nonneg_right h hd.le, h']

theorem threeLevelTail (e δ x y : ℝ) (hd : 0 < δ)
    (h : x*δ^2 ≤ y) (h' : y*δ ≤ e) : x*δ^3 ≤ e := by
  nlinarith only [mul_le_mul_of_nonneg_right h hd.le, h']

theorem gramDetLower (x y z : ℝ) (hx : 0 ≤ x)
    (h : x ≤ 1) (h' : z ≤ 1-y) : x*z ≤ 1-y*x := by
  nlinarith only [h, mul_le_mul_of_nonneg_left h' hx]

theorem varianceAtThreshold (p n d : ℝ) (hd : 0 < d)
    (h : d*p ≤ n) : p ≤ n/d := by rw [le_div_iff₀ hd]; linarith

end WholeSheets

section StaticSpectrum

theorem squareProjection (a b c d : ℝ) (h : a^2 ≤ c) (h' : b^2 ≤ d) :
    (a+b)^2 ≤ 2*c+2*d := by nlinarith [sq_nonneg (a-b)]

theorem energyClass (m n : ℝ) (hm : 0 ≤ m) (hn : 0 ≤ n) :
    min m n ≤ Real.sqrt m * Real.sqrt n := by
  rw [← Real.sqrt_mul hm]
  rcases le_total m n with h|h
  · rw [min_eq_left h]
    nlinarith [Real.sq_sqrt (mul_nonneg hm hn), Real.sqrt_nonneg (m*n),
      mul_le_mul_of_nonneg_left h hm]
  · rw [min_eq_right h]
    nlinarith [Real.sq_sqrt (mul_nonneg hm hn), Real.sqrt_nonneg (m*n),
      mul_le_mul_of_nonneg_right h hn]

theorem accumulatedEnergy (s : Finset ι) (n : ι → ℝ) (m : ℝ) (hm : 0 ≤ m)
    (hn : ∀ i ∈ s, 0 ≤ n i) :
    ∑ i ∈ s, min (n i) m ≤ Real.sqrt m * (∑ i ∈ s, Real.sqrt (n i)) := by
  rw [mul_sum]
  refine sum_le_sum fun i hi => ?_
  rw [min_comm]
  exact energyClass m _ hm (hn i hi)

theorem squareRetained (p h p' h' : ℝ) (hp : 0 ≤ p) (hh : 0 ≤ h)
    (ha : p ≤ p') (hb : h ≤ h') : Real.sqrt p*Real.sqrt h ≤ Real.sqrt p'*Real.sqrt h' := by
  rw [← Real.sqrt_mul hp, ← Real.sqrt_mul (hp.trans ha)]
  exact Real.sqrt_le_sqrt (mul_le_mul ha hb hh (hp.trans ha))

theorem jointSquaredClass (s : Finset ι) (p q : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hq : ∀ i ∈ s, p i ≤ q i) :
    (∑ i ∈ s, Real.sqrt (p i))^2 ≤ (∑ i ∈ s, Real.sqrt (q i))^2 := by
  rw [sq, sq, sum_mul_sum, sum_mul_sum]
  exact sum_le_sum fun i hi => sum_le_sum fun j hj =>
    squareRetained _ _ _ _ (hp i hi) (hp j hj) (hq i hi) (hq j hj)

theorem aggregateTrace (x a v p q : ℝ) (h : x ≤ a+v) (hx : 0 ≤ x)
    (ha : a^2 ≤ p) (hv : v^2 ≤ q) : x^2 ≤ 2*p+2*q := by
  exact (pow_le_pow_left₀ hx h 2).trans (squareProjection _ _ _ _ ha hv)

theorem coveringCount (s : Finset ι) (x : ι → ℝ) (t n : ℝ)
    (ht : 0 < t) (h : ∀ i ∈ s, t ≤ x i) (hn : ∑ i ∈ s, x i ≤ n) :
    (s.card : ℝ) ≤ n/t := by
  rw [le_div_iff₀ ht]
  simpa using (sum_le_sum h).trans hn

theorem staticChain (ge e g gt t get et q : ℝ)
    (hge : 0 < ge) (he : 0 < e) (hg : 0 < g) (hgt : 0 < gt)
    (ht : 0 < t) (het : 0 < et) (hq : 0 < q) :
    (ge/e/g)*(get/ge/q) = (gt/g/t)*(get*t/(gt*et))*(et/e/q) := by field_simp

theorem conditionalSlit (m v x z : ℝ) (hm : 0 < m) (hv : 0 < v)
    (hx : 0 < x) (hz : 0 < z) :
    (m/x)/(v/z) = (m/v)/(x/z) := by field_simp

theorem firstLinkAverage (s : Finset ι) (p u v : ι → ℝ)
    (hu : ∀ i ∈ s, u i ≠ 0) (h : (∑ i ∈ s, p i*u i) ≠ 0) :
    ∑ i ∈ s, (p i*u i/(∑ j ∈ s, p j*u j))*(v i/u i)
        = (∑ i ∈ s, p i*v i)/(∑ i ∈ s, p i*u i) :=
  bandRecurrence s p u v hu h

theorem staticBudget (d i a b x : ℝ) (hi : 2*d ≤ i)
    (ha : -(d/8) ≤ a) (hb : -(d/8) ≤ b) (hx : x ≤ d/2) :
    5*d/4 ≤ i+a+b-x := by linarith

theorem listCalibration (s : Finset ι) (p : ι → ℝ) (n r : ℝ)
    (hn : 0 < n) (hp : ∀ i ∈ s, 0 ≤ p i)
    (h : (∑ i ∈ s, p i)/n ≤ r) (k : ι) (hk : k ∈ s) :
    p k ≤ n*r := by
  have h' := single_le_sum hp hk
  rw [div_le_iff₀ hn] at h
  linarith

theorem overlapTV (p q x y : ℝ) (hp : p ≤ x) (hq : q ≤ y) : p+q ≤ x+y :=
  add_le_add hp hq

theorem smallAffinity (s : Finset ι) (p q : ι → ℝ) (e : ℝ)
    (h : ∑ i ∈ s, p i^2 ≤ e) (h' : ∑ i ∈ s, q i^2 ≤ 1) :
    ∑ i ∈ s, p i*q i ≤ Real.sqrt e := by
  have z := hilbertTest s p q e h h'
  have x := (sq_nonneg _).trans z
  nlinarith [Real.sqrt_nonneg e, Real.sq_sqrt x]

theorem maxPriorMass (s : Finset ι) (p : ι → ℝ) (a : ℝ)
    (h : ∀ i ∈ s, p i ≤ a^2) :
    ∑ i ∈ s, p i ≤ (s.card : ℝ)*a^2 := by simpa using sum_le_sum h

theorem integratedRows (s : Finset ι) (p a b : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (h : ∀ i ∈ s, a i ≤ b i) :
    ∑ i ∈ s, p i*a i ≤ ∑ i ∈ s, p i*b i :=
  sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (h i hi) (hp i hi)

end StaticSpectrum

section AnchoredBridge

theorem anchorCancel (w z u b v h l : ℝ) (hz : 0 < z) (hb : 0 < b) (hl : 0 < l) :
    w*(z*u/b)/l*(v*h/z) = w*u*v*h/(b*l) := by
  field_simp

theorem crossedHeat (a b c d r s t u : ℝ)
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (hr : 0 < r) (hu : 0 < u) :
    (a*d*s)*(b*c*t)/((a*c*r)*(b*d*u)) = s*t/(r*u) := by
  field_simp

theorem weightedOffDiagonal (s : Finset ι) (k m p : ι → ℝ)
    (hp : ∀ i ∈ s, 0 < p i) (z : ℝ) :
    (∑ i ∈ s, p i*(m i/p i*k i/z)) = (∑ i ∈ s, m i*k i)/z := by
  rw [Finset.sum_div]
  refine sum_congr rfl fun i hi => ?_
  have h := hp i hi
  rw [← mul_div_assoc, ← mul_assoc, mul_div_cancel₀ _ h.ne']

theorem purityUpper (s : Finset ι) (q : ι → ℝ) (x : ℝ)
    (h : ∀ i ∈ s, q i ^ 2 ≤ x) (ht : ∑ i ∈ s, q i^2 = 1) :
    ∑ i ∈ s, q i^4 ≤ x := by
  calc
    _ = ∑ i ∈ s, q i^2 * q i^2 := sum_congr rfl fun i _ => by ring
    _ ≤ ∑ i ∈ s, x * q i^2 := sum_le_sum fun i hi =>
      mul_le_mul_of_nonneg_right (h i hi) (sq_nonneg _)
    _ = _ := by rw [← mul_sum, ht, mul_one]

theorem rowNorm (s : Finset ι) (f g : ι → ℝ) (p q : ℝ)
    (h : ∑ i ∈ s, f i^2 = p) (k : ∑ i ∈ s, g i^2 = q) :
    (∑ i ∈ s, f i*g i)^2 ≤ p*q := h ▸ k ▸ evalBound s g f

theorem gaussFourProduct (x y a b : ℝ) :
    x*a+y*a+y*b+x*b=(x+y)*(a+b) := by ring

theorem gaussianPurityDet (z x y : ℝ) (hz : 0 < z) (hx : 0 < x) (hy : 0 < y) :
    (z / Real.sqrt (z*x*y))^2 = z/(x*y) := by
  rw [div_pow, Real.sq_sqrt (by positivity)]
  field_simp

theorem wallContraction (d p q f : ℝ) (hd : 0 < d)
    (hp : 0 ≤ p) (hq : 0 ≤ q) :
    (d*f)^2/((d+p)*(d+q)) ≤ f^2 := by
  rw [div_le_iff₀ (by positivity), mul_pow, mul_comm (d^2)]
  apply mul_le_mul_of_nonneg_left _ (sq_nonneg _)
  nlinarith [mul_nonneg hd.le hp, mul_nonneg hd.le hq, mul_nonneg hp hq]

theorem conditionalRatioMean (s : Finset ι) (p q : ι → ℝ) (x : ℝ)
    (hx : 0 < x) (h : ∑ i ∈ s, p i*q i = x) :
    ∑ i ∈ s, p i*(q i/x) = 1 := by
  simp_rw [← mul_div_assoc]
  rw [← Finset.sum_div, h, div_self hx.ne']

theorem quantileTransfer (p q a b : ℝ)
    (h : p ≤ q+a) (h' : q ≤ b) : p ≤ b+a := by linarith

theorem paymentThreeSheets (a b c d u : ℝ) (ha : 32*d ≤ a)
    (hb : -u ≤ b) (hc : c ≤ d) (hu : u ≤ d) : 29*d ≤ a+b-c-u := by linarith

theorem fourArms (x y z t u d : ℝ) (h : 29*d-5*u ≤ x+y+z+t)
    (hu : u ≤ d) (hd : 0 ≤ d) (hx : x < 2*d) (hy : y < 2*d)
    (hz : z < 2*d) (ht : t < 2*d) : False := by linarith

theorem slitExchange (x y d : ℝ) (hx : 2*d ≤ x) (hy : y ≤ d) : d ≤ x-y := by
  linarith

end AnchoredBridge

section OppositeWalls

theorem oppositeIdentity (p a b y ab ay byy : ℝ)
    (hp : 0 < p) (ha : 0 < a) (hb : 0 < b) (hy : 0 < y)
    (hab : 0 < ab) (hay : 0 < ay) (hby : 0 < byy) :
    (p*b/(ab*byy))*(p*a/(ab*ay)) =
      (p/(ab*y))*(p*y/(ay*byy))/(ab/(a*b)) := by
  field_simp

theorem oppositeLarge (p q j c i d u : ℝ)
    (h : p+q=j+c-i) (hj : d-u ≤ j) (hc : -u ≤ c)
    (hi : i ≤ d/6) (hu : 12*u ≤ d) : d/3 ≤ p ∨ d/3 ≤ q := by
  by_cases h' : d/3 ≤ p
  · exact Or.inl h'
  · right
    linarith

theorem symmetricEvents (p q e r : ℝ) (hp : 1-e ≤ p+q)
    (hq : q ≤ p+2*r) : (1-e)/2-r ≤ p := by linarith

theorem retainedHalf (x y e : ℝ) (hx : 0 ≤ x) (hy : y ≤ 1)
    (hle : y^2 ≤ 1/2+e) : (x+y)^2 ≤ 1/2+e+2*x+x^2 := by
  nlinarith [mul_le_mul_of_nonneg_left hy hx]

end OppositeWalls

#print axioms avgVar
#print axioms squareAvg
#print axioms gramToOneArm
#print axioms reflectionLoss
#print axioms gramFiber
#print axioms evalBound
#print axioms normSum
#print axioms tensorNormSq
#print axioms armProduct
#print axioms envelope
#print axioms envelopeMass
#print axioms ratioCancel
#print axioms ratioAverage
#print axioms normalizedPenalty
#print axioms rankBudget
#print axioms bothLow
#print axioms rareTail
#print axioms supportApprox
#print axioms widthNecessary
#print axioms overlapMoment
#print axioms rootWeighted
#print axioms rootPair
#print axioms posteriorSmall
#print axioms posteriorMax
#print axioms posteriorCount
#print axioms residualCount
#print axioms bayesComplement
#print axioms compareRows
#print axioms trimPair
#print axioms posteriorInfo
#print axioms wrongAvg
#print axioms clippedAvg
#print axioms rowPayment
#print axioms cutoffBudget
#print axioms productNear
#print axioms mixLoss
#print axioms bandRecurrence
#print axioms stackedAlternative
#print axioms stoppedIncrement
#print axioms stoppedLoss
#print axioms iteratedDelete
#print axioms scoreRatio
#print axioms twoCycle
#print axioms relDrift
#print axioms armGaugeRatio
#print axioms rowDiag
#print axioms classifierDisjoint
#print axioms normProjection
#print axioms rowMass
#print axioms normOffDiagonal
#print axioms nearIsometry
#print axioms hilbertTest
#print axioms gramDistance
#print axioms gramEigen
#print axioms gramSumEigen
#print axioms affinityError
#print axioms inverseGram
#print axioms likelihoodTest
#print axioms entropyTwo
#print axioms signedVariation
#print axioms timeUnit
#print axioms reverseGauge
#print axioms reverseEdge
#print axioms timeFace
#print axioms spaceFace
#print axioms spatialChain
#print axioms keepColumn
#print axioms terminalGauge
#print axioms energySym
#print axioms timeEliminate
#print axioms endEliminate
#print axioms nodeRatio
#print axioms longerRatio
#print axioms harmonicComparison
#print axioms modeDomination
#print axioms dataSplit
#print axioms infoChain
#print axioms logWeak
#print axioms logLower
#print axioms logScale
#print axioms logScaleSum
#print axioms logConvexPair
#print axioms thermalFlux
#print axioms u1Less
#print axioms uvSquare
#print axioms likelihoodPosterior
#print axioms allRowsMass
#print axioms shiftRN
#print axioms squareRootTail
#print axioms tensorGramCost
#print axioms pigeonholeTable
#print axioms listMultiplicity
#print axioms listOperator
#print axioms traceBudget
#print axioms jointChannels
#print axioms sameKernelVariation
#print axioms terminalPosterior
#print axioms postProcessTail
#print axioms threeLevelTail
#print axioms gramDetLower
#print axioms varianceAtThreshold
#print axioms squareProjection
#print axioms energyClass
#print axioms accumulatedEnergy
#print axioms squareRetained
#print axioms jointSquaredClass
#print axioms aggregateTrace
#print axioms coveringCount
#print axioms staticChain
#print axioms conditionalSlit
#print axioms firstLinkAverage
#print axioms staticBudget
#print axioms listCalibration
#print axioms overlapTV
#print axioms smallAffinity
#print axioms maxPriorMass
#print axioms integratedRows

#print axioms anchorCancel
#print axioms crossedHeat
#print axioms weightedOffDiagonal
#print axioms purityUpper
#print axioms rowNorm
#print axioms gaussFourProduct
#print axioms gaussianPurityDet
#print axioms wallContraction
#print axioms conditionalRatioMean
#print axioms quantileTransfer
#print axioms paymentThreeSheets
#print axioms fourArms
#print axioms slitExchange

#print axioms oppositeIdentity
#print axioms oppositeLarge
#print axioms symmetricEvents
#print axioms retainedHalf

end Slit200
