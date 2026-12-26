import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/- Finite assignment identities and estimates for DS. -/
noncomputable section
namespace Assign210
open Finset

variable {ι κ : Type*}

theorem permShift [Fintype ι] (s : ι → ι → ℝ) (x y : ι → ℝ) (π : Equiv.Perm ι) :
    (∑ i, (s i (π i) + x i + y (π i))) =
    (∑ i, s i (π i)) + (∑ i, x i) + ∑ i, y i := by
  simp only [sum_add_distrib, Equiv.sum_comp π y]

theorem permScale [Fintype ι] (j : ι → ι → ℝ) (x y : ι → ℝ) (π : Equiv.Perm ι) :
    (∏ i, (j i (π i) * x i * y (π i))) =
    (∏ i, j i (π i)) * (∏ i, x i) * ∏ i, y i := by
  simp only [prod_mul_distrib, Equiv.prod_comp π y]

theorem constantOdds (x y c : ℝ) (hc : 0 < c) : c*x / (c*y) = x/y := by
  exact mul_div_mul_left x y hc.ne'

theorem finitePosterior (s : Finset ι) (w : ι → ℝ) (z : ℝ)
    (hw : (∑ i ∈ s, w i) = z) (hz : 0 < z) :
    (∑ i ∈ s, w i / z) = 1 := by
  simp only [div_eq_mul_inv, ← sum_mul, hw, mul_inv_cancel₀ hz.ne']

theorem rowBayes (s : Finset ι) (t : Finset κ) (p : ι → ℝ) (a : ι → κ → ℝ) :
    (∑ i ∈ s, p i * ∑ j ∈ t, a i j) = ∑ j ∈ t, ∑ i ∈ s, p i * a i j := by
  simp only [mul_sum]
  rw [sum_comm]

theorem uniformCode (s : Finset ι) (t : Finset κ) (u : ι → κ → ℝ) (p : κ → ℝ)
    (m : ℝ) (hp : (∑ k ∈ t, p k) = 1)
    (hu : ∀ k ∈ t, (∑ i ∈ s, u i k) = m) :
    (∑ i ∈ s, ∑ k ∈ t, p k * u i k) = m := by
  rw [sum_comm]
  simp only [← mul_sum]
  calc
    _ = ∑ k ∈ t, p k * m := by
      exact sum_congr rfl (fun k hk => by rw [hu k hk])
    _ = m := by rw [← sum_mul, hp, one_mul]

theorem logTangent (x y : ℝ) (hx : 0 < x) (hy : 0 < y) :
    x * (Real.log y - Real.log x) ≤ y - x := by
  rw [← Real.log_div hy.ne' hx.ne']
  have h := Real.log_le_sub_one_of_pos (div_pos hy hx)
  apply (mul_le_mul_of_nonneg_left h hx.le).trans
  rw [mul_sub, mul_div_cancel₀ _ hx.ne', mul_one]

theorem posteriorInformation (s : Finset ι) (p u : ι → ℝ) (hp : ∀ i ∈ s, 0 < p i)
    (hu : ∀ i ∈ s, 0 < u i) (hn : (∑ i ∈ s, p i) = ∑ i ∈ s, u i) :
    (∑ i ∈ s, p i * Real.log (u i)) ≤ ∑ i ∈ s, p i * Real.log (p i) := by
  have h := sum_le_sum (s := s) (fun i hi => logTangent (p i) (u i) (hp i hi) (hu i hi))
  simp only [mul_sub, sum_sub_distrib] at h
  linarith

theorem likelihoodTail (s : Finset ι) (p u : ι → ℝ) (r : ℝ)
    (h : ∀ i ∈ s, p i ≤ r*u i) : (∑ i ∈ s, p i) ≤ r * ∑ i ∈ s, u i := by
  rw [mul_sum]
  exact sum_le_sum h

theorem subsetScale (n s t a p : ℝ) (hs : 0 < s) (ht : 0 < t) (hp : 0 < p) :
    (n * (a*s) / (p*s)) / t = n*a / (p*t) := by
  field_simp

theorem entropyTerm (x y : ℝ) (hx : 0 ≤ x) (hy : 0 < y) :
    x * (Real.log y - Real.log x) ≤ y - x := by
  rcases hx.eq_or_lt with h | h
  · rw [← h]
    simpa using hy.le
  exact logTangent x y h hy

theorem entropyDual (s : Finset ι) (t : Finset κ) (r b : ι → κ → ℝ)
    (hr : ∀ i ∈ s, ∀ j ∈ t, 0 ≤ r i j) (hb : ∀ i ∈ s, ∀ j ∈ t, 0 < b i j)
    (he : ∀ i ∈ s, (∑ j ∈ t, r i j) = ∑ j ∈ t, b i j) :
    (∑ i ∈ s, ∑ j ∈ t, r i j * (Real.log (b i j) - Real.log (r i j))) ≤ 0 := by
  apply sum_nonpos
  intro i hi
  have h := sum_le_sum (s := t) (fun j hj =>
    entropyTerm (r i j) (b i j) (hr i hi j hj) (hb i hi j hj))
  rwa [sum_sub_distrib, he i hi, sub_self] at h

theorem marginalShift (s : Finset ι) (p : ι → ι → ℝ) (x y : ι → ℝ)
    (hr : ∀ i ∈ s, (∑ j ∈ s, p i j) = 1)
    (hc : ∀ j ∈ s, (∑ i ∈ s, p i j) = 1) :
    (∑ i ∈ s, ∑ j ∈ s, p i j * (x i + y j)) = ∑ i ∈ s, (x i + y i) := by
  simp only [mul_add, sum_add_distrib]
  congr 1
  · refine sum_congr rfl ?_
    intro i hi
    rw [← sum_mul, hr i hi, one_mul]
  · rw [sum_comm]
    refine sum_congr rfl ?_
    intro j hj
    rw [← sum_mul, hc j hj, one_mul]

theorem permDeficit (a d b : ℝ) (ha : 0 ≤ a)
    (hb : 0 < b) (hmin : d ≤ b) (hd : 0 < d) (hmax : b ≤ 1) :
    d*a ≤ d*a/b ∧ d*a/b ≤ a := by
  constructor
  · exact le_div_self (by positivity) hb hmax
  · exact (div_le_iff₀ hb).mpr (by rw [mul_comm d]; gcongr)

theorem populationRow (m x : ℝ) (hm : 1 ≤ m) (hx : 0 < x) (hb : x ≤ m) :
    x/(2-1/m) ≤ m*x/(x+(m-1)) := by
  have h₁ : 0 < m := by linarith
  have h₂ : 0 < 2 - 1/m := by
    rw [sub_pos, div_lt_iff₀ h₁]
    linarith
  rw [div_le_div_iff₀ h₂ (by linarith : 0 < x + (m-1)), mul_assoc, mul_left_comm m x]
  rw [mul_sub m, mul_div_cancel₀ _ h₁.ne']
  exact mul_le_mul_of_nonneg_left (by linarith) hx.le

theorem softCertificate (r b d h : ℝ) (hd : d ≤ h) (hr : 0 ≤ r) : r*b - r*h ≤ r*(b-d) := by
  rw [mul_sub]
  gcongr

theorem fractionalPacking (s : Finset ι) (t : Finset κ)
    (w : ι → ℝ) (c : ι → κ → ℝ) (z : κ → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hz : ∀ j ∈ t, 0 ≤ z j)
    (hbad : ∀ i ∈ s, 1 ≤ ∑ j ∈ t, c i j * z j)
    (hvertex : ∀ j ∈ t, (∑ i ∈ s, w i * c i j) ≤ 1) :
    (∑ i ∈ s, w i) ≤ ∑ j ∈ t, z j := by
  calc
    _ ≤ ∑ i ∈ s, w i * ∑ j ∈ t, c i j * z j := by
      exact sum_le_sum fun i hi => le_mul_of_one_le_right (hw i hi) (hbad i hi)
    _ = ∑ j ∈ t, (∑ i ∈ s, w i * c i j) * z j := by
      simp only [mul_sum, sum_mul, mul_assoc]
      rw [sum_comm]
    _ ≤ _ := by
      exact sum_le_sum fun j hj => mul_le_of_le_one_left (hz j hj) (hvertex j hj)

theorem biasProduct (x y z : ℝ) (hx : 0 < x) (hy : 0 < y) :
    (z*y/x) * (x/y) = z := by
  field_simp

theorem weightedCS (s : Finset ι) (p x y : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) :
    (∑ i ∈ s, p i * (x i*y i))^2 ≤
    (∑ i ∈ s, p i*(x i)^2) * ∑ i ∈ s, p i*(y i)^2 := by
  have h := sum_mul_sq_le_sq_mul_sq s (fun i => Real.sqrt (p i) * x i)
    (fun i => Real.sqrt (p i) * y i)
  have a (f g : ι → ℝ) :
      (∑ i ∈ s, Real.sqrt (p i) * f i * (Real.sqrt (p i) * g i)) =
        ∑ i ∈ s, p i * (f i * g i) := by
    refine sum_congr rfl ?_
    intro i hi
    rw [mul_mul_mul_comm, ← sq, Real.sq_sqrt (hp i hi)]
  simp only [sq] at *
  rwa [a, a, a] at h

theorem finiteMean (s : Finset ι) (p x : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hn : (∑ i ∈ s, p i) = 1) :
    (∑ i ∈ s, p i * x i)^2 ≤ ∑ i ∈ s, p i*(x i)^2 := by
  simpa only [one_mul, one_pow, mul_one, hn] using weightedCS s p (fun _ => 1) x hp

theorem traceCut (s : Finset ι) (t : Finset κ)
    (p : ι → ℝ) (q : κ → ℝ) (w : ι → κ → ℝ) (u : ι → ℝ) (v : κ → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hq : ∀ j ∈ t, 0 ≤ q j)
    (hn : (∑ i ∈ s, p i) = 1) (hm : (∑ j ∈ t, q j) = 1)
    (hu : ∀ i ∈ s, (u i)^2 ≤ 1) (hv : ∀ j ∈ t, (v j)^2 ≤ 1) :
    (∑ i ∈ s, p i * (u i * ∑ j ∈ t, q j * (w i j * v j)))^4 ≤
    ∑ a ∈ t, q a * (∑ b ∈ t, q b * (∑ i ∈ s, p i * (w i a * w i b))^2) := by
  let f := fun i => ∑ j ∈ t, q j * (w i j * v j)
  let k := fun a b => ∑ i ∈ s, p i * (w i a * w i b)
  let z := fun a => ∑ b ∈ t, q b * (k a b * (v a * v b))
  have h₁ : (∑ i ∈ s, p i * (u i * f i))^2 ≤ ∑ i ∈ s, p i * f i^2 := by
    apply (weightedCS s p u f hp).trans
    apply mul_le_of_le_one_left (sum_nonneg (fun i hi => mul_nonneg (hp i hi) (sq_nonneg _)))
    rw [← hn] -- Normalize the bound only.
    exact sum_le_sum (fun i hi => mul_le_of_le_one_right (hp i hi) (hu i hi))
  have h₂ : (∑ i ∈ s, p i * f i^2) = ∑ a ∈ t, q a * z a := by
    dsimp only [f, z, k]
    simp only [sq, sum_mul, mul_sum]
    rw [sum_comm]
    refine sum_congr rfl ?_
    intro a ha
    rw [sum_comm]
    refine sum_congr rfl ?_
    intro b hb
    refine sum_congr rfl ?_
    intro i hi
    ring
  have h₃ (a : κ) (ha : a ∈ t) : z a ^ 2 ≤ ∑ b ∈ t, q b * k a b^2 := by
    apply (finiteMean t q (fun b => k a b * (v a * v b)) hq hm).trans
    refine sum_le_sum ?_
    intro b hb
    rw [mul_pow, mul_pow (v a)]
    exact mul_le_mul_of_nonneg_left (mul_le_of_le_one_right (sq_nonneg _)
      (mul_le_one₀ (hv a ha) (sq_nonneg _) (hv b hb))) (hq b hb)
  have h₄ : (∑ a ∈ t, q a * z a)^2 ≤ ∑ a ∈ t, q a * (∑ b ∈ t, q b * k a b^2) := by
    apply (finiteMean t q z hq hm).trans
    exact sum_le_sum fun a ha => mul_le_mul_of_nonneg_left (h₃ a ha) (hq a ha)
  rw [h₂] at h₁
  rw [show (4:ℕ) = 2*2 by decide, pow_mul]
  exact (pow_le_pow_left₀ (sq_nonneg _) h₁ 2).trans h₄

theorem energyRefine (s : Finset ι) (p a b : ι → ℝ)
    (h : (∑ i ∈ s, p i * (a i * b i)) = ∑ i ∈ s, p i * a i^2) :
    (∑ i ∈ s, p i * b i^2) - (∑ i ∈ s, p i * a i^2) =
     ∑ i ∈ s, p i * (b i - a i)^2 := by
  have hc : (∑ i ∈ s, p i * (b i-a i)^2) =
      (∑ i ∈ s, p i*b i^2) + (∑ i ∈ s, p i*a i^2) -
        2 * (∑ i ∈ s, p i * (a i * b i)) := by
    rw [mul_sum, ← sum_add_distrib, ← sum_sub_distrib]
    exact sum_congr rfl fun i _ => by ring
  linarith

theorem pairMass (s : Finset ι) (x : ι → ℝ) (b : ℝ)
    (hx : ∀ i ∈ s, 0 ≤ x i) (hb : ∀ i ∈ s, x i ≤ b)
    (hn : (∑ i ∈ s, x i) ≤ 1) (hp : 0 ≤ b) :
    (∑ i ∈ s, x i^2) ≤ b := by
  calc
    _ ≤ ∑ i ∈ s, x i * b := by
      exact sum_le_sum fun i hi => by rw [sq]; exact mul_le_mul_of_nonneg_left (hb i hi) (hx i hi)
    _ ≤ b := by rw [← sum_mul]; exact mul_le_of_le_one_left hp hn

theorem cellFrequency (s : Finset ι) (p q x : ι → ℝ)
    (hx : ∀ i ∈ s, |x i| ≤ 1) :
    |(∑ i ∈ s, p i * x i) - (∑ i ∈ s, q i * x i)| ≤ ∑ i ∈ s, |p i-q i| := by
  rw [← sum_sub_distrib]
  apply (abs_sum_le_sum_abs _ _).trans
  refine sum_le_sum ?_
  intro i hi
  rw [← sub_mul, abs_mul]
  exact mul_le_of_le_one_right (abs_nonneg _) (hx i hi)

theorem tensorFrequency (s : Finset ι) (p q : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hq : ∀ i ∈ s, 0 ≤ q i)
    (hn : (∑ i ∈ s, p i) = 1) (hm : (∑ i ∈ s, q i) = 1) :
    (∑ i ∈ s, ∑ j ∈ s, |p i * p j - q i * q j|) ≤ 2 * ∑ i ∈ s, |p i-q i| := by
  calc
    _ ≤ ∑ i ∈ s, ∑ j ∈ s, (p i * |p j-q j| + |p i-q i| * q j) := by
      refine sum_le_sum ?_
      intro i hi
      refine sum_le_sum ?_
      intro j hj
      have h := abs_add_le (p i*(p j-q j)) ((p i-q i)*q j)
      rw [abs_mul, abs_mul, abs_of_nonneg (hp i hi), abs_of_nonneg (hq j hj)] at h
      rwa [show p i * (p j-q j)+(p i-q i)*q j = p i*p j-q i*q j by ring] at h
    _ = _ := by
      simp only [sum_add_distrib, ← mul_sum, ← sum_mul, hn, hm, mul_one, one_mul, two_mul]

theorem stepTransfer (x y z d e a : ℝ)
    (hx : |x-y| ≤ d) (hy : |y-z| ≤ 2*a) (hz : |z| ≤ e) :
    x ≤ d + 2*a + e := by
  linarith [le_abs_self (x-y), le_abs_self (y-z), le_abs_self z]

theorem conditionalColumn (s : Finset ι) (p a : ι → ℝ) (g t : ℝ)
    (hg : (∑ i ∈ s, p i * a i) = g) (h₀ : 0 ≤ g) (ht : 0 < t) :
    (∑ i ∈ s, p i * (a i / (g+t))) ≤ 1 := by
  simp only [div_eq_mul_inv, ← mul_assoc, ← sum_mul, hg]
  rw [← div_eq_mul_inv]
  exact (div_le_one (by positivity)).mpr (by linarith)

theorem reverseHalfMoment (s : Finset ι) (p a g b : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (ha : ∀ i ∈ s, 0 < a i)
    (hg : ∀ i ∈ s, 0 < g i) (hb : ∀ i ∈ s, 0 ≤ b i)
    (hz : (∑ i ∈ s, p i * (a i / g i)) ≤ 1) :
    (∑ i ∈ s, p i * Real.sqrt (b i / g i))^2 ≤ ∑ i ∈ s, p i * (b i / a i) := by
  let x := fun i => Real.sqrt (a i / g i)
  let y := fun i => Real.sqrt (b i / a i)
  have hx (i : ι) (hi : i ∈ s) : x i ^ 2 = a i/g i :=
    Real.sq_sqrt (div_nonneg (ha i hi).le (hg i hi).le)
  have hy (i : ι) (hi : i ∈ s) : y i ^ 2 = b i/a i :=
    Real.sq_sqrt (div_nonneg (hb i hi) (ha i hi).le)
  have hxy (i : ι) (hi : i ∈ s) : x i*y i = Real.sqrt (b i/g i) := by
    dsimp only [x,y]
    rw [← Real.sqrt_mul (div_nonneg (ha i hi).le (hg i hi).le)]
    have h₁ := ha i hi
    have h₂ := hg i hi
    congr 1
    field_simp
  have h₁ : (∑ i ∈ s, p i * (x i*y i)) = ∑ i ∈ s, p i * Real.sqrt (b i/g i) :=
    sum_congr rfl (fun i hi => by rw [hxy i hi])
  have h₂ : (∑ i ∈ s, p i * x i^2) = ∑ i ∈ s, p i * (a i/g i) :=
    sum_congr rfl (fun i hi => by rw [hx i hi])
  have h₃ : (∑ i ∈ s, p i * y i^2) = ∑ i ∈ s, p i * (b i/a i) :=
    sum_congr rfl (fun i hi => by rw [hy i hi])
  rw [← h₁, ← h₃]
  apply (weightedCS s p x y hp).trans
  exact mul_le_of_le_one_left (sum_nonneg (fun i hi => mul_nonneg (hp i hi) (sq_nonneg _)))
    (h₂.le.trans hz)

theorem badRows (s : Finset ι) (p x : ι → ℝ) (a : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hx : ∀ i ∈ s, 1 ≤ a*x i) :
    (∑ i ∈ s, p i) ≤ a * ∑ i ∈ s, p i * x i := by
  rw [mul_sum]
  exact sum_le_sum fun i hi => by
    rw [mul_left_comm]
    exact le_mul_of_one_le_right (hp i hi) (hx i hi)

theorem coveredFraction (k f b a e d : ℝ) (h : k ≤ f+a)
    (hc : f ≤ b+e) (hd : e ≤ d) : k ≤ b + a + d := by
  linarith

theorem meanCoverage (s : Finset ι) (p x z : ι → ℝ) (a : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hn : (∑ i ∈ s, p i) = 1)
    (h : ∀ i ∈ s, x i ≤ a+z i) :
    (∑ i ∈ s, p i*x i) ≤ a + ∑ i ∈ s, p i*z i := by
  calc
    _ ≤ ∑ i ∈ s, p i*(a+z i) :=
      sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (h i hi) (hp i hi)
    _ = _ := by simp only [mul_add, sum_add_distrib, ← sum_mul, hn, one_mul]

theorem oneCellEstimate (n r d : ℝ)
    (h : r*(r-1) ≤ 2*n) (hd : d^2 = 1+8*n) (h₀ : 0 ≤ d) :
    r ≤ (1+d)/2 := by
  nlinarith

theorem weightedLoss (s : Finset ι) (p a b : ι → ℝ) (d : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (h : ∀ i ∈ s, a i ≤ d*b i) :
    (∑ i ∈ s, p i * a i) ≤ d * ∑ i ∈ s, p i * b i := by
  rw [mul_sum]
  exact sum_le_sum fun i hi => by
    rw [mul_left_comm]
    exact mul_le_mul_of_nonneg_left (h i hi) (hp i hi)

theorem quadraticAnchor (x y d : ℝ) (hy : 0 < y) (h : x^2 ≤ y*d) :
    x^2/y ≤ d := by
  exact (div_le_iff₀ hy).mpr (by rwa [mul_comm d])

theorem bridgeSquares (s : Finset ι) (t : Finset κ) (p : ι → ℝ)
    (q z : ι → κ → ℝ) :
    (∑ i ∈ s, p i * (∑ j ∈ t, q i j * z i j)^2) =
    ∑ i ∈ s, p i * ∑ j ∈ t, ∑ k ∈ t, (q i j * z i j) * (q i k * z i k) := by
  simp only [sq, sum_mul, mul_sum]
  refine sum_congr rfl ?_
  intro i hi
  rw [sum_comm]

theorem pairwisePrior (p q r s : ℝ) :
    (q / p) * (s / r) = q*s/(p*r) := by
  exact div_mul_div_comm q p s r

theorem gaussianPrecision (r : ℝ) (h₁ : 0 < 1+r) (h₂ : 0 < 1-r) :
    (2-1/(1+r))*(2-1/(1-r)) = (1-4*r^2)/(1-r^2) := by
  rw [show 1-r^2 = (1+r)*(1-r) by ring]
  field_simp
  ring


theorem clippedCover (s : Finset ι) (r p q h : ι → ℝ) (c : ℝ)
    (hr : ∀ i ∈ s, 0 ≤ r i) (hq : ∀ i ∈ s, 0 ≤ q i)
    (hh : ∀ i ∈ s, 0 ≤ h i) (hc : 0 ≤ c)
    (hp : ∀ i ∈ s, r i ≤ p i) (hu : ∀ i ∈ s, r i ≤ c*h i*q i)
    (hn : (∑ i ∈ s, q i) = 1) :
    (∑ i ∈ s, r i)^2 ≤ c * ∑ i ∈ s, p i*h i := by
  let x := fun i => Real.sqrt (c*(p i*h i))
  let y := fun i => Real.sqrt (q i)
  have hx (i : ι) (hi : i ∈ s) : x i ^ 2 = c*(p i*h i) :=
    Real.sq_sqrt (mul_nonneg hc (mul_nonneg ((hr i hi).trans (hp i hi)) (hh i hi)))
  have hy (i : ι) (hi : i ∈ s) : y i ^ 2 = q i := Real.sq_sqrt (hq i hi)
  have hz (i : ι) (hi : i ∈ s) : r i ≤ x i * y i := by
    have hprod : (r i)^2 ≤ (x i * y i)^2 := by
      rw [mul_pow, hx i hi, hy i hi, sq]
      exact (mul_le_mul (hp i hi) (hu i hi) (hr i hi)
        ((hr i hi).trans (hp i hi))).trans_eq (by ring)
    have hpos : 0 ≤ x i * y i := mul_nonneg (Real.sqrt_nonneg _) (Real.sqrt_nonneg _)
    nlinarith
  have h₁ : (∑ i ∈ s, x i ^ 2) = c * ∑ i ∈ s, p i*h i := by
    rw [mul_sum]
    exact sum_congr rfl hx
  have h₂ : (∑ i ∈ s, y i ^ 2) = 1 := (sum_congr rfl hy).trans hn
  apply (pow_le_pow_left₀ (sum_nonneg hr) (sum_le_sum hz) 2).trans
  have h₃ := sum_mul_sq_le_sq_mul_sq s x y
  rwa [h₁, h₂, mul_one] at h₃

theorem sumOfComponents (s : Finset ι) (r q : ι → ℝ) (b : ℝ)
    (h : ∀ i ∈ s, r i ^ 2 ≤ b * q i) :
    (∑ i ∈ s, r i)^2 ≤ (s.card:ℝ) * (b * ∑ i ∈ s, q i) := by
  have hc := sum_mul_sq_le_sq_mul_sq s (fun _ => (1:ℝ)) r
  simp only [one_mul, one_pow, sum_const, nsmul_eq_mul, mul_one] at hc
  apply hc.trans
  have he := sum_le_sum h
  rw [← mul_sum] at he
  exact mul_le_mul_of_nonneg_left he (Nat.cast_nonneg _)

theorem rowBudget (s : Finset ι) (t : Finset κ) (a : ι → ℝ) (q : κ → ℝ)
    (u : ι → κ → ℝ) (b : ℝ) (ha : ∀ i ∈ s, 0 ≤ a i)
    (hn : (∑ i ∈ s, a i) = 1) (ht : ∀ i ∈ s, (∑ j ∈ t, q j * u i j) ≤ b) :
    (∑ j ∈ t, q j * ∑ i ∈ s, a i * u i j) ≤ b := by
  calc
    _ = ∑ i ∈ s, a i * ∑ j ∈ t, q j * u i j := by
      simp only [mul_sum]
      rw [sum_comm]
      exact sum_congr rfl fun i _ => sum_congr rfl fun j _ => mul_left_comm _ _ _
    _ ≤ ∑ i ∈ s, a i * b :=
      sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (ht i hi) (ha i hi)
    _ = b := by rw [← sum_mul, hn, one_mul]

theorem uniqueChoice (s : Finset ι) (p t u : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (h : ∀ i ∈ s, t i * u i ≤ 1) :
    (∑ i ∈ s, (p i * t i) * u i) ≤ ∑ i ∈ s, p i := by
  exact sum_le_sum fun i hi => by
    rw [mul_assoc]
    exact mul_le_of_le_one_right (hp i hi) (h i hi)

theorem cyclePerturb (s : Finset ι) (x y : ι → ℝ) (d : ℝ)
    (hx : ∀ i ∈ s, |x i| ≤ d) (hy : ∀ i ∈ s, |y i| ≤ d) :
    |∑ i ∈ s, (x i-y i)| ≤ (s.card:ℝ)*(2*d) := by
  apply (abs_sum_le_sum_abs _ _).trans
  calc
    _ ≤ ∑ _i ∈ s, 2*d := by
      refine sum_le_sum ?_
      intro i hi
      linarith [abs_sub (x i) (y i), hx i hi, hy i hi]
    _ = _ := by simp

theorem twoTraceAverage (s : Finset ι) (x y : ι → ℝ)
    (hx : ∀ i ∈ s, 0 ≤ x i) (hy : ∀ i ∈ s, 0 ≤ y i) :
    (∑ i ∈ s, Real.sqrt (x i*y i))^2 ≤ (∑ i ∈ s, x i)*(∑ i ∈ s, y i) := by
  have h := sum_mul_sq_le_sq_mul_sq s (fun i => Real.sqrt (x i)) (fun i => Real.sqrt (y i))
  have ha : (∑ i ∈ s, Real.sqrt (x i)^2) = ∑ i ∈ s, x i :=
    sum_congr rfl (fun i hi => Real.sq_sqrt (hx i hi))
  have hb : (∑ i ∈ s, Real.sqrt (y i)^2) = ∑ i ∈ s, y i :=
    sum_congr rfl (fun i hi => Real.sq_sqrt (hy i hi))
  have hab : (∑ i ∈ s, Real.sqrt (x i)*Real.sqrt (y i)) =
      ∑ i ∈ s, Real.sqrt (x i*y i) :=
    sum_congr rfl (fun i hi => (Real.sqrt_mul (hx i hi) (y i)).symm)
  rwa [hab, ha, hb] at h

theorem traceVolume (z l h c : ℝ) :
    z*h+l*h+(z+l)*(c-h) = (z+l)*c := by
  ring

theorem orderedPairs (s : Finset ι) (p : ι → ℝ) (u : ι → ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hn : (∑ i ∈ s, p i) = 1)
    (hu : ∀ i ∈ s, ∀ j ∈ s, u i j + u j i ≤ 1) :
    (∑ i ∈ s, ∑ j ∈ s, p i*p j*u i j) ≤ 1/2 := by
  have h₁ : (∑ i ∈ s, ∑ j ∈ s, p i*p j*u i j) =
      ∑ i ∈ s, ∑ j ∈ s, p i*p j*u j i := by
    rw [sum_comm]
    exact sum_congr rfl fun i _ => sum_congr rfl fun j _ => by rw [mul_comm (p j)]
  have h₂ : (∑ i ∈ s, ∑ j ∈ s, p i*p j*(u i j+u j i)) ≤ 1 := by
    calc
      _ ≤ ∑ i ∈ s, ∑ j ∈ s, p i*p j := by
        exact sum_le_sum fun i hi => sum_le_sum fun j hj =>
          mul_le_of_le_one_right (mul_nonneg (hp i hi) (hp j hj)) (hu i hi j hj)
      _ = _ := by simp only [← mul_sum, hn, mul_one]
  simp only [mul_add, sum_add_distrib] at h₂
  linarith

#print axioms permShift
#print axioms permScale
#print axioms constantOdds
#print axioms finitePosterior
#print axioms rowBayes
#print axioms uniformCode
#print axioms logTangent
#print axioms posteriorInformation
#print axioms likelihoodTail
#print axioms subsetScale
#print axioms entropyTerm
#print axioms entropyDual
#print axioms marginalShift
#print axioms permDeficit
#print axioms populationRow
#print axioms softCertificate
#print axioms fractionalPacking
#print axioms biasProduct
#print axioms weightedCS
#print axioms finiteMean
#print axioms traceCut
#print axioms energyRefine
#print axioms pairMass
#print axioms cellFrequency
#print axioms tensorFrequency
#print axioms stepTransfer
#print axioms conditionalColumn
#print axioms reverseHalfMoment
#print axioms badRows
#print axioms coveredFraction
#print axioms meanCoverage
#print axioms oneCellEstimate
#print axioms weightedLoss
#print axioms quadraticAnchor
#print axioms bridgeSquares
#print axioms pairwisePrior
#print axioms gaussianPrecision
#print axioms clippedCover
#print axioms sumOfComponents
#print axioms rowBudget
#print axioms uniqueChoice
#print axioms cyclePerturb
#print axioms twoTraceAverage
#print axioms traceVolume
#print axioms orderedPairs

end Assign210
