import Mathlib.Analysis.MeanInequalities
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/- Scalar checks only. The positive-operator and conditioning arguments are in the text. -/
noncomputable section
namespace Sectors238

/- No model of the Wilson integrals in this file. -/

open Finset
variable {ι κ : Type*}





/- Marked-event averaging and positive-time spectral cutoff. -/
theorem weightedMean (p q a b e : ℝ)
    (ha : a = p*q) (hb : b ≤ p*q^2+e) :
    b - 2*q*a + q^2*p ≤ e := by
  rw [ha]
  linarith

theorem diagonalFraction (p n q z : ℝ) (hn : 0 < n)
    (hz : z*n^2 ≤ n*p + (n^2-n)*p*q^2) (hp : 0 ≤ p) :
    z - p*q^2 ≤ p/n := by
  apply (le_div_iff₀ hn).2
  apply le_of_mul_le_mul_right _ hn
  nlinarith [mul_nonneg (mul_nonneg hn.le hp) (sq_nonneg q)]

theorem concentration (p t n y : ℝ) (ht : 0 < t) (hn : 0 < n)
    (h : y*t^2 ≤ p/n) : y ≤ p/(n*t^2) := by
  have h' := (le_div_iff₀ hn).mp h
  apply (le_div_iff₀ (by positivity)).2
  nlinarith

theorem weightedLoss (a b ε c : ℝ)
    (ha : a ≤ ε) (hb : b ≤ ε) (hc : 0 ≤ c) (h1 : c ≤ 1) :
    a*c+b*(1-c) ≤ ε := by
  nlinarith [mul_le_mul_of_nonneg_right ha hc, mul_le_mul_of_nonneg_right hb (sub_nonneg.mpr h1)]

theorem collisionOne (h n : ℝ) (hn : 0 < n) (hh : 1 ≤ h) :
    h*(h-1)/(2*n) ≤ h^2/(2*n) := by
  exact div_le_div_of_nonneg_right (by nlinarith) (by positivity)

theorem twoLimits (x y z l e : ℝ) (a : |x-y| ≤ e)
    (b : |y-z| ≤ l) : |x-z| ≤ e+l := by
  rw [abs_le] at *
  constructor <;> linarith

theorem shortTail (c t r n : ℝ) (ht : 0 ≤ t)
    (h : c*n ≤ t) (h' : r ≤ c*t) (hn : 0 < n) :
    r ≤ t^2/n := by
  apply (le_div_iff₀ hn).mpr
  nlinarith [mul_le_mul_of_nonneg_right h' hn.le, mul_le_mul_of_nonneg_right h ht]

theorem reverseWord (x y z : ℝ) (ha : z ≤ y) (hb : y ≤ x)
    (hz : x ≤ z) : x = y ∧ y = z := by
  constructor <;> linarith

theorem higherMoment (a n : ℝ) (ha : 0 ≤ a) (hn : 0 < n) :
    n/4*(1-a) ≤ 2*n/4*(1-(Real.sqrt a)) := by
  have e := Real.sq_sqrt ha
  have h : 1-a ≤ 2*(1-Real.sqrt a) := by nlinarith [sq_nonneg (1-Real.sqrt a)]
  nlinarith [mul_le_mul_of_nonneg_left h hn.le]

theorem compactnessStep (a h tail : ℝ) (hh : 0 < h)
    (ha : h*tail ≤ a) : tail ≤ a/h :=
  (le_div_iff₀ hh).2 (by rwa [mul_comm])

theorem missingForm (x y z d : ℝ) (ha : x ≤ y)
    (hb : y ≤ z) (hd : d ≤ x) : d ≤ z := by linarith

theorem jensenOne (a b : ℝ) : 2*a*b ≤ a^2+b^2 := by
  nlinarith [sq_nonneg (a-b)]

theorem twoLosses (a b k : ℝ) (hm : b ≤ k) (ha : a ≤ b) :
    0 ≤ k-b ∧ k-b ≤ k-a := by
  constructor <;> linarith

theorem firstRoot (p k c z t : ℝ) (h : p*k ≤ c)
    (u : c ≤ t*z) (hz : 0 < z) : p*k/z ≤ t :=
  (div_le_iff₀ hz).2 (h.trans u)

theorem halfCircleResidual (k s x : ℝ) (hx : s ≤ x) :
    k+s-2*x ≤ k-s := by linarith

theorem residualBudget (s k p : ℝ) (hs : p*k ≤ s) :
    k-s ≤ (1-p)*k := by linarith

theorem hsResidual (I : Type) [Fintype I] (a b : I → ℝ)
    (s k : ℝ) (he : ∑ i, a i ^2 = k)
    (hu : ∑ i, b i ^2 = s) (hc : s ≤ ∑ i, a i * b i) :
    ∑ i, (a i - b i)^2 ≤ k-s := by
  calc
    _ = ∑ i, (a i ^ 2 + b i ^ 2 - 2 * (a i * b i)) := by
      apply Finset.sum_congr rfl
      intro i _
      ring
    _ ≤ _ := by
      rw [Finset.sum_sub_distrib, Finset.sum_add_distrib, ← Finset.mul_sum, he, hu]
      linarith

theorem thermalScale (b x : ℝ) (h : 0 < b) :
    b^2*(x/b-1)^2 = (x-b)^2 := by
  field_simp

theorem commutator (a b c k : ℝ)
    (h : c ≤ a + b) (hc : 0 ≤ c) (ha : a^2 ≤ k) (hb : b^2 ≤ k) :
    c^2 ≤ 4*k := by
  nlinarith [sq_nonneg (a-b)]

theorem lostWeight (r t eps z : ℝ) (ht : 0 < t)
    (h : r*t^2 ≤ eps*z) : r ≤ eps*z/t^2 :=
  (le_div_iff₀ (by positivity)).2 h

theorem afterDiscard (pc k l f g : ℝ) (hk : 0 ≤ k)
    (hc : 3*l/4 ≤ pc) (hf : f ≤ l*k/8) (hg : g ≤ l*k/8) :
    l*k/2 ≤ pc*k-f-g := by
  linarith [mul_le_mul_of_nonneg_right hc hk]

theorem oneBin (s n m k : ℝ) (hn : 0 < n)
    (hs : s ≤ n*m) (hk : k ≤ s) : k/n ≤ m :=
  (div_le_iff₀ hn).2 (by linarith)

theorem binLower (d e z r n : ℝ) (hr : 0 < r) (hn : 0 < n)
    (h : z/(2*r*n) ≤ d/e) (he : 0 < e) : z*e/(2*r*n) ≤ d := by
  rw [div_le_div_iff₀ (by positivity) he] at h
  exact (div_le_iff₀ (by positivity)).2 h

theorem relativeRow (x y a b : ℝ) (hx : |x| ≤ a)
    (hy : |y| ≤ b) (hb : 0 ≤ b) (h1 : b ≤ 1) :
    |y*x| ≤ a := by
  rw [abs_mul]
  have ha := le_trans (abs_nonneg _) hx
  nlinarith [mul_le_mul hy hx (abs_nonneg x) hb]

theorem rowScale (x a d : ℝ) (h : |x| ≤ a+2*d)
    (ha : a ≤ d) : x^2 ≤ 9*d^2 := by
  rw [abs_le] at h
  nlinarith [mul_nonneg (show 0 ≤ 3*d-x by linarith) (show 0 ≤ 3*d+x by linarith)]

theorem discardHalf (k n d : ℝ) (hd : 0 < d)
    (h : k*(18*d^2) ≤ n*(9*d^2)) : 2*k ≤ n := by
  apply le_of_mul_le_mul_right _ (show 0 < 9*d^2 by positivity)
  nlinarith

theorem window (r a t : ℝ) (ha : 0 < a) (h : a^2*r ≤ 18*t^2) :
    r ≤ 18*(t/a)^2 := by
  rw [div_pow, ← mul_div_assoc]
  exact (le_div_iff₀ (by positivity)).2 (by rwa [mul_comm])

theorem projectRatio (x t l : ℝ) (ht : l^2*x^2 ≤ t^2) 
    (hsmall : t ≤ 1/2) (ht' : 0 ≤ t) (hu : x^2-l^2*x^2 ≤ 1) :
    x^2 ≤ 5/4 := by nlinarith

theorem leakage (x r : ℝ) (h : |x| ≤ 2*r) (hr : 0 ≤ r) :
    x^2 ≤ 4*r^2 := by nlinarith [sq_abs x, abs_nonneg x]

theorem twoSigns (a b z p e : ℝ) (ha : a ≤ z*(1+p)/2)
    (hb : b ≤ z*(1-p)/2) (h : z-e ≤ a+b) :
    z*(1+p)/2-e ≤ a ∧ z*(1-p)/2-e ≤ b := by
  constructor <;> linarith

theorem oddMass (k r c a : ℝ) (hk : 0 < k)
    (hc : a ≥ k*(1-c)/2-r*k) (hc' : c ≤ 1/6) (hr : r ≤ 1/12) :
    k/3 ≤ a := by
  nlinarith [mul_le_mul_of_nonneg_right hc' hk.le, mul_le_mul_of_nonneg_right hr hk.le]

theorem menu (I : Type) [Fintype I] (x t : I → ℝ) (r : ℝ)
    (hx : ∀ i, x i ^2 ≤ r) (ht : ∀ i, 0 ≤ t i)
    (hs : ∑ i, t i = 1) :
    ∑ i, t i*x i ^ 2 ≤ r := by
  calc
    _ ≤ ∑ i, t i * r := Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (hx i) (ht i)
    _ = _ := by rw [← Finset.sum_mul, hs, one_mul]

#print axioms weightedMean
#print axioms diagonalFraction
#print axioms concentration
#print axioms weightedLoss
#print axioms collisionOne
#print axioms twoLimits
#print axioms shortTail
#print axioms reverseWord
#print axioms higherMoment
#print axioms compactnessStep
#print axioms missingForm
#print axioms jensenOne
#print axioms twoLosses
#print axioms firstRoot
#print axioms halfCircleResidual
#print axioms residualBudget
#print axioms hsResidual
#print axioms thermalScale
#print axioms commutator
#print axioms lostWeight
#print axioms afterDiscard
#print axioms oneBin
#print axioms binLower
#print axioms relativeRow
#print axioms rowScale
#print axioms discardHalf
#print axioms window
#print axioms projectRatio
#print axioms leakage
#print axioms twoSigns
#print axioms oddMass
#print axioms menu

end Sectors238
