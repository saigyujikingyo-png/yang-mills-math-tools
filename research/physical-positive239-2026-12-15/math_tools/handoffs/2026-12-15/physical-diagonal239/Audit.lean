import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.FieldSimp

/- EDI. Cut coordinates, finite identities and scalar inequalities only. -/
noncomputable section
namespace Diagonal239

open Finset
variable {ι : Type*}

theorem diagonalMirror (x t a : ℤ) :
    ((t+a)-(x-a), (t+a)+(x-a)) = (2*a-(x-t),x+t) := by
  apply Prod.ext <;> dsimp <;> ring

theorem transverseMirror (x t b : ℤ) :
    ((b-t)-(b-x), (b-t)+(b-x)) = (x-t,2*b-(x+t)) := by
  apply Prod.ext <;> dsimp <;> ring

theorem seamShift (x t n : ℤ) :
    ((x+n)-t,(x+n)+t) = (x-t+n,x+t+n) := by
  apply Prod.ext <;> dsimp <;> ring

theorem uniqueCutFace (x t i j : ℤ) (hu : x-t = 2*i) :
    x+t+1 ≠ 2*j := by omega

theorem rootCoordinates (x t u v : ℤ) (hu : u = x-t) (hv : v = x+t) :
    2*x = u+v ∧ 2*t = v-u := by constructor <;> linarith

theorem splitFace (b r : ℝ) : b*(2+2*r)/2 - 2*b = -b*(1-r) := by ring

theorem independentWalls (a b : ℝ) :
    a*(1-b)+(1-a)*b = a*(1-a)+b*(1-b)+(a-b)^2 := by ring

theorem posteriorLoss (a b : ℝ) (hb : 0 ≤ b) (hb' : b ≤ 1) :
    a*(1-a) ≤ a*(1-b)+(1-a)*b := by
  rw [independentWalls]
  nlinarith [mul_nonneg hb (sub_nonneg.mpr hb'), sq_nonneg (a-b)]

theorem oppositePrediction (p x y : ℝ) (hy : x = y) (h : x+y ≤ p) : 2*x ≤ p := by
  linarith

theorem binaryPrediction (a : ℝ) (ha : 0 ≤ a) (ha' : a ≤ 1) :
    a*|1-a|+(1-a)*|0-a| = 2*a*(1-a) := by
  rw [abs_of_nonneg (sub_nonneg.mpr ha'), zero_sub, abs_neg, abs_of_nonneg ha]
  ring

theorem translatedPrediction (e v d : ℝ) (hv : 2*v ≤ d)
    (he : e ≤ 2*d+4*v) : e ≤ 4*d := by linarith

theorem parityExpansion (m d : ℝ) :
    ((m+d)^2+(m-d)^2)/2 - (m+d)*(m-d) = 2*d^2 := by ring

theorem posteriorSquare (s : Finset ι) (w x y : ι → ℝ) :
    (∑ i ∈ s, w i * ((x i)^2+(y i)^2)/2) -
    (∑ i ∈ s, w i * x i * y i) =
    2 * ∑ i ∈ s, w i * ((x i-y i)/2)^2 := by
  rw [← Finset.sum_sub_distrib, Finset.mul_sum]
  exact Finset.sum_congr rfl (by intros; ring)

theorem crossingMass (p q v d b : ℝ) (h₁ : p = v+d) (h₂ : q = d-2*b) :
    p-q = v+2*b := by linarith

theorem ratioComplement (a b : ℝ) :
    a*(1-a) - b*(1-b) = (a-b)*(1-a-b) := by ring

theorem fourSquared (a b c d : ℝ) :
    (a-b-c+d)^2 ≤ 4*(a^2+b^2+c^2+d^2) := by
  nlinarith [sq_nonneg (a+b), sq_nonneg (a+c), sq_nonneg (a-d),
    sq_nonneg (b-c), sq_nonneg (b+d), sq_nonneg (c+d)]

theorem productDeviation (x y d : ℝ) (hx : |x| ≤ 1) (hd : |d| ≤ 1) :
    |d^2-x*y| ≤ |d-x|+|d-y| := by
  calc
    |d^2-x*y| = |(d-x)*d+x*(d-y)| := by ring_nf
    _ ≤ |(d-x)*d|+|x*(d-y)| := abs_add_le _ _
    _ ≤ |d-x|+|d-y| := by
      rw [abs_mul, abs_mul]
      nlinarith [mul_le_mul_of_nonneg_left hd (abs_nonneg (d-x)),
        mul_le_mul_of_nonneg_right hx (abs_nonneg (d-y))]

theorem positiveProduct (x d e : ℝ) (h : |d^2-x| ≤ e) :
    d^2 ≤ max 0 x + e ∧ max 0 (-x) ≤ e := by
  have h₁ := le_trans (le_abs_self _) h
  have h₂ := (abs_nonneg _).trans h
  exact ⟨by linarith [le_max_right (0 : ℝ) x], max_le h₂ (by nlinarith [sq_nonneg d])⟩

theorem switchBoth (u v r s : ℝ) :
    (u*v)*(r*s) = (v*u)*(s*r) := by ring

theorem twoSwitches (a b c d : ℝ) (ha : 0 < a) (hb : 0 < b) :
    (c*d)/(a*b) = (c/a)*(d/b) := by field_simp

theorem changedWeight (s : Finset ι) (p q : ι → ℝ) (u : ℝ)
    (h : ∀ i ∈ s, p i ≤ u*q i) :
    ∑ i ∈ s, p i ≤ u * ∑ i ∈ s, q i := by
  rw [Finset.mul_sum]
  exact Finset.sum_le_sum h

theorem pairFailure (d a c t : ℝ)
    (ht : 0 ≤ t) (ha : a ≤ 8*d) (hc : c ≤ 8*d) :
    a+t*c ≤ 8*(1+t)*d := by
  nlinarith [mul_le_mul_of_nonneg_left hc ht]

theorem rawFailure (d p q z : ℝ) (hz : 0 < z)
    (h : z*(p-q) ≤ d) : p-d/z ≤ q := by
  have e : p-q ≤ d/z := (le_div_iff₀ hz).2 (by nlinarith)
  linarith

theorem onlyOneSmall (x y v : ℝ) (h : v < x+y) (hx : x ≤ v/2) :
    v/2 < y := by linarith

theorem partitionPairs (x y z : ℝ) :
    ((1+x)*(1+y)*(1+z)+(1-x)*(1-y)*(1-z))/2 = 1+x*y+x*z+y*z := by ring

theorem posteriorOdds (a t : ℝ) (ha : 0 ≤ a) (ht : a ≤ t) :
    1-1/(1+a) ≤ t := by
  have hp : 0 < 1+a := by linarith
  field_simp
  nlinarith [mul_nonneg ha (ha.trans ht)]

theorem sumCross (s : Finset ι) (x y : ι → ℝ) :
    (∑ i ∈ s, x i) * (∑ j ∈ s, y j) =
    ∑ i ∈ s, ∑ j ∈ s, x i * y j := by
  rw [Finset.sum_mul]
  simp only [Finset.mul_sum]

theorem squaredTail (x y : ℝ) : x^2-y^2 = (x-y)*(x+y) := by ring

theorem finiteThermalTail (s : Finset ι) (x : ι → ℝ) (r : ℝ)
    (h : ∀ i ∈ s, x i ≤ r) (hn : ∀ i ∈ s, 0 ≤ x i) :
    ∑ i ∈ s, (x i)^2 ≤ r * ∑ i ∈ s, x i := by
  rw [Finset.mul_sum]
  refine Finset.sum_le_sum ?_
  intro i hi
  rw [sq]
  exact mul_le_mul_of_nonneg_right (h i hi) (hn i hi)

theorem besselTail (s : Finset ι) (a u : ι → ℝ) (r : ℝ)
    (h : ∀ i ∈ s, a i ≤ r) (hr : 0 ≤ r)
    (hu : ∑ i ∈ s, (u i)^2 ≤ 1) :
    ∑ i ∈ s, a i * (u i)^2 ≤ r := by
  calc
    _ ≤ ∑ i ∈ s, r * (u i)^2 :=
      Finset.sum_le_sum fun i hi => mul_le_mul_of_nonneg_right (h i hi) (sq_nonneg _)
    _ ≤ r := by
      rw [← Finset.mul_sum]
      exact (mul_le_mul_of_nonneg_left hu hr).trans_eq (mul_one r)

theorem besselRate (z a n : ℝ) (hz : 0 ≤ z) (hn : 0 < n) (h : n*a ≤ z) :
    2*a*z ≤ 2*z^2/n := by
  apply (le_div_iff₀ hn).2
  nlinarith [mul_le_mul_of_nonneg_right h hz]

theorem pairCost (s : Finset ι) (w h g : ι → ℝ) :
    ∑ i ∈ s, w i * (h i-g i)^2 =
    (∑ i ∈ s, w i * (h i)^2) + (∑ i ∈ s, w i * (g i)^2) -
    2*(∑ i ∈ s, w i*h i*g i) := by
  rw [Finset.mul_sum, ← Finset.sum_add_distrib, ← Finset.sum_sub_distrib]
  exact Finset.sum_congr rfl (by intros; ring)

theorem cutProjection (s : Finset ι) (x e : ι → ℝ) (r : ℝ)
    (h : ∀ i ∈ s, r ≤ 1-e i) :
    r * ∑ i ∈ s, (x i)^2 ≤ ∑ i ∈ s, (1-e i)*(x i)^2 := by
  rw [Finset.mul_sum]
  exact Finset.sum_le_sum fun i hi =>
    mul_le_mul_of_nonneg_right (h i hi) (sq_nonneg _)

theorem spectralLeak (e r x d t : ℝ) (hr : 0 < r)
    (h : r*x ≤ e) (he : e ≤ d/2+t) : x ≤ (d/2+t)/r := by
  apply (le_div_iff₀ hr).2
  nlinarith

theorem crossedUpper (p q v b y z : ℝ)
    (h : p-q = v+2*y^2) (hv : v ≤ b) (hy : 0 ≤ y) (hz : y ≤ z) :
    p-q ≤ b+2*z^2 := by nlinarith

theorem halfThreshold (p b : ℝ) (hp : 0 ≤ p) (hp' : p ≤ 1) (hb : b ≤ 1/2) :
    p^2 ≤ p-2*b*p*(1-p) := by
  nlinarith [mul_le_mul_of_nonneg_right hb (mul_nonneg hp (sub_nonneg.mpr hp'))]

theorem trivialBound (p : ℝ) (hp : 0 ≤ p) (hp' : p ≤ 1) :
    p-2*p*(1-p) ≤ max 0 (2*p-1) := by
  rcases le_total (2*p) 1 with h | h
  · apply le_trans _ (le_max_left _ _)
    nlinarith
  · apply le_trans _ (le_max_right _ _)
    nlinarith [mul_nonneg (sub_nonneg.mpr h) (sub_nonneg.mpr hp')]

theorem orthogonalNeeds (p b : ℝ) (hp : 0 < p) (hp' : p < 1)
    (h : p ≤ 2*b*p*(1-p)) : 1/(2*(1-p)) ≤ b := by
  have h₁ : 0 < 2*(1-p) := by linarith
  apply (div_le_iff₀ h₁).2
  exact (mul_le_mul_iff_left₀ hp).mp (by nlinarith)

theorem budgetSwap (a b c : ℝ) (h : c ≤ a) (k : c ≤ b) :
    c ≤ min a b := le_min h k

theorem budgetSum (s : Finset ι) (u v : ι → ℝ)
    (h : ∀ i ∈ s, u i ≤ v i) :
    ∑ i ∈ s, u i ≤ ∑ i ∈ s, v i := Finset.sum_le_sum h

theorem crossTest (p q r m b : ℝ) (h : 2*(p-q) ≤ r)
    (h' : p-q ≤ m) (h'' : q ≤ b) : max (p-r/2) (p-m) ≤ b := by
  exact max_le (by linarith) (by linarith)

theorem energyCost (p k a z w : ℝ) (hp : 0 ≤ p) (hk : 0 ≤ k)
    (h : p*k ≤ w) (hw : w ≤ a*z) :
    0 ≤ p*k ∧ p*k ≤ a*z := ⟨mul_nonneg hp hk, h.trans hw⟩

#print axioms diagonalMirror
#print axioms transverseMirror
#print axioms seamShift
#print axioms uniqueCutFace
#print axioms rootCoordinates
#print axioms splitFace
#print axioms independentWalls
#print axioms posteriorLoss
#print axioms oppositePrediction
#print axioms binaryPrediction
#print axioms translatedPrediction
#print axioms parityExpansion
#print axioms posteriorSquare
#print axioms crossingMass
#print axioms ratioComplement
#print axioms fourSquared
#print axioms productDeviation
#print axioms positiveProduct
#print axioms switchBoth
#print axioms twoSwitches
#print axioms changedWeight
#print axioms pairFailure
#print axioms rawFailure
#print axioms onlyOneSmall
#print axioms partitionPairs
#print axioms posteriorOdds
#print axioms sumCross
#print axioms squaredTail
#print axioms finiteThermalTail
#print axioms besselTail
#print axioms besselRate
#print axioms pairCost
#print axioms cutProjection
#print axioms spectralLeak
#print axioms crossedUpper
#print axioms halfThreshold
#print axioms trivialBound
#print axioms orthogonalNeeds
#print axioms budgetSwap
#print axioms budgetSum
#print axioms crossTest
#print axioms energyCost

end Diagonal239
