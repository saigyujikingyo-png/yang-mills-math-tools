import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/- DBL. Scalar algebra and finite sums only. -/
noncomputable section
namespace Blocks239
open Finset
variable {ι : Type*} [Fintype ι]

theorem splitMass (a b c : ι → ℝ) (h : ∀ i, a i = b i + c i) :
    ∑ i, a i = ∑ i, b i + ∑ i, c i := by
  simp only [h, Finset.sum_add_distrib]

theorem nullWeight (p v : ℝ) (hp : 0 < p) (hv : 0 ≤ v)
    (h : p*v ≤ 0) : v = 0 := by
  by_contra h'
  exact (not_lt_of_ge h) (mul_pos hp (lt_of_le_of_ne hv (Ne.symm h')))

theorem squaredLimit (a b c ε : ℝ) (h : a ≤ c + ε)
    (hb : c - ε ≤ b) : a - 2*b + c ≤ 3*ε := by linarith

theorem otherClass (a b u : ℝ) (hu : 0 ≤ u) (h : a ≠ b)
    (hs : (a-b)^2*u ≤ 0) : u = 0 :=
  nullWeight _ _ (sq_pos_of_ne_zero (sub_ne_zero.mpr h)) hu hs

theorem binGap (u x y : ℝ) (hu : 0 ≤ u) (hx : u/2 ≤ |x|)
    (hy : 0 ≤ y) : u^2*y ≤ 4*(x^2*y) := by
  have h : u^2 ≤ 4*x^2 := by
    nlinarith [sq_abs x, mul_nonneg (show 0 ≤ |x|-u/2 by linarith)
      (show 0 ≤ |x|+u/2 by positivity)]
  nlinarith [mul_le_mul_of_nonneg_right h hy]

theorem overlap (a b c x : ℝ) (ha : a ≤ x) (hb : b ≤ x)
    (hc : c ≤ x) : a + b + c ≤ 3*x := by linarith

theorem weightedSum (a b : ι → ℝ) (s t : ℝ) (ha : ∑ i, a i ≤ s)
    (hb : ∑ i, b i ≤ t) : ∑ i, (a i + b i) ≤ s+t := by
  rw [Finset.sum_add_distrib]
  exact add_le_add ha hb

theorem finiteUpper (a : ι → ℝ) (z : ℝ) (ha : ∀ i, a i ≤ z) :
    ∑ i, a i ≤ Fintype.card ι * z := by
  calc
    _ ≤ ∑ _i : ι, z := Finset.sum_le_sum fun i _ => ha i
    _ = _ := by simp

theorem badMass (e s u r : ℝ) (hu : 0 < u)
    (h : u*s ≤ e*r) : s ≤ e*r/u :=
  (le_div_iff₀ hu).mpr (by rwa [mul_comm])

theorem retained (p w z : ℝ) (h : p/4 ≥ w) (k : p/4 ≥ z) :
    p/2 ≤ p-w-z := by linarith

theorem binAverage (p n x : ℝ) (hn : 0 < n) (h : p ≤ n*x) :
    p/n ≤ x := (div_le_iff₀ hn).mpr (by rwa [mul_comm])

theorem halfKept (k d b : ℝ) (hb : 0 < b)
    (h : 2*b*k ≤ b*d) : 2*k ≤ d := by
  apply le_of_mul_le_mul_left _ hb
  nlinarith

theorem projected (x y z : ℝ) (h : y ≤ 1/2*x) (hz : x=y+z) :
    x ≤ 2*z := by linarith

theorem markerSupport (a b e δ : ℝ) (h : 1 ≤ a+b+e)
    (hb : b ≤ δ) : 1-δ-e ≤ a := by linarith

theorem segmentRatio (s t a b : ℝ) (hs : 0 < s) (hb : 0 < b) :
    s^2*(a*t/(b*s))^2 = (a/b)^2*t^2 := by
  field_simp

theorem mixedTail (x y t : ℝ) (ht : 0 < t)
    (hx : x ≤ t) (hy : 1/t ≤ y) : x/y ≤ t^2 := by
  have h := (div_le_iff₀ ht).mp hy
  have hpos : 0 < y := lt_of_lt_of_le (by positivity) hy
  apply (div_le_iff₀ hpos).mpr
  nlinarith [mul_le_mul_of_nonneg_right h ht.le]

theorem weightedHeat (p q x y : ℝ) (hp : 0 ≤ p)
    (hq : 0 ≤ q) (h : p+q=1) :
    (p*x+q*y)^2 ≤ p*x^2+q*y^2 := by
  have h' : p*x^2+q*y^2-(p*x+q*y)^2 =
      p*q*(x-y)^2 + (1-(p+q))*(p*x^2+q*y^2) := by ring
  rw [h, sub_self, zero_mul, add_zero] at h'
  exact sub_nonneg.mp (h' ▸ (show 0 ≤ p*q*(x-y)^2 from by positivity))

theorem unchangedRatio (m n p : ℝ) (hm : 0 < m) (hp : 0 < p) :
    (n/p)/(m/p) = n/m := by field_simp

theorem oddProjection (x y m n : ℝ) (hm : 0 < m) (hn : 0 < n) :
    (x-(n/m)*y)/(1+n/m) = (m*x-n*y)/(m+n) := by
  have : 0 < 1+n/m := by positivity
  field_simp

theorem swapAntisymmetry (x y m n : ℝ) :
    (m*x-n*y)/(m+n) = -(n*y-m*x)/(n+m) := by
  rw [add_comm n m, neg_sub]

theorem twoRoot (m n : ℝ) (hm : 0 < m) (hn : 0 < n) :
    m*(1-((m-n)/(m+n))^2) = 4*m^2*n/(m+n)^2 := by
  field_simp
  ring

theorem projectionStep (a b x : ℝ) :
    (a-b)^2+(x-b)^2-(x-a)^2=2*(x-b)*(a-b) := by ring

theorem projectionCost (d l j : ℝ) (hh : l+d ≤ 2*Real.sqrt (l*j))
    (hl : 0 ≤ l) (hj : 0 ≤ j) : d ≤ j := by
  have he := Real.sq_sqrt (mul_nonneg hl hj)
  have h : 2*Real.sqrt (l*j) ≤ l+j := by
    nlinarith [sq_nonneg (l-j)]
  linarith

theorem projectionEnergy (s t u k : ℝ) (hs : s*t ≤ u)
    (ht : 0 < t) (hk : u ≤ k*t) : s ≤ k :=
  le_of_mul_le_mul_right (hs.trans hk) ht

theorem firstOnly (x y a b : ℝ) (h : x ≤ y) (ha : 0 ≤ a)
    (hb : 0 ≤ b) : a*x ≤ a*y+b :=
  (mul_le_mul_of_nonneg_left h ha).trans (by linarith)

theorem sandwich (x y z : ℝ) : (x-y)^2 ≤ 2*(x-z)^2 + 2*(y-z)^2 := by
  nlinarith [sq_nonneg (x+y-2*z)]

theorem residualSplit (j x y : ℝ) (hj : j=0 ∨ j=1) :
    (x-j*y)^2=(1-j)*x^2+j*(x-y)^2 := by
  rcases hj with h|h <;> rw [h] <;> ring

theorem contractionCost (x y z : ℝ) (h : z ≤ x) :
    x-2*y+z ≤ 2*(x-y) := by linarith

theorem compareTrial (a b r e : ℝ) (h : a ≤ 2*r)
    (k : b ≤ e) : 2*a+2*b ≤ 4*r+2*e := by linarith

theorem posteriorTrace (a b : ι → ℝ) (p : ι → ℝ)
    (ha : ∀ i, 0 ≤ a i) (hp : ∀ i, 0 ≤ p i)
    (hb : ∀ i, 0 ≤ b i) :
    ∑ i, (p i*a i)*(b i/a i) ≤ ∑ i, p i*b i := by
  apply Finset.sum_le_sum
  intro i _
  rcases (ha i).eq_or_lt with h|h
  · rw [← h, mul_zero, zero_mul]
    exact mul_nonneg (hp i) (hb i)
  · exact le_of_eq (by field_simp)

theorem gramLower (x p e : ℝ) (h : 3*p/4-e ≤ x)
    (he : e ≤ p/4) : p/2 ≤ x := by linarith

theorem fiberRayleigh (d b p x : ℝ) (hb : 0 ≤ b)
    (hd : d ≤ b*p) (hx : p/2 ≤ x) : d ≤ 2*b*x := by
  nlinarith [mul_le_mul_of_nonneg_left hx hb]

theorem removeLarge (s n r t : ℝ) (ht : 0 < t)
    (h : s*t ≤ r*n*t) : n-r*n ≤ n-s := by
  linarith [le_of_mul_le_mul_right h ht]

theorem weightedWords (a p : ι → ℝ) (t : ℝ)
    (hp : ∀ i, 0 ≤ p i) (hs : ∑ i, p i = 1) (h : ∀ i, a i ≤ t) :
    ∑ i, p i*a i ≤ t := by
  calc
    _ ≤ ∑ i, p i*t := Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (h i) (hp i)
    _ = _ := by rw [← Finset.sum_mul, hs, one_mul]

theorem wordTrace (x b : ℝ) (m l : ℕ) (h : 1-b ≤ x) (hb : b ≤ 1) :
    (1-b)^(2*m)*(1-b/2)^l ≤ x^(2*m)*((1+x)/2)^l := by
  have h1 : 0 ≤ 1-b := by linarith
  have h2 : 0 ≤ x := h1.trans h
  have h3 : 0 ≤ 1-b/2 := by linarith
  exact mul_le_mul (pow_le_pow_left₀ h1 h _)
    (pow_le_pow_left₀ h3 (by linarith : 1-b/2 ≤ (1+x)/2) l)
    (pow_nonneg h3 _) (pow_nonneg h2 _)

theorem signedPenalty (x : ℝ) (m l : ℕ) (hx : -1 ≤ x) :
    0 ≤ x^(2*m)*((1+x)/2)^l := by
  rw [pow_mul]
  have h : 0 ≤ (1+x)/2 := by linarith
  exact mul_nonneg (pow_nonneg (sq_nonneg _) _) (pow_nonneg h _)

theorem largerGap (b x y d : ℝ) (hx : x^2 ≤ 2*b)
    (hy : y^2 ≤ 2*b) (hd : d ≤ 2*b+x*y) : d ≤ 4*b := by
  nlinarith [sq_nonneg (x-y)]

theorem outerShell (a b w j s : ℝ) (hs : s ≤ j)
    (hw : 4*j+2 < w) :
    a-w-1 < a-3*j-s ∧ b+3*j+s < b+w+1 := by
  constructor <;> linarith

theorem swappedTest (h u v : ℝ) :
    h*(v-u) = -(h*(u-v)) := by ring

theorem testCost (u v : ℝ) (hu : u=0 ∨ u=1) (hv : v=0 ∨ v=1) :
    (1-(u-v))^2 ≤ 2*(1-u)+2*v := by
  rcases hu with h|h <;> rcases hv with g|g <;> rw [h,g] <;> norm_num

theorem conditionalDensity (x y s t : ℝ) (hs : 0 < s) (ht : 0 < t) :
    (x/t+y/s)/2 = (s*x+t*y)/(2*s*t) := by
  field_simp

#print axioms outerShell
#print axioms swappedTest
#print axioms testCost
#print axioms conditionalDensity
#print axioms largerGap
#print axioms splitMass
#print axioms nullWeight
#print axioms squaredLimit
#print axioms otherClass
#print axioms binGap
#print axioms overlap
#print axioms weightedSum
#print axioms finiteUpper
#print axioms badMass
#print axioms retained
#print axioms binAverage
#print axioms halfKept
#print axioms projected
#print axioms markerSupport
#print axioms segmentRatio
#print axioms mixedTail
#print axioms weightedHeat
#print axioms unchangedRatio
#print axioms oddProjection
#print axioms swapAntisymmetry
#print axioms twoRoot
#print axioms projectionStep
#print axioms projectionCost
#print axioms projectionEnergy
#print axioms firstOnly
#print axioms sandwich
#print axioms residualSplit
#print axioms contractionCost
#print axioms compareTrial
#print axioms posteriorTrace
#print axioms gramLower
#print axioms fiberRayleigh
#print axioms removeLarge
#print axioms weightedWords
#print axioms wordTrace
#print axioms signedPenalty
end Blocks239
