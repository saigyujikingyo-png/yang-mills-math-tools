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
namespace Canopy268

/- No model of the Wilson integrals in this file. -/


variable {a b c d e f g h i j k l m n p q r s t u v w x y z : ℝ}



theorem sameBottom (hx : x ≤ y) (hz : x ≤ z) : x ≤ min y z :=
  le_min hx hz

theorem capped (hx : x ≤ y) (hz : x ≤ z) :
    x ≤ min w z + max (y-w) 0 := by
  rcases le_total w z with a|a
  · rw [min_eq_left a]
    linarith [le_max_left (y-w) 0]
  · rw [min_eq_right a]
    linarith [le_max_right (y-w) 0]

theorem transfer (hp : 0 ≤ p) (hg : g ≤ u) (hb : b ≤ u)
    (hd : 0 ≤ g) (he : 0 ≤ b) (hs : g ≤ h + p) :
    g^2 - b^2 ≤ 2*u*(max (h-b) 0+p) := by
  have h1 : g-b ≤ max (h-b) 0+p := by linarith [le_max_left (h-b) 0]
  have h2 := mul_le_mul h1 (show g+b ≤ 2*u by linarith)
    (by linarith) (add_nonneg (le_max_right (h-b) 0) hp)
  nlinarith

theorem positivePair (ha : 0 ≤ a) (hx : x ≤ a) (hy : y ≤ b)
    (h0 : 0 ≤ y) : x*y ≤ a*b := by
  exact mul_le_mul hx hy h0 ha

theorem jointPoint (hz : 0 ≤ z) (hd : 0 ≤ d) :
    min z d * Real.sqrt (min z d) ≤ Real.sqrt z * d := by
  rw [mul_comm]
  exact mul_le_mul (Real.sqrt_le_sqrt (min_le_left _ _)) (min_le_right _ _)
    (le_min hz hd) (Real.sqrt_nonneg _)

theorem jensenTangent (ha : 0 ≤ a) (hb : 0 ≤ b) :
    3*a*b^2 ≤ 2*b^3+a^3 := by
  nlinarith [mul_nonneg (sq_nonneg (a-b)) (show 0 ≤ a+2*b by linarith)]

theorem thirdMoment {ι : Type*} (I : Finset ι) (p r : ι → ℝ)
    (h0 : 0 ≤ b) (hp : ∀ i ∈ I, 0 ≤ p i) (hr : ∀ i ∈ I, 0 ≤ r i)
    (hs : ∑ i ∈ I, p i = 1) (ht : ∑ i ∈ I, p i * (r i)^2 = b^2) :
    b^3 ≤ ∑ i ∈ I, p i * (r i)^3 := by
  have hx : 3*b*(∑ i ∈ I, p i * (r i)^2) ≤
      2*(∑ i ∈ I, p i * (r i)^3) + b^3*(∑ i ∈ I, p i) := by
    simp only [Finset.mul_sum, ← Finset.sum_add_distrib]
    apply Finset.sum_le_sum
    intro i hi
    nlinarith only [mul_le_mul_of_nonneg_left (jensenTangent h0 (hr i hi)) (hp i hi)]
  rw [ht, hs] at hx
  nlinarith

theorem squareChoice (hz : 0 ≤ z) (hw : z ≤ 1) : z ≤ Real.sqrt z := by
  nlinarith [Real.sq_sqrt hz, Real.sqrt_nonneg z]

theorem rootTransfer (h0 : 0 ≤ x) (h1 : 2*x ≤ t*r+u*s) (ht : t*u = 1)
    (hp : t*r = u*s) : x^2 ≤ r*s := by
  have h2 : x ≤ t*r := by linarith
  have h3 : x ≤ u*s := by linarith
  have h4 := mul_le_mul h2 h3 h0 (h0.trans h2)
  calc
    _ = x*x := by ring
    _ ≤ (t*r)*(u*s) := h4
    _ = (t*u)*(r*s) := by ring
    _ = _ := by rw [ht,one_mul]

theorem rootContraction
    (hx : 0 ≤ x) (h : x ≤ r*s) (ht : r^2 ≤ t) (hu : s^2 ≤ z) :
    x^2 ≤ t*z := by
  calc
    _ ≤ (r*s)^2 := by nlinarith
    _ = r^2*s^2 := by ring
    _ ≤ _ := mul_le_mul ht hu (sq_nonneg _) ((sq_nonneg _).trans ht)

theorem mixedCubic (hx : 0 ≤ x) (hm : x^3 ≤ k*y)
    (hp : y^2 ≤ a*b) (ha : a ≤ 1) (hb : 0 ≤ b) :
    (x^2)^3 ≤ k^2*b := by
  have h0 : 0 ≤ x^3 := by positivity
  have h1 : y^2 ≤ b := hp.trans (by nlinarith)
  calc
    _ = (x^3)^2 := by ring
    _ ≤ (k*y)^2 := by nlinarith
    _ = k^2*y^2 := by ring
    _ ≤ _ := mul_le_mul_of_nonneg_left h1 (sq_nonneg _)

theorem predictorRatio (hx : 0 ≤ x) (hp : 0 < p) (hg : 0 < g)
    (hv : p ≤ x*g) : p ≤ Real.sqrt x * Real.sqrt (p*g) := by
  have hs : p^2 ≤ (Real.sqrt x * Real.sqrt (p*g))^2 := by
    rw [mul_pow, Real.sq_sqrt hx, Real.sq_sqrt (by positivity : 0 ≤ p*g)]
    nlinarith
  nlinarith [mul_nonneg (Real.sqrt_nonneg x) (Real.sqrt_nonneg (p*g))]

theorem sharedList (hg : g ≤ d*y) (hx : 0 ≤ x) (hp : p ≤ x*g) :
    p ≤ (d*x)*y := by nlinarith only [hp, mul_le_mul_of_nonneg_left hg hx]

theorem weightedList (hl : p ≤ x*g) (hc : w*g ≤ y) (hx : 0 ≤ x) (hw : 0 ≤ w) :
    w*p ≤ x*y := by
  nlinarith only [mul_le_mul_of_nonneg_left hl hw, mul_le_mul_of_nonneg_left hc hx]

theorem shortAtoms {ι : Type*} (I : Finset ι) (f : ι → ℝ)
    (hp : ∀ i ∈ I, f i ≤ a) (hn : (I.card : ℝ)*a ≤ b) :
    ∑ i ∈ I, f i ≤ b := by
  apply le_trans _ hn
  simpa using (Finset.sum_le_sum hp : ∑ i ∈ I, f i ≤ ∑ _i ∈ I, a)

theorem energyTail (h : a ≤ b) (ht : 1 ≤ t) :
    -t*b ≤ -b -(t-1)*a := by nlinarith

theorem entropyEliminate (h : m + k - z ≤ -(4-s)*b + y)
    (hb : z - 4*b - k ≤ x) (hs : s < 4) :
    4*m + s*(k-z) -4*y ≤ (4-s)*x := by
  nlinarith only [h, mul_le_mul_of_nonneg_left hb (show 0 ≤ 4-s by linarith)]

theorem cancelShift :
    s*((t*a + z - 4*l)-z)-4*(t*b + y - s*l)
      = -(4*b-s*a)*t-4*y := by ring

theorem contradictionRate (hp : 0 < t) (hd : 0 < d)
    (h : -t*(g+d/2) ≤ a) (hu : a ≤ -t*(g+d)) : False := by nlinarith


theorem everyPosition {ι : Type*} (I : Finset ι) (f : ι → ℝ)
    (h : ∀ i ∈ I, x ≤ f i) :
    I.card*x ≤ ∑ i ∈ I, f i := by
  simpa using (Finset.sum_le_sum h : ∑ _i ∈ I, x ≤ ∑ i ∈ I, f i)

theorem empiricalTilt (ht : 0 ≤ t) (hc : c ≤ x+e) :
    t*c-t*e ≤ t*x := by nlinarith

theorem empiricalTiltNeg (ht : t ≤ 0) (hc : x ≤ c+e) :
    t*c+t*e ≤ t*x := by nlinarith

theorem rateBudget (ht : t*e ≤ d*l/2)
    (hx : x ≤ t*q - (g+d)*l) :
    x-t*q+t*e ≤ -(g+d/2)*l := by nlinarith

theorem onePole (ha : 0 < a) (hc : c < d) :
    -(a*d) < -(a*c) := by nlinarith

theorem projectionRate (hy : 0 < y) (h : y*x ≤ y*z) :
    x ≤ z := le_of_mul_le_mul_left h hy

theorem intersectionCost
    (ha : a ≤ x) (hb : b ≤ y) :
    a+b-1 ≤ x+y-1 := by linarith

theorem conditionalChain
    (h : a+b = c+d) (hb : 0 ≤ b) (hd : d ≤ x) :
    a ≤ c+x := by linarith

theorem markovBill (hx : 0 ≤ x) (hm : m ≤ n)
    (h : t*p ≤ y + m*x) : t*p ≤ y+n*x := by nlinarith

theorem dyadTail (hu : u ≤ 1/2) (hv : v ≤ 1/2) (hw : w ≤ 1/4) :
    2*u + 3*v + 4*w ≤ (7:ℝ)/2 := by linarith

theorem reflectionMean (h : 2*y^2 ≤ a^2+b^2)
    (ha : a^2 ≤ c^2) (hb : b^2 ≤ c^2) :
    y^2 ≤ c^2 := by linarith

theorem halfFold (hx : x ≤ y+e)
    (hy : y ≤ z/Real.sqrt 2) :
    x ≤ (Real.sqrt 2/2)*z+e := by
  have hs : 0 < Real.sqrt 2 := by positivity
  have h := (le_div_iff₀ hs).mp hy
  have hm := mul_le_mul_of_nonneg_left h (le_of_lt hs)
  nlinarith only [hx, hm, congrArg (fun q : ℝ => y*q) (Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 2))]

theorem geomMajorant (hx : x ≤ 7/8*y+p)
    (hy : y ≤ 8*p) : x ≤ 8*p := by linarith

theorem commuteTwice : a^2*b - b*c^2 =
     2*(a*b-b*c)*c + (a^2*b-2*a*b*c+b*c^2) := by ring

theorem reduceCost
    (hz : 0 ≤ z) (h : z ≤ x+y) :
    z^2 ≤ 2*(x^2+y^2) := by
  nlinarith [sq_nonneg (x-y)]

theorem optimizedCost (hd : 0 < d) (hb : 0 < b)
    (hl : b ≤ 4*d^2) (hu : d^2 ≤ b) :
    1/d^2 + d^2/(b^2) ≤ 5/b := by
  have h1 : 1/d^2 ≤ 4/b := by
    rw [div_le_div_iff₀ (by positivity) hb]
    linarith
  have h2 : d^2/b^2 ≤ 1/b := by
    rw [div_le_div_iff₀ (by positivity) hb]
    nlinarith
  calc
    _ ≤ 4/b + 1/b := add_le_add h1 h2
    _ = _ := by ring

theorem lowerCount (hb : 0 < b)
    (hm : 0 ≤ m) (hd : d ≤ c/b) (hp : p ≤ m*d) :
    b*p ≤ m*c := by
  have := (le_div_iff₀ hb).mp hd
  nlinarith only [mul_le_mul_of_nonneg_right hp hb.le, mul_le_mul_of_nonneg_left this hm]

#print axioms sameBottom
#print axioms capped
#print axioms transfer
#print axioms positivePair
#print axioms jointPoint
#print axioms jensenTangent
#print axioms thirdMoment
#print axioms squareChoice
#print axioms rootTransfer
#print axioms rootContraction
#print axioms mixedCubic
#print axioms predictorRatio
#print axioms sharedList
#print axioms weightedList
#print axioms shortAtoms
#print axioms energyTail
#print axioms entropyEliminate
#print axioms cancelShift
#print axioms contradictionRate
#print axioms everyPosition
#print axioms empiricalTilt
#print axioms empiricalTiltNeg
#print axioms rateBudget
#print axioms onePole
#print axioms projectionRate
#print axioms intersectionCost
#print axioms conditionalChain
#print axioms markovBill
#print axioms dyadTail
#print axioms reflectionMean
#print axioms halfFold
#print axioms geomMajorant
#print axioms commuteTwice
#print axioms reduceCost
#print axioms optimizedCost
#print axioms lowerCount

end Canopy268
