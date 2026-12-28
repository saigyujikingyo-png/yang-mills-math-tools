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
namespace Creases249

/- No model of the Wilson integrals in this file. -/


variable {a b c d e f g h i j k l m n p q r s t u v w x y z : ℝ}


/- Thresholds, attenuation, rank, folding and the crossing example. -/


theorem youngCross (hγ : 0 < g) :
    8*t*z ≤ g*z^2/2 + 32/g*t^2 := by
  field_simp
  nlinarith [sq_nonneg (g*z-8*t)]

theorem blockDiagonal (hg : g < 1) 
    (h : x ≤ 1 + 4*t^2 + 8*t*z - (1-g)*z^2/2) :
    x ≤ 1 + (4+32/(1-g))*t^2 := by
  linarith [youngCross (t:=t) (z:=z) (g:=1-g) (by linarith)]

theorem quadraticLossAway
    (hx : 4*t ≤ (1-g)/2) :
    g + 4*t ≤ 1-(1-g)/2 := by linarith

theorem gapAbsorption (ht : 0 < t)
    (hm : c*t ≤ m/2) : c*t^2-m*t ≤ -m*t/2 := by
  nlinarith [mul_le_mul_of_nonneg_right hm ht.le]

theorem mapRisk (h : x ≤ y) : 1-y ≤ 1-x := by linarith

theorem mapMass {ι : Type*} [Fintype ι] (u : ι → ℝ)
    (hp : ∀ i, 0 ≤ u i) (hu : ∀ i, u i ≤ m) (hs : ∑ i, u i = 1) :
    ∑ i, (u i)^2 ≤ m := by
  calc
    _ ≤ ∑ i, m*u i := Finset.sum_le_sum (fun i _ => by
      rw [sq]
      exact mul_le_mul_of_nonneg_right (hu i) (hp i))
    _ = m := by rw [← Finset.mul_sum, hs, mul_one]

theorem duplicateWrong (h0 : 0 ≤ x) (h1 : x ≤ 1) :
    min x (1-x) ≤ 2*x*(1-x) := by
  rcases le_total x (1-x) with h | h
  · rw [min_eq_left h]; nlinarith
  · rw [min_eq_right h]; nlinarith

theorem jointFailure (h : p ≤ a+b) (h' : a ≤ c)
    (h'' : b ≤ c) : p ≤ 2*c := by linarith

theorem orientCount (hn : 0 ≤ n) (hc : x ≤ n+1) :
    2*x/((n+2)*(n+1)) ≤ 2/(n+2) := by
  field_simp
  linarith

theorem collisionHalf (hp : p ≤ 1-x+u) (hq : q ≤ 1-y+u) :
    (p+q)/2 ≤ 1-(x+y)/2+u := by linarith

theorem conditionalBad (hb : b ≤ 1-d+z)
    (hf : f ≤ n*e) : b+f ≤ 1-d+z+n*e := by linarith

theorem twoSeparate (h : 0 ≤ x) (h' : 0 ≤ y) (hxy : x+y ≤ a) :
    x ≤ a ∧ y ≤ a := ⟨by linarith, by linarith⟩

theorem likelihoodTail (hA : x ≤ t*r) (ht : 0 ≤ t) (hr : r ≤ d)
    (he : y ≤ d) : x+y ≤ (1+t)*d := by
  nlinarith [mul_le_mul_of_nonneg_left hr ht]

theorem binaryEntropyPayment (hc : 0 ≤ c) (hp : p ≥ 1-d)
    (hq : q ≥ p*c-b) : q ≥ (1-d)*c-b := by nlinarith

theorem projectedMatch (hp : 1-p ≤ 1-d+d*a) :
    d*(1-a) ≤ p := by linarith

theorem nearProjection (hd : 0 < d)
    (hp : d*(1-a) ≤ d^2) : 1-d ≤ a := by nlinarith

theorem rankCount (hd : 0 < d) (hd1 : d ≤ 1)
    (ha : 1-d ≤ a) (hc : a^2 ≤ b*n)
    (hb : b ≤ d^2) (hn : 0 ≤ n) : (1-d)^2/d^2 ≤ n := by
  apply (div_le_iff₀ (by positivity : 0 < d^2)).2
  nlinarith [mul_le_mul_of_nonneg_right hb hn, sq_nonneg (a-(1-d))]

theorem reciprocalBound (hd : 0 < d) (hp : d*(1-a) ≤ p) (hc : 0 ≤ p)
    (ha : a^2 ≤ b*n) (hn : 1 ≤ n) :
    1/n ≤ b + 2*p/d := by
  have hn0 : 0 < n := by linarith
  have hab : 1-a ≤ p/d := by
    apply (le_div_iff₀ hd).2; linarith
  rw [mul_div_assoc]
  apply (div_le_iff₀ hn0).2
  nlinarith [mul_le_mul_of_nonneg_right hn (div_nonneg hc hd.le),
    sq_nonneg (a-1)]

theorem positiveFraction (h1 : 1-p ≤ x)
    (h2 : x ≤ 1-y+u) : y-u ≤ p := by linarith


theorem edgeCounting :
    n*a + c - (n/2)*b - (2*a+(n/2-1)*b) =
    (n-2)*a-(n-1)*b+c := by ring

theorem baseline :
    (n-2)*(a+h*d+q)-(n-1)*(b+2*h*d+q)+(c+n*h*d+q) =
    (n-2)*a-(n-1)*b+c := by ring

theorem convexStep :
    (n-2)*a-(n-1)*b+c =
    (n-2)*(a-2*b+x)+((n-1)-2)*b-((n-1)-1)*x+c := by ring

theorem gridBound (hn : 2 ≤ n) (hab : a ≤ k)
    (hbc : c ≤ b) (hkb : g ≤ b) :
    (n-2)*a-(n-1)*b+c ≤ (n-2)*(k-g) := by nlinarith

theorem curvatureClaim (hn : 2 < n) (hs : 2*s ≤ (n-1)*(n-2)*b)
    (ha : a ≤ s) : 2*a/((n-1)*(n-2)) ≤ b := by
  have hn1 : 0 < n-1 := by linarith
  have hn2 : 0 < n-2 := by linarith
  apply (div_le_iff₀ (mul_pos hn1 hn2)).2
  linarith

theorem entropyReport (h0 : 2*i ≥ h-p) (h1 : h ≥ a*b) :
    2*i ≥ a*b-p := by linarith

theorem averagedWindow (hp : p ≥ a-e) (hl : 0 ≤ l)
    (hi : i ≥ p*l) : i ≥ a*l-e*l := by nlinarith

theorem successHole (hc : p ≥ a-e)
    (h : i ≥ p*(b-d)) (hle : d ≤ b) :
    i ≥ a*(b-d)-e*(b-d) := by nlinarith

theorem manyHoles
    (hi : i ≥ n*(b-d)) (hj : j ≤ b) :
    i-j ≥ (n-1)*b - n*d := by linarith

theorem oneCommonBit : n*b-b=(n-1)*b := by ring

#print axioms youngCross
#print axioms blockDiagonal
#print axioms quadraticLossAway
#print axioms gapAbsorption
#print axioms mapRisk
#print axioms mapMass
#print axioms duplicateWrong
#print axioms jointFailure
#print axioms orientCount
#print axioms collisionHalf
#print axioms conditionalBad
#print axioms twoSeparate
#print axioms likelihoodTail
#print axioms binaryEntropyPayment
#print axioms projectedMatch
#print axioms nearProjection
#print axioms rankCount
#print axioms reciprocalBound
#print axioms positiveFraction
#print axioms edgeCounting
#print axioms baseline
#print axioms convexStep
#print axioms gridBound
#print axioms curvatureClaim
#print axioms entropyReport
#print axioms averagedWindow
#print axioms successHole
#print axioms manyHoles
#print axioms oneCommonBit

end Creases249
