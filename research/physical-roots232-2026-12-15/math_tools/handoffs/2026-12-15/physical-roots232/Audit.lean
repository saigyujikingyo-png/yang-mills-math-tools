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
namespace Roots232

/- No model of the Wilson integrals in this file. -/

open Finset
variable {ι κ : Type*}


theorem fourReportCancellation (b r x y t : ℝ) (hx : x ≠ 0)
    (hy : y ≠ 0) (ht : t ≠ 0) : ((b/t)*(r/t))/((x/t)*(y/t))=b*r/(x*y) := by
  field_simp

theorem fourMultipliers (b r x y d e f : ℝ) (hd : 0 < d) (he : 0 < e)
    (hf : 0 < f) (hx : 0 < x) (hy : 0 < y) :
    (b*d*(r*d*e*f))/(x*d*e*(y*d*f))=b*r/(x*y) := by field_simp

theorem oneSizeBias (q w f : ℝ) (hw : w ≠ 0) (hf : f ≠ 0) :
    q*(w/f)*(f/w)=q := by field_simp

theorem sizeBiasSum (I : Finset ι) (q w : ι → ℝ) (f : ℝ) (hf : f ≠ 0)
    (hs : ∑ i ∈ I, q i * w i = f) :
    ∑ i ∈ I, q i * (w i / f) = 1 := by
  simp only [← mul_div_assoc, ← Finset.sum_div, hs, div_self hf]

theorem reverseExpectation (I : Finset ι) (q w : ι → ℝ) (f : ℝ) (hf : f ≠ 0)
    (hw : ∀ i ∈ I, w i ≠ 0) (hs : ∑ i ∈ I, q i = 1) :
    ∑ i ∈ I, q i * (w i / f) * (f / w i) = 1 := by
  rw [← hs]
  exact Finset.sum_congr rfl (fun i hi => oneSizeBias _ _ _ (hw i hi) hf)

theorem couplingDefect (q x : ℝ) (hq : 0 ≤ q) :
    |q*x-q|=q*|x-1| := by
  rw [show q*x-q=q*(x-1) by ring, abs_mul, abs_of_nonneg hq]

theorem plusDirection (a b c d x y z w : ℝ)
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (hx : 0 < x) (hy : 0 < y) (hz : 0 < z) (hw : 0 < w) :
    (a*b/(c*d))/(x*y/(z*w))=(a/x)*(b/y)*(z/c)*(w/d) := by field_simp

theorem fourthPowers (a b c d : ℝ) :
    4*a*b*c*d ≤ a^4+b^4+c^4+d^4 := by
  nlinarith [sq_nonneg (a*b-c*d),sq_nonneg (a^2-b^2),sq_nonneg (c^2-d^2)]

theorem pairPowers (a b : ℝ) : 2*a*b ≤ a^2+b^2 := by nlinarith [sq_nonneg (a-b)]

theorem shareBoth (u v t : ℝ) (ht : 0 < t)
    :
    2*u*v ≤ t*u^2 + v^2/t := by
  have h := sq_nonneg (t*u-v)
  apply (mul_le_mul_iff_left₀ ht).mp
  rw [add_mul,div_mul_cancel₀ _ ht.ne']
  nlinarith

theorem tailAdd (a b c u : ℝ) (ha : a ≤ b + u) (hb : b ≤ c+u) :
    a ≤ c + 2*u := by linarith

theorem pointLower (x z : ℝ) (h : x ≤ 1-z) : z ≤ |x-1| := by
  exact le_trans (by linarith : z ≤ -(x-1)) (neg_le_abs _)

theorem pointUpper (x z : ℝ) (h : 1+z ≤ x) : z ≤ |x-1| := by
  exact le_trans (by linarith : z ≤ x-1) (le_abs_self _)

theorem normalizeCandidate (s : Finset ι) (f q : ι → ℝ)
    (hq : ∀ i ∈ s, 0 < q i) :
    ∑ i ∈ s, q i * (f i / q i)=∑ i ∈ s, f i := by
  refine Finset.sum_congr rfl ?_
  intro i hi
  exact mul_div_cancel₀ _ (hq i hi).ne'

theorem commonRatio (a b c d : ℝ) (ha : 0 < a) (hc : 0 < c) (hd : 0 < d) :
    a*b/(a*c)/d=b/(c*d) := by field_simp

theorem partialCollision (s : Finset ι) (p : ι → ℝ)
    (i : ι) (q : ℝ) :
    ∑ j ∈ s, p i * p j / q = p i * (∑ j ∈ s, p j)/q := by
  rw [Finset.mul_sum,Finset.sum_div]

theorem collisionCost (I : Finset ι) (p q : ι → ℝ) (c : ℝ)
    (hp : ∀ i ∈ I, 0 ≤ p i) (hs : ∑ i ∈ I, p i = 1)
    (hu : ∀ i ∈ I, p i / q i ≤ c) :
    ∑ i ∈ I, p i ^ 2 / q i ≤ c := by
  calc
    _ ≤ ∑ i ∈ I, p i * c := by
      refine Finset.sum_le_sum ?_
      intro i hi
      simpa [sq, mul_div_assoc] using mul_le_mul_of_nonneg_left (hu i hi) (hp i hi)
    _ = c := by rw [← Finset.sum_mul, hs, one_mul]

theorem averageCollision (p b q M : ℝ) (hp : 0 < p) (hq : 0 < q)
    (hb : 0 ≤ b) (hm : b/q ≤ M) :
    p*((b/p)^2/q) ≤ (b/p)*M := by
  calc
    _ = b/p * (b/q) := by field_simp
    _ ≤ _ := mul_le_mul_of_nonneg_left hm (by positivity)

theorem sliceBound (x y z : ℝ) (h : x^2 ≤ y*z) (hx : 0 ≤ x) :
    x ≤ Real.sqrt (y*z) := by
  have hx' := Real.sqrt_le_sqrt h
  rwa [Real.sqrt_sq hx] at hx'

theorem capNorm (a b t : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) (h : t ≤ 1) :
    a*t*b ≤ (a^2+b^2)/2 := by
  nlinarith [mul_nonneg (mul_nonneg ha hb) (sub_nonneg.mpr h),sq_nonneg (a-b)]

theorem costMult (x s u v : ℝ) (hx : 0 ≤ x) (hs : x ≤ s) (hu : u ≤ v) (h : 0 ≤ u) :
    x*u ≤ s*v := mul_le_mul hs hu h (hx.trans hs)

theorem traceProxy (x y : ℝ) (hy : 1 ≤ y) (h : y ≤ x) :
    x ≤ x^2/y ∧ x^2/y ≤ x^2 := by
  have hp : 0 < y := by linarith
  constructor
  · apply (le_div_iff₀ hp).mpr
    nlinarith
  · exact div_le_self (sq_nonneg x) hy

theorem countBudget (n k b eps : ℝ) (h : 32*k*b ≤ n*eps^2)
    (hn : 0 < n) : k*b/n ≤ eps^2/32 := by
  rw [div_le_div_iff₀ hn (by norm_num : (0:ℝ)<32)]
  linarith

theorem posteriorIdentity (a x q w : ℝ) (ha : 0 < a) (hq : 0 < q) :
    (q*w/a) * (x/q) = w*x/a := by field_simp

theorem fourWeights (d f g x y : ℝ)
    (hf : 0 < f) (hg : 0 < g)
    (hx : f*(1-d) ≤ x) (hy : y ≤ g) (hz : d < 1) :
    y*(f*(1-d)) ≤ x*g := by
  exact le_trans (mul_le_mul_of_nonneg_right hy (mul_nonneg hf.le (sub_nonneg.mpr hz.le)))
    (by rw [mul_comm g]; exact mul_le_mul_of_nonneg_right hx hg.le)

theorem choiceKL (a b t d : ℝ)
    (h : a ≤ d + b) : a+t ≤ d+(b+t) := by linarith

theorem commonAux (q y k h : ℝ) (hk : k ≠ 0) (hh : h ≠ 0) :
    q*y/(h*k)=q/k*(y/h) := by field_simp

theorem liftedWeight (q h k d : ℝ) (hk : k ≠ 0) (hh : h ≠ 0)
    (hd : d ≠ 0) : (q/(d*h))/(k/h)=q/k/d := by field_simp

theorem conditionalRatio (p q a b : ℝ)
    (hp : 0 < p) (hq : 0 < q) (ha : 0 < a) (hb : 0 < b) :
    (p/q)/(a/b)=(p/a)/(q/b) := by field_simp

theorem positiveBlock (p q k : ℝ) (hp : 0 ≤ p) (hq : 0 < q)
    (hk : 0 < k) : 0 ≤ p/(q*k) := by positivity

theorem badEventBound (c d t r : ℝ) (hc : 0 < c)
    (ht : c*(d+t) < r)  :
    t < r/c-d := by
  rw [lt_sub_iff_add_lt,lt_div_iff₀ hc]; linarith

theorem truncatedSquare (w t : ℝ) (h : 0 ≤ w) (h' : w ≤ t) :
    w^2 ≤ w*t := by nlinarith

theorem lostMass (x y z : ℝ) (h : 0 ≤ x-y) (hz : z ≤ 1) :
    |x-1| ≤ x-y+|y-z|+(1-z) := by
  rw [abs_le]
  constructor <;> linarith [le_abs_self (y-z),neg_le_abs (y-z)]

theorem avgBound (t n z : ℝ) (hn : 0 < n) (hz : 0 ≤ z)
    (h : t ≤ n*z^2) : Real.sqrt (t/n) ≤ z := by
  have g : t/n ≤ z^2 := by
    rw [div_le_iff₀ hn]; linarith
  simpa [Real.sqrt_sq hz] using Real.sqrt_le_sqrt g

theorem logMargin (x y z : ℝ) (hx : 0 < x) (hu : x ≤ 1)
    (hy : y ≤ x^2/1000) (hz : z ≤ x/16+2*y) : z < x/8 := by
  nlinarith

theorem totalCost (x alpha rho : ℝ) (h : 0 < x) (hu : x ≤ 1)
    (ha : 0 ≤ alpha) (hb : alpha ≤ x^2/2000) (hr : rho ≤ x^2/1000) :
    (5/2+256/x)*alpha+2*rho < x := by
  rw [add_mul, div_mul_eq_mul_div 256 x alpha, add_assoc, ← lt_sub_iff_add_lt', ← lt_sub_iff_add_lt]
  rw [div_lt_iff₀ h]
  have h₁ : alpha*x ≤ alpha := mul_le_of_le_one_right ha hu
  have h₂ : (2*rho)*x ≤ (2*(x^2/1000))*x :=
    mul_le_mul_of_nonneg_right (by linarith) h.le
  have h₃ : x^2*x ≤ x^2 := mul_le_of_le_one_right (sq_nonneg x) hu
  nlinarith [sq_pos_of_pos h]

theorem correctedTV (a u v : ℝ) (hb : a ≤ 1) (hu : 0 ≤ u)
    (h : v ≤ 1-a+a*u) : v ≤ 1-a+u := by nlinarith

theorem tvWeight (a p d : ℝ) (ha : a ≤ 1) (hd : 0 ≤ d) : |p-a*d| ≤ |p-d| + (1-a)*d := by
  rw [abs_le]
  constructor <;> nlinarith [le_abs_self (p-d),neg_le_abs (p-d)]

theorem smoothCap (x r : ℝ) (hx : 0 < x) (hr : 0 < r) :
    0 < x/(x+r) ∧ x/(x+r) < 1 := by
  exact ⟨by positivity,(div_lt_one (by positivity)).mpr (by linarith)⟩

theorem smoothOrder (x y r : ℝ) (hx : 0 < x) (hr : 0 < r) (hy : x ≤ y) :
    x/(x+r) ≤ y/(y+r) := by
  have : 0 < y := hx.trans_le hy
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  nlinarith

theorem smoothSlope (x r : ℝ) (hx : 0 < x) (hr : 0 < r) :
    x*r/(x+r)^2 ≤ 1/4 := by
  rw [div_le_div_iff₀ (by positivity) (by norm_num : (0:ℝ)<4)]
  nlinarith [sq_nonneg (x-r)]

theorem smoothShift (x r t : ℝ) (hx : 0 < x) (hr : 0 < r) (ht : 0 < t) :
    (t*x)/(t*x+r)=x/(x+r/t) := by field_simp

theorem starFailure :
    (5/9+5:ℝ)/2=25/9 ∧ (9/10:ℝ)*(5/9)^2+1/10*5^2=25/9 ∧
    (9/10:ℝ)*(5/9)+1/10*5=1 := by norm_num

theorem spike (n : ℝ) (hn : 1 ≤ n) :
    n*((1-1/n+1/n^2)^2+(n-1)*(1/n^2)^2)=1+(n-1)*(1-1/n)^2 := by
  have hn' : 0 < n := by linarith
  field_simp
  ring

theorem plantedVar (q f z : ℝ) :
    q*(z/f)*(z/f-1)=q*(z/f-1)^2+q*(z/f-1) := by ring

#print axioms fourReportCancellation
#print axioms fourMultipliers
#print axioms oneSizeBias
#print axioms sizeBiasSum
#print axioms reverseExpectation
#print axioms couplingDefect
#print axioms plusDirection
#print axioms fourthPowers
#print axioms pairPowers
#print axioms shareBoth
#print axioms tailAdd
#print axioms pointLower
#print axioms pointUpper
#print axioms normalizeCandidate
#print axioms commonRatio
#print axioms partialCollision
#print axioms collisionCost
#print axioms averageCollision
#print axioms sliceBound
#print axioms capNorm
#print axioms costMult
#print axioms traceProxy
#print axioms countBudget
#print axioms posteriorIdentity
#print axioms fourWeights
#print axioms choiceKL
#print axioms commonAux
#print axioms liftedWeight
#print axioms conditionalRatio
#print axioms positiveBlock
#print axioms badEventBound
#print axioms truncatedSquare
#print axioms lostMass
#print axioms avgBound
#print axioms logMargin
#print axioms totalCost
#print axioms correctedTV
#print axioms tvWeight
#print axioms smoothCap
#print axioms smoothOrder
#print axioms smoothSlope
#print axioms smoothShift
#print axioms starFailure
#print axioms spike
#print axioms plantedVar

end Roots232
