import Mathlib.Analysis.SpecialFunctions.ExpDeriv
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

noncomputable section
namespace Profile292
open Finset

variable {ι : Type} {a b c d e f g h j k l m n p q r s t u v w x y z : ℝ}


/- PI1–65, PV9–12, TP7–20. Scalar bookkeeping and finite sums. -/
theorem splitPower (x y : ℝ) : x^2 - y^2 = (x-y)*(x+y) := by ring

theorem signedMixture (hy : 2*x = y + z) : 2*(x-w) = y-w + (z-w) := by linarith

theorem splitBranches (x y : ℝ) :
    2*((1/2:ℝ)*x + (1/2)*y) = x+y := by ring

theorem interpolatePair (x h p : ℝ) : p + h*x = h*(p+x)+(1-h)*p := by ring

theorem twoArms (p q x y : ℝ) :
    (p+q-p*x-q*y)=p*(1-x)+q*(1-y) := by ring

theorem twoWay (a b : ℝ) :
    a+b-(a*b) = 1-(1-a)*(1-b) := by ring

theorem twoWayBounds (ha' : a ≤ 1) (hb : 0 ≤ b) (hb' : b ≤ 1) :
    a ≤ a+b-a*b ∧ a+b-a*b ≤ 1 := by constructor <;> nlinarith

theorem renormalizePeak (hm : 0 < m) (ht : 0 < t) :
    (m*t)^2 / (m^2*t) = t := by field_simp

theorem calibrated (h : y = p + q) (h' : p > 0) :
    y/p - 1 = q/p := by rw [h]; field_simp; ring

theorem retainedDyad (hm : b ≤ x + (1-x)*y) :
    b - y ≤ (1-y)*x := by nlinarith

theorem lowerFraction (h : y < 1) (hm : b ≤ x + (1-x)*y) :
    (b-y)/(1-y) ≤ x := by rw [div_le_iff₀ (by linarith : 0 < 1-y)]; nlinarith

theorem mixtureShift (a b p q : ℝ) :
    (p*a+(1-p)*b)-(q*a+(1-q)*b)=(p-q)*(a-b) := by ring

theorem weightedTruncation (a b c : ℝ) (h : a ≤ b) (hc : 0 ≤ c) :
    a*c ≤ b*c := mul_le_mul_of_nonneg_right h hc

theorem signFreedom (x y : ℝ) : x*y ≤ (x^2+y^2)/2 := by nlinarith [sq_nonneg (x-y)]

theorem slopeWindow (hb : 0 < b) (h : b*x ≤ y) :
    x ≤ y/b := by rw [le_div_iff₀ hb]; linarith

theorem finitePositiveRank (S : Finset ι) (c d : ι → ℝ) (h : ∀ i ∈ S, 0 ≤ c i) :
    0 ≤ ∑ i ∈ S, c i * d i ^ 2 :=
  Finset.sum_nonneg fun i hi => mul_nonneg (h i hi) (sq_nonneg _)

theorem peakGap (x y : ℝ) :
    (x-y)*x - (x-y)*y = (x-y)^2 := by ring

theorem temporalShape (x y : ℝ) :
    x^2+2*x*y+y^2=(x+y)^2 := by ring

theorem positiveProduct (a b c d : ℝ) :
    (a+b)*(c+d)-a*d-b*c=a*c+b*d := by ring

theorem shortDecay (hx : 0 ≤ x) (hy : 0 ≤ y) (hz : 0 ≤ z) (hw : 0 ≤ w) :
    x*z ≤ (x+y)*(z+w) := mul_le_mul (by linarith) (by linarith) hz (by linarith)

/- WP1–6: choose marginal price first and keep both budgets. -/
theorem fillMin (p q r : ℝ) (hp : p ≤ q) (hr : p ≤ r) :
    p ≤ min q r := le_min hp hr

theorem priceUpper (he : 0 ≤ e) (h : y ≤ x+e) :
    min y z ≤ min x z + e := by
  rcases le_total x z with h₁|h₂
  · rw [min_eq_left h₁]
    exact le_trans (min_le_left y z) h
  · rw [min_eq_right h₂]
    exact le_trans (min_le_right y z) (by linarith)

theorem layerGap (hq : 0 ≤ q) (hq' : q ≤ 1) :
    q*min a c+(1-q)*min b c ≤ min (q*a+(1-q)*b) c := by
  apply le_min
  · exact add_le_add (mul_le_mul_of_nonneg_left (min_le_left _ _) hq)
      (mul_le_mul_of_nonneg_left (min_le_left _ _) (by linarith))
  · nlinarith [min_le_right a c, min_le_right b c,
               mul_le_mul_of_nonneg_left (min_le_right a c) hq,
               mul_le_mul_of_nonneg_left (min_le_right b c) (by linarith : 0 ≤ 1-q)]

theorem splitIntegral (hp : 1 < p) (h : y = x*z) :
    y/p + x*(1-z)/(p-1) = x/(p-1) - y/(p*(p-1)) := by
  rw [h]
  have h₀ : 0 < p := by linarith
  have h₁ : 0 < p - 1 := by linarith
  field_simp
  ring

theorem priceMoment (hp : 1 < p) (hh : 0 < h) :
    p*(p-1)/h*((t*x-h*y/(p*(p-1)))-(t*x-h*z/(p*(p-1)))) = z-y := by
  have h₀ : 0 < p := by linarith
  have h₁ : 0 < p-1 := by linarith
  field_simp
  ring

theorem priceVariance (x y : ℝ) :
    4*((x-x^2/4)-(x-y/4))=y-x^2 := by ring

theorem profileAverage (y p q : ℝ) :
    (p-q)^2*y*(1-y)=y*p^2+(1-y)*q^2-(y*p+(1-y)*q)^2 := by ring

theorem removeNonempty (a b m : ℝ) :
    2*((m+a)/2 - (m+b)/2)=a-b := by ring

theorem unionTwo (x y : ℝ) : (x+y)^2-x^2-y^2=2*x*y := by ring
theorem unionThree (x y z : ℝ) :
    (x+y+z)^3-(x+y)^3-(y+z)^3-(x+z)^3+x^3+y^3+z^3=6*x*y*z := by ring


/- WP7–14: normalized kernels, shifted moments and support. -/
theorem twoSigns (a b r : ℝ) (hr : 0 ≤ r) :
    (1+r)*((a+b)/(1+r))=a+b := by
  have : 0 < 1+r := by linarith
  field_simp

theorem recoverHalf (u v a c : ℝ) (hv : v = 2*(a+c)) (hu : u = 2*(a-c)) :
    4*a-v=u := by linarith

theorem varianceBySection (u v w : ℝ) :
    (u-v)^2-(u-w)^2 = (w-v)*(2*u-v-w) := by ring

theorem headAtZero (x : ℝ) : 4*(x/2)^2-x^2=0 := by ring

theorem recoverEntire (z q : ℝ) (hz : 0 < z) (hq : 0 ≤ q) :
    2*(z*(1-q)+q+1-1-q)/(z^2*(1+q)) = 2*(1-q)/(z*(1+q)) := by
  have : 0 < 1+q := by linarith
  field_simp
  ring

theorem halfContrast (z q : ℝ) (hz : 0 < z) :
    4*(2*(z/2*(1-q^2)+q+q-1-q^2)/(z^2*(1+q^2))) -
    2*(1-q^2)/(z*(1+q^2)) =
    2*(1-q^2)/(z*(1+q^2))-8*(1-2*q/(1+q^2))/z^2 := by
  have : 0 < 1+q^2 := by positivity
  field_simp
  ring

theorem halfFactor (z q : ℝ) :
    z*(1-q^2)-4*(1+q^2-2*q)=(1-q)*(z*(1+q)-4*(1-q)) := by ring

theorem factorStrict (h : q < 1) (hz : 4*(1-q) < z*(1+q)) :
    0 < z*(1-q^2)-4*(1+q^2-2*q) := by
  rw [halfFactor]
  exact mul_pos (by linarith) (by linarith)

theorem finiteDiff (p q a s t : ℝ) :
    (a*(s+t)+p)+(a*(s-t)+q)-2*(a*s)=p+q := by ring

theorem finiteCos (r : ℝ) (hr : 0 < r) :
    r+1/r-2 = (r-1)^2/r := by field_simp; ring

theorem weightedTwo (x p q : ℝ) (hr : 0 ≤ x) (hp : 0 ≤ p) (hq : 0 ≤ q) :
    0 ≤ x*p+q := add_nonneg (mul_nonneg hr hp) hq

theorem momentFirst (x : ℝ) :
    ((x+1/x)/2)^2= (x^2 + 2*(x*(1/x)) + (1/x)^2)/4 := by ring

theorem shiftedSquare (x y : ℝ) (hx : 1 ≤ x) :
    0 ≤ (x-1)*y^2 := mul_nonneg (by linarith) (sq_nonneg _)

theorem hankelShift (S : Finset ι) (x c d : ι → ℝ)
    (h : ∀ i ∈ S, 1 ≤ x i) (hc : ∀ i ∈ S, 0 ≤ c i) :
    0 ≤ ∑ i ∈ S, c i * (x i-1)*(d i)^2 := by
  exact Finset.sum_nonneg fun i hi => mul_nonneg
    (mul_nonneg (hc i hi) (by linarith [h i hi])) (sq_nonneg _)

theorem hankelCoefficient (x : ℝ) (i j : ℕ) :
    x^(i+j+1)-x^(i+j) = (x-1)*x^i*x^j := by rw [pow_succ, pow_add]; ring

theorem hankelDirection (S : Finset ι) (v : ι → ℝ) (w : ℝ) :
    (∑ i ∈ S, ∑ j ∈ S, (w * v i)*v j) = w * (∑ i ∈ S, v i)^2 := by
  simp only [← Finset.mul_sum, ← Finset.sum_mul]
  ring

theorem thresholdRemainder (hc : c ≤ z/2) (hw : w ≤ z/4)
    (h : z ≤ c+w+t) : z/4 ≤ t := by linarith

theorem minimizeSupport (h : 2*l ≤ r*(r-1)) (hl : 0 < l) (hr : 0 ≤ r) :
    1 < r := by nlinarith

theorem zeroGap (d y : ℝ) : d*(1-1)*y^2 = 0 := by ring

theorem weightedGap (a b : ℝ) :
    (a-b)^2 = a^2+b^2-2*a*b := by ring

theorem rankOneDet (a b u v : ℝ) :
    (a+b)*(a*u^2+b*v^2)-(a*u+b*v)^2=a*b*(u-v)^2 := by ring

#print axioms splitPower
#print axioms signedMixture
#print axioms splitBranches
#print axioms interpolatePair
#print axioms twoArms
#print axioms twoWay
#print axioms twoWayBounds
#print axioms renormalizePeak
#print axioms calibrated
#print axioms retainedDyad
#print axioms lowerFraction
#print axioms mixtureShift
#print axioms weightedTruncation
#print axioms signFreedom
#print axioms slopeWindow
#print axioms finitePositiveRank
#print axioms peakGap
#print axioms temporalShape
#print axioms positiveProduct
#print axioms shortDecay
#print axioms fillMin
#print axioms priceUpper
#print axioms layerGap
#print axioms splitIntegral
#print axioms priceMoment
#print axioms priceVariance
#print axioms profileAverage
#print axioms removeNonempty
#print axioms unionTwo
#print axioms unionThree
#print axioms twoSigns
#print axioms recoverHalf
#print axioms varianceBySection
#print axioms headAtZero
#print axioms recoverEntire
#print axioms halfContrast
#print axioms halfFactor
#print axioms factorStrict
#print axioms finiteDiff
#print axioms finiteCos
#print axioms weightedTwo
#print axioms momentFirst
#print axioms shiftedSquare
#print axioms hankelShift
#print axioms hankelCoefficient
#print axioms hankelDirection
#print axioms thresholdRemainder
#print axioms minimizeSupport
#print axioms zeroGap
#print axioms weightedGap
#print axioms rankOneDet

end Profile292
