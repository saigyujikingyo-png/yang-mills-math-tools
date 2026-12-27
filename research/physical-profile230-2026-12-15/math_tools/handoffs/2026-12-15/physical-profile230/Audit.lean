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
namespace Profile230

/- No model of the Wilson integrals in this file. -/

open Finset
variable {ι κ : Type*}

/- In PRF2 the n² counts ordered choices even for equal readouts. -/
theorem cofactorRatio (n h q z w : ℝ) (hh : 0 < h) (hz : 0 < z)
    (he : q*(n^2*z) = h*w) : n^2*q/h=w/z := by
  field_simp
  linear_combination he

theorem rowRatio (n x y p q a b : ℝ) (hn : 0 < n)
    (hx : 0 < x) (hy : 0 < y) (hp : 0 < p) (ha : 0 < a) (hb : 0 < b) :
    (n^2*q/p)/((n*x/a)*(n*y/b)) = (q/(x*y))/(p/(a*b)) := by
  field_simp

theorem logAccounting (l u v w x y z : ℝ) :
    (w-u-v)-(z-x-y)=(2*l+w-z)-(l+u-x)-(l+v-y) := by ring

theorem eraseDifference (D E R : ℝ) (h : R+D=E) : R=E-D := by linarith

theorem restrictedBase (s h n k q : ℝ) :
    2*n+q-h=(2*k+q-(h-s))+2*(n-k)-s := by ring

theorem expectedRestriction (s a b h : ℝ) (hb : 0 ≤ b)
    (ha : a ≤ -s) (he : h ≤ -b+2*a-s) : h ≤ -3*s := by linarith

theorem positiveTransfer (w v d : ℝ) (h : v ≤ w) (hd : 0 ≤ d) :
    v*d ≤ w*d := mul_le_mul_of_nonneg_right h hd

theorem abelStep (w v d e : ℝ) (hw : v ≤ w) (hd : 0 ≤ d) :
    -w*d+v*(d-e) ≤ -v*e := by nlinarith [mul_nonneg (sub_nonneg.mpr hw) hd]

theorem abelPrefix (D w : ℕ → ℝ) (h0 : D 0 = 0)
    (hd : ∀ i, 0 ≤ D i) (hw : ∀ i, w (i+1) ≤ w i) (n : ℕ) :
    ∑ i ∈ range n, w i*(D i-D (i+1)) ≤ -w n*D n := by
  induction n with
  | zero => simp [h0]
  | succ n h =>
    rw [sum_range_succ]
    have h' := mul_le_mul_of_nonneg_right (hw n) (hd (n+1))
    linarith

theorem abelNonpos (D w : ℕ → ℝ) (h0 : D 0 = 0)
    (hd : ∀ i, 0 ≤ D i) (hw : ∀ i, w (i+1) ≤ w i)
    (n : ℕ) (hp : 0 ≤ w n) :
    ∑ i ∈ range n, w i*(D i-D (i+1)) ≤ 0 :=
  (abelPrefix D w h0 hd hw n).trans (mul_nonpos_of_nonpos_of_nonneg (neg_nonpos.mpr hp) (hd n))

theorem conditionalMix (s p f z : ℝ) (hp : 0 < p) (hz : 0 < z)
    (he : s=p*z) : s*(f/(p*z))=f := by
  rw [he]
  field_simp

theorem cancelRight (p z k h : ℝ) (hp : 0 < p) (hz : 0 < z) (hk : 0 < k) :
    (p*z)*(h/k/z)=p*h/k := by field_simp

theorem inverseBudget (n A s b : ℝ) (hn : 0 < n)
    (h : n*s*b ≤ (n-1)+A) : s*b ≤ 1+(A-1)/n := by
  field_simp
  linarith

theorem twoOrders (r x y d : ℝ) :
    (x+d)+(r-x+d)=(y+d)+(r-y+d) := by ring

theorem exposure (r x y d : ℝ) :
    (r-y+d)-(x+d)=r-x-y := by ring

theorem pairTail (r x d g : ℝ) (h : r+2*d ≤ g)
    (hx : 0 ≤ x+d) (hy : 0 ≤ r-x+d) :
    x+d ≤ g ∧ r-x+d ≤ g := by constructor <;> linarith

theorem errorTriangle (g u v : ℝ) (hu : |u| ≤ g) (hv : |v| ≤ g) :
    |u-v| ≤ 2*g := by
  apply (abs_sub u v).trans
  linarith

theorem weightedMiss (s t : ℝ) : 1-s+s*t=1-s*(1-t) := by ring

theorem signedParts (z : ℝ) : |z|=z+2*max (-z) 0 := by
  rcases le_total z 0 with h|h
  · rw [max_eq_left (neg_nonneg.mpr h), abs_of_nonpos h]; ring
  · rw [max_eq_right (neg_nonpos.mpr h), abs_of_nonneg h]; ring

theorem extraPart (a r z : ℝ) (hz : z ≤ r-a) (ha : 0 ≤ a) : z ≤ r := by linarith

theorem revealSuffix (l k a b : ℝ) (h : a ≤ b) :
    2*k-b ≤ 2*l-a+2*(k-l) := by linarith

theorem stepWindow (s : Finset ι) (w : ι → ℝ) (a b : ℝ)
    (h : ∀ i ∈ s, a ≤ w i+b) :
    (s.card:ℝ)*a ≤ ∑ i ∈ s, w i+(s.card:ℝ)*b := by
  have k := sum_le_sum h
  rw [sum_add_distrib] at k
  simpa using k

theorem vanishingPrice (x t a b : ℝ) (ht : 0 < t) (h : x*t ≤ a+b*t) :
    x ≤ a/t+b := by
  field_simp
  linarith

theorem priorError (s a r d : ℝ) (h : d ≤ -3*s+a)
    (h' : r ≤ d+2*(-s)) : r ≤ -5*s+a := by linarith

theorem indicatorDown {x y d v : ℝ} (h : |x-y| ≤ d) (g : v+d < x) : v<y := by
  have k := (abs_le.mp h).2
  linarith

theorem indicatorUp {x y d v : ℝ} (h : |x-y| ≤ d) (g : v < y) : v-d<x := by
  have k := (abs_le.mp h).1
  linarith

theorem threeScores (l a b h : ℝ) :
    (l+h-a)+(l+h-b)-(2*l+h)=h-a-b := by ring

theorem negativeToAbsolute (s : Finset ι) (x w : ι → ℝ) :
    (∑ i ∈ s, w i*|x i|)=(∑ i ∈ s, w i*x i)+
           2*∑ i ∈ s, w i*max (-x i) 0 := by
  rw [mul_sum, ← sum_add_distrib]
  apply sum_congr rfl
  intro i _
  rw [signedParts]
  ring

theorem rateLoss (d u v c x y z : ℝ)
    (hd : d = x+y-z) (hc : c = u+v-z) :
    d-c=(x-u)+(y-v) := by linarith

theorem splitLedger (r a b c e z : ℝ)
    (h : r-z=a+b+c) (hb : 0 ≤ b) (hc : 0 ≤ c) (he : r ≤ e) :
    a ≤ e-z := by linarith

theorem averageBound (s : Finset ι) (q w : ι → ℝ)
    (h : ∀ i ∈ s, q i ≤ w i) (a : ℝ) (ha : (∑ i ∈ s, w i) ≤ a) :
    ∑ i ∈ s, q i ≤ a := (sum_le_sum h).trans ha

theorem conditionProjection (a b c d h : ℝ)
    (hc : c ≤ a) (hd : d ≤ b) (he : a+b ≤ h) :
    c+d ≤ h := by linarith

theorem clipping4 (s c l z : ℝ) (hl : 0 < l)
    (h : l*(1-s) ≤ 4*c+z) : 1-s ≤ (4*c+z)/l := by
  apply (le_div_iff₀ hl).mpr
  linarith


/- Cost of the fractional triangle; no integrality assumption on n by n by n tables. -/
theorem fractionalTriangle (a b c h d : ℝ)
    (hc : c ≤ h) (hp : a+b ≤ h+d) :
    (a+b+c)/2 ≤ h+d/2 := by linarith

theorem chargeRows (s : Finset ι) (w a b : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i)
    (h : ∀ i ∈ s, a i ≤ b i) :
    ∑ i ∈ s, w i*a i ≤ ∑ i ∈ s, w i*b i :=
  sum_le_sum fun i h' => mul_le_mul_of_nonneg_left (h i h') (hw i h')

theorem fractionalSmall (a b c h x y z : ℝ) (hh : 0 ≤ h)
    (ha : a ≤ h) (hb : b ≤ h) (hc : c ≤ h)
    (hx : 0 ≤ x) (hy : 0 ≤ y) (hz : 0 ≤ z)
    (hsum : x+y+z ≤ 1) :
    x*a+y*b+z*c ≤ h := by
  nlinarith [mul_nonneg hx (sub_nonneg.mpr ha), mul_nonneg hy (sub_nonneg.mpr hb),
    mul_nonneg hz (sub_nonneg.mpr hc), mul_nonneg hh (sub_nonneg.mpr hsum)]

theorem fractionalLarge (a b c h x y z : ℝ)
    (ha : a ≤ h) (hb : b ≤ h) (hc : c ≤ h) (hd : a+b+c ≤ 2*h)
    (hx : y+z ≤ 1) (hy : z+x ≤ 1) (hz : x+y ≤ 1)
    (hsum : 1 ≤ x+y+z) :
    x*a+y*b+z*c ≤ h := by
  have H1 := mul_nonneg (sub_nonneg.mpr hx) (sub_nonneg.mpr ha)
  have H2 := mul_nonneg (sub_nonneg.mpr hy) (sub_nonneg.mpr hb)
  have H3 := mul_nonneg (sub_nonneg.mpr hz) (sub_nonneg.mpr hc)
  have H4 := mul_nonneg (sub_nonneg.mpr hsum) (sub_nonneg.mpr hd)
  linarith

theorem liftWeight (x y d h : ℝ) (hd : 0 ≤ d) (he : d ≤ 1)
    (hx : x ≤ h) (hy : y ≤ h) : d*x+(1-d)*y ≤ h := by
  nlinarith [mul_nonneg hd (sub_nonneg.mpr hx),
    mul_nonneg (sub_nonneg.mpr he) (sub_nonneg.mpr hy)]

theorem discardExtra (s z a n r : ℝ) (hn : 0 < n) (hz : 0 < z)
    (ha : a ≤ n*z^2) (hr : s-a/(n*z) ≤ r) : s-z ≤ r := by
  have h : a/(n*z) ≤ z := by
    rw [div_le_iff₀ (by positivity : 0 < n*z)]
    nlinarith
  linarith

theorem cancellation (h w f b c d z : ℝ) (hf : f ≤ b+d/2+2*z)
    (hb : b=h-c) : w-h+f ≤ w-c+d/2+2*z := by linarith

theorem badMass (z a b : ℝ) (h : a ≤ z) (g : b ≤ z) : a+b ≤ 2*z := by linarith

theorem scalingPrice (W h f : ℝ) : (W-h)-f=W-(h+f) := by ring

theorem shiftedWeights (l x r z : ℝ) :
    l*(x-1)+z*(3-x)+r -2*l=(3-x)*(z-l)+r := by ring

theorem offsetError (x y e : ℝ) (hx : |x| ≤ e) (hy : |y| ≤ e) :
    |x-y| ≤ e+e :=
  (abs_sub x y).trans (add_le_add hx hy)

theorem nonzeroBalance (a b c : ℝ) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) :
    0 < a*b*c := by positivity

theorem slotBounds (x y z u : ℝ) (hx : x ≤ u) (hy : y ≤ u) (hz : z ≤ u) :
    x+y+z+u ≤ 4*u := by linarith

theorem correctionBudget (a b t : ℝ) (h : t ≤ a) (g : t ≤ b) :
    max (a-b) 0 ≤ a-t := max_le (by linarith) (by linarith)

theorem scaleRounds (v w d : ℝ) (hd : 0 ≤ d) (h : d ≤ v+2*w) :
    2*d^2/5 ≤ 2*v^2+2*w^2 := by
  nlinarith [sq_nonneg (2*v-w),mul_nonneg (sub_nonneg.mpr h)
    (show 0 ≤ v+2*w+d by linarith)]

theorem stopBound (x n d : ℝ) (h : x < n*(2*d^2/5)) : x-n*(2*d^2/5) < 0 := by
  linarith

theorem missingMass (x y d : ℝ) (hx : x ≤ d) (hy : y ≤ d) :
    x+y ≤ 2*d := by linarith

theorem angleNumerator (x y : ℝ) :
    (x+y)*(1+x*y) = x + y + x^2*y + x*y^2 := by ring

theorem summedCosts (x y z : ℝ) :
    (x+y)*(x+z) = x^2+x*y+x*z+y*z := by ring

theorem lossPair (x y z t : ℝ) :
    (x-t)+(y-t)-(z-2*t)=x+y-z := by ring

theorem simultaneousCurve (m a b c x y z : ℝ)
    (ha : |a-x| ≤ m) (hb : |b-y| ≤ m) (hc : |c-z| ≤ m) :
    |a+b-c-(x+y-z)| ≤ 3*m := by
  rw [abs_le] at ha hb hc ⊢
  constructor <;> linarith

theorem minStability (m a b c d : ℝ) (hu : |a-c| ≤ m) (hv : |b-d| ≤ m) :
    |min a b-min c d| ≤ m := by
  rw [abs_le] at hu hv ⊢
  constructor
  · have h : min c d - m ≤ min a b :=
      le_min (by linarith [min_le_left c d]) (by linarith [min_le_right c d])
    linarith
  · have h : min a b - m ≤ min c d :=
      le_min (by linarith [min_le_left a b]) (by linarith [min_le_right a b])
    linarith

theorem minSaturate (a b l : ℝ) (h : a ≤ b) : min a (min b l)=min a l := by
  rw [← min_assoc, min_eq_left h]

theorem profileEnd (a b c l r : ℝ) (ha : r ≤ l+a) (hb : r ≤ l+b)
    (hc : r ≤ l+c) (hl : r ≤ 2*l) :
    min (2*l) (min r (l+min a (min b c)))=r := by
  have h : r-l ≤ min a (min b c) := le_min (by linarith) (le_min (by linarith) (by linarith))
  rw [min_eq_left (by linarith : r ≤ l+min a (min b c)), min_eq_right hl]

#print axioms cofactorRatio
#print axioms rowRatio
#print axioms logAccounting
#print axioms eraseDifference
#print axioms restrictedBase
#print axioms expectedRestriction
#print axioms positiveTransfer
#print axioms abelStep
#print axioms abelPrefix
#print axioms abelNonpos
#print axioms conditionalMix
#print axioms cancelRight
#print axioms inverseBudget
#print axioms twoOrders
#print axioms exposure
#print axioms pairTail
#print axioms errorTriangle
#print axioms weightedMiss
#print axioms signedParts
#print axioms extraPart
#print axioms revealSuffix
#print axioms stepWindow
#print axioms vanishingPrice
#print axioms priorError
#print axioms indicatorDown
#print axioms indicatorUp
#print axioms threeScores
#print axioms negativeToAbsolute
#print axioms rateLoss
#print axioms splitLedger
#print axioms averageBound
#print axioms conditionProjection
#print axioms clipping4
#print axioms fractionalTriangle
#print axioms chargeRows
#print axioms fractionalSmall
#print axioms fractionalLarge
#print axioms liftWeight
#print axioms discardExtra
#print axioms cancellation
#print axioms badMass
#print axioms scalingPrice
#print axioms shiftedWeights
#print axioms offsetError
#print axioms nonzeroBalance
#print axioms slotBounds
#print axioms correctionBudget
#print axioms scaleRounds
#print axioms stopBound
#print axioms missingMass
#print axioms angleNumerator
#print axioms summedCosts
#print axioms lossPair
#print axioms simultaneousCurve
#print axioms minStability
#print axioms minSaturate
#print axioms profileEnd

end Profile230
