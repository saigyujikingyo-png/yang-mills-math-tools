import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/- XS. Algebraic checks. The positive transfer, conditional measures and
   asymptotic inputs are analytic arguments in README.md. -/

noncomputable section
namespace Sections179

-- XS6–10. The polynomial, including the boundary exponents.
theorem filterRange (x : ℝ) (hx : 0 ≤ x) (hx' : x ≤ 1) (n : ℕ) :
    0 ≤ 1 - (1-x)^n ∧ 1 - (1-x)^n ≤ 1 := by
  have a : 0 ≤ 1-x := by linarith
  have b : 1-x ≤ 1 := by linarith
  constructor
  · exact sub_nonneg.mpr (pow_le_one₀ a b)
  · linarith [pow_nonneg a n]

theorem filterLinear (x : ℝ) (hx : 0 ≤ x) (hx' : x ≤ 1) (n : ℕ) :
    1-(1-x)^n ≤ (n:ℝ)*x := by
  induction n with
  | zero => simp
  | succ n ih =>
    have h := mul_le_mul_of_nonneg_right (pow_le_one₀
      (show 0 ≤ 1-x by linarith) (show 1-x ≤ 1 by linarith) (n := n)) hx
    rw [pow_succ, Nat.cast_succ]
    linarith

theorem profilePoint (x y C p : ℝ) (h : p*(x+y)^2 ≤ C) :
    p*(x^2-y^2)^2 ≤ C*(x-y)^2 := by
  linarith [mul_le_mul_of_nonneg_right h (sq_nonneg (x-y))]

theorem densityBound (x y : ℝ) (hx : x^2 ≤ 2) (hy : y^2 ≤ 2) :
    (x+y)^2 ≤ 8 := by linarith [sq_nonneg (x-y)]

theorem tailBill (head tail T r U x : ℝ)
    (hr : 0 ≤ r) (h : T ≤ head + r*tail) (ht : tail ≤ U+x) :
    T ≤ head + r*U+r*x := by linarith [mul_le_mul_of_nonneg_left ht hr]

-- XS13. The two ends use the same anchor. No choice of commutativity
-- for the conditional operators is built into the next two lemmas.
theorem anchorCancel (a b : Bool) : xor a (xor a b) = b := by
  cases a <;> cases b <;> rfl

theorem anchorTranslate (a b t : Bool) :
    xor (xor a t) (xor b t) = xor a b := by
  cases a <;> cases b <;> cases t <;> rfl

theorem movePower {R : Type*} [Monoid R] (x y a : R) (h : x*a=a*y)
    (n : ℕ) : x^n*a = a*y^n := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [pow_succ, pow_succ, mul_assoc, h, ← mul_assoc, ih, mul_assoc]

theorem moveFilter {R : Type*} [Ring R] (x y a : R) (h : x*a=a*y)
    (n : ℕ) : (1-(1-x)^n)*a=a*(1-(1-y)^n) := by
  have hm : (1-x)*a=a*(1-y) := by rw [sub_mul, mul_sub, one_mul, mul_one, h]
  rw [sub_mul, mul_sub, one_mul, mul_one, movePower _ _ _ hm]

-- XS23. For the application take a = T*, b = T, p = P and s = sqrt Q.
-- In the rectangular case extend each map by zero on the other summand.
theorem calibratedFactor {R : Type*} [Ring R] (a b p s : R) (h : b*a=s*s)
    (n : ℕ) :
    a*b*(1-(1-a*p*b)^n)*(a*b) = a*(s*(1-(1-s*p*s)^n)*s)*b := by
  have h₁ : (s*s*p)*b=b*(a*p*b) := by rw [← h]; simp only [mul_assoc]
  have h₂ : (s*s*p)*s=s*(s*p*s) := by simp only [mul_assoc]
  calc
    _ = a*((b*(1-(1-a*p*b)^n))*a)*b := by simp only [mul_assoc]
    _ = a*(((1-(1-s*s*p)^n)*b)*a)*b := by rw [← moveFilter _ _ _ h₁]
    _ = a*(((1-(1-s*s*p)^n)*s)*s)*b := by
      rw [mul_assoc (1-(1-s*s*p)^n) b a, h, ← mul_assoc (1-(1-s*s*p)^n) s s]
    _ = _ := by rw [moveFilter _ _ _ h₂]

theorem missedCalibration : (2:ℝ)-1/4=7/4 ∧ 1<(2:ℝ)-1/4 := by norm_num

-- XS22–30. Positive-part correction and nonuniform diagonal weights.
theorem rayleighBound (d e x : ℝ) (h : d+e+2*x ≤ 2)
    (k : 0 ≤ d+e-2*x) : x ≤ 1/2 := by linarith

theorem offDiagonal (h x : ℝ) (hh : 0 ≤ h) (hx : x ≤ 1/2) :
    h*x-h/2 ≤ 0 := by linarith [mul_le_mul_of_nonneg_left hx hh]

theorem diagCancel (x h : ℝ) :
    x*h-h/2+h/2=x*h := by ring

theorem rootLoss (a b : ℝ) (ha : 0 ≤ a) (hle : a ≤ b) :
    1-a*b ≤ 1-a^2 := by linarith [mul_le_mul_of_nonneg_left hle ha]

theorem rowCut (x y t : ℝ) (hx : 1/2 ≤ x) (hy : 1/2 ≤ y)
    (ht : x*y/2 < t) : 1/8 < t := by
  linarith [mul_le_mul hx hy (by norm_num : (0:ℝ) ≤ 1/2) (by linarith : 0 ≤ x)]

theorem rowSquares (x : ℝ) (h : 1/4 < x) : 1/16 < x^2 := by
  linarith [mul_pos (show 0 < x-1/4 by linarith) (show 0 < x+1/4 by linarith)]

theorem sparseCount (n : ℝ) (h : n*(1/16) ≤ 1) : n ≤ 16 := by linarith

theorem guessConversion (loss err : ℝ) (h : 1-loss ≥ 1-2*err) :
    loss ≤ 2*err := by linarith

theorem collisionDiff (p q : ℝ) : p^2-q^2=(p-q)*(p+q) := by ring

theorem harmonicOff (p q w : ℝ) (h : w^2 ≤ (p-w)*(q-w)) :
    w*(p+q) ≤ p*q := by linarith

theorem samePrior (p w : ℝ) (hp : 0 < p) (h : w^2 ≤ (p-w)^2) :
    w ≤ p/2 := by
  apply le_of_mul_le_mul_right _ hp
  linarith

theorem degreeCap (d l p : ℝ) (hp : 0 < p)
    (h : d*l*p/2 ≤ p) : d*l ≤ 2 := by
  apply le_of_mul_le_mul_right _ hp
  linarith

theorem doubleton (l : ℝ) (h : l < 1/2) : 1/2 < 1-l := by linarith

theorem erasureWindow :
    (1:ℝ)-(9/10)^13 < 3/4 ∧ (3:ℝ)/4 < 1-(9/10)^14 := by norm_num

theorem erasureScore (a b : ℝ) :
    b+(1-b)*(1-a)=1-(1-b)*a := by ring

theorem conditionalTV (v e d : ℝ) (h : v ≤ e+d) (hd : d ≤ e) :
    v ≤ 2*e := by linarith

theorem arrowCount (n e : ℝ) :
    e+(2*n+2)*(2*e)=(4*n+5)*e := by ring

theorem weightSum (r k : ℝ) : 4*(r*k/2)+5*(k-1) ≤ (2*r+5)*k := by linarith

-- XS35–42. Squaring affinity before comparing two different labels.
theorem affinitySame (a : ℝ) : 1-a^2 ≤ 2*(1-a) := by
  linarith [sq_nonneg (1-a)]

theorem affinitySplit (x y : ℝ) : (x+y)^2 ≤ 2*(x^2+y^2) := by
  linarith [sq_nonneg (x-y)]

theorem affinityOther (x y p q : ℝ) (hx : x^2 ≤ 1-p) (hy : y^2 ≤ 1-q) :
    (x+y)^2 ≤ 2*(1-p+ (1-q)) := by
  linarith [affinitySplit x y]

theorem tensorCost (a t : ℝ) (ht : 1-a ≤ t) : 2*(1-a^2) ≤ 4*t := by
  linarith [affinitySame a]

theorem labelMistake (a b : ℝ) (h : a ≤ b) :
    1/2 ≤ (1-a)^2+b^2 := by
  linarith [sq_nonneg (b+a-1), sq_nonneg (b-a)]

theorem twoEdges (d x y z : ℝ) (h : d ≤ (x+y+z)^2) :
    d ≤ 3*(x^2+y^2+z^2) := by
  linarith [sq_nonneg (x-y), sq_nonneg (y-z), sq_nonneg (z-x)]

theorem varianceProjection (a b c : ℝ) (h : b=a-c) : a-b=c := by linarith

-- XS44–60. A column can contribute a signed covariance. Orthogonality
-- bounds its absolute sum even if the number of columns grows.
theorem centeredProduct (x y u v : ℝ) :
    (x-u)*(y-v)=x*y-x*v-u*y+u*v := by ring

theorem splitCov (a b c : ℝ) : (a-b)+(b-c)=a-c := by ring

theorem telescopeCov (a : ℕ → ℝ) (n : ℕ) :
    ∑ i ∈ Finset.range n, (a (i+1)-a i) = a n - a 0 := by
  induction n with
  | zero => simp
  | succ n ih => rw [Finset.sum_range_succ, ih]; ring

theorem halfBessel (u v : ℝ) : 2*(u*v) ≤ u^2+v^2 := by
  linarith [sq_nonneg (u-v)]

theorem absoluteBill (x a b : ℝ) (h : 2*x ≤ a+b) (ha : a ≤ 1)
    (hb : b ≤ 1) : x ≤ 1 := by linarith

theorem signedDifference (x y a b : ℝ) :
    x*y-a*b=(x-a)*y+a*(y-b) := by ring

theorem signedMinimum (x y a e : ℝ) (h : y ≤ a) (he : x-y ≤ e)
    (he' : 0 ≤ e) : x ≤ min x a+e := by
  rcases le_total x a with h'|h'
  · rw [min_eq_left h']; linarith
  · rw [min_eq_right h']; linarith

theorem powerDeficit (s : ℝ) (hs : 0 ≤ s) (hs' : s ≤ 1) (n : ℕ) :
    1-s^n ≤ (n:ℝ)*(1-s) := by
  have h := filterLinear (1-s) (by linarith) (by linarith) n
  rw [sub_sub_cancel] at h
  exact h

theorem budgetColumn (d e n N : ℝ) (he : 0 ≤ e)
    (h : d ≤ n*e) (hn : n ≤ N) : d ≤ N*e := by
  exact h.trans (mul_le_mul_of_nonneg_right hn he)

theorem budgetAll (N : ℝ) (s : Finset ℕ) (v z e t : ℕ → ℝ)
    (he : ∀ i ∈ s, 0 ≤ e i) (ht : ∀ i ∈ s, t i ≤ N)
    (hv : ∀ i ∈ s, v i-z i ≤ t i*e i) :
    (∑ i ∈ s, v i) - ∑ i ∈ s, z i ≤ N * ∑ i ∈ s, e i := by
  rw [← Finset.sum_sub_distrib, Finset.mul_sum]
  exact Finset.sum_le_sum fun i hi => budgetColumn _ _ _ _ (he i hi) (hv i hi) (ht i hi)

theorem biasCylinder (t a b : ℝ) (ht : 0 ≤ t) (ha : 0 ≤ a)
    (hb : 0 ≤ b) : 0 ≤ t*(a+b) := mul_nonneg ht (add_nonneg ha hb)

theorem convexAverage (x y t : ℝ) (ht : 0 ≤ t) (hs : t ≤ 1) :
    (t*x+(1-t)*y)^2 ≤ t*x^2+(1-t)*y^2 := by
  linarith [mul_nonneg (mul_nonneg ht (show 0 ≤ 1-t by linarith)) (sq_nonneg (x-y))]

theorem totalBill (D E b c e f : ℝ) (h : D-E ≤ b+e) (k : E ≤ c+f) :
    D ≤ b+c+e+f := by linarith

theorem reverseBudget (d s e g : ℝ) (h : 1/4+g ≤ d) (k : d ≤ s+e) :
    1/4+g-e ≤ s := by linarith

theorem exclusion (r t d g : ℝ) (h : r ≤ 3/4-g) (k : t ≤ r+d)
    (hs : 3/4 ≤ t) : g ≤ d := by linarith

theorem rarePair (p : ℝ) : 1-(p^2+(1-p)^2)=2*p*(1-p) := by ring

theorem rareUpper (p t : ℝ) (hp : 0 ≤ p) (ht : 0 ≤ t) (hu : t ≤ 1) :
    2*p*(1-p)*t ≤ 2*p := by
  linarith [mul_nonneg (sq_nonneg p) ht, mul_le_mul_of_nonneg_left hu hp]

theorem localEnergy (a b t : ℝ) :
    t*a^2+(1-t)*b^2 - (t*a+(1-t)*b)^2 = t*(1-t)*(a-b)^2 := by ring

-- The model controls use only their indicated algebraic consequences.
theorem strictMagnetic (s t : ℝ) (h : s ≠ t) : 4*s*t < (s+t)^2 := by
  linarith [sq_pos_of_ne_zero (sub_ne_zero.mpr h)]

theorem shapeRatio : ((2:ℝ)^2/3)^3=64/27 := by norm_num

theorem twoLoop : (2:ℝ)-40*(1/20)=0 := by norm_num

theorem twoRootTrace (p q s t : ℝ) :
    (p*s+q*t)*(p*s^3+q*t^3)-(p*s^2+q*t^2)^2=p*q*s*t*(s-t)^2 := by ring

theorem ultraviolet : (8:ℝ)*(1/2)=4 := by norm_num

theorem tiltedSlope (x y a b : ℝ) :
    (-2*(a*x^2+b*y^2))*(a+b)+2*(a*x+b*y)^2=-2*a*b*(x-y)^2 := by ring

-- XS79. Weighted endpoint identity, without symmetry of the coupling.
theorem weightedDifference (S : Finset ℕ) (p f : ℕ → ℝ) (w : ℕ → ℕ → ℝ)
    (row : ∀ i ∈ S, ∑ j ∈ S, w i j = p i)
    (col : ∀ i ∈ S, ∑ j ∈ S, w j i = p i) :
    (∑ i ∈ S, ∑ j ∈ S, w i j * (f i - f j)^2) =
    2*((∑ i ∈ S, p i * (f i)^2) - ∑ i ∈ S, ∑ j ∈ S, w i j*f i*f j) := by
  have lhs : (∑ i ∈ S, ∑ j ∈ S, w i j * (f i)^2) =
      ∑ i ∈ S, p i*(f i)^2 := by
    apply Finset.sum_congr rfl
    intro i hi
    rw [← Finset.sum_mul, row i hi]
  have rhs : (∑ i ∈ S, ∑ j ∈ S, w i j * (f j)^2) =
      ∑ i ∈ S, p i*(f i)^2 := by
    rw [Finset.sum_comm]
    apply Finset.sum_congr rfl
    intro i hi
    rw [← Finset.sum_mul, col i hi]
  have step (i j : ℕ) :
      w i j * (f i - f j)^2 =
      w i j*(f i)^2 + w i j*(f j)^2 - 2*(w i j*f i*f j) := by ring
  simp_rw [step, Finset.sum_sub_distrib, Finset.sum_add_distrib, ← Finset.mul_sum]
  rw [lhs, rhs]
  ring

theorem rowMask (p d b : ℝ) (hp : 0 ≤ p) (hd : d ≤ b) :
    p*d ≤ p*b := mul_le_mul_of_nonneg_left hd hp

theorem badPair (x y : ℝ) : (x-y)^2 ≤ 2*(x^2+y^2) := by
  linarith [sq_nonneg (x+y)]

theorem mixedFilter (x q : ℝ) (n : ℕ) (hx : 0 ≤ x) (hX : x ≤ 1)
    (hq : 0 ≤ q) (hQ : q ≤ 1) :
    1-(1-x)^n ≤ q+(n:ℝ)*((1-q)*x) := by
  have a := mul_le_mul_of_nonneg_left (filterRange x hx hX n).2 hq
  have b := mul_le_mul_of_nonneg_left (filterLinear x hx hX n)
    (show 0 ≤ 1-q by linarith)
  linarith

theorem mixedTrace (S : Finset ℕ) (x q : ℕ → ℝ) (n : ℕ)
    (hx : ∀ i ∈ S, 0 ≤ x i ∧ x i ≤ 1)
    (hq : ∀ i ∈ S, 0 ≤ q i ∧ q i ≤ 1) :
    (∑ i ∈ S, (1-(1-x i)^n)) ≤
    (∑ i ∈ S, q i) + (n:ℝ)*∑ i ∈ S, (1-q i)*x i := by
  rw [Finset.mul_sum, ← Finset.sum_add_distrib]
  exact Finset.sum_le_sum fun i hi =>
    mixedFilter _ _ _ (hx i hi).1 (hx i hi).2 (hq i hi).1 (hq i hi).2

theorem thresholdTail (N d U t : ℝ) (ht : 0 < t) (h : N*t ≤ U) :
    max 0 (N-d) ≤ max 0 (U/t-d) := by
  exact max_le_max (le_refl 0) (sub_le_sub_right ((le_div_iff₀ ht).mpr h) d)

theorem roundingBudget (a d t : ℝ) (ht : 0 < 1-t) (h : a*(1-t) ≤ d) :
    a ≤ d/(1-t) := (le_div_iff₀ ht).mpr h

theorem complementOrder : (1:ℝ)-(1-1/2)^3=7/8 ∧ (3:ℝ)/4 < 7/8 := by norm_num

-- XS86–92. One-sided normalization and deterministic finite integration.
theorem relativeSensitivity (x y u v b h c : ℝ)
    (hx : 0 < x) (hy : x ≤ y)
    (hu : u = h-x*b/2) (hv : h-y*b/2 ≤ v) (hb : 0 ≤ u) (hc : h ≤ c) :
    (u-v)*x ≤ (y-x)*c := by
  have he : x*b/2 ≤ c := by linarith
  have hf : u-v ≤ (y-x)*b/2 := by linarith
  linarith [mul_le_mul_of_nonneg_left he (sub_nonneg.mpr hy),
    mul_le_mul_of_nonneg_right hf hx.le]

theorem halfWitness (s x b e : ℝ) (hs : 1/2 ≤ s) (h : s-e ≤ x*b) :
    1-2*e ≤ 2*x*b := by linarith

theorem pairRescale : (1:ℝ)-(2-1)/2=1/2 ∧ (1:ℝ)-(1-1)/2=1 := by norm_num

theorem fourLinks (a b c d h : ℝ) (ha : a ≤ h) (hb : b ≤ h)
    (hc : c ≤ h) (hd : d ≤ h) : a+b+c+d ≤ 4*h := by linarith

theorem cellCount (n : ℝ) : 4*(6*n^4)=24*n^4 := by ring

theorem wallCharge (a : ℝ) : a+2*a+a=4*a := by ring

theorem columnCharge (n a : ℝ) :
    4*a + ((2*n+1)*a+2*a+a)=(2*n+8)*a := by ring

theorem returnCharge (a : ℝ) : (2*1+1)*a+2*a+a=6*a := by ring

end Sections179

#print axioms Sections179.filterRange
#print axioms Sections179.filterLinear
#print axioms Sections179.profilePoint
#print axioms Sections179.densityBound
#print axioms Sections179.tailBill
#print axioms Sections179.anchorCancel
#print axioms Sections179.anchorTranslate
#print axioms Sections179.movePower
#print axioms Sections179.moveFilter
#print axioms Sections179.calibratedFactor
#print axioms Sections179.missedCalibration
#print axioms Sections179.rayleighBound
#print axioms Sections179.offDiagonal
#print axioms Sections179.diagCancel
#print axioms Sections179.rootLoss
#print axioms Sections179.rowCut
#print axioms Sections179.rowSquares
#print axioms Sections179.sparseCount
#print axioms Sections179.guessConversion
#print axioms Sections179.collisionDiff
#print axioms Sections179.harmonicOff
#print axioms Sections179.samePrior
#print axioms Sections179.degreeCap
#print axioms Sections179.doubleton
#print axioms Sections179.erasureWindow
#print axioms Sections179.erasureScore
#print axioms Sections179.conditionalTV
#print axioms Sections179.arrowCount
#print axioms Sections179.weightSum
#print axioms Sections179.affinitySame
#print axioms Sections179.affinitySplit
#print axioms Sections179.affinityOther
#print axioms Sections179.tensorCost
#print axioms Sections179.labelMistake
#print axioms Sections179.twoEdges
#print axioms Sections179.varianceProjection
#print axioms Sections179.centeredProduct
#print axioms Sections179.splitCov
#print axioms Sections179.telescopeCov
#print axioms Sections179.halfBessel
#print axioms Sections179.absoluteBill
#print axioms Sections179.signedDifference
#print axioms Sections179.signedMinimum
#print axioms Sections179.powerDeficit
#print axioms Sections179.budgetColumn
#print axioms Sections179.budgetAll
#print axioms Sections179.biasCylinder
#print axioms Sections179.convexAverage
#print axioms Sections179.totalBill
#print axioms Sections179.reverseBudget
#print axioms Sections179.exclusion
#print axioms Sections179.rarePair
#print axioms Sections179.rareUpper
#print axioms Sections179.localEnergy
#print axioms Sections179.strictMagnetic
#print axioms Sections179.shapeRatio
#print axioms Sections179.twoLoop
#print axioms Sections179.twoRootTrace
#print axioms Sections179.ultraviolet
#print axioms Sections179.tiltedSlope
#print axioms Sections179.weightedDifference
#print axioms Sections179.rowMask
#print axioms Sections179.badPair
#print axioms Sections179.mixedFilter
#print axioms Sections179.mixedTrace
#print axioms Sections179.thresholdTail
#print axioms Sections179.roundingBudget
#print axioms Sections179.complementOrder
#print axioms Sections179.relativeSensitivity
#print axioms Sections179.halfWitness
#print axioms Sections179.pairRescale
#print axioms Sections179.fourLinks
#print axioms Sections179.cellCount
#print axioms Sections179.wallCharge
#print axioms Sections179.columnCharge
#print axioms Sections179.returnCharge
