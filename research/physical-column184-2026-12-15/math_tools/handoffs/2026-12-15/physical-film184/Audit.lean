import Mathlib.Tactic.Abel
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity
import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.Group.Basic

/- Finite audit of FI1–100. Continuous results are in README.md. -/
noncomputable section
namespace Film184

-- FI10–22. The order of quaternion factors in the comparison of two gauges.
theorem gaugeDifference {R : Type} [Ring R] (p q a b : R)
    (h : b*q=p*a) :
    p-q = (b-a)+(b-1)*(q-1)-(p-1)*(a-1) := by
  rw [mul_sub, sub_mul, h, one_mul, mul_one, sub_mul, mul_sub, one_mul, mul_one]
  abel

theorem relativeRotation {G : Type} [Group G] (x y u v c : G) :
    (x*c*y⁻¹)*(y*v⁻¹)=(x*u⁻¹)*(u*c*v⁻¹) := by
  simp [mul_assoc]

theorem reductionReal (a b c d : ℝ) (h : a^2+b^2+c^2+d^2=1) :
    a-1 = -((a-1)^2+b^2+c^2+d^2)/2 := by linarith

theorem crossSkew (x y z a b c : ℝ) :
    x*(y*c-z*b)+y*(z*a-x*c)+z*(x*b-y*a)=0 := by ring

theorem spinReal (x y z a b c : ℝ) :
    (y*c-z*b)^2+(z*a-x*c)^2+(x*b-y*a)^2 =
      (x^2+y^2+z^2)*(a^2+b^2+c^2)-(x*a+y*b+z*c)^2 := by ring

theorem projectedInjection (u f e : ℝ) (hu : 0 ≤ u) (he : e ≤ 1/2)
    (hf : (1-e)*u ≤ f) (hz : f=0) : u=0 := by
  nlinarith

theorem missingTrace (loss e k n m : ℝ) (h : loss ≤ e+k+n*m)
    (hk : k ≤ e) : loss ≤ 2*e+n*m := by linarith

theorem quarticAbsorb (b c x : ℝ) :
    4*b*c*x^2 ≤ b^2*x^4+4*c^2 := by
  linarith [sq_nonneg (b*x^2-2*c)]

theorem densityLoss (s m k p q : ℝ)
    (hs : s ≤ m+k+p) (hk : k ≤ q) (hp : p+q ≤ 0) : s ≤ m := by
  linarith

theorem logDetResidual (e r n k : ℝ)
    (h : e ≤ r + n + k) (hk : k ≤ r) : e ≤ 2*r+n := by linarith

theorem capMonotone (a b t : ℝ) :
    (min a t-min b t)^2 ≤ (a-b)*(min a t-min b t) := by
  rcases le_total a t with h | h <;> rcases le_total b t with k | k
  · rw [min_eq_left h, min_eq_left k, sq]
  · rw [min_eq_left h, min_eq_right k]
    nlinarith [mul_nonneg (sub_nonneg.mpr h) (sub_nonneg.mpr k)]
  · rw [min_eq_right h, min_eq_left k]
    nlinarith [mul_nonneg (sub_nonneg.mpr h) (sub_nonneg.mpr k)]
  · rw [min_eq_right h, min_eq_right k]
    ring_nf
    exact le_rfl

theorem tailCutoff (s t a : ℝ) (hs : 0 ≤ s) (ht : s ≤ t) (ha : a ≤ s) :
    s*a ≤ t*s := by nlinarith

theorem dyadicCost (u v : ℝ) (hu : 0 < u) (hv : u ≤ v) :
    u^4 ≤ v^4 := by
  have z : u^2 ≤ v^2 := by nlinarith
  nlinarith [mul_nonneg (sub_nonneg.mpr z) (show 0 ≤ v^2+u^2 by positivity)]

-- FI24–53. Signed terms and discrete integration by parts.
theorem noiseCancellation (n z t u : ℝ) (h : t ≤ 3*n+u) :
    (z-3*n/2)+t/2-z ≤ u/2 := by linarith

theorem noiseEven (a b c d : ℝ) :
    ((a+b+c+d)+(a-b+c-d))/2=a+c := by ring

theorem radialLoss (x c s : ℝ) (h : c^2+s^2=1) (k : x=2*(1-c)) :
    (c-1)^2=x^2/4 ∧ s^2=x-x^2/4 := by
  rw [k]
  constructor <;> linarith

theorem sumByParts (u v w : ℝ) :
    (v-u)*w = v*w-u*w := by ring

theorem productShift (a b c d : ℝ) :
    a*b-c*d=(a-c)*b+c*(b-d) := by ring

theorem cubicAbsorption (x y : ℝ) :
    x*y ≤ x^2/8 + 2*y^2 := by linarith [sq_nonneg (x-4*y)]

theorem hodgeSquare (a b c d : ℝ) :
    (a-b)^2+(c+d)^2=a^2+b^2+c^2+d^2+2*(c*d-a*b) := by ring

theorem hodgeCancellation {ι : Type} (s : Finset ι) (a b c d : ι → ℝ)
    (h : ∑ i ∈ s, c i*d i=∑ i ∈ s, a i*b i) :
    (∑ i ∈ s, ((a i-b i)^2+(c i+d i)^2)) =
    ∑ i ∈ s, (a i^2+b i^2+c i^2+d i^2) := by
  simp_rw [hodgeSquare]
  rw [Finset.sum_add_distrib, ← Finset.mul_sum, Finset.sum_sub_distrib, h]
  ring

theorem positiveHessian (k a b c g : ℝ) (hb : 0 ≤ b)
    (hk : c ≤ 4*k) (hg : a+b- a/2-c*b+4*k*b ≤ g) :
    a/2+b ≤ g := by
  nlinarith

theorem symmetryWeight (x y h : ℝ) :
    (x*h+y*h)/2-h=(x+y-2)*h/2 := by ring

theorem localNorm (m x y z : ℝ)
    (h : y ≤ m*x) (k : x-y ≤ z) (hm : m ≤ 1/2) (hx : 0 ≤ x) :
    x/2 ≤ z := by nlinarith

theorem scalarSwap (a b c d e f g h : ℝ) :
    (a+b+c+d)-(e+f+g+h)=(a-e)+(b-f)+(c-g)+(d-h) := by ring

theorem linearResidual (q g a l : ℝ) (h : a = -g-l*q) :
    g+a = -l*q := by linarith

theorem rotationResidual (x y a b w : ℝ)
    (h : a+b=w) : x*a+y*b = x*w+(y-x)*b := by
  rw [← h]
  ring

theorem tailFourth (x t : ℝ) (ht : 0 ≤ t) (h : t ≤ x) :
    t^4 ≤ x^4 := by
  have z : t^2 ≤ x^2 := by nlinarith
  nlinarith [mul_nonneg (sub_nonneg.mpr z) (show 0 ≤ x^2+t^2 by positivity)]

theorem reverseJensen (a z b : ℝ) (h : a ≤ z) (k : z ≤ b) (p : 0 ≤ b) :
    max a 0 ≤ b := max_le (h.trans k) p

-- FI55–69. Words and the relative point gauge.
theorem fixedPrefix {G : Type} [Group G] (t p x : G) :
    (t*p)*x*(t*(p*x))⁻¹=1 := by simp [mul_assoc]

theorem terminalEdge {G : Type} [Group G] (t u p x : G) :
    (t*p)*x*u⁻¹=t*(p*x)*u⁻¹ := by simp [mul_assoc]

theorem solvedWord {G : Type} [Group G] (a h b : G) :
    a*(a⁻¹*h*b⁻¹)*b=h := by simp [mul_assoc]

theorem inverseWord {G : Type} [Group G] (a h b : G) :
    a*((a⁻¹*h*b⁻¹)⁻¹)⁻¹*b=h := by simp [mul_assoc]

theorem commonChart {G : Type} [Group G] (t v u p : G) :
    (t*u⁻¹*p*v⁻¹)*v*u=t*(u⁻¹*p*u) := by simp [mul_assoc]

theorem diagonalWord {G : Type} [Group G] (x y a b : G) :
    x*a*b*y⁻¹=(x*a*x⁻¹)*(x*b*y⁻¹) := by simp [mul_assoc]

theorem fourthLoss (u v : ℝ) :
    2*u^2*v^2 ≤ u^4+v^4 := by linarith [sq_nonneg (u^2-v^2)]

theorem coordinateBudget (d b : ℝ) (hd : 0 ≤ d)
    (h : d^2 ≤ b) : d^3 ≤ d*b := by nlinarith [mul_le_mul_of_nonneg_left h hd]

theorem meshCost (d h : ℝ) (hd : 0 < d) (hh : 0 < h) (h₁ : h^2 ≤ d^3) :
    h/d^3 ≤ 1/h := by
  rw [div_le_div_iff₀ (by positivity) hh]
  nlinarith

theorem sparseMesh (d b : ℝ) (hd : 0 < d) (h : b ≤ d^2) :
    b/d^3 ≤ 1/d := by
  rw [div_le_div_iff₀ (by positivity) hd]
  nlinarith [mul_le_mul_of_nonneg_right h hd.le]

-- FI70–89. Products of positive kernels and the dyadic trace padding.
theorem localCommon (a b x y : ℝ) :
    min (a*b) (x*y) = min (x*y) (a*b) := min_comm _ _

theorem firstHit (p m v w : ℝ) :
    (p-m)*v+m*w=p*v+m*(w-v) := by ring

theorem firstHitSum (a b x y m : ℝ) :
    (a-m)*x+(b-m)*y+m*(x+y)=a*x+b*y := by ring

theorem underApprox (p q r : ℝ) (hp : r ≤ p) (hq : r ≤ q) :
    r ≤ min p q := le_min hp hq

theorem replaceCommon (a b c : ℝ) (ha : 0 ≤ a) (h : b ≤ c) :
    a*(1-c) ≤ a*(1-b) := mul_le_mul_of_nonneg_left (by linarith) ha

theorem commonRemainder (e p : ℝ) (hp : 0 ≤ p) :
    1-(1-e)^2*p ≤ 1-p+2*e*p := by
  nlinarith [mul_nonneg (sq_nonneg e) hp]

theorem threeLosses (e : ℝ) (hu : e ≤ 1) :
    1-(1-e)^3 ≤ 3*e := by
  nlinarith [mul_nonneg (sq_nonneg e) (show 0 ≤ 3-e by linarith)]

theorem barrierStep (a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    max (1-a*b) 0 ≤ max (1-a) 0+max (1-b) 0 := by
  rcases le_total a 1 with x|x
  · rcases le_total b 1 with y|y
    · rw [max_eq_left (by linarith : 0 ≤ 1-a), max_eq_left (by linarith : 0 ≤ 1-b)]
      apply max_le
      · nlinarith [mul_nonneg (sub_nonneg.mpr x) (sub_nonneg.mpr y)]
      · linarith
    · have h : a ≤ a*b := by nlinarith
      exact max_le (by linarith [le_max_left (1-a) 0, le_max_right (1-b) (0:ℝ)])
        (by linarith [le_max_right (1-a) (0:ℝ), le_max_right (1-b) (0:ℝ)])
  · have h : b ≤ a*b := by nlinarith
    exact max_le (by linarith [le_max_left (1-b) 0, le_max_right (1-a) (0:ℝ)])
      (by linarith [le_max_right (1-a) (0:ℝ), le_max_right (1-b) (0:ℝ)])

theorem zeroGap (x y z : ℝ) :
    (x-y)^2+2*(x-y)*(y-z)+(y-z)^2=(x-z)^2 := by ring

theorem contractionRadius (r e : ℝ) (hr : 0 ≤ r) (h : e ≤ 1/2) :
    r/2+e*r ≤ r := by nlinarith

theorem traceSquares (a b c x y : ℝ) :
    (a*x)^2+(c*y)^2+b^2*(x^2+y^2) -
      ((a*x)^2+(c*y)^2+2*b^2*x*y) = b^2*(x-y)^2 := by ring

theorem dyadicTraceTwo (a b c x y : ℝ) :
    (a*x)^2+(c*y)^2+2*b^2*x*y ≤ (a*x)^2+(c*y)^2+b^2*(x^2+y^2) := by
  linarith [traceSquares a b c x y, mul_nonneg (sq_nonneg b) (sq_nonneg (x-y))]

theorem transferPadding (l k r s : ℝ) (h : k*(r+s)=l) :
    k*s=l-k*r := by linarith

theorem periodBudget (l k r s m : ℝ) (h : k*(r+s)=l) :
    m*(r+s)+((k-m)*(r+s))=l := by linarith

theorem gapRemains (r s a : ℝ) (hs : s ≤ r) (ha : r ≤ a) :
    0 ≤ a-s ∧ s/2+s/2=s := by constructor <;> linarith

theorem residualExponent (l r p m : ℝ) (h : p*r ≤ l)
    (hm : 0 ≤ m) : l*(p-m) ≤ p*(l-m*r) := by
  nlinarith [mul_le_mul_of_nonneg_left h hm]

theorem mirrorBudget (a z b : ℝ) (h : a^2 ≤ b*z)
    (hz : 0 < z) : (a/z)^2 ≤ b/z := by
  rw [div_pow, div_le_div_iff₀ (by positivity) hz]
  nlinarith [mul_le_mul_of_nonneg_right h hz.le]

theorem firstFailure (f g n : ℝ) (h : n/2 ≤ f+g) :
    n/4 ≤ f ∨ n/4 ≤ g := by
  by_cases h₁ : n/4 ≤ f
  · exact Or.inl h₁
  · exact Or.inr (by linarith)

theorem extractionLoss (c m l n : ℝ) (hl : 0 ≤ l)
    (h : n ≤ c*m*l) (hm : 0 ≤ m) :
    n ≤ c*m*l+m*l := by linarith [mul_nonneg hm hl]

theorem wallPrediction (x y a b : ℝ) (hx : x ≤ a) (hy : y ≤ b) :
    x+y ≤ a+b := add_le_add hx hy

-- FI90–96. Wall extension and discount.
theorem wallCost (d h : ℝ) (hh : 0 < h) (hd : 0 < d) (h₀ : h^2 ≤ d) :
    h/d ≤ 1/h := by
  rw [div_le_div_iff₀ hd hh]
  nlinarith

theorem commonWall {G : Type} [Group G] (x y p q u : G) :
    (x*u*y⁻¹)*(y*q⁻¹)=(x*p⁻¹)*(p*u*q⁻¹) := by
  simp [mul_assoc]

theorem harmonicDiscount (a b n : ℝ) (h : a-b=n*b/16) :
    (1+n/16)*b=a := by linarith

theorem harmonicTail (x y n h : ℝ) (a : h=n*(x-y)) :
    n*x=h+n*y := by linarith

theorem weakFieldConversion (x t : ℝ) (h : (1+x)*t ≤ 1) :
    x ≤ (1+x)*(1-t) := by linarith

theorem reflectedStep (x y : ℝ) :
    (x-y)+(x-x)=x-y := by ring

theorem transformedCut (d a b c : ℝ) (h : d ≤ a+b) (k : b ≤ c) :
    d ≤ a+c := by linarith

-- FI97–100. Entropy comparison after posterior filling.
theorem reverseDpi (info rev kl loss : ℝ) (hk : kl ≤ info)
    (hl : 0 ≤ loss) (he : rev = kl - loss) : rev ≤ info := by linarith

theorem forwardCost (info rev f b : ℝ) (hk : rev ≤ info)
    (hb : 2*info - f - rev ≤ b) : info - f ≤ b := by linarith

theorem empiricalMatching (info f b n : ℝ) (hn : 0 ≤ n)
    (hb : info - f ≤ b) : n*info - n*f ≤ n*b := by
  rw [← mul_sub]
  exact mul_le_mul_of_nonneg_left hb hn

theorem noFixedPoint (i r c b : ℝ) (hb : b ≤ 2*(i+r))
    (hc : c = -r) : b/2 ≤ i-c := by linarith

theorem logExcess (d a b u v w : ℝ) (hd : d ≤ u)
    (ha : -a ≤ v) (hb : -b ≤ w) : d-a-b ≤ u+v+w := by linarith

-- Physical controls
theorem traceGap (p q x y : ℝ) :
    (p*x+q*y)*(p*x^3+q*y^3)-(p*x^2+q*y^2)^2 =
       p*q*x*y*(x-y)^2 := by ring

theorem fluxLimit : ((4:ℝ)/3)^3=64/27 := by norm_num

theorem formalZero : (2:ℝ)-40*(1/20)=0 := by norm_num

theorem angularGap (x y : ℝ) (h : x ≠ y) :
    4*x*y < (x+y)^2 := by nlinarith [sq_pos_of_ne_zero (sub_ne_zero.mpr h)]

theorem thermalDerivative (x y p : ℝ) :
    -2*(p*x^2+(1-p)*y^2-(p*x+(1-p)*y)^2) =
       -2*p*(1-p)*(x-y)^2 := by ring

#print axioms gaugeDifference
#print axioms relativeRotation
#print axioms reductionReal
#print axioms crossSkew
#print axioms spinReal
#print axioms projectedInjection
#print axioms missingTrace
#print axioms quarticAbsorb
#print axioms densityLoss
#print axioms logDetResidual
#print axioms capMonotone
#print axioms tailCutoff
#print axioms dyadicCost
#print axioms noiseCancellation
#print axioms noiseEven
#print axioms radialLoss
#print axioms sumByParts
#print axioms productShift
#print axioms cubicAbsorption
#print axioms hodgeSquare
#print axioms hodgeCancellation
#print axioms positiveHessian
#print axioms symmetryWeight
#print axioms localNorm
#print axioms scalarSwap
#print axioms linearResidual
#print axioms rotationResidual
#print axioms tailFourth
#print axioms reverseJensen
#print axioms fixedPrefix
#print axioms terminalEdge
#print axioms solvedWord
#print axioms inverseWord
#print axioms commonChart
#print axioms diagonalWord
#print axioms fourthLoss
#print axioms coordinateBudget
#print axioms meshCost
#print axioms sparseMesh
#print axioms localCommon
#print axioms firstHit
#print axioms firstHitSum
#print axioms underApprox
#print axioms replaceCommon
#print axioms commonRemainder
#print axioms threeLosses
#print axioms barrierStep
#print axioms zeroGap
#print axioms contractionRadius
#print axioms traceSquares
#print axioms dyadicTraceTwo
#print axioms transferPadding
#print axioms periodBudget
#print axioms gapRemains
#print axioms residualExponent
#print axioms mirrorBudget
#print axioms firstFailure
#print axioms extractionLoss
#print axioms wallPrediction
#print axioms wallCost
#print axioms commonWall
#print axioms harmonicDiscount
#print axioms harmonicTail
#print axioms weakFieldConversion
#print axioms reflectedStep
#print axioms transformedCut
#print axioms reverseDpi
#print axioms forwardCost
#print axioms empiricalMatching
#print axioms noFixedPoint
#print axioms logExcess
#print axioms traceGap
#print axioms fluxLimit
#print axioms formalZero
#print axioms angularGap
#print axioms thermalDerivative

end Film184
