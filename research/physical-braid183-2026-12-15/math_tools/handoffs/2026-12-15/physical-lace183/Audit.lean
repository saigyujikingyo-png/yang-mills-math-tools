import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity
import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/- Group, scalar and finite-sum checks for Wilson exchange bounds in LA1–88. -/
noncomputable section
namespace Lace183

-- LA7–12. Pairing, the loss of spin coupling, and the corrected square.
theorem twoPathError (a b c d : ℝ) :
    a*b+c*d ≤ (a^2+b^2+c^2+d^2)/2 := by
  linarith [sq_nonneg (a-b), sq_nonneg (c-d)]

theorem sameVertex (a b : ℝ) :
    (a-1)*b + a*(b-1) - (a-1)*(b-1) = a*b-1 := by ring

theorem rotationRemainder (a b c : ℝ) :
    (a-b)^2 = (a-c)^2 + (b-c)^2 - 2*(a-c)*(b-c) := by ring

theorem completion (b x t : ℝ) :
    (b*(x-1)-t)^2-t^2 = b^2*(x-1)^2-2*b*t*(x-1) := by ring

theorem directionNorm (u b t : ℝ) :
    (u-b)^2 + 2*b*u*(1-t) = u^2+b^2-2*b*u*t := by ring

theorem reducedCoupling (q v : ℝ) (hq : q ≤ 1/4) (hv : v ≤ q) :
    1/2 ≤ 1-2*q ∧ 1-2*q ≤ (1-q)-v := by constructor <;> linarith

theorem couplingLoss (q e a f t z h : ℝ)
    (h₁ : h ≤ t+q*e) (h₂ : (1-q)*e-t ≥ (1-2*q)*f-a)
    (h₃ : z = (1-2*q)*f) :
    e ≥ h-a+z := by
  linarith

theorem inverseLoss (q : ℝ) (hl : 0 ≤ q) (hu : q ≤ 1/4) :
    1 ≤ (1-q)*(1+2*q) := by nlinarith

theorem wrongSignWitness :
    ¬ (∀ e q t h z : ℝ, 0 ≤ e → 0 ≤ q → q ≤ 1/4 →
       h ≤ t+q*e → (1+q)*e-t ≥ z → e ≥ h+z) := by
  intro h
  have a := h 1 (1/4) 0 (1/4) 1 (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num)
  norm_num at a

theorem lossPrice (k q e b : ℝ) (hq : 0 ≤ q) (hb : k*e ≤ b) :
    (2*q*k)*e ≤ 2*b*q := by
  nlinarith [mul_le_mul_of_nonneg_left hb hq]

theorem recoverable (p f a b : ℝ) (h : p ≤ f-a) (u : b ≤ a) :
    p+b ≤ f := by linarith

-- LA13–27. Projections, truncation, and the symmetric weighting.
theorem columnProjection (u v w a : ℝ) (h : a = u+v+w) : a-u = v+w := by linarith

theorem harmonicResidual (x y z : ℝ) (hx : 0 ≤ x)
    (hy : x+y ≤ z) : y ≤ z := by linarith

theorem truncateSquare (x y : ℝ) :
    2*x*y-y^2 = x^2-(x-y)^2 := by ring

theorem truncatedNorm (x y : ℝ) : y^2 ≤ 2*x^2+2*(x-y)^2 := by
  linarith [sq_nonneg (2*x-y)]

theorem clippedDual (x y e : ℝ) (he : 0 ≤ e) :
    (1-2*e)*x^2-(1+2*e)*(x-y)^2 ≤ 2*x*y-(1+e)*y^2 := by
  linarith [mul_nonneg he (sq_nonneg (2*x-y))]

theorem residualTail (x s k : ℝ) (hx : 0 ≤ x) (hs : s ≤ x)
    (hk : 0 ≤ k) (h : 1 ≤ k*s) :
    x ≤ k*x^2 := by
  have hs' : 1 ≤ k*x := h.trans (mul_le_mul_of_nonneg_left hs hk)
  linarith [mul_le_mul_of_nonneg_left hs' hx]

theorem linearSmoothing (x u : ℝ) (hu : 0 ≤ u) (h : x^2 ≤ u^2) :
    x ≤ u := by nlinarith

theorem lossComparison (q k y : ℝ) (hu : q ≤ 1/4)
    (hy : y ≤ k) : (1-q)*y ≤ (1-q)*k :=
  mul_le_mul_of_nonneg_left hy (by linarith)

theorem smoothMax (x a : ℝ) : a^2+x^2 ≤ (a+x)^2+2*a^2+2*x^2 := by
  nlinarith [sq_nonneg (a+x)]

theorem revisedFace (l g q p v : ℝ) (h : 0 ≤ p+(g-l)*q)
    (hv : v = l^2/2+p+g*q+q^2/2) :
    (l+q)^2/2 ≤ v := by linarith

theorem localTail (x l q s : ℝ) (h : s < l) (hx : l ≤ x+q)
    (hq : 2*q ≤ s) : s/2 < x := by linarith

theorem screenError (r c : ℝ) :
    2*r*c ≤ r^2/2 + 2*c^2 := by
  linarith [sq_nonneg (r-2*c)]

theorem curvatureAbsorb (d z l r : ℝ)
    (h : z ≥ d-2*l*r) : z ≥ d-l^2/2-2*r^2 := by linarith [screenError l r]

theorem positiveGap (m x e h : ℝ) (h₀ : e ≤ m*x/2) (h₁ : m*x-e ≤ h) :
    m*x/2 ≤ h := by linarith

theorem weightedCancellation (h a b : ℝ) :
    (a*h+b*h)/2-h = (a+b-2)*h/2 := by ring

theorem inverseWeight (a b h : ℝ) (h₀ : a*b = 1) :
    (a-1)*(b-1)*h = (2-a-b)*h := by
  linear_combination h*h₀

theorem symmetricExpansion (a b c : ℝ) :
    ((a+b+c)+(a-b+c))/2-a = c := by ring

theorem farGradients (x y z t : ℝ) (hx : 0 ≤ x)
    (h : y ≤ z) : x*(t+y) ≤ x*(t+z) :=
  mul_le_mul_of_nonneg_left (by linarith) hx

-- LA28–48. Swap and pin bookkeeping.
theorem twoEnds (l r x y : ℝ) :
    (l+x)+(r+y)-(l+y)-(r+x) = 0 := by ring

theorem crossedSeams (a b c d u v : ℝ)
    (h : a-b ≤ u) (g : c-d ≤ v) : a+c-(b+d) ≤ u+v := by linarith

theorem pinLoss (a b c d : ℝ) (h : a ≤ b) (k : c ≤ d) :
    a+c-b-d ≤ 0 := by linarith

theorem normalizedSign (x y c : ℝ) (h : 0 ≤ x) (k : y ≤ x+c) (hc : 0 ≤ c) :
    max y 0 ≤ x+c := max_le k (by linarith)

theorem randomRotation (x k : ℝ) (h : 0 ≤ x) (hk : k ≤ 1) :
    k*x ≤ x := by nlinarith

theorem fourTerms (a b c d : ℝ) :
    (a+b+c+d)^2 ≤ 4*(a^2+b^2+c^2+d^2) := by
  linarith [sq_nonneg (a-b), sq_nonneg (a-c), sq_nonneg (a-d),
    sq_nonneg (b-c), sq_nonneg (b-d), sq_nonneg (c-d)]

theorem pointwiseU (u v a : ℝ) (hu : 0 ≤ u) (hv : v ≤ u)
    (ha : a ≤ u+v) (hp : 0 ≤ a) : a^2 ≤ 4*u^2 := by nlinarith

theorem pointwiseV (u v a : ℝ) (h : u ≤ v) (k : a ≤ u+v) :
    a ≤ 2*v := by linarith

theorem sphereTail (u v a k : ℝ) (ha : a ≤ u+v) (hp : 0 ≤ a)
    (hu : 0 ≤ u) (hv : 0 ≤ v) (hk : 0 ≤ k) :
    min a (k*a^2) ≤ 4*k*u^2+2*v := by
  rcases le_total u v with h|h
  · exact (min_le_left _ _).trans
      (by linarith [pointwiseV u v a h ha, mul_nonneg hk (sq_nonneg u)])
  · exact (min_le_right _ _).trans
      (by linarith [mul_le_mul_of_nonneg_left (pointwiseU u v a hu h ha hp) hk])

theorem thinCoupling (r x h z : ℝ) (hr : 0 < r)
    (h₁ : r/2 ≤ z) (h₂ : z ≤ x+r/50+h) :
    r/5 ≤ x ∨ r/5 ≤ h := by
  rcases le_total (r/5) x with g|g
  · exact Or.inl g
  · exact Or.inr (by linarith)

theorem harmonicSplit (p h v a : ℝ) (hs : v = p+h)
    (ha : a ≤ v) : a ≤ p+h := by linarith

theorem wallCharge (x a c : ℝ) (h : x ≤ a) :
    x+c ≤ a+c := by linarith

-- LA49–63. Dyadic trace and report comparison.
theorem twoBounds (w x y : ℝ) (hw : 0 ≤ w) (h : w ≤ x) (g : w ≤ y) :
    w^2 ≤ x*y := by
  nlinarith [mul_le_mul h g hw (hw.trans h)]

theorem rowColumnSymmetry (i j k p q : ℝ) :
    (i*j*k*p)*(j*i*k*q) = (i*j*k)^2*(p*q) := by ring

theorem diagonalSum {ι : Type*} (s : Finset ι) (p q : ι → ℝ)
    (h : ∀ i ∈ s, p i ≤ q i) : ∑ i ∈ s, p i ≤ ∑ i ∈ s, q i :=
  Finset.sum_le_sum h

theorem projectionTriangle (a b c : ℝ)
    (h : a-b ≤ c) : a ≤ b+c := by linarith

theorem compareSquares (x y : ℝ) (hx : 0 ≤ x) :
    x^2-2*x*|x-y| ≤ y^2 := by
  linarith [mul_le_mul_of_nonneg_left (le_abs_self (x-y)) hx, sq_nonneg (x-y)]

theorem priceCancellation (f h m x : ℝ)
    (a : x ≤ f+h) (b : f ≤ m) : x-m ≤ h := by linarith

theorem preserveRemainder (u w a b : ℝ)
    (h : u ≤ a) (k : w ≤ b) : u+w ≤ a+b := by linarith

theorem ratioPlus (r u c : ℝ) (hc : 0 ≤ c) (hu : u ≤ r+c) :
    max u 0 ≤ max r 0 + c := by
  apply max_le
  · linarith [le_max_left r 0]
  · linarith [le_max_right r 0]

theorem crossedTerms (u v w z : ℝ) :
    u+v-w-z = (u-w)+(v-z) := by ring

theorem fourLogs (a b c d e : ℝ) (ha : a ≤ e) (hb : b ≤ e)
    (hc : -c ≤ e) (hd : -d ≤ e) : a+b-c-d ≤ 4*e := by linarith

theorem ratioBin (u v c t : ℝ) (h : u ≤ v+c) (ht : 0 ≤ t) :
    t*u ≤ t*v+t*c := by linarith [mul_le_mul_of_nonneg_left h ht]

theorem entropyPair (a b x y : ℝ) :
    (a-b)*x+(b-a)*y = (a-b)*(x-y) := by ring

theorem commonOldBit : 2*((9/20:ℝ)^2-(1/20)^2)=2/5 := by norm_num


-- LA64–73. Sequential densities, random guessing and exact coefficients.
theorem conditionalSecondMoment (p x y u : ℝ) (hp : 0 ≤ p)
    (hu : 1+u ≥ x) : p*y^2*x ≤ p*y^2*(1+u) :=
  mul_le_mul_of_nonneg_left hu (mul_nonneg hp (sq_nonneg y))

theorem weightedSecondMoment {ι : Type*} (s : Finset ι) (p f : ι → ℝ)
    (hp : ∑ i ∈ s, p i = 1) (hf : ∑ i ∈ s, p i * f i = 1) :
    ∑ i ∈ s, p i * (f i-1)^2 = (∑ i ∈ s, p i * (f i)^2) - 1 := by
  calc
    _ = ∑ i ∈ s, (p i * (f i)^2 - 2*(p i * f i) + p i) := by
      apply Finset.sum_congr rfl
      intro i _
      ring
    _ = _ := by
      rw [Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum, hp, hf]
      ring

theorem positiveDensity (x u : ℝ) (h : |x-1| ≤ u) :
    (x-1)^2 ≤ u^2 := by nlinarith [abs_nonneg (x-1), sq_abs (x-1)]

theorem fourierSeries (x : ℝ) :
    (1+x)-(1-x)^3=x*(4-3*x+x^2) := by ring

theorem privateConstant (x : ℝ) (hx : 0 ≤ x) (hu : x ≤ 1/2) :
    x*(4-3*x+x^2) ≤ (32*x)*(1-x)^3 := by
  have h : (1/2:ℝ)^3 ≤ (1-x)^3 := pow_le_pow_left₀ (by norm_num) (by linarith) 3
  have g : 4-3*x+x^2 ≤ 32*(1-x)^3 := by nlinarith
  linarith [mul_le_mul_of_nonneg_left g hx]

theorem squareBudget (x m : ℝ) (hx : 0 ≤ x) (hu : m*x ≤ 1/2) :
    m*x^2 ≤ x/2 := by nlinarith [mul_le_mul_of_nonneg_left hu hx]

theorem hitAfterGuess (h u c v q : ℝ)
    (a : h ≤ u) (b : u ≤ c+v) (d : u ≤ q) :
    h ≤ min (c+v) q := le_min (by linarith) (by linarith)

theorem posteriorDraw {ι : Type*} (s : Finset ι) (p : ι → ℝ) (m : ℝ)
    (hp : ∑ i ∈ s, p i = 1) (hn : ∀ i ∈ s, 0 ≤ p i) (hm : ∀ i ∈ s, p i ≤ m) :
    ∑ i ∈ s, (p i)^2 ≤ m := by
  calc
    _ ≤ ∑ i ∈ s, m * p i := by
      apply Finset.sum_le_sum
      intro i hi
      rw [pow_two]
      exact mul_le_mul_of_nonneg_right (hm i hi) (hn i hi)
    _ = _ := by rw [← Finset.mul_sum, hp, mul_one]

theorem tvTransfer (p q a u : ℝ) (hp : p ≤ q+a) (hq : q ≤ u+a) :
    p ≤ u+2*a := by linarith

theorem triangleRows (a b c d e : ℝ) (h : e ≤ a+b+c) (ha : a ≤ d/4)
    (hc : c ≤ d/4) (he : d ≤ e) : d/2 ≤ b := by linarith

theorem twoLoopZero : 2-40*(1/20:ℝ) = 0 := by norm_num
theorem threeColours : (4/3:ℝ)^3=64/27 := by norm_num
theorem scaleAccounting (t : ℝ) : t^3*t^10*t^2 = t^15 := by ring
theorem priceAccounting (t : ℝ) : t^5*t^3 = t^8 := by ring


-- LA74–83. Finite Fourier comparisons, martingale and event accounting.
theorem varianceVsSup {ι : Type*} (s : Finset ι) (a : ι → ℝ)
    (h : ∀ i ∈ s, 0 ≤ a i) : ∑ i ∈ s, (a i)^2 ≤ (∑ i ∈ s, a i)^2 := by
  conv_rhs => rw [pow_two, Finset.mul_sum]
  apply Finset.sum_le_sum
  intro i hi
  have hx : a i ≤ ∑ j ∈ s, a j := Finset.single_le_sum h hi
  rw [pow_two]
  exact mul_le_mul_of_nonneg_right hx (h i hi)

theorem conditionalInnovation {ι : Type*} (s : Finset ι) (p f : ι → ℝ)
    (hp : ∑ i ∈ s, p i = 1) (m : ℝ) (hm : ∑ i ∈ s, p i*f i = m) :
    ∑ i ∈ s, p i*(f i-m)^2 = (∑ i ∈ s, p i*(f i)^2) - m^2 := by
  calc
    _ = ∑ i ∈ s, (p i * (f i)^2 - 2*m*(p i * f i) + m^2*p i) := by
      apply Finset.sum_congr rfl
      intro i _
      ring
    _ = _ := by
      rw [Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum,
          ← Finset.mul_sum, hp, hm]
      ring

theorem squareSum (x y : ℝ) : (x+y)^2=x^2+y^2+2*x*y := by ring

theorem minRows (x y a b c d : ℝ) (hx : a-b ≤ x) (hy : a-c ≤ y)
    (hb : 0 ≤ b) (hc : 0 ≤ c) (hd : d ≤ a) :
    d-b-c ≤ min x y := le_min (by linarith) (by linarith)

theorem guessFailures (p m : ℝ) (g : m ≤ (1-p)) :
    3/32*p ≤ (1-m)*(3/4)*(1/8) := by
  linarith

theorem balancedRisk (a b : ℝ) : (a+b)^2 - 4*a*b=(a-b)^2 := by ring

theorem logarithmicCosts :
    (5/8:ℝ)-1/8=1/2 ∧ (1:ℝ)-5/16+1/2=19/16 ∧ (4:ℝ)/8=1/2 := by norm_num

theorem thresholdConstant (a b : ℝ) (h : 2*a ≤ 4*b) : a/2 ≤ b := by linarith

theorem explicitNegativeSign :
    (2:ℝ) < 1/5-1/50+2 ∧ (2:ℝ) ≥ 1/5-(1/50)/(1-1/10)+(1-2/10)*2 := by norm_num

-- LA84–88. Noncommutative reconstruction on each side of a cut.
def reconstitute {G : Type*} [Group G] (a h b : G) : G := a⁻¹*h*b⁻¹

theorem oldWord {G : Type*} [Group G] (a h b : G) :
    a*reconstitute a h b*b = h := by
  simp [reconstitute, mul_assoc]

theorem oldMiddle {G : Type*} [Group G] (a x b : G) :
    reconstitute a (a*x*b) b = x := by
  simp [reconstitute, mul_assoc]

theorem reverseWord {G : Type*} [Group G] (a h b : G) :
    a*((reconstitute a h b)⁻¹)⁻¹*b = h := by
  rw [inv_inv, oldWord]

theorem reverseMiddle {G : Type*} [Group G] (a x b : G) :
    (reconstitute a (a*x⁻¹*b) b)⁻¹ = x := by
  rw [oldMiddle, inv_inv]

theorem fixedWordRoundTrip {G : Type*} [Group G] (a x b c d : G) :
    reconstitute a (c*reconstitute c (a*x*b) d*d) b = x := by
  rw [oldWord, oldMiddle]

theorem swappableCounts {ι : Type*} (f : ι → ℝ) (x y : ι) :
    f x*f y = f y*f x := mul_comm _ _

theorem cutsDoubleSum {ι κ : Type*} (js : Finset ι) (edges : Finset κ)
    (f : ι → κ → ℝ) (t : ℝ) (h : ∀ e ∈ edges, ∑ j ∈ js, f j e ≤ t) :
    (∑ j ∈ js, ∑ e ∈ edges, f j e) ≤ ∑ _e ∈ edges, t := by
  rw [Finset.sum_comm]
  exact Finset.sum_le_sum h

theorem crossingCharges (p q f x y : ℝ)
    (hx : p*x ≤ f) (hy : q*y ≤ f) : p*x+q*y ≤ 2*f := by linarith

theorem perEdgePrices (t : ℝ) :
    t^3*t^8=t^11 ∧ t^3*t^2=t^5 := by constructor <;> ring

#print axioms twoPathError
#print axioms sameVertex
#print axioms rotationRemainder
#print axioms completion
#print axioms directionNorm
#print axioms reducedCoupling
#print axioms couplingLoss
#print axioms inverseLoss
#print axioms wrongSignWitness
#print axioms lossPrice
#print axioms recoverable
#print axioms columnProjection
#print axioms harmonicResidual
#print axioms truncateSquare
#print axioms truncatedNorm
#print axioms clippedDual
#print axioms residualTail
#print axioms linearSmoothing
#print axioms lossComparison
#print axioms smoothMax
#print axioms revisedFace
#print axioms localTail
#print axioms screenError
#print axioms curvatureAbsorb
#print axioms positiveGap
#print axioms weightedCancellation
#print axioms inverseWeight
#print axioms symmetricExpansion
#print axioms farGradients
#print axioms twoEnds
#print axioms crossedSeams
#print axioms pinLoss
#print axioms normalizedSign
#print axioms randomRotation
#print axioms fourTerms
#print axioms pointwiseU
#print axioms pointwiseV
#print axioms sphereTail
#print axioms thinCoupling
#print axioms harmonicSplit
#print axioms wallCharge
#print axioms twoBounds
#print axioms rowColumnSymmetry
#print axioms diagonalSum
#print axioms projectionTriangle
#print axioms compareSquares
#print axioms priceCancellation
#print axioms preserveRemainder
#print axioms ratioPlus
#print axioms crossedTerms
#print axioms fourLogs
#print axioms ratioBin
#print axioms entropyPair
#print axioms commonOldBit
#print axioms conditionalSecondMoment
#print axioms weightedSecondMoment
#print axioms positiveDensity
#print axioms fourierSeries
#print axioms privateConstant
#print axioms squareBudget
#print axioms hitAfterGuess
#print axioms posteriorDraw
#print axioms tvTransfer
#print axioms triangleRows
#print axioms twoLoopZero
#print axioms threeColours
#print axioms scaleAccounting
#print axioms priceAccounting
#print axioms varianceVsSup
#print axioms conditionalInnovation
#print axioms squareSum
#print axioms minRows
#print axioms guessFailures
#print axioms balancedRisk
#print axioms logarithmicCosts
#print axioms thresholdConstant
#print axioms explicitNegativeSign
#print axioms oldWord
#print axioms oldMiddle
#print axioms reverseWord
#print axioms reverseMiddle
#print axioms fixedWordRoundTrip
#print axioms swappableCounts
#print axioms cutsDoubleSum
#print axioms crossingCharges
#print axioms perEdgePrices
end Lace183
