import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- NC1–86. Only the finite scalar and finite-sum steps below are certified. -/
noncomputable section
namespace Closure176
open Finset

-- NC3–12. Translation, masks and local mixed blocks.
theorem majorityLoss (z p : ℝ) (hz : z / 2 ≤ p) : z ≤ 2*p := by linarith

theorem degreePair (x y : ℝ) : 2*x*y ≤ x^2+y^2 := by
  nlinarith [sq_nonneg (x-y)]

theorem degreeSum {ι : Type*} (s : Finset ι) (x y : ι → ℝ) :
    (∑ i ∈ s, 2*x i*y i) ≤ (∑ i ∈ s, (x i)^2) + ∑ i ∈ s, (y i)^2 := by
  rw [← sum_add_distrib]
  exact sum_le_sum (fun i _ => degreePair (x i) (y i))

theorem mixedHessian (a b k : ℝ) :
    (a^2+b^2)*k - (a-b)^2*k = 2*a*b*k := by ring

theorem twoSteps (x y : ℝ) : (x+y)^2 ≤ 2*(x^2+y^2) := by
  nlinarith [degreePair x y]

theorem mixedDifference (a b x y : ℝ) :
    (a-b)^2*x*y ≤ (a-b)^2*(x^2+y^2)/2 := by
  nlinarith [mul_le_mul_of_nonneg_left (degreePair x y) (sq_nonneg (a-b))]

theorem wilsonDegree (d v : ℝ) :
    (6*3:ℝ)*(2*d)*v/2 = 18*d*v := by ring

theorem multiplierPrimitive (b h t r f g : ℝ)
    (hb : 0 ≤ b) (hh : 0 ≤ h) (hr : r ≤ b*f+18*h*g)
    (hf : f ≤ 1) (hg : g ≤ t) :
    r ≤ b+18*t*h := by
  nlinarith [mul_le_mul_of_nonneg_left hf hb, mul_le_mul_of_nonneg_left hg hh]

theorem primitiveSpectral (p y : ℝ) (hp : 0 ≤ p) (hq : p ≤ 1)
    (hy : 1-p ≤ y) : (1-p)^2 ≤ y := by nlinarith

theorem lateIntegral (t s d b : ℝ) (hs : s ≤ t) (hd : 0 ≤ d) :
    b+18*s*d ≤ b+18*t*d := by nlinarith

theorem freeCrossCancellation (u v f g h : ℝ) :
    (u*g+v*h)*f - (u*f+v*h)*g = v*h*(f-g) := by ring

theorem edgeWeighted (x y w : ℝ) (hw : 0 < w) :
    2*x*y ≤ x^2/w+w*y^2 := by
  field_simp
  nlinarith [sq_nonneg (x-w*y)]

theorem bothEnds (a b : ℝ) :
    (1+b)*a + b*a + (1+b)*a + b*a = 2*(1+2*b)*a := by ring

-- NC13–20. Counting and the odd-component inequality.
theorem productCenter (a b c d : ℝ) (h : a ≤ b+c) (hb : b ≤ d+c) :
    a ≤ d+2*c := by linarith

theorem layerOscillation (r h η k : ℝ) (hr : 0 < r) (ha : r*η ≤ 1)
    (hk : r*h ≤ 1/4) (hx : k ≤ 1/r+h+η) : r*k ≤ 9/4 := by
  have he : r*(1/r) = 1 := by field_simp
  nlinarith [mul_le_mul_of_nonneg_left hx hr.le]

theorem concentrationBalance (r h m : ℝ) (hr : r ≠ 0)
    (he : r^3*h^2 = m) : (r*h)^2 = m/r := by
  rw [← he]
  field_simp

theorem stableBound (a b c p : ℝ) (h₁ : a ≤ b+c) (h₂ : c ≤ 1-p) :
    a ≤ 1-p+b := by linarith

theorem stableExclusion (a c p δ : ℝ) (h₁ : a ≤ 1-p+c)
    (h₂ : 3/4+δ ≤ p) (h₃ : c < δ) : a < 1/4 := by linarith

theorem gramBlock (n t u p : ℝ) (hn : 1 ≤ n) (h : u ≤ p)
    (hq : u ≤ n*t) : n*(u-t) ≤ (n-1)*p := by
  nlinarith [mul_le_mul_of_nonneg_left h (sub_nonneg.mpr hn)]

theorem graphCut (m t c o : ℝ) (h : o ≤ c) :
    2*t+(m-t-c) ≤ m-(o-t) := by linarith

theorem matchingDeficiency (m c θ ε n : ℝ)
    (hc : m*(θ-2*ε) ≤ m-c) (hn : m-c ≤ 2*n) :
    m*(θ/2-ε) ≤ n := by linarith

theorem matchedFraction (m θ ε n : ℝ) (hm : 0 ≤ m) (ht : 1/4 ≤ θ)
    (hn : m*(θ/2-ε) ≤ n) : m*(1/8-ε) ≤ n := by
  nlinarith [mul_le_mul_of_nonneg_left ht hm]

-- NC21–28. Transport, sharp pinning and words.
theorem simultaneousCosts (a b c : ℝ) (ha : a ≤ c) (hb : b ≤ c) :
    a+b ≤ 2*c := by linarith

theorem matchingRetention (p q loss δ : ℝ)
    (h : loss ≤ δ) (hp : 0 ≤ p) (hq : 0 ≤ q) :
    min p q*(1-δ) ≤ min p q*(1-loss) := by
  apply mul_le_mul_of_nonneg_left (by linarith)
  exact le_min hp hq

theorem deletedRate (a c : ℝ) : a-(a-c) = 1-(1-c) := by ring

theorem remainderRate (a c : ℝ) (h : c ≤ a) (ha : a ≤ 1) :
    0 ≤ a-c ∧ a-c ≤ 1-c := by constructor <;> linarith

theorem pinningEnergy (f z a u q : ℝ) (hq : 0 ≤ q)
    (hu : u ≤ a^2*f^2/2) (hz : q ≤ z^2/2) :
    u*q ≤ (a*f*z/2)^2 := by
  have hp : 0 ≤ a^2*f^2/2 := by positivity
  nlinarith [mul_le_mul_of_nonneg_right hu hq, mul_le_mul_of_nonneg_left hz hp]

theorem wordPartition {ι : Type*} (s : Finset ι) (f : ι → ℝ)
    (hf : ∀ i ∈ s, 0 ≤ f i) (hg : ∀ i ∈ s, f i ≤ 1)
    (hn : (∑ i ∈ s, f i) = 1) :
    ∑ i ∈ s, (f i)^2 ≤ 1 := by
  calc
    _ ≤ ∑ i ∈ s, f i := by
      apply sum_le_sum
      intro i hi
      nlinarith [hf i hi, hg i hi]
    _ = 1 := hn

theorem productTelescope (p q u v : ℝ) :
    p*u - q*v = (p-q)*u + q*(u-v) := by ring

theorem wordError (p b d q : ℝ) (hp : p ≤ b+d) (hb : b ≤ q) :
    p ≤ q+d := by linarith

-- NC29–38. Currents, entropy and the tent map.
theorem bridgeDivergence (f g f₂ g₂ f₁ g₁ : ℝ) :
    f₂*g-f*g₂ + (f₁*g₁+f*g₂-g₁*f₁-g*f₂) = 0 := by ring

theorem bridgeReversal (f g u v : ℝ) :
    g*u - f*v = -(f*v - g*u) := by ring

theorem entropyCancellation (f g h u z : ℝ) (hf : f ≠ 0) :
    g*((z+1)*h-((z+1)*h+u^2/f)) = -(g*u^2/f) := by
  field_simp
  ring

theorem currentSquare (f g u v : ℝ) (hf : 0 < f) (hg : 0 < g) :
    (f*v-g*u)^2/(f*g) ≤ 2*(g*u^2/f+f*v^2/g) := by
  field_simp
  nlinarith [sq_nonneg (f*v+g*u)]

theorem mergeIdentity (x y a b : ℝ) (hx : 0 < x) (hy : 0 < y) :
    (x+y)*(a^2/x+b^2/y)-(a+b)^2 = (y*a-x*b)^2/(x*y) := by
  field_simp
  ring

theorem aggregateCurrent (x y a b : ℝ) (hx : 0 < x) (hy : 0 < y) :
    (a+b)^2/(x+y) ≤ a^2/x+b^2/y := by
  have h := mergeIdentity x y a b hx hy
  have hp : 0 ≤ (y*a-x*b)^2/(x*y) := by positivity
  rw [div_le_iff₀ (by positivity : 0 < x+y)]
  nlinarith

theorem entropyBudget (b f g w : ℝ) (hb : 0 < b)
    (hf : f ≤ w) (hg : g ≤ w) : 2*(f+g)/b ≤ 4*w/b := by
  apply div_le_div_of_nonneg_right _ hb.le
  linarith

theorem projectedEnergy (e a : ℝ) (ha : a ≤ e) :
    2*e+8*(2*a) ≤ 18*e := by linarith

theorem tentIdentity (a x : ℝ) (ha : 0 < a) (hb : a < 1) :
    (a*x)/a = x ∧ (1-(1-(1-a)*x))/(1-a) = x := by
  have hc : 0 < 1-a := by linarith
  constructor
  · field_simp
  · field_simp
    ring

theorem tentBranches (a y : ℝ) :
    a*y+(1-a)*y=y := by ring

theorem tentSpeed (a t : ℝ) (ha : 0 < a) (hb : a < 1) :
    t^2/(3*a)+t^2/(3*(1-a))=t^2/(3*a*(1-a)) := by
  have hc : 0 < 1-a := by linarith
  field_simp
  ring

theorem tentEnergy (a t : ℝ) (ha : 1/2 ≤ a) (hb : a < 1)
    (he : t^2=2*(1-a)) : t^2/(3*a*(1-a)) ≤ 4/3 := by
  have hp : 0 < a := by linarith
  have hq : 0 < 1-a := by linarith
  field_simp
  nlinarith [mul_nonneg (sub_nonneg.mpr ha) hq.le]

theorem dyadicReparam (a : ℝ) (ha : a ≠ 0) :
    a^2/(a/2)=2*a := by field_simp

-- NC40–54. Spectral envelopes, averaged costs, and core test.
theorem unionMask (a b : ℝ) :
    1-(1-a)*(1-b)=a+b-a*b := by ring

theorem unionRange (a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hc : a ≤ 1) (hd : b ≤ 1) :
    0 ≤ 1-(1-a)*(1-b) ∧ 1-(1-a)*(1-b) ≤ 1 := by
  constructor <;> nlinarith

theorem plateauRatio (r : ℝ) (hr : 0 ≤ r) :
    (4*r+1)/(2*r+1) ≤ 2 := by
  rw [div_le_iff₀ (by positivity : 0 < 2*r+1)]
  linarith

theorem envelopeBound {ι : Type*} (s : Finset ι) (v a b : ι → ℝ)
    (hv : ∀ i ∈ s, 0 ≤ v i) (h : ∀ i ∈ s, (a i)^2 ≤ (b i)^2) :
    (∑ i ∈ s, (a i)^2*v i) ≤ ∑ i ∈ s, (b i)^2*v i :=
  sum_le_sum (fun i hi => mul_le_mul_of_nonneg_right (h i hi) (hv i hi))

theorem multiplierConvolution (a b u v σ : ℝ)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hs : σ ≤ u+v) :
    σ*(a*b) ≤ (u*a)*b+a*(v*b) := by
  nlinarith [mul_le_mul_of_nonneg_right hs (mul_nonneg ha hb)]

theorem geometricTail (x y : ℝ) (h : y ≤ 1) (he : x ≤ 1+y) :
    x ≤ 2 := by linarith

theorem currentSum (a b c : ℝ) (ha : 0 ≤ a)
    (hb : b ≤ 4*c) : a*b ≤ 4*a*c := by
  nlinarith [mul_le_mul_of_nonneg_left hb ha]

theorem retainedPair (w loss r : ℝ) (h : w-r ≤ loss) :
    w-loss ≤ r := by linarith

theorem coreFlow (p e d c f : ℝ) (hd : 0 < d)
    (hp : p ≤ 1-f+e+c) (hc : d*c ≤ e) :
    p ≤ 1-f+(1+1/d)*e := by
  field_simp
  nlinarith [mul_le_mul_of_nonneg_left hp hd.le]

theorem rotatingStar (n x : ℝ) (hn : 0 < n) (hx : n*x^2 ≤ 1) :
    x^2 ≤ 1/n := by
  rw [le_div_iff₀ hn]
  nlinarith

theorem liftCost (a b c e t : ℝ) (ha : a ≤ e) (hb : b ≤ e) (hc : c ≤ t) :
    a+b+c ≤ 2*e+t := by linarith

-- NC55–56 and diagnostics.
theorem magneticDeficit (a b : ℝ) (ha : 0 < a) (hb : 0 < b) (hd : a ≠ b) :
    4*a*b/(a+b)^2 < 1 := by
  rw [div_lt_iff₀ (by positivity : 0 < (a+b)^2)]
  nlinarith [sq_pos_of_ne_zero (sub_ne_zero.mpr hd)]

theorem fluxRatio : ((1:ℝ)/3^3)/(1/2^3)^2=64/27 := by norm_num

theorem positiveHeat (a b : ℝ) (ha : 0 < a) (hb : 0 < b) (hd : a ≠ b) :
    (a^2+b^2)^2 < (a+b)*(a^3+b^3) := by
  have h : 0 < a*b*(a-b)^2 :=
    mul_pos (mul_pos ha hb) (sq_pos_of_ne_zero (sub_ne_zero.mpr hd))
  nlinarith

theorem formalZero : 2-40*(1/20:ℝ)=0 := by norm_num

theorem isingCovariance (a b c d : ℝ) (h : a+b+c+d=1) :
    a-b-c+d - (a+b-c-d)*(a-b+c-d) = 4*(a*d-b*c) := by
  linear_combination -(a-b-c+d)*h

theorem twoModes (a b x y : ℝ) :
    (a+b)*(a*x^2+b*y^2)-(a*x+b*y)^2 = a*b*(x-y)^2 := by ring

-- NC57–65. Rotated reports and the tangential permutation.
theorem listOverflow (a b d h : ℝ) (h₁ : a ≤ b+d) (h₂ : b ≤ h) :
    a ≤ h+d := by linarith

theorem kernelContraction {ι : Type*} (s : Finset ι) (f d : ι → ℝ)
    (hf : ∀ i ∈ s, 0 ≤ f i) (hg : ∀ i ∈ s, f i ≤ 1) :
    (∑ i ∈ s, d i*f i) ≤ ∑ i ∈ s, max (d i) 0 := by
  apply sum_le_sum
  intro i hi
  rcases le_total (d i) 0 with h | h
  · exact le_trans (mul_nonpos_of_nonpos_of_nonneg h (hf i hi)) (le_max_right _ _)
  · have h₁ := mul_le_mul_of_nonneg_left (hg i hi) h
    rw [mul_one] at h₁
    exact le_trans h₁ (le_max_left _ _)

theorem rawTVSandwich (t r a b : ℝ) (hr : r ≤ t) (ht : t ≤ a+r+b) :
    |t-r| ≤ a+b := by
  rw [abs_of_nonneg (sub_nonneg.mpr hr)]
  linarith

theorem productAgreement {ι : Type*} (s : Finset ι) (p q : ι → ℝ) (a : ℝ)
    (hp : ∀ i ∈ s, p i ≤ a) (hq : ∀ i ∈ s, 0 ≤ q i)
    (hn : (∑ i ∈ s, q i)=1) : (∑ i ∈ s, p i*q i) ≤ a := by
  calc
    _ ≤ ∑ i ∈ s, a*q i :=
      sum_le_sum (fun i hi => mul_le_mul_of_nonneg_right (hp i hi) (hq i hi))
    _ = a := by rw [← mul_sum, hn, mul_one]

theorem repeatedOutput (n m : ℝ) (hn : 2 ≤ n) (hm : 0 < m) :
    (n-1)/(4*m) ≤ (3*n-5)/(4*m) := by
  apply div_le_div_of_nonneg_right _ (by positivity)
  linarith

-- NC66–72. Four-axis return and intersections.
theorem rotationError (a b c d e : ℝ)
    (ha : a ≤ c+e) (hb : c ≤ b+e) (hc : b ≤ d+e) :
    a ≤ d+3*e := by linarith

theorem unionOfFour (a b c d h : ℝ) (ha : a ≤ h) (hb : b ≤ h)
    (hc : c ≤ h) (hd : d ≤ h) :
    1-4*h ≤ 1-(a+b+c+d) := by linarith

theorem pairCounting (n : ℝ) (hn : n=0 ∨ n=1 ∨ 2 ≤ n) :
    n - min n 1 ≤ n*(n-1)/2 := by
  rcases hn with h|h|h
  · rw [h]
    norm_num
  · rw [h]
    norm_num
  · rw [min_eq_right (by linarith : 1 ≤ n)]
    nlinarith

theorem jointReturn (z e q b u : ℝ) (hz : 1-e ≤ z) (hq : b ≤ q)
    (hu : z-(1-q) ≤ u) : b-e ≤ u := by linarith

theorem sixPairs (x q e : ℝ) (h : q-e ≤ 6*(x+e)) (he : 14*e ≤ q) :
    q/12 ≤ x := by linarith

theorem gramFiltered (a b n t p : ℝ) (ha : a ≤ b) (hn : 1 ≤ n)
    (hb : b+t ≤ p) (hc : b+t ≤ n*t) :
    n*a ≤ (n-1)*p := by
  have h := gramBlock n t (b+t) p hn hb hc
  nlinarith [mul_le_mul_of_nonneg_left ha (by linarith : 0 ≤ n)]

-- NC73–78. Binary products and polynomial propagation.
theorem dominatedProduct (f g : ℝ) (hf : 0 ≤ f) (hg : 0 ≤ g)
    (h₁ : f ≤ 1) (h₂ : g ≤ 1) : f*g ≤ f ∧ f*g ≤ g := by
  constructor <;> nlinarith

theorem meanSquare {ι : Type*} (s : Finset ι) (p x : ι → ℝ) (a : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hn : (∑ i ∈ s, p i)=1)
    (ha : (∑ i ∈ s, p i*x i)=a) : a^2 ≤ ∑ i ∈ s, p i*(x i)^2 := by
  have h : (0:ℝ) ≤ ∑ i ∈ s, (p i*(x i)^2-(2*a)*(p i*x i)+a^2*p i) := by
    apply sum_nonneg
    intro i hi
    nlinarith [mul_nonneg (hp i hi) (sq_nonneg (x i-a))]
  rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, ← mul_sum, ha, hn] at h
  nlinarith

theorem binaryMoment (a b : ℝ) (h : (a/16)^2 ≤ b/16) : a^2/16 ≤ b := by
  nlinarith

theorem polynomialBase (x : ℝ) : 2*(2*x-1)^2-1=8*x^2-8*x+1 := by ring

theorem polynomialGrowth (a b c t : ℝ) (ha : a ≤ 7*t) (hb : b ≤ t)
    (ht : 0 ≤ t) (hc : c ≤ 6*a+b) : c ≤ 49*t := by linarith

theorem binomialTail (t x m : ℝ) (hm : 0 < m)
    (ht : t*m^2 ≤ x/2) : t ≤ x/(2*m^2) := by
  rw [le_div_iff₀ (by positivity : 0 < 2*m^2)]
  linarith

theorem polynomialError (a b c d e : ℝ)
    (ha : a ≤ b+c) (hb : b ≤ d) (hc : c ≤ 4*e) :
    a ≤ d+4*e := by linarith

theorem propagationLower (a t y r : ℝ) (ht : 0 < t) (ha : 0 ≤ a)
    (hy : a ≤ 4*t*y+r) (hr : r ≤ a/2) :
    a^2/(64*t^2) ≤ y^2 := by
  have h : a ≤ 8*t*y := by linarith
  rw [div_le_iff₀ (by positivity : 0 < 64*t^2)]
  nlinarith [mul_self_le_mul_self ha h]

-- NC79–81. Joint return and sign tests.
theorem jointError {ι : Type*} (s : Finset ι) (p d : ι → ℝ) (k : ℝ)
    (hp : (∑ i ∈ s, p i)=1) (h : ∀ i ∈ s, d i ≤ p i*k) :
    (∑ i ∈ s, d i) ≤ k := by
  calc
    _ ≤ ∑ i ∈ s, p i*k := sum_le_sum h
    _ = k := by rw [← sum_mul, hp, one_mul]

theorem threeReturns (q₁ q₂ q₁₂ p₁ p₂ p₁₂ a : ℝ)
    (h₁ : q₁-p₁ ≤ a) (h₂ : q₂-p₂ ≤ a) (h₃ : p₁₂-q₁₂ ≤ a) :
    (1-p₁-p₂+p₁₂)-(1-q₁-q₂+q₁₂) ≤ 3*a := by linarith

theorem twoSignCode (f g : ℝ) :
    (f*g+(-f)*g+f*(-g)+(-f)*(-g))/4 = 0 := by ring

theorem equalSignCode (f : ℝ) (hf : f=1 ∨ f= -1) :
    (f*f+(-f)*(-f))/2=1 := by
  rcases hf with h|h <;> rw [h] <;> norm_num

theorem twoTestExpansion (x y : ℝ) :
    (1-x)*(1-y) = 1-x-y+x*y := by ring

theorem recordCoefficients (n p : ℝ) :
    (n*p+2*n*p)=3*n*p := by ring

-- NC82–86. Selector probabilities and trajectory costs.
theorem trajectoryStar (x y t : ℝ) (hx : x^2 ≤ t) (hy : y^2 ≤ t) :
    (x+y)^2 ≤ 4*t := by
  nlinarith [twoSteps x y]

theorem activeStar (m n r : ℝ) (hn : 0 < n) (hr : r*n=m) :
    r=m/n := by
  rw [eq_div_iff hn.ne']
  exact hr

theorem groupedTrajectory {ι : Type*} (s : Finset ι) (cost mass energy : ι → ℝ)
    (a b t : ℝ) (ha : 0 ≤ a)
    (hc : ∀ i ∈ s, cost i ≤ a * energy i + b * mass i)
    (hm : (∑ i ∈ s, mass i)=1) (he : (∑ i ∈ s, energy i) ≤ t) :
    (∑ i ∈ s, cost i) ≤ a*t+b := by
  calc
    _ ≤ ∑ i ∈ s, (a * energy i + b * mass i) := sum_le_sum hc
    _ ≤ a*t+b := by
      rw [sum_add_distrib, ← mul_sum, ← mul_sum, hm]
      nlinarith [mul_le_mul_of_nonneg_left he ha]

theorem edgeWeights {ι : Type*} (s : Finset ι) (p d : ι → ℝ) (a : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hn : (∑ i ∈ s, p i)=1)
    (hd : ∀ i ∈ s, d i ≤ a) : (∑ i ∈ s, p i*d i) ≤ a := by
  calc
    _ ≤ ∑ i ∈ s, p i*a :=
      sum_le_sum (fun i hi => mul_le_mul_of_nonneg_left (hd i hi) (hp i hi))
    _ = a := by rw [← sum_mul, hn, one_mul]

theorem trajectoryScale (a b x l v : ℝ) (hb : 0 < b) (hl : 0 < l)
    (hv : v=x*l^2*a) :
    l^2/l^4*(1+v*a/b)=1/l^2+x*a^2/b := by
  rw [hv]
  field_simp

end Closure176

#print axioms Closure176.majorityLoss
#print axioms Closure176.degreePair
#print axioms Closure176.degreeSum
#print axioms Closure176.mixedHessian
#print axioms Closure176.twoSteps
#print axioms Closure176.mixedDifference
#print axioms Closure176.wilsonDegree
#print axioms Closure176.multiplierPrimitive
#print axioms Closure176.primitiveSpectral
#print axioms Closure176.lateIntegral
#print axioms Closure176.freeCrossCancellation
#print axioms Closure176.edgeWeighted
#print axioms Closure176.bothEnds
#print axioms Closure176.productCenter
#print axioms Closure176.layerOscillation
#print axioms Closure176.concentrationBalance
#print axioms Closure176.stableBound
#print axioms Closure176.stableExclusion
#print axioms Closure176.gramBlock
#print axioms Closure176.graphCut
#print axioms Closure176.matchingDeficiency
#print axioms Closure176.matchedFraction
#print axioms Closure176.simultaneousCosts
#print axioms Closure176.matchingRetention
#print axioms Closure176.deletedRate
#print axioms Closure176.remainderRate
#print axioms Closure176.pinningEnergy
#print axioms Closure176.wordPartition
#print axioms Closure176.productTelescope
#print axioms Closure176.wordError
#print axioms Closure176.bridgeDivergence
#print axioms Closure176.bridgeReversal
#print axioms Closure176.entropyCancellation
#print axioms Closure176.currentSquare
#print axioms Closure176.mergeIdentity
#print axioms Closure176.aggregateCurrent
#print axioms Closure176.entropyBudget
#print axioms Closure176.projectedEnergy
#print axioms Closure176.tentIdentity
#print axioms Closure176.tentBranches
#print axioms Closure176.tentSpeed
#print axioms Closure176.tentEnergy
#print axioms Closure176.dyadicReparam
#print axioms Closure176.unionMask
#print axioms Closure176.unionRange
#print axioms Closure176.plateauRatio
#print axioms Closure176.envelopeBound
#print axioms Closure176.multiplierConvolution
#print axioms Closure176.geometricTail
#print axioms Closure176.currentSum
#print axioms Closure176.retainedPair
#print axioms Closure176.coreFlow
#print axioms Closure176.rotatingStar
#print axioms Closure176.liftCost
#print axioms Closure176.magneticDeficit
#print axioms Closure176.fluxRatio
#print axioms Closure176.positiveHeat
#print axioms Closure176.formalZero
#print axioms Closure176.isingCovariance
#print axioms Closure176.twoModes
#print axioms Closure176.listOverflow
#print axioms Closure176.kernelContraction
#print axioms Closure176.rawTVSandwich
#print axioms Closure176.productAgreement
#print axioms Closure176.repeatedOutput
#print axioms Closure176.rotationError
#print axioms Closure176.unionOfFour
#print axioms Closure176.pairCounting
#print axioms Closure176.jointReturn
#print axioms Closure176.sixPairs
#print axioms Closure176.gramFiltered
#print axioms Closure176.dominatedProduct
#print axioms Closure176.meanSquare
#print axioms Closure176.binaryMoment
#print axioms Closure176.polynomialBase
#print axioms Closure176.polynomialGrowth
#print axioms Closure176.binomialTail
#print axioms Closure176.polynomialError
#print axioms Closure176.propagationLower
#print axioms Closure176.jointError
#print axioms Closure176.threeReturns
#print axioms Closure176.twoSignCode
#print axioms Closure176.equalSignCode
#print axioms Closure176.twoTestExpansion
#print axioms Closure176.recordCoefficients
#print axioms Closure176.trajectoryStar
#print axioms Closure176.activeStar
#print axioms Closure176.groupedTrajectory
#print axioms Closure176.edgeWeights
#print axioms Closure176.trajectoryScale
