import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity
import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/- Scalar checks for ME1–64. No geometric or physical inputs are assumed. -/
noncomputable section
namespace Mesh182



-- ME3–11. Probability, angular errors, and row congestion.
theorem binVariance (p : ℝ) : p*(1-p) ≤ 1/4 := by
  nlinarith [sq_nonneg (2*p-1)]

theorem binRange (h : ℝ) (hl : -1 ≤ h) (hu : h ≤ 1) :
    1/4 ≤ (2+h)/4 ∧ (2+h)/4 ≤ 3/4 := by constructor <;> linarith

theorem centeredScore (a n h : ℝ) :
    (-a)*(2-h)+(n-a)*(2+h) = n*h-(4*a-2*n) := by ring

theorem binDenominator (h : ℝ) (hl : -1 ≤ h) (hu : h ≤ 1) :
    1 ≤ (2+h)^2 ∧ (2+h)^2 ≤ 9 := by constructor <;> nlinarith

theorem countCurvature (a n u v : ℝ) (ha : 0 ≤ a) (hn : a ≤ n)
    (hu : 1/9 ≤ u) (hv : 1/9 ≤ v) (hu' : u ≤ 1) (hv' : v ≤ 1) :
    n/9 ≤ a*u + (n-a)*v ∧ a*u + (n-a)*v ≤ n := by
  constructor
  · linarith [mul_le_mul_of_nonneg_left hu ha,
      mul_le_mul_of_nonneg_left hv (sub_nonneg.mpr hn)]
  · linarith [mul_le_mul_of_nonneg_left hu' ha,
      mul_le_mul_of_nonneg_left hv' (sub_nonneg.mpr hn)]

theorem normalization (x y z : ℝ) (h : x ≤ y+z) (k : z ≤ y) : x ≤ 2*y := by linarith

theorem threeTerms (x y z : ℝ) :
    (x+y+z)^2 ≤ 3*(x^2+y^2+z^2) := by
  linarith [sq_nonneg (x-y), sq_nonneg (y-z), sq_nonneg (z-x)]

theorem rowCost (x y z f g d : ℝ)
    (a : x^2 ≤ 4*d*f) (b : y^2 ≤ 4*d^2*g) :
    (x+y+z)^2 ≤ 12*d*f+12*d^2*g+3*z^2 := by
  linarith [threeTerms x y z]

theorem columnCost (d f g h : ℝ) (s : ℕ) :
    d*(d^(s+1)*f)+d^2*(d^s*g)+d^(s+1)*h
      = d^(s+2)*(f+g)+d^(s+1)*h := by ring

theorem witnessCut (x y r : ℝ) (h : r ≤ x+y) : r/2 ≤ x ∨ r/2 ≤ y := by
  rcases le_total (r/2) x with a|a
  · exact Or.inl a
  · exact Or.inr (by linarith)

theorem witnessSquare (x r f d : ℝ) (hr : 0 ≤ r)
    (h : r/2 ≤ x) (k : x^2 ≤ d^2*f) : r^2 ≤ 4*d^2*f := by nlinarith

theorem momentThreshold (d : ℝ) (s : ℕ) :
    d^(2*s+6) = d^(2*(s+1)+2)*d^2 := by
  rw [← pow_add]
  congr 1

theorem selectedBlocks (n a b : ℝ) (h : n ≤ 81*a) (k : a ≤ 4*b) :
    n ≤ 324*b := by linarith

theorem momentSlack (t d c k : ℝ) (h : c*d^2+k ≤ t) :
    c*d^2-t ≤ -k := by linarith

-- ME12–20. Quadratic form, localization, insertion and connectivity.
theorem angularCost (x y : ℝ) (hy : 0 ≤ y) (h : y ≤ 2*x) :
    y^2/4 ≤ x^2 := by nlinarith

theorem combineMass (a b m x : ℝ) (h : m*x ≤ a+b) (ha : 0 ≤ a) :
    m*x/9 ≤ a+b/9 := by linarith

theorem absorbCurvature (m z e w : ℝ) (h : m*z-e ≤ w) (k : 2*e ≤ m*z) :
    (m/2)*z ≤ w := by linarith

theorem symmetrizedWeight (a b h : ℝ) :
    (a*h+b*h)/2-h = ((a+b)/2-1)*h := by ring

theorem weightedDecay (m x a b : ℝ) (h : m*x ≤ a) (k : b ≤ m*x/2) :
    -2*(a-b) ≤ -m*x := by linarith

theorem blockSeparation (t j r : ℝ) (h : (j-1)*r-2 ≤ t)
    (hj : 2 ≤ j) (hr : 4 ≤ r) : (j-1)*r/2 ≤ t := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hj) (sub_nonneg.mpr hr)]

theorem localMixed (a b c r : ℝ) (ha : a ≤ b*r) (hb : b ≤ c*r) (hr : 0 ≤ r) :
    a ≤ c*r^2 := by linarith [mul_le_mul_of_nonneg_right hb hr]

theorem doubledCost (a b u : ℝ) (ha : -u ≤ a) (hb : a ≤ u)
    (hc : -u ≤ b) (hd : b ≤ u) : -2*u ≤ a+b ∧ a+b ≤ 2*u := by
  constructor <;> linarith

theorem expansion (a b c d : ℝ) :
    a*b = c*d + (a-c)*d + c*(b-d)+(a-c)*(b-d) := by ring

theorem openedFactor (u a b : ℝ) (hb : a*(1-2*u) ≤ b) :
    a-b ≤ 2*u*a := by nlinarith

theorem connectedLoss (p y : ℝ) (hp : 0 ≤ p) (h : 1-p ≤ y) :
    max 0 (1-y) ≤ p := max_le hp (by linarith)

theorem pathDiameter (t c n : ℝ) (hn : n ≤ c) (h : t ≤ 2*c+n+3) :
    t ≤ 3*c+3 := by linarith

theorem pathLength (t c : ℝ) (ht : 6 ≤ t) (h : t ≤ 3*c+3) :
    t/6 ≤ c := by linarith

theorem seriesTail (a b : ℝ) (ha : 0 ≤ a) (hb : b ≤ 1/2) :
    a ≤ (1-b)*(2*a) := by nlinarith

-- ME21–32. Two arcs, open end comparison and the Hilbert–Schmidt error.
theorem productIdentity (a b : ℝ) :
    1-a*b = (1-a) + a*(1-b) := by ring

theorem productLoss (a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    max 0 (1-a*b) ≤ max 0 (1-a) + max 0 (1-b) := by
  apply max_le (add_nonneg (le_max_left _ _) (le_max_left _ _))
  have h1 := le_max_right (0 : ℝ) (1-a)
  have h2 := le_max_right (0 : ℝ) (1-b)
  rcases le_total a 1 with h|h
  · rcases le_total b 1 with k|k
    · nlinarith [mul_nonneg (sub_nonneg.mpr h) (sub_nonneg.mpr k)]
    · nlinarith [mul_le_mul_of_nonneg_left k ha, le_max_left (0 : ℝ) (1-b)]
  · nlinarith [mul_le_mul_of_nonneg_right h hb, le_max_left (0 : ℝ) (1-a)]

theorem independentGuess (p q m : ℝ) (hp : p ≤ m) (hq : 0 ≤ q) :
    p*q ≤ m*q := mul_le_mul_of_nonneg_right hp hq

theorem reportBudget (d l g : ℝ) :
    d*(d^3*g*l^3) = d^4*g*l^3 := by ring

theorem traceCancellation (x a b c : ℝ) :
    (x+a)+(x+b)-2*(x+c)=a+b-2*c := by ring

theorem hsOff (x y z : ℝ) (hx : 0 ≤ x) (h : x ≤ y) :
    x^2 ≤ 2*x*z+(y-z)^2 := by
  linarith [sq_nonneg (x-(y-z)), mul_le_mul_of_nonneg_left h hx]

theorem hsSplit (x y : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) :
    x^2+y^2 ≤ (x+y)^2 := by nlinarith

theorem diagFactor (x y : ℝ) : x^2-y^2 = (x-y)*(x+y) := by ring

theorem diagTrim (x : ℝ) (h : 2 ≤ x) : 1 ≤ x-1 := by linarith

theorem restrictedSupport (x y b c : ℝ) (hb : 0 ≤ c)
    (h : b ≤ 2) (k : c ≤ 2) (hs : x^2 ≤ b*c*y^2) :
    x^2 ≤ 4*y^2 := by
  have z : b*c ≤ 4 := by nlinarith [mul_le_mul h k hb (by norm_num : (0:ℝ) ≤ 2)]
  exact hs.trans (mul_le_mul_of_nonneg_right z (sq_nonneg y))

theorem offDiagSum {ι : Type*} (s : Finset ι) (x y : ι → ℝ)
    (h : ∀ i ∈ s, (x i)^2 ≤ 4*(y i)^2) :
    ∑ i ∈ s, (x i)^2 ≤ 4*∑ i ∈ s, (y i)^2 := by
  rw [Finset.mul_sum]
  exact Finset.sum_le_sum h


-- ME33–45. Couplings, collision terms, diffuse posteriors and covers.
theorem scoreComplement (x : ℝ) : max 0 (1-x) + min 1 x = 1 := by
  rcases le_total x 1 with h|h
  · rw [min_eq_right h, max_eq_right (by linarith : 0 ≤ 1-x)]
    ring
  · rw [min_eq_left h, max_eq_left (by linarith : 1-x ≤ 0)]
    ring

theorem truncateSquare (t : ℝ) (h : 0 ≤ t) : min 1 (t*t) ≤ t := by
  rcases le_total t 1 with ht|ht
  · exact (min_le_right _ _).trans (by nlinarith)
  · exact (min_le_left _ _).trans ht

theorem matchedRow (p q t : ℝ) (ht : 0 ≤ t) : t*min p q ≤ t*p :=
  mul_le_mul_of_nonneg_left (min_le_left p q) ht

theorem matchedCol (p q t : ℝ) (ht : 0 ≤ t) : t*min p q ≤ t*q :=
  mul_le_mul_of_nonneg_left (min_le_right p q) ht

theorem matchedSquare (p q : ℝ) (hp : 0 ≤ p) (hq : 0 ≤ q) :
    (min p q)^2 ≤ p*q := by
  rcases le_total p q with h|h
  · rw [min_eq_left h]
    nlinarith
  · rw [min_eq_right h]
    nlinarith

theorem residualMass (a b r : ℝ) (h : a+r=b) : b-a=r := by linarith

theorem openComparison (p q a b : ℝ) (hp : 0 ≤ p) (hq : q ≤ b)
    (ha : p ≤ a) (hb : 0 ≤ b) : p*q ≤ a*b := by
  exact (mul_le_mul_of_nonneg_left hq hp).trans (mul_le_mul_of_nonneg_right ha hb)

theorem ratioCross (p a v w : ℝ) (hp : 0 ≤ p) (ha : p ≤ a)
    (hv : 0 ≤ v) (h : a*v = w) : p^2*v ≤ p*w := by
  rw [← h]
  linarith [mul_le_mul_of_nonneg_right ha (mul_nonneg hp hv)]

theorem cauchyPair (a b : ℝ) : 2*a*b ≤ a^2+b^2 := by nlinarith [sq_nonneg (a-b)]

theorem matchedLoss (a b r p : ℝ) (hb : b ≤ r*p)
    (ha : a ≤ b) : a ≤ r*p := ha.trans hb

theorem geometricProduct (a b t : ℝ) (ht : 0 ≤ t) :
    2*t*a*b ≤ t*(a^2+b^2) := by
  linarith [mul_le_mul_of_nonneg_left (cauchyPair a b) ht]

theorem tvMinimum (p q : ℝ) : 2*min p q = p+q-|p-q| := by
  rcases le_total p q with h|h
  · rw [min_eq_left h, abs_of_nonpos (sub_nonpos.mpr h)]
    ring
  · rw [min_eq_right h, abs_of_nonneg (sub_nonneg.mpr h)]
    ring

theorem matchCoverage (M r a : ℝ) (h : M-2*a ≤ r) :
    M-r ≤ 2*a := by linarith

theorem overlapCoverage (M r a t : ℝ) (ht : t ≤ 1) (h : M-r ≤ 2*a) :
    (1-t)*(M-r) ≤ (1-t)*(2*a) := mul_le_mul_of_nonneg_left h (sub_nonneg.mpr ht)

theorem diffuseDiagonal (p t : ℝ) (hp : 0 ≤ p) (h : p ≤ t) :
    p^2 ≤ t*p := by nlinarith

theorem diffusePairs (m a d u c : ℝ) (h : a ≥ m^2) (k : d ≤ c)
    (l : a-d ≤ u) : m^2-c ≤ u := by linarith

theorem matchedHeavy (p q t a : ℝ) (hp : 0 ≤ p) (hq : 0 ≤ q)
    (ha : a ≤ min p q) (ht : 0 ≤ t) (k : t ≤ max p q) : t*a ≤ p*q := by
  have h := (mul_le_mul_of_nonneg_left ha ht).trans
    (mul_le_mul_of_nonneg_right k (le_min hp hq))
  rcases le_total p q with z|z
  · rw [max_eq_right z, min_eq_left z] at h
    nlinarith
  · rw [max_eq_left z, min_eq_right z] at h
    exact h

theorem tailSplit (H a b u x : ℝ) (h : H ≤ a+b) (k : a ≤ u+x) :
    H ≤ x+u+b := by linarith

theorem squareLoad (m h : ℝ) (hh : 0 ≤ h) (hm : m^2 ≤ h^2/8) : m ≤ h/2 := by
  nlinarith

theorem tailForced (h z m q : ℝ) (a : h ≤ z+m+q) (b : z ≤ h/4)
    (c : m ≤ h/2) : h/4 ≤ q := by linarith

theorem tailThreshold (p t h : ℝ) (hp : h/4 ≤ p) (ht : 0 ≤ t) :
    t*h/4 ≤ t*p := by linarith [mul_le_mul_of_nonneg_left hp ht]

theorem coverSum (a b c d : ℝ) (h : a ≤ b+c) (k : b+c = 2*d) :
    a ≤ 2*d := by linarith

theorem coverSymmetry (x y a b c d : ℝ) (h : x ≤ a+d)
    (k : y ≤ b+c) (e : x=y) : x ≤ (a+b)/2+(c+d)/2 := by linarith

theorem coverDiagonal (a b : ℝ) (h : 0 ≤ a+b) : 0 ≤ (a+b)/2 := by linarith

-- ME46–48. Block table, positive spectrum and scale controls.
theorem pairKernel (a b : ℝ) : (a^2+b^2)^2-(2*a*b)^2=(a^2-b^2)^2 := by ring

theorem pairGap (a b : ℝ) : (2*a*b)^2 ≤ (a^2+b^2)^2 := by
  linarith [pairKernel a b, sq_nonneg (a^2-b^2)]

theorem twoRoot (s t p q : ℝ) :
    (p*s+q*t)*(p*s^3+q*t^3)-(p*s^2+q*t^2)^2=p*q*s*t*(s-t)^2 := by ring

theorem angularContrast (x y : ℝ) : (x+y)^2-4*x*y=(x-y)^2 := by ring

theorem threeColors : (4/3 : ℝ)^3=64/27 := by norm_num

theorem formalZero : (2:ℝ)-40*(1/20)=0 := by norm_num

theorem auxiliarySign (x y : ℝ) (h : x^2 ≤ y) : -2*(y-x^2) ≤ 0 := by linarith


-- ME49–55. Conditional resampling, sequence budgets and projection trace.
theorem resampleError (e a b d : ℝ) (ha : a ≤ e) (hb : b ≤ e)
    (hd : d ≤ a+b) : d ≤ 2*e := by linarith

theorem resampleApprox (e a b d x y : ℝ) (ha : a ≤ e+x) (hb : b ≤ e+y)
    (hd : d ≤ a+b) : d ≤ 2*e+x+y := by linarith

theorem sequenceCost {ι : Type*} (s : Finset ι) (x y e : ι → ℝ)
    (h : ∀ i ∈ s, x i ≤ 2*e i + y i) :
    ∑ i ∈ s, x i ≤ 2*(∑ i ∈ s, e i) + ∑ i ∈ s, y i := by
  rw [Finset.mul_sum, ← Finset.sum_add_distrib]
  exact Finset.sum_le_sum h

theorem collisionGuess (p m : ℝ) (hp : 0 ≤ p) (hm : p ≤ m) :
    p^2 ≤ m*p := by nlinarith

theorem pairResidual (a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) (h : a+b ≤ 1) :
    min a b ≤ a*(1-a)+b*(1-b) := by
  rcases le_total a b with k|k
  · rw [min_eq_left k]
    nlinarith [mul_nonneg hb (sub_nonneg.mpr h), mul_le_mul_of_nonneg_left k ha]
  · rw [min_eq_right k]
    nlinarith [mul_nonneg ha (sub_nonneg.mpr h), mul_le_mul_of_nonneg_left k hb]

theorem independentTarget (d u v c : ℝ) (ht : u-v ≤ d) (hu : 1-c ≤ u) :
    1-c-v ≤ d := by linarith

theorem perLabelTrace (x a p b : ℝ) (hx : 0 ≤ x) (hp : b ≤ p)
    (h : x*p = a) : x*b ≤ a := by linarith [mul_le_mul_of_nonneg_left hp hx]

theorem spectralCount (m r c n t : ℝ) (h : (m-r)*t ≤ c*n)
    (ht : 0 < t) : m-c*n/t ≤ r := by
  rw [sub_le_comm, le_div_iff₀ ht]
  exact h

theorem compression (n t a p : ℝ) (h : n-a ≤ t*n) (k : a ≤ p) :
    (1-t)*n ≤ p := by linarith

theorem transitionOverlap (e a b p q k v : ℝ)
    (he : e ≤ 2*(a+b)+v) (h : 0 ≤ p) (hk : 0 ≤ k) :
    2*e+q+k*p*e ≤ 2*(2*(a+b)+v)+q+k*p*(2*(a+b)+v) := by
  linarith [mul_le_mul_of_nonneg_left he (mul_nonneg hk h)]

theorem endpointBudget (x d v c : ℝ) (h : v ≤ x) (k : 1-c-v ≤ d) :
    1-c ≤ x+d := by linarith

-- ME56–59. Stability under discretization, including singular pairings.
theorem logBudget (b n l e : ℝ) :
    6*l^4*(4*b*e)+4*l^4*(4*n*e)=(24*b+16*n)*l^4*e := by ring

theorem fourCorner (a b c d h : ℝ) (ha : a ≤ h) (hb : b ≤ h)
    (hc : -h ≤ c) (hd : -h ≤ d) : a+b-c-d ≤ 4*h := by linarith

theorem trimMin (a b : ℝ) :
    1-min 1 (min a b) ≤ max 0 (1-a)+max 0 (1-b) := by
  have hz := le_max_left (0 : ℝ) (1-a)
  have hy := le_max_left (0 : ℝ) (1-b)
  have hx := le_max_right (0 : ℝ) (1-a)
  have hw := le_max_right (0 : ℝ) (1-b)
  rw [sub_le_comm]
  exact le_min (by linarith) (le_min (by linarith) (by linarith))

theorem dominatedLeft (x a b : ℝ) (hx : 0 ≤ x) :
    x*min 1 (min a b) ≤ x*a :=
  mul_le_mul_of_nonneg_left ((min_le_right _ _).trans (min_le_left _ _)) hx

theorem dominatedRight (x a b : ℝ) (hx : 0 ≤ x) :
    x*min 1 (min a b) ≤ x*b :=
  mul_le_mul_of_nonneg_left ((min_le_right _ _).trans (min_le_right _ _)) hx

theorem sameResidual (x y c a b : ℝ) (hx : a=x-c) (hy : b=y-c)
    (h : x=y) : a=b := by linarith

theorem truncatedScore (p t : ℝ) (hp : p ≤ 1) (ht : t ≤ 1) :
    p-t*p ≤ 1-t := by nlinarith [mul_nonneg (sub_nonneg.mpr hp) (sub_nonneg.mpr ht)]

theorem optimalChange (x y z t h : ℝ) (ha : x-z ≤ 2*t)
    (hb : z-y ≤ 4*h) : x-y ≤ 2*t+4*h := by linarith

theorem independentChange (x y z t h : ℝ) (ha : x-z ≤ 5*t)
    (hb : z-y ≤ 4*h) : x-y ≤ 5*t+4*h := by linarith

-- ME60–64. Interior collars, data processing and finite reconstruction errors.
theorem ringRadii : (9/32 : ℝ) = 27/96 ∧ (11/32 : ℝ) = 33/96 := by norm_num

theorem ringWidth (L a b : ℝ) (h : a ≤ 28*L/96) (k : 29*L/96-1 ≤ b) :
    L/96-1 ≤ b-a := by linarith

theorem ringGap (L a b : ℝ) (h : a ≤ 29*L/96) (k : 31*L/96-1 ≤ b) :
    2*L/96-1 ≤ b-a := by linarith

theorem projectionErrors (x y z a b : ℝ) (h : x-y ≤ a) (k : y-z ≤ b) :
    x-z ≤ a+b := by linarith

theorem pullback (f a : ℝ) (hf : 0 ≤ f) (hg : f ≤ 1) : f*a ≤ max 0 a := by
  rcases le_total a 0 with h|h
  · exact (mul_nonpos_of_nonneg_of_nonpos hf h).trans (le_max_left _ _)
  · exact (mul_le_of_le_one_left h hg).trans (le_max_right _ _)

theorem tensorRadius (x y z : ℝ) :
    x*y-z^2 = (x-z)*y+z*(y-z) := by ring

theorem hockeyError (x y u v k d : ℝ) (hk : 0 ≤ k)
    (h : x-u ≤ 2*d) (j : v-y ≤ 2*d) :
    (x-k*y)-(u-k*v) ≤ 2*(1+k)*d := by
  linarith [mul_le_mul_of_nonneg_left j hk]

theorem boundedLevel (x k L : ℝ) (h : k ≤ x^4) (l : x^4 ≤ L) :
    k ≤ L := h.trans l

theorem groupLower (a b c d u v : ℝ) (h : a+b ≥ 1-u)
    (k : a ≤ c+v) (l : b ≤ d+v) : c+d ≥ 1-u-2*v := by linarith

theorem squareTransfer (x y h : ℝ) (hy : 0 ≤ y) (hh : 0 ≤ h)
    (k : x^2 ≤ y^2+h^2) : x ≤ y+h := by nlinarith

#print axioms binVariance
#print axioms binRange
#print axioms centeredScore
#print axioms binDenominator
#print axioms countCurvature
#print axioms normalization
#print axioms threeTerms
#print axioms rowCost
#print axioms columnCost
#print axioms witnessCut
#print axioms witnessSquare
#print axioms momentThreshold
#print axioms selectedBlocks
#print axioms momentSlack
#print axioms angularCost
#print axioms combineMass
#print axioms absorbCurvature
#print axioms symmetrizedWeight
#print axioms weightedDecay
#print axioms blockSeparation
#print axioms localMixed
#print axioms doubledCost
#print axioms expansion
#print axioms openedFactor
#print axioms connectedLoss
#print axioms pathDiameter
#print axioms pathLength
#print axioms seriesTail
#print axioms productIdentity
#print axioms productLoss
#print axioms independentGuess
#print axioms reportBudget
#print axioms traceCancellation
#print axioms hsOff
#print axioms hsSplit
#print axioms diagFactor
#print axioms diagTrim
#print axioms restrictedSupport
#print axioms offDiagSum
#print axioms scoreComplement
#print axioms truncateSquare
#print axioms matchedRow
#print axioms matchedCol
#print axioms matchedSquare
#print axioms residualMass
#print axioms openComparison
#print axioms ratioCross
#print axioms cauchyPair
#print axioms matchedLoss
#print axioms geometricProduct
#print axioms tvMinimum
#print axioms matchCoverage
#print axioms overlapCoverage
#print axioms diffuseDiagonal
#print axioms diffusePairs
#print axioms matchedHeavy
#print axioms tailSplit
#print axioms squareLoad
#print axioms tailForced
#print axioms tailThreshold
#print axioms coverSum
#print axioms coverSymmetry
#print axioms coverDiagonal
#print axioms pairKernel
#print axioms pairGap
#print axioms twoRoot
#print axioms angularContrast
#print axioms threeColors
#print axioms formalZero
#print axioms auxiliarySign
#print axioms resampleError
#print axioms resampleApprox
#print axioms sequenceCost
#print axioms collisionGuess
#print axioms pairResidual
#print axioms independentTarget
#print axioms perLabelTrace
#print axioms spectralCount
#print axioms compression
#print axioms transitionOverlap
#print axioms endpointBudget
#print axioms logBudget
#print axioms fourCorner
#print axioms trimMin
#print axioms dominatedLeft
#print axioms dominatedRight
#print axioms sameResidual
#print axioms truncatedScore
#print axioms optimalChange
#print axioms independentChange
#print axioms ringRadii
#print axioms ringWidth
#print axioms ringGap
#print axioms projectionErrors
#print axioms pullback
#print axioms tensorRadius
#print axioms hockeyError
#print axioms boundedLevel
#print axioms groupLower
#print axioms squareTransfer

end Mesh182
