import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/- Finite implications in FE1–57. No transfer law, continuum limit or stochastic
   integral is postulated here. See README.md for the analytic hypotheses. -/
noncomputable section
namespace Lens186

-- FE3–11. Relative entropy and conditioning.
theorem logMajorant (x : ℝ) (h : 0 < x) :
    Real.log x ≤ x - 1 := Real.log_le_sub_one_of_pos h

theorem negLogBound (x : ℝ) (h : 0 < x) :
    -x * Real.log x ≤ 1 - x := by
  have a := mul_le_mul_of_nonneg_left (logMajorant x⁻¹ (inv_pos.mpr h)) h.le
  rw [Real.log_inv, mul_sub, mul_inv_cancel₀ h.ne'] at a
  linarith

theorem weightedLog {ι : Type} (s : Finset ι) (p q : ι → ℝ)
    (hp : ∀ i ∈ s, 0 < p i) (hq : ∀ i ∈ s, 0 < q i)
    (h : ∑ i ∈ s, p i = ∑ i ∈ s, q i) :
    0 ≤ ∑ i ∈ s, p i * Real.log (p i / q i) := by
  have e : ∑ i ∈ s, (p i - q i) = 0 := by rw [Finset.sum_sub_distrib, h, sub_self]
  rw [← e]
  apply Finset.sum_le_sum
  intro i hi
  have v := mul_le_mul_of_nonneg_left (logMajorant (q i / p i)
    (div_pos (hq i hi) (hp i hi))) (hp i hi).le
  rw [Real.log_div (hq i hi).ne' (hp i hi).ne', mul_sub _ (_ / _) _,
    mul_div_cancel₀ _ (hp i hi).ne'] at v
  rw [Real.log_div (hp i hi).ne' (hq i hi).ne']
  linarith

theorem overlapLog (q r x : ℝ) (hq : 0 ≤ q) (hr : q ≤ r) (hx : 0 < x) :
    q * Real.log x ≤ r * (x-1) + (r-q) := by
  linarith [mul_le_mul_of_nonneg_left (logMajorant x hx) hq,
    mul_le_mul_of_nonneg_right hr hx.le]

theorem conditionalSplit (joint label errY errZ errBoth : ℝ) :
    joint - label + errY + errZ - errBoth =
      joint - (label-errY-errZ+errBoth) := by ring

theorem posteriorIdentity (p a b c j y z : ℝ)
    (hp : p ≠ 0) (ha : a ≠ 0) (hb : b ≠ 0)
    (hc : c ≠ 0) (hj : j ≠ 0) (hy : y ≠ 0) (hz : z ≠ 0) :
    (j/(y*z))*p/((p*a/y)*(p*b/z)) = (c/(a*b))/(p*c/j) := by
  field_simp

theorem posteriorRemainder (ell i k hy hz h pair err : ℝ)
    (a : |k - ell| ≤ err) (b : 0 ≤ pair) (c : pair ≤ err)
    (d : 0 ≤ h) (e : h ≤ err) (f : i = k-hy-hz+h+pair) :
    |i - (ell-hy-hz)| ≤ 3*err := by
  rw [abs_le] at a ⊢
  constructor <;> linarith

theorem deficitSplit (b l : ℝ) (h : 0 ≤ b) :
    max (b+l) 0 ≤ b + max l 0 := by
  exact max_le (add_le_add le_rfl (le_max_left _ _))
    (add_nonneg h (le_max_right _ _))

theorem positiveLog (x : ℝ) (h : 0 < x) :
    Real.log x ≤ x / Real.exp 1 := by
  have t := logMajorant (x / Real.exp 1) (by positivity)
  rw [Real.log_div h.ne' (Real.exp_pos 1).ne', Real.log_exp] at t
  linarith

theorem reverseGap (R I l q o hy hz e : ℝ)
    (h : R ≥ l-2*q-e) (k : I ≤ l-o-hy-hz+e) :
    R-I ≥ o+hy+hz-2*q-2*e := by linarith

-- FE12–22. Rank and survival gains, normalization on a single common section.
theorem cover (c l d : ℝ) (hl : 0 ≤ l) (hd : d ≤ 1/2) :
    d*l < c ∨ c ≤ (1-d)*l := by
  by_cases h : d*l < c
  · exact Or.inl h
  · right
    nlinarith

theorem posteriorSmall (q r c : ℝ) (h : q ≤ r+c)
    (k : r ≤ -c*4) : q ≤ -3*c := by linarith

theorem fourFlips (q a b c : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c) :
    q / 4 ≤ (q+a+b+c)/4 := by linarith

theorem stepSquares (x a c y : ℝ) (ha : 0 ≤ a) (hc : 0 ≤ c)
    (hs : a ≤ c) (h : y ≤ x^2 / 4 + 3*(a^2)/4) :
    y ≤ x^2/4 + 3*(c^2)/4 := by nlinarith

theorem contraction (x a z e t : ℝ) (he : 0 ≤ e)
    (hz : 0 ≤ z) (hs : a^2 ≤ (1-t)*x^2) (heq : z^2 = (1-3*t/4)*x^2) :
    x^2/4 + 3*(a+e)^2/4 ≤ (z+e)^2 := by
  have q : (3:ℝ)/4*a ≤ z := by
    by_contra! h
    linarith [mul_pos (sub_pos.mpr h) (show 0 < (3:ℝ)/4*a+z by linarith),
      sq_nonneg x, sq_nonneg a]
  linarith [mul_le_mul_of_nonneg_right q he, sq_nonneg e]

theorem exponentialLoss (t : ℝ) :
    1-3*t/4 ≤ Real.exp (-3*t/4) := by linarith [Real.add_one_le_exp (-3*t/4)]

theorem survivalRecursion (u : ℕ → ℝ) (q e : ℝ) (hq : 0 ≤ q) (hq' : q ≤ 1)
    (he : 0 ≤ e) (h : u 0 ≤ 1) (hs : ∀ k, u (k+1) ≤ q*u k + e) (n : ℕ) :
    u n ≤ q^n + (n:ℝ)*e := by
  induction n with
  | zero => simpa using h
  | succ k ih =>
    have a := mul_le_mul_of_nonneg_left ih hq
    have b := mul_le_mul_of_nonneg_right hq' (show 0 ≤ (k:ℝ)*e by positivity)
    rw [pow_succ, Nat.cast_succ]
    linarith [hs k]

theorem twoSquares (a b : ℝ) : (a+b)^2 ≤ 2*(a^2+b^2) := by
  linarith [sq_nonneg (a-b)]

theorem anchoredHit (t n : ℝ) (hn : 0 < n) :
    t * Real.exp (-(3*n*t/4)) ≤ 4/(3*n) := by
  rw [Real.exp_neg, ← div_eq_mul_inv]
  apply (div_le_div_iff₀ (Real.exp_pos _) (by positivity)).mpr
  linarith [Real.add_one_le_exp (3*n*t/4)]

theorem bridgeLeak (w f : ℝ) (h : w ≤ f/2) (hf : 0 ≤ f) :
    f^2 ≤ 4*(w-f)^2 := by nlinarith

theorem eventTransfer (p q : ℝ) :
    p^2 ≤ 2*q^2+2*(p-q)^2 := by linarith [sq_nonneg (p-2*q)]

theorem unionBudget (k d : ℝ) (h : 2 ≤ k*d/4) :
    1-k*d/4 ≤ -1 := by linarith

theorem sectionIdentity (s t u v w m l : ℝ) (hs : s ≠ 0)
    (ht : t ≠ 0) (hm : m ≠ 0) :
    ((u*v)/m)*(l*w*m/(s*t))*s*t = u*v*w*l := by field_simp

theorem sectionBound (u v w : ℝ)
    (hu : 0 ≤ u) (hv : 0 ≤ v) (u2 : u ≤ 2) (v2 : v ≤ 2) (w2 : w ≤ 2) :
    u*v*w ≤ 8 := by
  have a := mul_le_mul u2 v2 hv (by norm_num)
  linarith [mul_le_mul_of_nonneg_left w2 (mul_nonneg hu hv)]

theorem cubeWeight (x s t : ℝ) (hs : s ≠ 0) (ht : t ≠ 0) :
    (x*s*t)*s⁻¹*t⁻¹=x := by field_simp

theorem threeHolder (x y z : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) (hz : 0 ≤ z) :
    3*x*y*z ≤ x^3+y^3+z^3 := by
  have h := mul_nonneg (show 0 ≤ x+y+z by linarith)
    (show 0 ≤ (x-y)^2+(y-z)^2+(z-x)^2 by positivity)
  linarith

theorem selectedColumn (l x y : ℝ) :
    max (l-max x y) 0 ≤ max (l-x) 0 := by
  exact max_le_max (sub_le_sub_left (le_max_left _ _) _) le_rfl

theorem intersectionBudget (u v p q d l : ℝ) (hu : u ≥ l*p-d)
    (hv : v ≥ l*q-d) : u+v ≥ l*(p+q)-2*d := by linarith

-- FE23–36. Local prediction estimates and time change.
theorem orientedLog (u v : ℝ) :
    (u-v)*u - (u^2-v^2)/2 = (u-v)^2/2 ∧
    (u-v)*v - (u^2-v^2)/2 = -(u-v)^2/2 := by constructor <;> ring

theorem predictionDrift (x y a b : ℝ) :
    2*(x-y)*(a*(y-x)-b*(y-y)) = -2*a*(x-y)^2 ∧
    2*(x-y)*(a*(x-x)-b*(x-y)) = -2*b*(x-y)^2 := by constructor <;> ring

theorem unitCovariance (x : ℝ) : 1-x^2 ≤ 2*(1-x) := by
  linarith [sq_nonneg (1-x)]

theorem fieldLength (h b x : ℝ) (hh : 24*b ≤ h) (hx : h/2 ≤ x) :
    h/4 ≤ x-6*b := by linarith

theorem goodDiameter (h b : ℝ) : (12/h)*(2*(6*b)) = 144*b/h := by ring

theorem tailConstants (b h : ℝ) :
    ((144*b)^2/2)/h = 10368*b^2/h ∧ (4:ℝ)*4*16/2=128 := by
  constructor
  · ring
  · norm_num

theorem mixedCovariance (h b : ℝ) (hh : 0 < h) (k : 2^15*b^2 ≤ h) :
    12/h + (144*b/h)^2 ≤ 13/h := by
  field_simp
  nlinarith [sq_nonneg b]

theorem predictionDerivative (d u k e : ℝ)
    (hu : 0 ≤ u) (hk : d = u-2*k) (he : k ≤ e) : -2*e ≤ d := by linarith

theorem geometricMesh (d : ℝ) (h : 0 ≤ d) :
    26 * Real.log (1+d/52) ≤ d/2 := by
  linarith [logMajorant (1+d/52) (by positivity)]

theorem smallMesh (d s t : ℝ) (h : t-s ≤ d/4) :
    2*(t-s) ≤ d/2 := by linarith

theorem largeMesh (a b u : ℝ) (hab : b ≤ 2*a) (hu : u ≤ b) :
    -a/16 ≤ -u/32 := by linarith

theorem tailBudget (z : ℝ) (hz : 0 ≤ z) :
    10368*z/2^16 + z/4 + 128*z/2^16 ≤ z := by linarith

theorem pairedQuadrature (r i u x y q e g : ℝ)
    (hr : r ≤ u) (hu : u = q*x+e) (hx : x ≤ y+g)
    (hy : y ≤ q*i + e/4) (hq : 0 ≤ q) (hq' : q ≤ 2) (he : 0 ≤ e) :
    r ≤ q^2*i+q*g+2*e := by
  linarith [mul_le_mul_of_nonneg_left hx hq, mul_le_mul_of_nonneg_left hy hq,
    mul_le_mul_of_nonneg_right hq' he]

theorem stopDeviation (a z x y : ℝ) (h : x ≤ y) :
    2*x-a+z ≤ 2*y-a+z := by linarith

theorem absSplit (x : ℝ) : |x| = 2*max x 0-x := by
  rcases le_total x 0 with h | h
  · rw [max_eq_right h, abs_of_nonpos h]
    ring
  · rw [max_eq_left h, abs_of_nonneg h]
    ring

theorem reflection (x a t : ℝ) (ht : t ≠ 0) :
    x/2 - t/4 - (2*a-x)^2/(4*t) = a - (x-2*a-t)^2/(4*t) := by
  field_simp
  ring

theorem hitConvolution (a b c d e : ℝ) (h : a ≤ b+c) (k : b ≤ d+e) :
    a-d ≤ c+e := by linarith

theorem minCDF (x y z : ℝ) (h : x ≤ z ∨ y ≤ z) : min x y ≤ z := by
  rcases h with h|h
  · exact le_trans (min_le_left _ _) h
  · exact le_trans (min_le_right _ _) h

-- FE37–46. Band ratios, convexity and temperature differences.
theorem fourArcs (a b c d p q z : ℝ)
    (ha : a ≠ 0) (hc : c ≠ 0) (hp : p ≠ 0) (hq : q ≠ 0) (hz : z ≠ 0) :
    (a*b*c*d/z)/((a*p/z)*(c*q/z)) = z*(b*d)/(p*q) := by field_simp

theorem entropyPair (f g h p q x y : ℝ) :
    (f+(g-p)+(h-q))+(-f+(p-x)+(q-y)) = (g-x)+(h-y) := by ring

theorem arcIncrements (f g h p q x y : ℝ)
    (hf : f+g-p ≤ f+h-q) (hr : -f+q-y ≥ -f+p-x) :
    g-h ≤ p-q ∧ p-q ≤ x-y := by constructor <;> linarith

theorem curvature (x y g : ℝ) (hg : g^2 = x*y) :
    (x+y)^2-(2*g)^2 = (x-y)^2 := by linarith

theorem thermalCancellation (x y d : ℝ) :
    x*y-d^2 = d*(x+y-2*d)+(x-d)*(y-d) := by ring

theorem arcSlope (x y m d h : ℝ) (h0 : 0 ≤ h)
    (lo : -m*d ≤ x) (hi : y ≤ m*d) (ha : h*x ≤ d*(y-x))
    (hb : d*(y-x) ≤ h*y) :
    -(h*(m*d)) ≤ d*(y-x) ∧ d*(y-x) ≤ h*(m*d) := by
  constructor <;> linarith [mul_le_mul_of_nonneg_left lo h0,
    mul_le_mul_of_nonneg_left hi h0]

theorem stepSum (f : ℕ → ℝ) (n : ℕ) :
    ∑ j ∈ Finset.range n, (f (j+1)-f j) = f n - f 0 := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [Finset.sum_range_succ, ih]
    ring

theorem reverseIncrement (a b x y : ℝ) :
    (a-x)-(b-y) = y-x-(b-a) := by ring

theorem pathPower (x : ℝ) (hx : 1 ≤ x) (n r : ℕ) (h : r ≤ n) :
    x^r ≤ x^n := pow_le_pow_right₀ hx h

-- FE47–57. Positive paired responses and area independent cutoff.
theorem logisticDrift (p : ℝ) : -p+p*(1-p) = -p^2 := by ring

theorem logisticDerivative (p : ℝ) (hp : 0 ≤ p) (h : p ≤ 1) :
    0 ≤ 2*p^2*(1-p) ∧ 2*p^2*(1-p) ≤ 8/27 := by
  constructor
  · exact mul_nonneg (by positivity) (sub_nonneg.mpr h)
  · linarith [mul_nonneg (sq_nonneg (3*p-2)) (show 0 ≤ 3*p+1 by linarith)]

theorem softClip (a l : ℝ) (ha : 0 < a) (hl : 0 < l) :
    Real.log (1+a)-Real.log (1+a*l) =
    Real.log ((1+a)/(1+a*l)) := by
  rw [Real.log_div (by positivity) (by positivity)]

theorem softUpper (x : ℝ) (h : 0 ≤ x) : 1+x^2 ≤ (1+x)^2 := by linarith

theorem clippedRoot (x k w : ℝ) (h : x ≤ w) (hx : 0 ≤ x) (hk : 0 ≤ k) :
    (1-k*w)*x ≤ x-k*x^2 := by
  linarith [mul_le_mul_of_nonneg_left h (mul_nonneg hk hx)]

theorem clippedTail (A T a p : ℝ) (h : p^2*T=a) (k : p*(T-A)=2*a) :
    p*(A-T)+p^2*T = -a := by linarith

theorem stopChoice (x y : ℝ) :
    (x+y)^2-(x^2-y^2) = 2*y*(x+y) := by ring

theorem posteriorPair (x l : ℝ) (hx : 0 < x) (hl : 0 < l) :
    x/(1+x)-l*(x/(x+l)) = x*(1/(1+x)-l/(x+l)) := by
  field_simp

theorem derivativeSign (x y l : ℝ) (hx : 0 < x) (hy : 0 < y) (hl : 0 < l) :
    x/(x+l) - y/(y+l) = l*(x-y)/((x+l)*(y+l)) := by
  field_simp
  ring

theorem responsePair (a b x : ℝ) :
    (a-b) - x*(a-b) = (1-x)*(a-b) := by ring

theorem meshVariation (a b x y : ℝ) (ha : 0 ≤ a) (hb : a ≤ 1) (hy : |y| ≤ 1) :
    |a*x-b*y| ≤ |x-y|+|a-b| := by
  calc
    |a*x-b*y| = |a*(x-y)+(a-b)*y| := by congr 1; ring
    _ ≤ |a*(x-y)|+|(a-b)*y| := abs_add_le _ _
    _ ≤ |x-y|+|a-b| := by
      rw [abs_mul, abs_mul, abs_of_nonneg ha]
      exact add_le_add (mul_le_of_le_one_left (abs_nonneg _) hb)
        (mul_le_of_le_one_right (abs_nonneg _) hy)

theorem meshEstimate {ι : Type} (s : Finset ι) (a b : ι → ℝ) (d : ℝ)
    (hd : 0 ≤ d) (ha : ∀ i ∈ s, |a i| ≤ d*b i) (hb : ∑ i ∈ s, b i ≤ 5) :
    |∑ i ∈ s, a i| ≤ 5*d := by
  calc
    _ ≤ ∑ i ∈ s, |a i| := Finset.abs_sum_le_sum_abs _ _
    _ ≤ ∑ i ∈ s, d*b i := Finset.sum_le_sum ha
    _ ≤ 5*d := by rw [← Finset.mul_sum]; linarith [mul_le_mul_of_nonneg_left hb hd]

theorem selectedCost (l x y r : ℝ) (h : l-x ≤ r) :
    l-max x y ≤ r := by linarith [le_max_left x y]

theorem strictTrace (p q u v : ℝ) :
    (p*u+q*v)*(p*u^3+q*v^3)-(p*u^2+q*v^2)^2 = p*q*u*v*(u-v)^2 := by ring

theorem fluxTest : (2:ℝ)^6/3^3 = 64/27 := by norm_num

theorem bzTest : (2:ℝ)-40*(1/20) = 0 := by norm_num

-- FE58–63. Information projection and sensitivity to zero entries.
theorem relativeCurvature (b t : ℝ) (hb : 0 < b) (ht : 0 < t) :
    (b^2*t)/(1+b*t)^2 ≤ b/4 := by
  field_simp
  nlinarith [sq_nonneg (1-b*t), mul_nonneg hb.le (sq_nonneg (1-b*t))]

theorem residualLog (b x y : ℝ) (hb : 0 ≤ b) (hx : 0 ≤ x) (hy : x ≤ y) :
    (1+b*y)/(1+b*x) ≤ 1+b*(y-x) := by
  apply (div_le_iff₀ (by positivity)).mpr
  linarith [mul_nonneg (mul_nonneg (sq_nonneg b) hx) (sub_nonneg.mpr hy)]

theorem nestedRegularization (b d e h f : ℝ) (hb : 0 ≤ b)
    (h1 : d ≤ b/4*e) (h2 : e ≤ h*f) : d ≤ (b/4)*h*f := by
  linarith [mul_le_mul_of_nonneg_left h2 hb]

theorem collisionError {ι : Type} (s : Finset ι) (p : ι → ℝ)
    (j : ι) (hj : j ∈ s) : 1-∑ i ∈ s, (p i)^2 ≤ 2*(1-p j) := by
  have h := Finset.single_le_sum (f := fun i => (p i)^2)
    (fun i _ => sq_nonneg (p i)) hj
  linarith [sq_nonneg (1-p j)]

theorem responseInP (p r q b : ℝ) (hp : 0 < p) (hr : 0 < r)
    (hq : 0 < q) (hb : 0 < b) :
    b*p*q/(p+b*q)-b*r*q/(r+b*q) =
    (p-r)*((b*q)^2/((p+b*q)*(r+b*q))) := by
  field_simp
  ring

theorem responseInQ (p q r b : ℝ) (hp : 0 < p) (hr : 0 < r)
    (hq : 0 < q) (hb : 0 < b) :
    b*p*q/(p+b*q)-b*p*r/(p+b*r) =
    b*(q-r)*(p^2/((p+b*q)*(p+b*r))) := by
  field_simp
  ring

theorem responseLipschitz (a p q : ℝ) (ha : 0 ≤ a) (hp : 0 ≤ p) (hq : 0 ≤ q) :
    a^2 ≤ (a+p)*(a+q) := by nlinarith

theorem conditionalTV (p q a b : ℝ) (hp : 0 ≤ p) (hb : 0 ≤ b) :
    p * |a-b| ≤ |p*a-q*b| + |p-q| * b := by
  calc
    _ = |p*(a-b)| := by rw [abs_mul, abs_of_nonneg hp]
    _ = |(p*a-q*b)-(p-q)*b| := by congr 1; ring
    _ ≤ |p*a-q*b| + |(p-q)*b| := abs_sub _ _
    _ = _ := by rw [abs_mul, abs_of_nonneg hb]

theorem modulusConcavity (b t : ℝ) (hb : 0 < b) (ht : 0 < t) :
    -(b^2)/(t*(b+t)^2) ≤ 0 := by
  exact div_nonpos_of_nonpos_of_nonneg (by nlinarith) (by positivity)

theorem weightedPosteriorError (r q t a b : ℝ)
    (h : |r-q| ≤ a) (k : |q-t| ≤ b) : |r-t| ≤ a+b := by
  exact (abs_sub_le r q t).trans (add_le_add h k)

-- FE64–68. Exact four-point constants.
theorem responseLow (t : ℝ) (h : 0 ≤ t) : t^2/(1+t^2) ≤ t/2 := by
  apply (div_le_iff₀ (by positivity)).mpr
  linarith [mul_nonneg h (sq_nonneg (t-1))]

theorem responseLowCut (t c : ℝ) (ht : 0 ≤ t) (h : t ≤ 4) (hc : 0 ≤ c) :
    t^2/(1+t^2) ≤ max (t-c*t^2) 0 / 2 + 8*c := by
  have e : t^2 ≤ 16 := by nlinarith
  linarith [responseLow t ht, mul_le_mul_of_nonneg_left e hc,
    le_max_left (t-c*t^2) (0:ℝ)]

theorem responseMidCut (t c : ℝ) (ht : 4 ≤ t) (h : c*t ≤ 1/2) :
    t^2/(1+t^2) ≤ max (t-c*t^2) 0 / 2 := by
  have e : t^2/(1+t^2) ≤ 1 := by
    apply (div_le_iff₀ (by positivity)).mpr
    linarith
  linarith [mul_le_mul_of_nonneg_right h (show 0 ≤ t by linarith),
    le_max_left (t-c*t^2) (0:ℝ)]

theorem responseTail (t c : ℝ) (h : 1/2 ≤ c*t) :
    1 ≤ 4*c^2*t^2 := by
  linarith [sq_nonneg (c*t-1/2)]

theorem responseScale (x k v c t : ℝ) (hx : 0 < x) (hk : 0 < k)
    (h : t^2 = x*v/k^2) :
    k*(t-c*k/x*t^2) = k*t-c*v := by
  rw [h]
  field_simp

theorem stoppedResponse (p : ℝ) (hp : 0 ≤ p) :
    2*p^2*(1-p) ≤ 2*p^2 := by linarith [mul_nonneg (sq_nonneg p) hp]

theorem singleCut (o u : ℝ) (ho : 1 ≤ o) (hu : 0 ≤ u) (hu' : u ≤ 1) :
    1/2 ≤ o/(o+u) := by
  apply (le_div_iff₀ (by linarith)).mpr
  linarith

theorem correctOrbit (s k u : ℝ) (hs : 0 ≤ s) (hk : 0 < k)
    (hu : 0 ≤ u) (hu' : u ≤ 1) :
    s/2 ≤ s*k/(k+k*u) := by
  apply (le_div_iff₀ (by positivity)).mpr
  linarith [mul_le_mul_of_nonneg_left hu' (mul_nonneg hs hk.le)]

theorem maxResponse (a q e z d : ℝ) (h : a-q/2-z ≤ e) (k : z ≤ d) :
    d ≥ a-q/2-e := by linarith

-- FE69–73. Overlap at a fixed mixture weight.
theorem orbitCountBound (p x a : ℝ) (ha : |a| ≤ 1) :
    |(p-x)*a| ≤ |p-x| := by
  rw [abs_mul]
  exact mul_le_of_le_one_right (abs_nonneg _) ha

theorem harmonicLow (p q : ℝ) (hp : 0 < p) (hq : 0 < q) :
    min p q / 2 ≤ p*q/(p+q) := by
  apply (le_div_iff₀ (by positivity)).mpr
  linarith [mul_le_mul_of_nonneg_right (min_le_left p q) hq.le,
    mul_le_mul_of_nonneg_right (min_le_right p q) hp.le]

theorem harmonicHigh (p q : ℝ) (hp : 0 < p) (hq : 0 < q) :
    p*q/(p+q) ≤ min p q := by
  apply le_min
  · apply (div_le_iff₀ (by positivity)).mpr
    nlinarith [sq_nonneg p]
  · apply (div_le_iff₀ (by positivity)).mpr
    nlinarith [sq_nonneg q]

theorem cubicResponse (x : ℝ) (hx : 0 ≤ x) :
    x^3/(1+x^3) ≤ x := by
  apply (div_le_iff₀ (by positivity)).mpr
  rcases le_total x 1 with h | h
  · have h2 : x^2 ≤ 1 := by nlinarith
    linarith [mul_le_mul_of_nonneg_right h2 hx, sq_nonneg (x^2)]
  · linarith [mul_le_mul_of_nonneg_right h (show 0 ≤ x^3 by positivity)]

theorem unitPosterior (p q : ℝ) (hp : 0 < p) (hq : 0 < q) :
    p*(q/p)/(1+q/p) = p*q/(p+q) := by field_simp

theorem fixedResponse (p : ℝ) :
    -p*(1-p)+p*(1-p)*(1-2*p) = -2*p^2*(1-p) := by ring

theorem stopShortfall (a b r : ℝ) (ha : a ≤ r) (hb : 0 ≤ b) :
    a-b ≤ r := by linarith

theorem gaussianCauchy (m : ℝ) (h : 1 ≤ m*7) : 1-m ≤ 6/7 := by linarith

theorem gaussianTilt : Real.exp (-(1/4:ℝ)) ≤ 4/5 := by
  rw [Real.exp_neg, inv_eq_one_div]
  apply (div_le_iff₀ (Real.exp_pos _)).mpr
  linarith [Real.add_one_le_exp (1/4:ℝ)]

theorem fixedBenchmark (a b : ℝ) (hb : 0 ≤ b)
    (h : a ≤ 4/5) (k : b ≤ 6/7) :
    11/70 ≤ 1/2 - a*b/2 := by
  linarith [mul_le_mul h k hb (show (0:ℝ) ≤ 4/5 by norm_num)]

#print axioms logMajorant
#print axioms negLogBound
#print axioms weightedLog
#print axioms overlapLog
#print axioms conditionalSplit
#print axioms posteriorIdentity
#print axioms posteriorRemainder
#print axioms deficitSplit
#print axioms positiveLog
#print axioms reverseGap
#print axioms cover
#print axioms posteriorSmall
#print axioms fourFlips
#print axioms stepSquares
#print axioms contraction
#print axioms exponentialLoss
#print axioms survivalRecursion
#print axioms twoSquares
#print axioms anchoredHit
#print axioms bridgeLeak
#print axioms eventTransfer
#print axioms unionBudget
#print axioms sectionIdentity
#print axioms sectionBound
#print axioms cubeWeight
#print axioms threeHolder
#print axioms selectedColumn
#print axioms intersectionBudget
#print axioms orientedLog
#print axioms predictionDrift
#print axioms unitCovariance
#print axioms fieldLength
#print axioms goodDiameter
#print axioms tailConstants
#print axioms mixedCovariance
#print axioms predictionDerivative
#print axioms geometricMesh
#print axioms smallMesh
#print axioms largeMesh
#print axioms tailBudget
#print axioms pairedQuadrature
#print axioms stopDeviation
#print axioms absSplit
#print axioms reflection
#print axioms hitConvolution
#print axioms minCDF
#print axioms fourArcs
#print axioms entropyPair
#print axioms arcIncrements
#print axioms curvature
#print axioms thermalCancellation
#print axioms arcSlope
#print axioms stepSum
#print axioms reverseIncrement
#print axioms pathPower
#print axioms logisticDrift
#print axioms logisticDerivative
#print axioms softClip
#print axioms softUpper
#print axioms clippedRoot
#print axioms clippedTail
#print axioms stopChoice
#print axioms posteriorPair
#print axioms derivativeSign
#print axioms responsePair
#print axioms meshVariation
#print axioms meshEstimate
#print axioms selectedCost
#print axioms strictTrace
#print axioms fluxTest
#print axioms bzTest
#print axioms relativeCurvature
#print axioms residualLog
#print axioms nestedRegularization
#print axioms collisionError
#print axioms responseInP
#print axioms responseInQ
#print axioms responseLipschitz
#print axioms conditionalTV
#print axioms modulusConcavity
#print axioms weightedPosteriorError
#print axioms responseLow
#print axioms responseLowCut
#print axioms responseMidCut
#print axioms responseTail
#print axioms responseScale
#print axioms stoppedResponse
#print axioms singleCut
#print axioms correctOrbit
#print axioms maxResponse
#print axioms orbitCountBound
#print axioms harmonicLow
#print axioms harmonicHigh
#print axioms cubicResponse
#print axioms unitPosterior
#print axioms fixedResponse
#print axioms stopShortfall
#print axioms gaussianCauchy
#print axioms gaussianTilt
#print axioms fixedBenchmark

end Lens186
