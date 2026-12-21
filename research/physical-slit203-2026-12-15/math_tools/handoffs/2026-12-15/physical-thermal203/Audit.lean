import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Ring.Finset

/- Only scalar and finite-sum checks for ET. No limiting or Wilson claim is formalised. -/
noncomputable section
namespace Thermal203
open Finset
variable {ι : Type*}

theorem centeredSquare (x a : ℝ) :
    (x-a)^2 = x^2-2*a*x+a^2 := by ring

theorem weightedVariance (s : Finset ι) (p x : ι → ℝ) (a : ℝ)
    (hm : ∑ i ∈ s, p i = 1) (ha : ∑ i ∈ s, p i*x i = a) :
    (∑ i ∈ s, p i*(x i-a)^2) = (∑ i ∈ s, p i*x i^2)-a^2 := by
  have h : ∀ i, p i*(x i-a)^2 = p i*x i^2-2*a*(p i*x i)+a^2*p i := by
    intro i
    ring
  simp only [h, sum_add_distrib, sum_sub_distrib, ← mul_sum, hm, ha]
  ring

theorem curvature (T a b r : ℝ) :
    T*b+T^2*r-(T*a)^2 = T*b+T^2*(r-a^2) := by ring

theorem curvatureFloor (T v b m : ℝ) (ht : 0 ≤ T) (hv : 0 ≤ v) (h : m ≤ b) :
    T*m ≤ T^2*v+T*b := by
  exact le_add_of_nonneg_of_le (mul_nonneg (sq_nonneg _) hv) (mul_le_mul_of_nonneg_left h ht)

theorem classDomination (p f r : ℝ) (hp : 0 < p) (hf : 0 ≤ f)
    (h : 1 ≤ 2*r*p) : f/p ≤ 2*r*f := by
  apply (div_le_iff₀ hp).mpr
  nlinarith [mul_le_mul_of_nonneg_right h hf]

theorem posteriorHigh (m q δ : ℝ) (h : m ≤ q+δ) (h' : 2*q ≤ m) :
    m ≤ 2*δ := by linarith

theorem rectangleOdds (p q r h : ℝ) (hp : 0 < p) (hq : 0 < q) (hr : 0 < r) :
    (h/p)/((q/p)*(r/p)) = h*p/(q*r) := by
  field_simp

theorem affinityProduct (a b c d : ℝ) :
    (a*b)*(c*d)=(a*d)*(c*b) := by ring

theorem affinityRatio (x a b c d : ℝ)
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) :
    x/(a*d)=(x/(b*c))*(b*c/(a*d)) := by
  field_simp

theorem mixedCoefficient (a b c : ℝ) :
    (1+a+b+c)-(1+a)*(1+b) = c-a*b := by ring

theorem squaredError (x u v : ℝ) :
    (x-u-v)^2 = (x-u)^2-2*(x-u)*v+v^2 := by ring

theorem modalLoss (T l : ℝ) (hl : 0 < l) :
    (T/l^3)^4/l^2 = T^4/l^14 := by
  field_simp

theorem mixedMoment (p k l u v : ℝ) :
    p*(k*u)*(l*v)=(p*k*l)*(u*v) := by ring

theorem residualPair (r x y : ℝ) (h : r = x-y) :
    (x-y)^2 = 2*r*(x-y)-r^2 := by
  rw [h]
  ring

theorem conditionalRatio (a b c d : ℝ) :
    (a-b)-(c-d) = (a+d)-(b+c) := by ring

theorem cancelReference (x y p q a b c d : ℝ) :
    (a-x-p)+(b-y-q)-(c-x-q)-(d-y-p)=a+b-c-d := by ring

theorem crossedOdds (a b c d L w : ℝ) (ha : L-w ≤ a) (hb : L-w ≤ b)
    (hc : c ≤ w) (hd : d ≤ w) : 2*L-4*w ≤ a+b-c-d := by linarith

theorem shortOdds (a b c d L w : ℝ) (ha : L-2*w ≤ a) (hb : L-2*w ≤ b)
    (hc : c ≤ w) (hd : d ≤ w) : 2*L-6*w ≤ a+b-c-d := by linarith

theorem diagonalMargin (L w x : ℝ) (hL : 8*w ≤ L) (hw : 0 < w) (hx : x ≤ w) :
    x+w+w < L-w-w := by linarith

theorem rankProduct (m a b r : ℝ) (hb : 0 ≤ b) (hr : 0 ≤ r)
    (h : m ≤ a*b) (hm : r^2 < m) : r < a ∨ r < b := by
  by_contra! h'
  have t := mul_le_mul h'.1 h'.2 hb hr
  nlinarith

theorem proximity (u : ℝ) (h : 2-2*u ≤ (1/2:ℝ)^2) : (7/8:ℝ) ≤ u := by
  linarith

theorem lossFromProjection (u v : ℝ) (hu : (7/8:ℝ) ≤ u) (hv : v ≤ (1/8:ℝ)) :
    (3/4:ℝ) ≤ u-v := by linarith

theorem pairMarkov (x d : ℝ) (h : x/4 ≤ 12*d) : x ≤ 48*d := by linarith

theorem shortMarkov (x d q : ℝ) (hq : 0 < q) (h : x/(3*q)^2 ≤ 12*d) :
    x ≤ 108*d*q^2 := by
  have t := (div_le_iff₀ (by positivity : 0 < (3*q)^2)).mp h
  linarith

theorem orbitDistance (q m d : ℝ) (hq : 0 < q) (hm : m ≤ q)
    (hd : 0 ≤ d) (h : 1 ≤ m*d) : 1/q ≤ d := by
  apply (div_le_iff₀ hq).mpr
  nlinarith [mul_le_mul_of_nonneg_right hm hd]

theorem disjointBall (q x y : ℝ) (hq : 0 < q)
    (hx : x ≤ 1/(3*q)) (hy : y ≤ 1/(3*q)) : x+y < 1/q := by
  have t : 1/(3*q)+1/(3*q) < 1/q := by
    field_simp
    norm_num
  linarith

theorem inputLogs (y s l w : ℝ) (hy : l-w ≤ y) (hs : l-w ≤ s) :
    l-2*w ≤ y+s-l := by linarith

theorem conditionalInformation (u v o i j r a z f g : ℝ) :
    (z-u-v)+(r-z-o)+(a-i-j-o)-(f-u-j-o)-(g-i-v-o)
      = r+a-f-g := by ring

theorem densityComparison (I a b f j L w c : ℝ) (hi : L-2*w ≤ I)
    (ha : -w ≤ a) (hb : -w ≤ b) (hf : f ≤ c) (hj : j ≤ c) :
    L-4*w-2*c ≤ I+a+b-f-j := by linarith

theorem entropyLower (p b d e : ℝ) (hb : 0 ≤ b) (hp : 1-e ≤ p)
    (h : p*b-1 ≤ d) : (1-e)*b-1 ≤ d := by
  linarith [mul_le_mul_of_nonneg_right hp hb]

theorem continuousDifference (a b c d : ℝ) :
    a+b-c-d = (a-d)-(c-b) := by ring

theorem magneticCancellation (m a b c d : ℝ) :
    (m/2+a)+(m/2+b)-(m/2+c)-(m/2+d)=a+b-c-d := by ring

theorem fisher (b n u x : ℝ) (hb : 0 < b) :
    (n^2/b)*(u*b*x/2)^2=(n^2*b/4)*u^2*x^2 := by
  field_simp
  ring

theorem predictedGain (s : Finset ι) (p j : ι → ℝ) (x y : ℝ)
    (h : ∑ i ∈ s, p i*(j i-x)=0) :
    (∑ i ∈ s, p i*(j i-y)^2) =
      (∑ i ∈ s, p i*(j i-x)^2)+(∑ i ∈ s, p i*(x-y)^2) := by
  have e : ∀ i, p i*(j i-y)^2 =
      p i*(j i-x)^2+p i*(x-y)^2+2*(x-y)*(p i*(j i-x)) := by
    intro i
    ring
  simp only [e, sum_add_distrib, ← mul_sum, h, mul_zero, add_zero]

theorem disjointGaps (s : Finset ι) (x : ι → ℝ) (a : ℝ)
    (h : ∀ i ∈ s, a ≤ x i) : (s.card:ℝ)*a ≤ ∑ i ∈ s, x i := by
  simpa using sum_le_sum (s := s) (f := fun _ => a) h

theorem smallDenominator (b x y q : ℝ) (hb : 0 ≤ b) (hx : b ≤ x) (hy : y ≤ x)
    (hq : 2 ≤ q) : b/2 ≤ x-y/q := by
  have hp : 0 < q := by linarith
  have t : y/q ≤ x/2 := by
    apply (div_le_iff₀ hp).mpr
    nlinarith [mul_le_mul_of_nonneg_left hq (show 0 ≤ x by linarith)]
  linarith

theorem largeDenominator (b x y : ℝ) (hx : 4*x ≤ b) (hy : 4*y ≤ b) :
    -b+x+y ≤ -b/2 := by linarith

theorem complexLoss (u v x y b : ℝ) (hb : 0 ≤ b) :
    b*((u-v)^2+(x-y)^2)/16 ≤ b*(u-v)^2/8+b*((x-y)/2)^2/4 := by
  nlinarith [mul_nonneg hb (sq_nonneg (u-v))]

theorem couplingSquared (x y z : ℝ) :
    (x-z)^2 ≤ 2*(x-y)^2+2*(y-z)^2 := by nlinarith [sq_nonneg (x-2*y+z)]

theorem spectralTail (s : Finset ι) (p q x : ι → ℝ) (a : ℝ)
    (h : ∀ i ∈ s, p i ≤ a*q i) :
    (∑ i ∈ s, p i*x i^2) ≤ a*∑ i ∈ s, q i*x i^2 := by
  rw [mul_sum]
  apply sum_le_sum
  intro i hi
  rw [← mul_assoc]
  exact mul_le_mul_of_nonneg_right (h i hi) (sq_nonneg _)

theorem normalizeLowWeight (x y e v : ℝ) (hy : 0 < y)
    (hx : x*y ≤ 2*e) (he : 2*e ≤ v*y) : x ≤ v :=
  le_of_mul_le_mul_right (hx.trans he) hy

theorem weightedBlock (d y e w z : ℝ) (hw : 0 ≤ w)
    (hz : z = w*y) (h : d*y ≤ 2*e) : z*d ≤ 2*w*e := by
  rw [hz]
  nlinarith [mul_le_mul_of_nonneg_left h hw]

theorem commonMargin (c x u v : ℝ) (hc : 32*c ≤ x) (hu : u ≤ 4*c) (hv : v ≤ c) :
    u-x ≤ -28*c ∧ -6*c+v ≤ -5*c := by
  constructor <;> linarith

theorem squareRootWeight (x y : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) :
    (x-y)^2 ≤ |x^2-y^2| := by
  by_cases h : y ≤ x
  · exact le_trans (by nlinarith [mul_le_mul_of_nonneg_right h hy] : (x-y)^2 ≤ x^2-y^2)
      (le_abs_self _)
  · push Not at h
    exact le_trans (by nlinarith [mul_le_mul_of_nonneg_right h.le hx] : (x-y)^2 ≤ -(x^2-y^2))
      (neg_le_abs _)

theorem spectralComparison (a b u v : ℝ) (h : u ≤ v) :
    a+b-2*v ≤ a+b-2*u := by linarith

theorem squaredListLoss (s : Finset ι) (x y : ι → ℝ) :
    (∑ i ∈ s, |x i^2-y i^2|)^2 ≤
     (∑ i ∈ s, (x i-y i)^2)*(∑ i ∈ s, (x i+y i)^2) := by
  have h := sum_mul_sq_le_sq_mul_sq s (fun i => |x i-y i|) (fun i => |x i+y i|)
  have e : ∀ i, (x i-y i)*(x i+y i) = x i^2-y i^2 := by
    intro i
    ring
  simp only [sq_abs, ← abs_mul, e] at h
  exact h

theorem modalRank (n X q w a : ℝ) (hX : 0 < X) (hq : 0 < q) (hw : 0 ≤ w)
    (ha : w ≤ 4*q*a) (hs : X*a^2 ≤ n) : w^2*X/(16*q^2) ≤ n := by
  apply (div_le_iff₀ (by positivity : 0 < 16*q^2)).mpr
  have h := mul_le_mul_of_nonneg_right (pow_le_pow_left₀ hw ha 2) hX.le
  nlinarith [mul_le_mul_of_nonneg_right hs (sq_nonneg q)]

theorem bitConvolution (x y : ℝ) :
    ((1+x)/2)*((1+y)/2)+((1-x)/2)*((1-y)/2)=(1+x*y)/2 := by ring

theorem mixedGaussian (x y z w q : ℝ) :
    x*q*y+z*q*w-x*q*w-z*q*y=(x-z)*q*(y-w) := by ring

theorem gaussianMode (n a t x : ℝ) (hn : 0 < n) (ha : 0 < a) (ht : 0 < t) :
    (1/a)^2*(2/n)*x^2/(a*t) = 2/(a^2*(n*a))*x^2/t := by
  field_simp

theorem greenDifference (r : ℝ) (hr : 0 < r) :
    (r+1/r)-2=(1-r)^2/r := by
  field_simp
  ring


#print axioms centeredSquare
#print axioms weightedVariance
#print axioms curvature
#print axioms curvatureFloor
#print axioms classDomination
#print axioms posteriorHigh
#print axioms rectangleOdds
#print axioms affinityProduct
#print axioms affinityRatio
#print axioms mixedCoefficient
#print axioms squaredError
#print axioms modalLoss
#print axioms mixedMoment
#print axioms residualPair
#print axioms conditionalRatio
#print axioms cancelReference
#print axioms crossedOdds
#print axioms shortOdds
#print axioms diagonalMargin
#print axioms rankProduct
#print axioms proximity
#print axioms lossFromProjection
#print axioms pairMarkov
#print axioms shortMarkov
#print axioms orbitDistance
#print axioms disjointBall
#print axioms inputLogs
#print axioms conditionalInformation
#print axioms densityComparison
#print axioms entropyLower
#print axioms continuousDifference
#print axioms magneticCancellation
#print axioms fisher
#print axioms predictedGain
#print axioms disjointGaps
#print axioms smallDenominator
#print axioms largeDenominator
#print axioms complexLoss
#print axioms couplingSquared
#print axioms spectralTail
#print axioms normalizeLowWeight
#print axioms weightedBlock
#print axioms commonMargin
#print axioms squareRootWeight
#print axioms spectralComparison
#print axioms squaredListLoss
#print axioms modalRank
#print axioms bitConvolution
#print axioms mixedGaussian
#print axioms gaussianMode
#print axioms greenDifference

end Thermal203
