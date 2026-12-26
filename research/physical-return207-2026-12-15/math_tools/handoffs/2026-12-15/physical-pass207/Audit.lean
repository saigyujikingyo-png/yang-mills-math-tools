import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/- Finite identities in EI. The Haar cuts and spectral limits are in README.md. -/
noncomputable section
namespace Pass207
open Finset
variable {ι κ : Type*}

theorem crossRatio (a b c d x y u v : ℝ)
    (ha : a ≠ 0) (hb : b ≠ 0) (hc : c ≠ 0) (hd : d ≠ 0) :
    ((a*c*x)*(b*d*y))/((a*d*u)*(b*c*v)) = x*y/(u*v) := by field_simp

theorem bridgeFactor (p a b c : ℝ) (hc : c ≠ 0) :
    (p/(c*b))*(c/a) = p/(a*b) := by field_simp

theorem ordinaryInsertion (p d h : ℝ) (hd : d ≠ 0) :
    p*d*(h/d) = p*h := by field_simp

theorem sumCross (s : Finset ι) (t : Finset κ) (p : ι → κ → ℝ)
    (r : ι → ℝ) (c : κ → ℝ) (h : ι → κ → ℝ)
    (hr : ∀ i ∈ s, r i ≠ 0) (hc : ∀ j ∈ t, c j ≠ 0) :
    (∑ i ∈ s, ∑ j ∈ t, r i*c j*(p i j/(r i*c j)*h i j))
      = ∑ i ∈ s, ∑ j ∈ t, p i j*h i j := by
  apply sum_congr rfl
  intro i hi
  apply sum_congr rfl
  intro j hj
  have u := hr i hi
  have v := hc j hj
  field_simp

theorem finiteClosure (s : Finset ι) (t : Finset κ)
    (a : ι → ℝ) (d : ι → κ → ℝ) (b : κ → ℝ) :
    ∑ j ∈ t, (∑ i ∈ s, a i*d i j)*b j =
      ∑ i ∈ s, a i * ∑ j ∈ t, d i j*b j := by
  simp_rw [sum_mul, mul_sum, mul_assoc]
  exact sum_comm

theorem centerMass (s : Finset ι) (m : ι → ℝ)
    (hm : ∀ i ∈ s, m i ≤ 1) :
    ∑ i ∈ s, m i ≤ (s.card : ℝ) := by
  simpa using sum_le_sum hm

theorem centerPair (a b c d : ℝ) (h : a = d) (k : b = c) :
    a+b = c+d := by linarith

theorem armLoss (u v a w b : ℝ) (hu : a-4*w-b ≤ u) (hv : -w ≤ v) :
    a-5*w-b ≤ u+v := by linarith

theorem averageLoss (s : Finset ι) (d : ι → ℝ) (a b : ℝ)
    (h : ∑ i ∈ s, d i ≤ (s.card:ℝ)*b) :
    (s.card:ℝ)*(a-b) ≤ ∑ i ∈ s, max (a-d i) 0 := by
  have k := sum_le_sum (s:=s) fun i _ => le_max_left (a-d i) 0
  rw [sum_sub_distrib, sum_const, nsmul_eq_mul] at k
  linarith

theorem paidDeficit (d a T : ℝ) (ha : 0 ≤ a) (ht : 0 ≤ T) (h : -T ≤ d) :
    max (a-d) 0 ≤ a+T := by
  rw [max_le_iff]
  constructor <;> linarith

theorem twoSwaps (x y u v a b : ℝ)
    (hx : a ≤ x) (hy : a ≤ y) (hu : u ≤ b) (hv : v ≤ b) :
    2*a-2*b ≤ x+y-u-v := by linarith

theorem fourErrors (x y u v w : ℝ)
    (hx : |x| ≤ w) (hy : |y| ≤ w) (hu : |u| ≤ w) (hv : |v| ≤ w) :
    |x+y-u-v| ≤ 4*w := by
  rw [abs_le] at *
  constructor <;> linarith

theorem signedTraceCost (s : Finset ι) (a b : ι → ℝ)
    (ha : ∀ i ∈ s, 0 ≤ a i) (hb : ∀ i ∈ s, b i ≤ 1) :
    ∑ i ∈ s, a i*b i ≤ ∑ i ∈ s, a i := by
  exact sum_le_sum fun i hi => mul_le_of_le_one_right (ha i hi) (hb i hi)

theorem copyCost (x y e : ℝ) (hx : x ≤ e) (hy : y ≤ e+x) :
    x+2*y ≤ 5*e := by linarith

theorem copyExpand (u v r s a b : ℝ) :
    u*r*a-v*s*b = u*(r-s)*a+u*s*(a-b)+(u-v)*s*b := by ring

theorem parityAverage (p e o : ℝ) (h : p = e) (ho : 0 ≤ o) :
    p ≤ 2*((e+o)/2) := by linarith

theorem orbitCost (p d t : ℝ) (ht : 0 < t) (h : t*p ≤ d) :
    p ≤ d/t := (le_div_iff₀ ht).mpr (by linarith)

theorem oneBadRatio (a b t : ℝ) (hb : 0 ≤ b) (ht : 0 < t) (ht' : t ≤ 1)
    (h : a ≤ t*b ∨ b ≤ t*a) :
    (1-t)*b ≤ |a-b| := by
  rcases h with h|h
  · linarith [neg_le_abs (a-b)]
  · have k : b ≤ a := by
      by_contra! r
      linarith [mul_lt_mul_of_pos_left r ht, mul_le_of_le_one_left hb ht']
    nlinarith [le_abs_self (a-b), mul_le_mul_of_nonneg_left k ht.le]

theorem swapError (e d : ℝ) (hd : 0 ≤ d) (he' : e ≤ 1) :
    e*(5*d)+4*(2*d) ≤ 13*d := by nlinarith

theorem likelihoodIdentity (a b u v : ℝ) (hu : u ≠ 0) (hv : v ≠ 0) :
    ((a/u)*(b/v))/((b/u)*(a/v)) = (a*b)/(a*b) := by field_simp

theorem detach (x y a z : ℝ) (h : x+y ≥ a) (hy : y ≤ z) :
    a-z ≤ x := by linarith

theorem heatPair (s : Finset ι) (u v : ι → ℝ)
    (hu : ∑ i ∈ s, (u i)^2 ≤ 1) (hv : ∑ i ∈ s, (v i)^2 ≤ 1) :
    (∑ i ∈ s, u i*v i)^2 ≤ 1 := by
  refine (sum_mul_sq_le_sq_mul_sq s u v).trans ?_
  exact (mul_le_of_le_one_left (sum_nonneg fun i _ => sq_nonneg _) hu).trans hv

theorem affinityMean (x y : ℝ) (h : x+y ≠ 0) :
    ((x+y)/2)*(2*Real.sqrt (x*y)/(x+y)) = Real.sqrt (x*y) := by field_simp

theorem purityMass (a b c p : ℝ) (h : a ≤ p+(1-p)*c) (hc : c < 1)
    (ha : b ≤ a) : (b-c)/(1-c) ≤ p := by
  apply (div_le_iff₀ (by linarith : 0 < 1-c)).mpr
  linarith

theorem largestFourth (a b : ℝ) (ha : 0 ≤ a) (h : a ≤ b) :
    a^4 ≤ (b^2)^2 := by
  have k : a^2 ≤ b^2 := by nlinarith
  nlinarith [sq_nonneg (a^2), mul_le_mul_of_nonneg_right k (sq_nonneg a),
    mul_le_mul_of_nonneg_right k (sq_nonneg b)]

theorem privateReport (a b c d e : ℝ) (h : a ≤ b+c) (hb : b ≤ d) (hc : c ≤ e) :
    a ≤ d+e := by linarith

theorem rankTransport (s : Finset ι) (p a b : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) :
    (∑ i ∈ s, p i*(a i*b i))^2 ≤
      (∑ i ∈ s, p i*a i^2)*(∑ i ∈ s, p i*b i^2) := by
  have k := sum_mul_sq_le_sq_mul_sq s
    (fun i => Real.sqrt (p i)*a i) (fun i => Real.sqrt (p i)*b i)
  have he (i : ι) (hi : i ∈ s) (x y : ℝ) :
      Real.sqrt (p i)*x*(Real.sqrt (p i)*y) = p i*(x*y) := by
    calc
      _ = Real.sqrt (p i)^2*(x*y) := by ring
      _ = _ := by rw [Real.sq_sqrt (hp i hi)]
  have k₁ : (∑ i ∈ s, Real.sqrt (p i)*a i*(Real.sqrt (p i)*b i)) =
            ∑ i ∈ s, p i*(a i*b i) := sum_congr rfl fun i hi => he i hi _ _
  have k₂ (f : ι → ℝ) : (∑ i ∈ s, (Real.sqrt (p i)*f i)^2) =
            ∑ i ∈ s, p i*f i^2 := by
    apply sum_congr rfl
    intro i hi
    rw [mul_pow, Real.sq_sqrt (hp i hi)]
  rwa [k₁, k₂ a, k₂ b] at k

theorem rankThreshold (p a t n : ℝ) (ht : 0 < t) (h : t*p ≤ a) (ha : a ≤ n) :
    p ≤ n/t := (le_div_iff₀ ht).mpr (by linarith)

theorem compactMass (a p z : ℝ) (hz : 0 < z) (h : a^2 ≤ z*p) :
    a^2/z ≤ p := (div_le_iff₀ hz).mpr (by linarith)

theorem markovSum (s : Finset ι) (p f : ι → ℝ) (c : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hf : ∀ i ∈ s, c ≤ f i) :
    c*(∑ i ∈ s, p i) ≤ ∑ i ∈ s, p i*f i := by
  rw [mul_sum]
  exact sum_le_sum fun i hi => by
    rw [mul_comm]
    exact mul_le_mul_of_nonneg_left (hf i hi) (hp i hi)

theorem missingArm (h : ℝ) (hh : 2 ≤ h) : h ≤ 2*(h-1) := by linarith

theorem normalizedBridge (s : Finset ι) (a d : ι → ℝ) (m : ℝ)
    (h : ∑ i ∈ s, a i*d i = m) (hm : m ≠ 0) :
    ∑ i ∈ s, a i*d i/m = 1 := by
  simp_rw [div_eq_mul_inv]
  rw [← sum_mul, h, mul_inv_cancel₀ hm]

theorem chainSplit (p r s a b : ℝ) (hr : r ≠ 0) (hs : s ≠ 0) :
    (p/(r*s))*((r*s)/(a*b)) = p/(a*b) := by field_simp

theorem lowCost (x y u b w : ℝ) (h : x+y-u ≥ b) (hy : y ≤ w) (hu : -w ≤ u) :
    x ≥ b-2*w := by linarith

theorem shortRatio (a b : ℝ) (ha : 0 < a) :
    (a*b)/a = b := by field_simp


theorem wallSupport (a b u v : ℝ) (ha : a ≠ 0) (hb : b ≠ 0) :
    (a^2*b^2)*((u-v)/(a*b))^2 = (u-v)^2 := by field_simp

theorem hiddenProduct (s : Finset ι) (u v w : ι → ℝ)
    (hu : ∀ i ∈ s, u i ≠ 0) :
    ∑ i ∈ s, u i^2*((v i/u i)*(w i/u i)) =
       ∑ i ∈ s, v i*w i := by
  apply sum_congr rfl
  intro i hi
  have h := hu i hi
  field_simp

theorem splitLow (p e v : ℝ) (he : 0 < e)
    (h₁ : e^2*(1-p) ≤ v) (h₂ : v ≤ e^2/2) : 1/2 ≤ p := by
  apply le_of_mul_le_mul_left _ (sq_pos_of_pos he)
  linarith

theorem pairedCuts (s : Finset ι) (p q : ι → ℝ) (v : ℝ)
    (h : ∀ i ∈ s, v ≤ 2*(p i+q i))
    (hq : ∑ i ∈ s, p i = ∑ i ∈ s, q i) :
    (s.card:ℝ)*v ≤ 4*(∑ i ∈ s, p i) := by
  have k := sum_le_sum h
  rw [sum_const, nsmul_eq_mul, ← mul_sum, sum_add_distrib, ← hq] at k
  linarith

theorem interpolationPoint (g a s : ℝ) (hg : 0 < g)
    (ha : g/3 ≤ a) (hs : a ≤ s) :
    (s-a)/(s+a-g/3) ≤ 1-g/(3*s) := by
  have hs' : 0 < s := by linarith
  have hd : 0 < s+a-g/3 := by linarith
  apply (div_le_iff₀ hd).mpr
  field_simp
  nlinarith [mul_nonneg (show 0 ≤ a-g/3 by linarith) (show 0 ≤ s-g/3 by linarith)]

theorem shortInterpolation (p m r : ℝ) (hm : m*r ≤ 1/8) (hr : r ≤ 1)
    (hp : p ≤ 1/16+(m+1/16)*r) : p ≤ 1/4 := by linarith

theorem copyDensity (a b c d e f : ℝ) :
    ((c*d)/a)/((e*f)/b) = ((c/e)*(d/f))/(a/b) := by field_simp

theorem copyThreshold (a b c m : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hm : 0 < m) (hc : 1/m ≤ c) (h₁ : a ≤ m) (h₂ : b ≤ m) :
    a*b/c ≤ m^3 := by
  have hc' : 0 < c := lt_of_lt_of_le (by positivity) hc
  apply (div_le_iff₀ hc').mpr
  calc
    a*b ≤ m*m := mul_le_mul h₁ h₂ hb (ha.trans h₁)
    _ = m^3*(1/m) := by field_simp
    _ ≤ _ := mul_le_mul_of_nonneg_left hc (by positivity)

theorem pushTail (a b c d : ℝ)
    (ha : a ≤ c*b+d) (hb : c*b ≤ a/2) :
    a ≤ 2*d := by linarith

theorem truncatedMoment (s : Finset ι) (p k : ι → ℝ) (c : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hc : 0 ≤ c) (hk : ∀ i ∈ s, c ≤ k i) :
    c*(∑ i ∈ s, p i*k i) ≤ ∑ i ∈ s, p i*(k i)^2 := by
  rw [mul_sum]
  apply sum_le_sum
  intro i hi
  have h := mul_le_mul_of_nonneg_left (hk i hi) (mul_nonneg (hp i hi) (hc.trans (hk i hi)))
  linarith

theorem reportPosterior (r p a b z s : ℝ) :
    ((a*b/p)*r/z)/s = (a/s)*(b/p)*r/z := by
  field_simp

theorem reportMixture (t : Finset ι) (p a b r : ι → ℝ) (u v : ℝ)
    (hp : ∀ i ∈ t, p i ≠ 0) (hu : u ≠ 0) (hv : v ≠ 0) :
    (∑ i ∈ t, (p i*a i/u)*(p i*b i/v)/p i*r i)*(u*v)
     = ∑ i ∈ t, p i*(a i*b i*r i) := by
  rw [sum_mul]
  apply sum_congr rfl
  intro i hi
  have hi' := hp i hi
  field_simp

theorem splitInfo (x y a b c t : ℝ) (h : x = y+a+b+c) (hx : x ≤ 2*t)
    (ha : -t ≤ a) (hb : -t ≤ b) (hc : -t ≤ c) :
    y ≤ 5*t := by linarith

theorem reportLoss (p x y z r t : ℝ) (h : p = r+x+y-z)
    (hx : -t ≤ x) (hy : -t ≤ y) (hz : z ≤ 6*t) :
    r-8*t ≤ p := by linarith

theorem subfamilyReport (s : Finset ι) (p r : ι → ℝ) (a t : ℝ)
    (h : ∀ i ∈ s, r i-8*t ≤ p i)
    (hr : (s.card:ℝ)*a ≤ ∑ i ∈ s, r i) :
    (s.card:ℝ)*(a-8*t) ≤ ∑ i ∈ s, p i := by
  have k := sum_le_sum h
  rw [sum_sub_distrib, sum_const, nsmul_eq_mul] at k
  linarith

#print axioms crossRatio
#print axioms bridgeFactor
#print axioms ordinaryInsertion
#print axioms sumCross
#print axioms finiteClosure
#print axioms centerMass
#print axioms centerPair
#print axioms armLoss
#print axioms averageLoss
#print axioms paidDeficit
#print axioms twoSwaps
#print axioms fourErrors
#print axioms signedTraceCost
#print axioms copyCost
#print axioms copyExpand
#print axioms parityAverage
#print axioms orbitCost
#print axioms oneBadRatio
#print axioms swapError
#print axioms likelihoodIdentity
#print axioms detach
#print axioms heatPair
#print axioms affinityMean
#print axioms purityMass
#print axioms largestFourth
#print axioms privateReport
#print axioms rankTransport
#print axioms rankThreshold
#print axioms compactMass
#print axioms markovSum
#print axioms missingArm
#print axioms normalizedBridge
#print axioms chainSplit
#print axioms lowCost
#print axioms shortRatio
#print axioms wallSupport
#print axioms hiddenProduct
#print axioms splitLow
#print axioms pairedCuts
#print axioms interpolationPoint
#print axioms shortInterpolation
#print axioms copyDensity
#print axioms copyThreshold
#print axioms pushTail
#print axioms truncatedMoment
#print axioms reportPosterior
#print axioms reportMixture
#print axioms splitInfo
#print axioms reportLoss
#print axioms subfamilyReport

end Pass207
