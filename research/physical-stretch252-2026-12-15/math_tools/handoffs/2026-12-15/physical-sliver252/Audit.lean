import Mathlib.Analysis.MeanInequalities
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite and scalar steps only. No continuum gauge model is formalized here. -/
noncomputable section
namespace Sliver252

open Finset
variable {a b c d e f g h i j k l m n p q r s t u v w x y z : ℝ}

/- SLV3–6. Odd and even parity use the same numerator. -/
theorem orientationCost (hp : 0 < a+b) :
    2*b/(a+b) = 1-(a-b)/(a+b) := by
  field_simp
  ring

theorem parityStep :
    (1+u)*(1+v)+(1-u)*(1-v)=2*(1+u*v) ∧
    (1+u)*(1-v)+(1-u)*(1+v)=2*(1-u*v) := by
  constructor <;> ring

theorem costNumerator (he : e^2=1) :
    (1-u*e)*(1+u*e)=1-u^2 := by
  linear_combination -u^2*he

theorem unitStep (hu : 0 ≤ u) (hu' : u ≤ 1) (hp' : p ≤ 1) :
    u*p*(1-u^2) ≤ 2*(1-u) := by
  have ht : u*p ≤ 1 := by nlinarith
  have hs : 0 ≤ 1-u^2 := by nlinarith
  nlinarith [mul_le_mul_of_nonneg_right ht hs, sq_nonneg (1-u)]

theorem parityList (l : List ℝ) (hl : ∀ t ∈ l, 0 ≤ t ∧ t ≤ 1) :
    0 ≤ l.prod ∧ l.prod ≤ 1 ∧
    l.prod * (l.map (fun t => 1-t^2)).sum ≤ 2*(1-l.prod) := by
  induction l with
  | nil => simp
  | cons u l ih =>
    obtain ⟨hu, hu'⟩ := hl u (by simp)
    obtain ⟨hp, hp', hb⟩ := ih (fun t ht => hl t (by simp [ht]))
    simp only [List.prod_cons, List.map_cons, List.sum_cons]
    refine ⟨mul_nonneg hu hp, by nlinarith, ?_⟩
    have h₁ := unitStep hu hu' hp'
    have h₂ := mul_le_mul_of_nonneg_left hb hu
    linarith

theorem oddCorrection (hp : p < 1) (h : p*s ≤ 2*(1-p)) :
    s/(1-p) ≤ s+2 := by
  rw [div_le_iff₀ (by linarith)]
  linarith

theorem evenCorrection (hp : 0 ≤ p) (hs : 0 ≤ s) :
    s/(1+p) ≤ s := by
  rw [div_le_iff₀ (by linarith)]
  nlinarith

theorem energyCost (hu : 0 < u) : 1-u^2 ≤ -Real.log (u^2) := by
  linarith [Real.log_le_sub_one_of_pos (show 0 < u^2 by positivity)]

/- SLV7–10. A finite entropy tilt and the Schur bound. -/
theorem weightedPair (hf : 0 < f) (hg : 0 < g) :
    2*x*y ≤ x^2*(g/f)+y^2*(f/g) := by
  field_simp
  nlinarith [sq_nonneg (x*g-y*f)]

theorem entropyPoint (hp : 0 < p) (hq : 0 < q) (hh : 0 < h) :
    p*Real.log h-p*Real.log (p/q) ≤ q*h-p := by
  have ht := Real.log_le_sub_one_of_pos (show 0 < q*h/p by positivity)
  rw [Real.log_div (by positivity) hp.ne', Real.log_mul hq.ne' hh.ne'] at ht
  rw [Real.log_div hp.ne' hq.ne']
  have ht' := mul_le_mul_of_nonneg_left ht hp.le
  rw [mul_sub, mul_sub, mul_div_cancel₀ _ hp.ne', mul_one] at ht'
  linarith

theorem finiteTilt {ι : Type*} [Fintype ι] (p q v : ι → ℝ)
    (hp : ∀ i, 0 < p i) (hq : ∀ i, 0 < q i) (hv : ∀ i, 0 < v i)
    (hn : ∑ i, p i = 1) (hc : ∑ i, q i * v i ≤ 1) :
    ∑ i, p i*Real.log (v i) ≤ ∑ i, p i*Real.log (p i/q i) := by
  have h := sum_le_sum (s := univ) (fun i _ => entropyPoint (hp i) (hq i) (hv i))
  rw [sum_sub_distrib, sum_sub_distrib, hn] at h
  linarith

theorem subprobability (hl : 0 < l) (hd : 0 ≤ d) (h : d-Real.log l ≤ t) :
    1-l ≤ t := by
  linarith [Real.log_le_sub_one_of_pos hl]

theorem cancellation (hm : 0 < m) (h : m*d ≤ l+s+r)
    (h' : m*p ≤ -s+2) : d+p ≤ (l+r+2)/m := by
  rw [le_div_iff₀ hm]
  linarith

theorem stackPrice (hm : 0 < m) (h : d+p ≤ (l+r+2)/m) (hj : j ≤ d+p) :
    m*j-r-2 ≤ l := by
  rw [le_div_iff₀ hm] at h
  nlinarith

/- SLV11–15. The actual cross ratio and the squared-affinity prediction. -/
theorem crossed (ha : 0 < a) (hb : 0 < b)
    (hc : c^2 ≤ 1) (hk : a*c^2 ≤ b) :
    c^2 ≤ 2*b/(a+b) := by
  rw [le_div_iff₀ (by positivity)]
  nlinarith [mul_le_mul_of_nonneg_left hc hb.le]

theorem overlapProjection (hc : 0 ≤ c)
    (h : (a^2+b^2)^2 ≤ a^2+b^2+2*a*b*c) :
    a^2+b^2 ≤ 1+c := by
  have h₁ : 2*a*b*c ≤ (a^2+b^2)*c := by
    nlinarith [mul_nonneg (sq_nonneg (a-b)) hc]
  by_contra! hx
  have : 0 < (a^2+b^2)*(a^2+b^2-(1+c)) := by
    exact mul_pos (by linarith) (by linarith)
  nlinarith

theorem predictionGap (h : a^2+b^2 ≤ 1+c) :
    1-c ≤ (1-a^2)+(1-b^2) := by linarith

theorem meanSquare {ι : Type*} [Fintype ι] (p x : ι → ℝ)
    (hp : ∀ i, 0 ≤ p i) (hn : ∑ i, p i = 1) :
    (∑ i, p i*x i)^2 ≤ ∑ i, p i*(x i)^2 := by
  have aux : ∀ m : ℝ, 0 ≤ ∑ i, p i*(x i)^2 - 2*m*∑ i, p i*x i + m^2*∑ i, p i := by
    intro m
    rw [mul_sum, mul_sum, ← sum_sub_distrib, ← sum_add_distrib]
    exact sum_nonneg (fun i _ => by
      nlinarith only [mul_nonneg (hp i) (sq_nonneg (x i-m))])
  have h := aux (∑ i, p i*x i)
  rw [hn] at h
  linarith

theorem meanPrediction (h : 1-c ≤ 2*b) (hc : c^2 ≤ d^2) (hd : 0 ≤ d)
    (hb : b ≤ q+t) : 1/2-d/2-t ≤ q := by
  have : c ≤ d := by nlinarith
  linarith

theorem normalizedGap (hl : 1-d ≤ l) (hb : 1/2-e ≤ b)
    (hl' : 0 ≤ l) (he : 0 ≤ e) (hl₂ : l ≤ 1) :
    1/2-e-d/2 ≤ l*b := by
  nlinarith [mul_le_mul_of_nonneg_left hb hl', mul_le_mul_of_nonneg_right hl₂ he]

/- SLV18–21. Ground-state transform and angular loss after projection. -/
theorem edgeDifference :
    a*x^2+a*y^2-2*a*x*y=a*(x-y)^2 := by ring

theorem edgeDomination (hab : a ≤ b) : a*(x-y)^2 ≤ b*(x-y)^2 :=
  mul_le_mul_of_nonneg_right hab (sq_nonneg _)

theorem rayleighTail (h : r^2*(1-t) ≤ d) (ht : t < 1) :
    r^2 ≤ d/(1-t) := by
  rw [le_div_iff₀ (by linarith)]
  exact h

theorem angleNorm (hx : x^2+u^2=1) (hy : y^2+v^2=1) :
    (x*y+u*v)^2+(x*v-u*y)^2=1 := by
  linear_combination (y^2+v^2)*hx + hy

theorem angleLower (hx : x^2+u^2=1) (hy : y^2+v^2=1)
    (hw : t^2+r^2=1) (hr : 0 ≤ r) (ht : 0 ≤ t)
    (hx0 : 0 ≤ x) (hu : 0 ≤ u) (hh : t ≤ x*y+u*v) :
    x*t-u*r ≤ y := by
  have hq : t^2 ≤ (x*y+u*v)^2 := by nlinarith
  have hc : x*v-u*y ≤ r := by nlinarith [angleNorm hx hy]
  have he : y=x*(x*y+u*v)-u*(x*v-u*y) := by linear_combination -y*hx
  linarith [mul_le_mul_of_nonneg_left hc hu, mul_le_mul_of_nonneg_left hh hx0]

theorem bandLower (ht : 0 ≤ t) (hv : t ≤ v) (he : v^2-b ≤ e) :
    t^2-e ≤ b := by nlinarith

theorem thresholdTen (hx : 0 ≤ x) (hy : 0 ≤ y)
    (hx' : x^2=9/10) (hy' : y^2=1/10) : (x-y)^2/2=1/5 := by
  have : x=3*y := by nlinarith
  rw [this]
  nlinarith

theorem traceCompression (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : b ≤ c)
    (h : a*c^2 ≤ z*p) : a*b^2 ≤ z*p := by
  exact le_trans (mul_le_mul_of_nonneg_left (by nlinarith : b^2 ≤ c^2) ha) h

theorem normSquare (h : 0 < z) (he : 0 < e)
    (ha : e*t^2 ≤ z*p) (ht : t ≠ 0) : 0 < p := by
  have : 0 < e*t^2 := mul_pos he (sq_pos_of_ne_zero ht)
  by_contra! hp
  nlinarith

/- SLV22–23. One true bridge swap, and a finite heat-bath comparison. -/
theorem signedSwap (ha : 0 < a+b) :
    a*((a-b)/(a+b))+b*((b-a)/(a+b))
      =(a+b)*((a-b)/(a+b))^2 := by
  field_simp
  ring

theorem affinitySwap (ha : 0 < a+b) :
    1-((a-b)/(a+b))^2=4*a*b/(a+b)^2 := by
  field_simp
  ring

theorem affinityCost (h : z^2+u^2=1) (hu : 0 ≤ u) :
    z^2/2 ≤ 1-u ∧ 1-u ≤ z^2 := by
  have h' : u ≤ 1 := by nlinarith [sq_nonneg z]
  constructor <;> nlinarith [sq_nonneg (1-u)]

theorem secondMomentGap (h : p-q^2=x) (hx : 0 ≤ x) : q^2 ≤ p := by
  linarith

theorem mirrorSingle (ha : 0 ≤ a) (hb : b ≤ 1) : a*b ≤ a := by nlinarith

/- SLV24–28. The odd coin, conditional chain rule and the binary check. -/
theorem coinComparison (hp : 0 ≤ p) (hq : 0 ≤ q) (hp' : p^2=1+w)
    (hq' : q^2=1-w) : w^2/4 ≤ 2-p-q := by
  have ht : 0 ≤ p+q := by linarith
  have h₂ : p+q ≤ 2 := by nlinarith [sq_nonneg (p-q)]
  have hpq : 0 ≤ p*q := mul_nonneg hp hq
  have hpq' : p*q ≤ 1 := by nlinarith [sq_nonneg (p-q)]
  have hw : w^2=1-(p*q)^2 := by
    linear_combination q^2*hp'+(1+w)*hq'
  nlinarith [sq_nonneg (2-p-q), sq_nonneg (1-p*q)]

theorem signChain : 2-2*a*b=(2-2*a)+a*(2-2*b) := by ring

theorem fractionalEndpoint (ht : 0 ≤ t) (ht' : t ≤ 1)
    (hc : 0 ≤ c) : 0 ≤ t*c ∧ t*c ≤ c := by
  exact ⟨mul_nonneg ht hc, by nlinarith⟩

theorem binaryFactor :
    a^2*((a^2-d^2)/(a^2+d^2))^2 =
     (a*((a^2-d^2)/(a^2+d^2)))^2 := by
  ring

/- SLV29–32. Character identities and the estimate uniform in the partition. -/
theorem spinOne : 1-8*a/3+4*b/3=(4*(1-2*a+b)-1)/3 := by ring

theorem momentFour (h : 1-n*a ≤ x)
    (h' : y ≤ 1-n*(8*a/3-4*b/3)+4*n^2*a^2) :
    5/4-2*x+3*y/4 ≤ n*b+3*n^2*a^2 := by linarith

theorem squaredAffinity (ha : 0 ≤ h) (hb : h ≤ 1) : h^2 ≤ h := by
  nlinarith

theorem onePair (ha : 0 < a) (hb : 0 ≤ b)
    (ht : t^2=a*b) (ht' : 0 ≤ t) :
    a*(1-((a-b)/(a+b))^2) ≤ 4*t := by
  rw [affinitySwap (by positivity), ← mul_div_assoc, div_le_iff₀ (by positivity)]
  have h₁ : t ≤ a+b := by nlinarith [sq_nonneg (a-b)]
  have h₂ : a*t ≤ (a+b)^2 := by
    nlinarith [mul_le_mul_of_nonneg_left h₁ ha.le]
  nlinarith [mul_le_mul_of_nonneg_left h₂ ht']

theorem productLoss (l : List ℝ) (hl : ∀ t ∈ l, 0 ≤ t ∧ t ≤ 1) :
    1-l.prod ≤ (l.map (fun t => 1-t)).sum := by
  induction l with
  | nil => simp
  | cons u l ih =>
    have h := ih (fun t ht => hl t (by simp [ht]))
    obtain ⟨hu, hu'⟩ := hl u (by simp)
    have hp := (parityList l (fun t ht => hl t (by simp [ht]))).2.1
    simp only [List.prod_cons, List.map_cons, List.sum_cons]
    nlinarith [mul_nonneg (show 0 ≤ 1-u by linarith) (show 0 ≤ 1-l.prod by linarith)]

theorem partitionPower (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hx : x ≤ z) (hy : y ≤ z) : a*x+b*y ≤ (a+b)*z := by
  nlinarith

/- SLV33–40. One pair of center insertions and the common-letter argument. -/
theorem centerProduct :
    ((a+b)/2)*((x+y)/2)=((a*x+b*y)+(a*y+b*x))/4 := by ring

theorem evenIdempotent (he : e^2=1) :
    ((1+e)/2)^2=(1+e)/2 := by
  linear_combination he/4

theorem twoSectorMass (hs : 0 < s) (hz : s ≤ z) (hp : 0 ≤ p)
    (h : z*p ≤ 2*s*q) : p ≤ 2*q := by
  apply le_of_mul_le_mul_left _ hs
  nlinarith [mul_le_mul_of_nonneg_right hz hp]

theorem exclusiveProduct (hx : 0 ≤ x) (hy : 0 ≤ y) (h : x+y ≤ 1) :
    x*y ≤ 1/4 := by
  nlinarith [sq_nonneg (x-y), mul_nonneg (add_nonneg hx hy)
    (sub_nonneg.mpr h)]

theorem independentLetters (l : List (ℝ × ℝ))
    (hl : ∀ t ∈ l, 0 ≤ t.1 ∧ 0 ≤ t.2 ∧ t.1+t.2 ≤ 1) :
    (l.map Prod.fst).prod * (l.map Prod.snd).prod ≤ ((1:ℝ)/4)^l.length := by
  induction l with
  | nil => simp
  | cons t l ih =>
    obtain ⟨hx, hy, h⟩ := hl t (by simp)
    have hk := ih (fun s hs => hl s (by simp [hs]))
    have h₁ := mul_le_mul_of_nonneg_left hk (mul_nonneg hx hy)
    have h₂ := mul_le_mul_of_nonneg_right (exclusiveProduct hx hy h)
      (show (0:ℝ) ≤ (1/4:ℝ)^l.length by positivity)
    simp only [List.map_cons, List.prod_cons, List.length_cons, pow_succ]
    linarith

theorem runnerUp {n : ℕ} (hp : 0 ≤ p) (hq : p ≤ q)
    (h : p*q ≤ ((1:ℝ)/4)^n) : p ≤ ((1:ℝ)/2)^n := by
  have hh : ((1:ℝ)/4)^n = (((1:ℝ)/2)^n)^2 := by
    rw [← pow_mul, Nat.mul_comm, pow_mul]
    norm_num
  have h₁ : (0:ℝ) ≤ ((1:ℝ)/2)^n := by positivity
  rw [hh] at h
  nlinarith

theorem commonLetterGap (h₁ : 7*t/8 ≤ p) (h₂ : x ≤ t/8)
    (h₃ : p-x ≤ 2*q) (h₄ : q ≤ v+t/8) : t/4 ≤ v := by
  linarith

theorem allRooms (ht : 0 ≤ t) (h : t/4 ≤ v)
    (h' : v^2 ≤ 10*(2*n*m)*x) : t^2 ≤ 320*n*m*x := by
  nlinarith

theorem oneProjectedSide (h : t^2 ≤ 320*n*m*x)
    (h' : x ≤ 4*(p+q)) (hp : p ≤ a) (hq : q ≤ a)
    (hn : 0 ≤ n) (hm : 0 ≤ m) :
    t^2 ≤ 2560*n*m*a := by
  have h₁ : x ≤ 8*a := by linarith
  nlinarith [mul_le_mul_of_nonneg_left h₁ (mul_nonneg hn hm)]

/- SLV43–45. Scalar estimates in the finite center group. -/
theorem flatTrace (hy : 0 < y) (hr : 0 < r) (hx : y ≤ x) (hx' : x ≤ y*r)
    (hz : 8*y ≤ z) (hz' : z ≤ 8*y*r) :
    8/r ≤ z/x ∧ z/x ≤ 8*r := by
  have h : 0 < x := by linarith
  constructor
  · rw [div_le_div_iff₀ hr h]
    nlinarith
  · rw [div_le_iff₀ h]
    nlinarith

theorem defectWeight (ha : 0 < a) (hr : 1 ≤ r)
    (hz : a ≤ z) (hz' : z ≤ a*r) :
    1-a/z ≤ r-1 := by
  have h : 0 < z := by linarith
  rw [sub_le_iff_le_add, ← sub_le_iff_le_add', le_div_iff₀ h]
  nlinarith [mul_nonneg (sub_nonneg.mpr hr) (sub_nonneg.mpr hz)]

theorem fairSign (hx : x^2=1/8) (hx' : 0 ≤ x) (hr : r^2=2) (hr' : 0 ≤ r) :
    2-2*(x+x)=2-r := by
  nlinarith

theorem productContinuity (hp : p ≤ d) (hg : g ≤ p+d)
    (hr : r ≤ p+d) (hv : v ≤ p+g+r) : v ≤ 5*d := by
  linarith

theorem projectedSwapUpper (hq : q^2+t^2=1) :
    q^2 ≤ 2*(1-t) := by
  nlinarith [sq_nonneg (1-t)]

#print axioms orientationCost
#print axioms parityStep
#print axioms costNumerator
#print axioms unitStep
#print axioms parityList
#print axioms oddCorrection
#print axioms evenCorrection
#print axioms energyCost
#print axioms weightedPair
#print axioms entropyPoint
#print axioms finiteTilt
#print axioms subprobability
#print axioms cancellation
#print axioms stackPrice
#print axioms crossed
#print axioms overlapProjection
#print axioms predictionGap
#print axioms meanSquare
#print axioms meanPrediction
#print axioms normalizedGap
#print axioms edgeDifference
#print axioms edgeDomination
#print axioms rayleighTail
#print axioms angleNorm
#print axioms angleLower
#print axioms bandLower
#print axioms thresholdTen
#print axioms traceCompression
#print axioms normSquare
#print axioms signedSwap
#print axioms affinitySwap
#print axioms affinityCost
#print axioms secondMomentGap
#print axioms mirrorSingle
#print axioms coinComparison
#print axioms signChain
#print axioms fractionalEndpoint
#print axioms binaryFactor
#print axioms spinOne
#print axioms momentFour
#print axioms squaredAffinity
#print axioms onePair
#print axioms productLoss
#print axioms partitionPower
#print axioms centerProduct
#print axioms evenIdempotent
#print axioms twoSectorMass
#print axioms exclusiveProduct
#print axioms independentLetters
#print axioms runnerUp
#print axioms commonLetterGap
#print axioms allRooms
#print axioms oneProjectedSide
#print axioms flatTrace
#print axioms defectWeight
#print axioms fairSign
#print axioms productContinuity
#print axioms projectedSwapUpper

end Sliver252
