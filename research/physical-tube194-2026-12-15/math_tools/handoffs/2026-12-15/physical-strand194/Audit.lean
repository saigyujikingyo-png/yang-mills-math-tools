import Mathlib.Analysis.MeanInequalities
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite sums, normalization, errors and permutation identities for ES.
   Integration, the Wilson geometry and spectral comparisons are in the text. -/
noncomputable section
namespace Strand194
open Finset

theorem normalizeSum {ι : Type*} (s : Finset ι) (p : ι → ℝ)
    (hn : 0 < ∑ i ∈ s, p i) :
    (∑ i ∈ s, p i / ∑ j ∈ s, p j) = 1 := by
  rw [← sum_div]
  exact div_self hn.ne'

theorem normalizeMass (n p : ℝ) (hn : 0 < n) :
    p / n - p = (p/n)*(1-n) := by
  field_simp

theorem normChange (n : ℝ) : |1-n| = |n-1| := abs_sub_comm _ _

theorem openError (n m a b : ℝ) : n*a-m*b = n*(a-b)+(n-m)*b := by ring

theorem twoEnds (a b c d : ℝ) : a*b-c*d = (a-c)*b+c*(b-d) := by ring

theorem weightedCauchy {ι : Type*} (s : Finset ι) (a p : ι → ℝ)
    (u v : ℝ) (ha : ∑ i ∈ s, (a i)^2 ≤ u) (hp : ∑ i ∈ s, (p i)^2 ≤ v) :
    (∑ i ∈ s, a i * p i)^2 ≤ u*v := by
  have h : 0 ≤ ∑ i ∈ s, (a i)^2 := sum_nonneg fun _ _ => sq_nonneg _
  have k : 0 ≤ ∑ i ∈ s, (p i)^2 := sum_nonneg fun _ _ => sq_nonneg _
  exact (sum_mul_sq_le_sq_mul_sq s a p).trans (mul_le_mul ha hp k (h.trans ha))

theorem oddDifference (a b c d : ℝ) : a*(d-c)+b*(c-d) = -(a-b)*(c-d) := by ring

theorem oddProjection (r s : ℝ) : (r*(s-(-s)) - (-r)*(s-(-s)))/2 = 2*r*s := by ring

theorem screenedSquare {ι : Type*} (s : Finset ι) (a b f : ι → ℝ)
    (ha : ∀ i ∈ s, 0 ≤ a i) (hb : ∀ i ∈ s, a i ≤ b i) :
    0 ≤ (∑ i ∈ s, a i * (f i)^2) ∧
      (∑ i ∈ s, a i * (f i)^2) ≤ ∑ i ∈ s, b i * (f i)^2 := by
  exact ⟨sum_nonneg fun i hi => mul_nonneg (ha i hi) (sq_nonneg _),
    sum_le_sum fun i hi => mul_le_mul_of_nonneg_right (hb i hi) (sq_nonneg _)⟩

theorem heatSecond (a b : ℝ) : a^2-2*a*b+b^2 = (a-b)^2 := by ring

theorem projectionChange (X x y z B : ℝ)
    (ha : |x-X| ≤ B) (hb : |y-X| ≤ B) (hc : |z-X| ≤ B) :
    x-2*y+z ≤ 4*B := by
  rw [abs_le] at ha hb hc
  linarith

theorem dyadicLower (a b z X B : ℝ)
    (ha : |a-X| ≤ B) (hb : |b-X| ≤ B) (hz : 3*b-2*a ≤ z) :
    X-5*B ≤ z := by
  rw [abs_le] at ha hb
  linarith

theorem periodChange (s T j : ℝ) (h : j*s = 2*T) :
    (T-j*s/2 = 0) ∧ (T+j*s/2 = 2*T) ∧ s*T = (s/2)*(2*T) := by
  exact ⟨by linarith, by linarith, by ring⟩

theorem fourSlots (R w T D : ℝ) (hw : 0 ≤ w) (hr : R ≥ 8*(1+w))
    (hD : D = R/1024) (hT : T ≥ 12*R) :
    T/12-2*w-16*D > w ∧ R-2*w-16*D > 16*D ∧ R/2 > 2*w+8*D := by
  exact ⟨by linarith, by linarith, by linarith⟩

theorem extrapolationOrder (n R g m : ℝ) (hR : 0 < R)
    (hg : 0 < g) (hm : 0 < m) (hn : 4096*R*m/g ≤ n) :
    1024*m < n*g/(2*R) := by
  have h := (div_le_iff₀ hg).mp hn
  apply (lt_div_iff₀ (by positivity : 0 < 2*R)).mpr
  nlinarith [mul_pos hR hm]

theorem recurrenceLeft (x j : ℝ) (h : j ≤ 2+x/13) :
    5*j - x ≤ 10 - (8/13)*x := by linarith

theorem recurrenceRight (x j : ℝ) (h : 1+x/13 ≤ j) :
    -8*j ≤ -8 - (8/13)*x := by linarith

theorem stageSum (a b K : ℝ) (hK : 0 ≤ K)
    (ha : a ≤ 1024*K) (hb : b ≤ K/256) : a+b ≤ 2048*K := by linarith

theorem relativeCost (b t m : ℝ) (ht : t > 0) (h : m*t ≤ b) :
    m ≤ b/t := (le_div_iff₀ ht).mpr h

theorem translationLoss (d a b c : ℝ) (h : d ≤ a+b+c) (hp : b+c ≤ a) :
    d ≤ 2*a := by linarith

theorem highLoss (d l v p : ℝ) (h : 2*d ≤ l+2*p) (hl : l ≤ v) :
    d-v/2 ≤ p := by linarith

theorem tailThreshold (d p L V : ℝ) (h : (2*d-2*p)^2 ≤ 2*L*V) :
    2*(d-p)^2 ≤ L*V := by nlinarith

theorem highCount (δ r n p : ℝ) (hr : 0 < r) (hd : 0 < δ)
    (hl : (9/10)*δ*r ≤ n) (hu : n ≤ δ*r/2+p*r) : δ/3 ≤ p := by
  apply le_of_mul_le_mul_right _ hr
  nlinarith [mul_pos hd hr]

theorem trialNormalized {ι : Type*} (s : Finset ι) (p u : ι → ℝ)
    (hp : ∀ i ∈ s, 0 < p i) (hu : ∑ i ∈ s, u i = 1) :
    ∑ i ∈ s, p i*(u i/p i) = 1 := by
  calc
    _ = ∑ i ∈ s, u i := by
      refine sum_congr rfl fun i hi => ?_
      exact mul_div_cancel₀ (u i) (hp i hi).ne'
    _ = 1 := hu

theorem trialToJoint (k u p n Z s : ℝ)
    (h₁ : Z ≤ u-p) (h₂ : u-k ≤ s) (h₃ : n-p ≤ 1) :
    Z-s-1 ≤ k-n := by linarith

theorem chamberBudget (δ r U s : ℝ) (hd : 0 < δ)
    (hr : 0 < r) (hU : 4*s ≤ U) (h : 8*(s+1) ≤ δ*r*U) :
    δ*r*U/4 ≤ (δ*r/2)*(U-s)-s-1 := by
  have hl := mul_le_mul_of_nonneg_left hU (mul_pos hd hr).le
  linarith

theorem massAfterLoss (d p e : ℝ) (hp : d/3 ≤ p) (he : e ≤ d/12) :
    d/4 ≤ p-e := by linarith

theorem densityTail {ι : Type*} (s : Finset ι) (p t : ι → ℝ)
    (x : ℝ) (hp : ∀ i ∈ s, 0 ≤ p i) (ht : ∀ i ∈ s, x ≤ t i) :
    x*(∑ i ∈ s, p i) ≤ ∑ i ∈ s, p i*t i := by
  rw [mul_sum]
  refine sum_le_sum fun i hi => ?_
  rw [mul_comm]
  exact mul_le_mul_of_nonneg_left (ht i hi) (hp i hi)

theorem pairedDensity (a b c d e f g j k : ℝ) :
    (a+b-c)-((d+e-f)+(g+j-k)) =
      (a-d-g)+(b-e-j)-(c-f-k) := by ring

theorem pairedLower (J L a b h r s z : ℝ)
    (hh : z-s ≤ h) (hr : r ≤ 1) (hl : L ≤ 1) (ha : -s ≤ a) (hb : -s ≤ b)
    (hpos : -s ≤ J+L-a-b-h+r) :
    z-4*s-2 ≤ J := by linarith

theorem addCaps (J J' z g a s : ℝ)
    (h : J' = J+g-a) (hl : z-4*s-2 ≤ J) (hg : -s ≤ g) (ha : a ≤ 1) :
    z-5*s-3 ≤ J' := by linarith

theorem localBayes (a b j k q : ℝ) (ha : 0 < a) (hb : 0 < b)
    (hq : 0 < q) (hk : 0 < k) :
    k/q * ((j/(a/b))*(a/k)*(q/b)) = j := by
  field_simp

theorem cutoffSum (v z J l₁ l₂ l₃ s : ℝ)
    (h : v = J-l₁-l₂-l₃) (hj : z-5*s-3 ≤ J)
    (h₁ : l₁ ≤ s) (h₂ : l₂ ≤ s) (h₃ : l₃ ≤ s) :
    z-8*s-3 ≤ v := by linarith

theorem sixteenCuts (d s v : ℝ)
    (hs : 64*s+24 < d) (h : d/4-8*s-3 ≤ v) :
    16*(d/128) < v := by linarith

theorem badSum {ι : Type*} (s : Finset ι) (z : ι → ℝ) (L : ℝ)
    (hn : s.card = 16) (hz : ∀ i ∈ s, z i ≤ L) :
    ∑ i ∈ s, z i ≤ 16*L := by
  have h := sum_le_sum hz
  simpa [hn] using h

theorem independentFailure (q : ℝ) :
    q*q*q*q = q^4 := by ring

theorem binomialVariance (m p : ℝ) (hm : 0 ≤ m) (hp : 0 ≤ p) :
    m*p*(1-p) ≤ m*p := by
  exact mul_le_of_le_one_right (mul_nonneg hm hp) (by linarith)

theorem twoTails (n a b : ℝ) (hn : 0 < n)
    (ha : a*(n/2)^2 ≤ n) (hb : b*(n/2)^2 ≤ n) :
    (a+b)*n ≤ 8 := by
  apply le_of_mul_le_mul_right _ hn
  linarith

theorem fourthPower (m q δ b : ℝ) (hm : 0 ≤ m) (hd : δ/6 ≤ b)
    (h : b*(m*q^4) ≤ 8) : δ*(m*q^4) ≤ 48 := by
  have h₁ := mul_le_mul_of_nonneg_right hd (show 0 ≤ m*q^4 by positivity)
  linarith

theorem floorLoss (c u r : ℝ) (h : 2 ≤ c*u) (hr : c*u-1 ≤ r) :
    c*u/2 ≤ r := by linarith

theorem actualTarget (d c u r : ℝ) (hd : 0 ≤ d)
    (h : c*u/2 ≤ r) : d*c*u/256 ≤ d*r/128 := by
  linarith [mul_le_mul_of_nonneg_left h hd]

theorem truncation (z c : ℝ) (hc : 0 ≤ c) :
    max 0 (c-z) ≤ c + max 0 (-z) := by
  apply max_le
  · linarith [le_max_left (0 : ℝ) (-z)]
  · linarith [le_max_right (0 : ℝ) (-z)]

theorem transferSplit (a b c d e f g h m n : ℝ) (hc : 0 < c)
    (hd : 0 < d) (hg : 0 < g) (hh : 0 < h) (hm : 0 < m) (hn : 0 < n) :
    ((a*e/m)*(b*f/n))/((c*g/m)*(d*h/n)) = (a*b/(c*d))*(e*f/(g*h)) := by
  field_simp

theorem singleFactor (l r a b c d : ℝ) (hl : 0 < l) (hr : 0 < r) :
    (l*a)*(r*b)/((l*c)*(r*d)) = a*b/(c*d) := by
  rw [show l*a*(r*b) = l*r*(a*b) by ring, show l*c*(r*d) = l*r*(c*d) by ring]
  exact mul_div_mul_left _ _ (by positivity)

theorem crossCancel (p k a b c : ℝ) (hk : 0 < k) (ha : 0 < a) :
    p*k*((b*c)/(a*k)) = p*c*b/a := by
  field_simp

theorem partnerMarginal {ι κ : Type*} (s : Finset ι) (u : Finset κ)
    (p b : ι → ℝ) (a : κ → ℝ) (k : ι → κ → ℝ) (z : ℝ)
    (hz : 0 < z) (hk : ∀ i ∈ s, ∀ j ∈ u, 0 < k i j)
    (ha : ∑ j ∈ u, a j = 1) :
    (∑ i ∈ s, ∑ j ∈ u, p i*k i j*((a j*b i)/(z*k i j))) =
        (∑ i ∈ s, p i*b i)/z := by
  rw [sum_div]
  refine sum_congr rfl fun i hi => ?_
  calc
    _ = ∑ j ∈ u, p i*b i*a j/z := by
      refine sum_congr rfl fun j hj => ?_
      exact crossCancel _ _ _ _ _ (hk i hi j hj) hz
    _ = _ := by rw [← sum_div, ← mul_sum, ha, mul_one]

theorem reversedMarginal {ι : Type*} (s : Finset ι) (w q : ι → ℝ)
    (v : ℝ) (hw : ∀ i ∈ s, 0 < w i) (hv : 0 < v) :
    (∑ i ∈ s, w i*((q i)/(w i*v))) = (∑ i ∈ s, q i)/v := by
  rw [sum_div]
  refine sum_congr rfl fun i hi => ?_
  have h := hw i hi
  field_simp

theorem acceptanceBound {ι : Type*} (s : Finset ι) (p t : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) :
    (∑ i ∈ s, p i*min 1 (t i)) ≤ ∑ i ∈ s, p i*t i :=
  sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (min_le_right _ _) (hp i hi)

theorem markovBound {ι : Type*} (s : Finset ι) (p t : ι → ℝ)
    (L e : ℝ) (hL : 0 < L) (hp : ∀ i ∈ s, 0 ≤ p i)
    (ht : ∀ i ∈ s, L ≤ t i) (he : ∑ i ∈ s, p i*t i ≤ e) :
    (∑ i ∈ s, p i) ≤ e/L := by
  apply (le_div_iff₀ hL).mpr
  rw [mul_comm]
  exact (densityTail s p t L hp ht).trans he

theorem twoStrong (x y u v t s : ℝ) (hx : t ≤ x) (hy : t ≤ y) (h : u+v ≤ 2*s) :
    2*t-2*s ≤ x+y-u-v := by linarith

theorem directExchange (a b c d p q : ℝ) (ha : 0 < a) (hb : 0 < b) :
    p*a*(q*b)*(c*d/(a*b)) = p*c*(q*d) := by
  field_simp

theorem replaceTwo (p q a b x y : ℝ) (ha : 0 < a) (hb : 0 < b) :
    (p*a)*(q*b)*((x/a)*(y/b)) = (p*x)*(q*y) := by
  field_simp

theorem pairMean {ι κ : Type*} (s : Finset ι) (u : Finset κ)
    (p a : ι → ℝ) (q b : κ → ℝ) :
    (∑ i ∈ s, ∑ j ∈ u, (p i*q j)*(a i*b j)) =
    (∑ i ∈ s, p i*a i)*(∑ j ∈ u, q j*b j) := by
  rw [sum_mul]
  refine sum_congr rfl fun i _ => ?_
  rw [mul_sum]
  exact sum_congr rfl fun _ _ => by ring

theorem parentExchange (x y a b M N : ℝ)
    (hx : 0 < x) (hy : 0 < y) (hM : 0 < M) (hN : 0 < N) :
    (x*y)/(M*N)*(a*b/(x*y)) = (a*b)/(M*N) := by
  field_simp

theorem martingaleStep {ι : Type*} (s : Finset ι) (p x : ι → ℝ)
    (y a : ℝ) (h : ∑ i ∈ s, p i*x i = a) :
    ∑ i ∈ s, p i*(x i*y) = a*y := by
  rw [← h, sum_mul]
  exact sum_congr rfl fun _ _ => by ring

theorem sqrtMean {ι : Type*} (s : Finset ι) (p x : ι → ℝ)
    (h : ∑ i ∈ s, (p i)^2 = 1) :
    (∑ i ∈ s, p i*(p i*x i))^2 ≤ ∑ i ∈ s, (p i*x i)^2 := by
  have hh := sum_mul_sq_le_sq_mul_sq s p (fun i => p i*x i)
  rw [h, one_mul] at hh
  exact hh

theorem matchedTail (a b t : ℝ) (ht : 0 < t) (h : t*a ≤ 2*t*b+b) :
    a ≤ 2*b+b/t := by
  have h₀ : a-2*b ≤ b/t := (le_div_iff₀ ht).mpr (by linarith)
  linarith

theorem pairException (a b t s : ℝ)
    (ha : a < t/2-s) (hb : b < t/2-s) (h : t-2*s ≤ a+b) : False := by linarith

theorem atMostOne {ι : Type*} (s : Finset ι) (x : ι → ℝ) (t u : ℝ)
    (h : ∀ i ∈ s, ∀ j ∈ s, i ≠ j → t-2*u ≤ x i+x j) :
    (s.filter (fun i => x i < t/2-u)).card ≤ 1 := by
  apply card_le_one.mpr
  intro i hi j hj
  obtain ⟨hᵢ, hᵢ'⟩ := mem_filter.mp hi
  obtain ⟨hⱼ, hⱼ'⟩ := mem_filter.mp hj
  by_contra hne
  exact pairException _ _ _ _ hᵢ' hⱼ' (h i hᵢ j hⱼ hne)

theorem moveDestination {ι : Type*} (p : Equiv.Perm ι) (a : ι) (hp : p a ≠ a) :
    p.symm a ≠ a := by
  intro h
  exact hp ((congrArg p h).symm.trans (p.apply_symm_apply a))

theorem fixedCoordinate {ι : Type*} (p : Equiv.Perm ι) (a : ι) (v : ι → ℝ) :
    v (p (p.symm a)) = v a := by rw [p.apply_symm_apply]

theorem backwardDensity (w q z f b : ℝ)
    (hw : 0 < w) (hf : 0 < f) (hz : 0 < z) :
    w/z*f*(q*b/(w*f)) = q*b/z := by
  field_simp

theorem proposalComparison {ι : Type*} (s : Finset ι)
    (w k l : ι → ℝ) (z v : ℝ) (hz : 0 < z) (hv : 0 ≤ v)
    (hw : ∀ i ∈ s, 0 < w i) (hk : ∀ i ∈ s, 0 < k i)
    (hl : ∑ i ∈ s, l i ≤ 1) :
    ∑ i ∈ s, w i/z*k i*(v*l i/(w i*k i)) ≤ v/z := by
  calc
    _ = ∑ i ∈ s, v*l i/z := sum_congr rfl fun i hi =>
      backwardDensity _ _ _ _ _ (hw i hi) (hk i hi) hz
    _ ≤ v/z := by
      rw [← sum_div, ← mul_sum]
      exact div_le_div_of_nonneg_right (mul_le_of_le_one_right hv hl) hz.le

theorem proposalSupport (n d a q : ℝ)
    (h : n ≤ d) (hd : d ≤ a) (ha : 0 ≤ q) : n*q ≤ a*q :=
  mul_le_mul_of_nonneg_right (h.trans hd) ha

theorem slotCost {ι : Type*} (s : Finset ι) (p : ι → ℝ) (b : ℝ)
    (h : ∀ i ∈ s, p i ≤ b) :
    ∑ i ∈ s, p i ≤ (s.card : ℝ)*b := by
  simpa using sum_le_sum h

theorem groupCost {ι κ : Type*} (s : Finset ι) (u : Finset κ)
    (p : ι → κ → ℝ) (b : ℝ) (h : ∀ i ∈ s, ∑ j ∈ u, p i j ≤ b) :
    ∑ i ∈ s, ∑ j ∈ u, p i j ≤ (s.card : ℝ)*b :=
  slotCost s (fun i => ∑ j ∈ u, p i j) b h

theorem menuCost {ι : Type*} (s : Finset ι) (p a : ι → ℝ) (b : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (h : ∀ i ∈ s, a i ≤ b)
    (hn : ∑ i ∈ s, p i = 1) :
    ∑ i ∈ s, p i*a i ≤ b := by
  calc
    _ ≤ ∑ i ∈ s, p i*b := sum_le_sum fun i hi =>
      mul_le_mul_of_nonneg_left (h i hi) (hp i hi)
    _ = b := by rw [← sum_mul, hn, one_mul]

theorem menuSelect {ι : Type*} (s : Finset ι) (p a : ι → ℝ) (b : ℝ)
    (i : ι) (hi : i ∈ s) (hn : ∀ j ∈ s, 0 ≤ p j*a j)
    (hm : ∑ j ∈ s, p j*a j ≤ b) (hp : 0 < p i) : a i ≤ b/p i := by
  apply (le_div_iff₀ hp).mpr
  rw [mul_comm]
  exact (single_le_sum hn hi).trans hm

theorem failureCost (A t r s : ℝ) (h : A ≤ r-t+s) : -A ≥ t-s-r := by linarith

theorem twoMarkov (p q a b : ℝ) (h : p ≤ a) (k : q ≤ b) :
    p+q ≤ a+b := add_le_add h k

theorem sourceCost (w q e a : ℝ) (h : w*q ≤ a+e) :
    w*q-e ≤ a := by linarith

theorem rankBound (e r b p : ℝ) (hb : 0 < b) (h : 1-p ≤ e+r/b) :
    (1-p-e)*b ≤ r := by
  apply (le_div_iff₀ hb).mp
  linarith

theorem constantRight (a b q : ℝ) (h : a+b = 1) :
    a/q+b/q = 1/q := by rw [← add_div, h]

theorem constantCross (a : ℝ) (ha : 0 < a) : (a*a)/(a*a) = 1 :=
  div_self (by positivity)

theorem uniformRefresh (q : ℝ) (hq : 0 < q) :
    q*(1-1/q+1/q^2) = q-1+1/q := by
  field_simp

theorem receivingWeight (x k n : ℝ) (hk : 0 < k) (hn : 0 < n) :
    n*(x/n + (1-x)/k) = x+(1-x)*n/k := by
  field_simp

theorem receiverSum (q z x : ℝ) :
    x+(1-x)*(q*(1-z)) = x+(1-x)*q*(1-z) := by ring

theorem sharpStep (q z : ℝ) (hq : 0 < q) :
    q*(1-z)+z = q*(1-z*(1-1/q)) := by
  field_simp
  ring

theorem sharpSeries (q : ℝ) (hq : 0 < q) (n : ℕ) :
    (∑ j ∈ range n, (1-1/q)^j) = q*(1-(1-1/q)^n) := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [sum_range_succ, ih, pow_succ]
    exact sharpStep q _ hq

theorem signedScreen (a : ℝ) (ha : 0 < a) : 9*a < 12*a := by linarith

theorem powerLabels (q : ℝ) (hq : 0 < q) :
    q^2*(1/q)^2 = 1 ∧ q^2*(1/q) = q ∧ q^2/q^4 = 1/q^2 := by
  refine ⟨?_, ?_, ?_⟩ <;> field_simp

theorem conformalGap (p q a b : ℝ) :
    (p*a+q*b)*(p*a^3+q*b^3)-(p*a^2+q*b^2)^2 = p*q*a*b*(a-b)^2 := by ring

theorem conformalPositive (p q a b : ℝ) (hp : 0 < p) (hq : 0 < q)
    (ha : 0 < a) (hb : 0 < b) (hne : a ≠ b) :
    0 < (p*a+q*b)*(p*a^3+q*b^3)-(p*a^2+q*b^2)^2 := by
  rw [conformalGap]
  have hs := sq_pos_of_ne_zero (sub_ne_zero.mpr hne)
  exact mul_pos (by positivity) hs

theorem compactAbelian (a b : ℝ) (ha : 0 < a) (hb : 0 < b) (hne : a ≠ b) :
    4*a*b/(a+b)^2 < 1 := by
  apply (div_lt_iff₀ (by positivity : 0 < (a+b)^2)).mpr
  nlinarith [sq_pos_of_ne_zero (sub_ne_zero.mpr hne)]

theorem threeCopies (x : ℝ) (hx : 0 < x) (hu : x < 1) :
    0 < x^3 ∧ x^3 < 1 := by
  have h : x^2 < 1 := by nlinarith
  exact ⟨by positivity, by nlinarith [mul_lt_mul_of_pos_right h hx]⟩

theorem longitudinal (x Y v : ℝ) (hx : 0 < x) : Y*(v/x) = v*(Y/x) := by
  field_simp

theorem fixedShape (x v : ℝ) (hx : 0 < x) : x*(v/x) = v :=
  mul_div_cancel₀ v hx.ne'

theorem magneticRatio : ((4:ℝ)/3)^3 = 64/27 := by norm_num

theorem betaPolynomial : (2:ℝ)-40*(1/20) = 0 := by norm_num

theorem candidateStep (a q : ℝ) (ha : 0 ≤ a) :
    (1-q)*(1+(a+1)*q) ≤ 1+a*q := by
  have h := mul_nonneg (show 0 ≤ a+1 by linarith) (sq_nonneg q)
  linarith

theorem candidateProduct (q : ℝ) (hq : q ≤ 1) (p : ℕ) :
    (1-q)^p * (1+(p : ℝ)*q) ≤ 1 := by
  induction p with
  | zero => simp
  | succ n ih =>
    rw [pow_succ, Nat.cast_succ, mul_assoc]
    exact (mul_le_mul_of_nonneg_left (candidateStep _ q (Nat.cast_nonneg n))
      (pow_nonneg (sub_nonneg.mpr hq) _)).trans ih

theorem candidateBound (q θ : ℝ) (p : ℕ) (hn : 0 ≤ q) (hq : q ≤ 1) (hθ : θ = 1-(1-q)^p)
    (hsmall : θ ≤ 1/2) : (p : ℝ)*q ≤ 2*θ := by
  have h := candidateProduct q hq p
  have hh : (1-q)^p = 1-θ := by linarith
  rw [hh] at h
  have h₁ : 0 ≤ (p : ℝ)*q := mul_nonneg (Nat.cast_nonneg p) hn
  linarith [mul_le_mul_of_nonneg_left hsmall h₁]

theorem candidateFailure (d m p q θ : ℝ) (hm : 0 ≤ m) (hd : 0 ≤ d)
    (hq : 0 ≤ p*q) (h : p*q ≤ 2*θ) (ht : d*(m*θ^4) ≤ 48) :
    d*(m*(p*q)^4) ≤ 768 := by
  have he := pow_le_pow_left₀ hq h 4
  have hs := mul_le_mul_of_nonneg_left he (mul_nonneg hd hm)
  linarith

theorem largeSide (l r t : ℝ) (h : t ≤ l+r) : t/2 ≤ l ∨ t/2 ≤ r := by
  by_cases hl : t/2 ≤ l
  · exact Or.inl hl
  · exact Or.inr (by linarith)

theorem interiorFails (p q i : ℕ) (hp : p < i) (hq : i < q) :
    ¬ (i ≤ p ∨ q ≤ i) :=
  not_or.mpr ⟨not_le.mpr hp, not_le.mpr hq⟩

theorem interiorCard (s bad : Finset ℕ) (p q : ℕ)
    (h : ∀ i ∈ s, i ∉ bad → i ≤ p ∨ q ≤ i) :
    (s.filter (fun i => p < i ∧ i < q)).card ≤ bad.card := by
  apply card_le_card
  intro i hi
  obtain ⟨his, hp, hq⟩ := mem_filter.mp hi
  exact by_contra fun hb => interiorFails _ _ _ hp hq (h i his hb)

theorem twoArms {ι : Type*} [DecidableEq ι] (p q : Finset ι) (x : ι → ℝ)
    (a : ℝ) (hx : ∀ i, 0 ≤ x i)
    (hp : ∑ i ∈ p, x i ≤ a) (hq : ∑ i ∈ q, x i ≤ a) :
    ∑ i ∈ p ∪ q, x i ≤ 2*a := by
  have h : (∑ i ∈ p ∪ q, x i) + (∑ i ∈ p ∩ q, x i) =
      (∑ i ∈ p, x i) + (∑ i ∈ q, x i) := sum_union_inter
  have h₀ : 0 ≤ ∑ i ∈ p ∩ q, x i := sum_nonneg fun i _ => hx i
  linarith

theorem sumSquares {ι : Type*} (s : Finset ι) (x : ι → ℝ)
    (hx : ∀ i ∈ s, 0 ≤ x i) :
    ∑ i ∈ s, (x i)^2 ≤ (∑ i ∈ s, x i)^2 := by
  rw [pow_two, sum_mul]
  refine sum_le_sum fun i hi => ?_
  rw [pow_two]
  exact mul_le_mul_of_nonneg_left (single_le_sum hx hi) (hx i hi)

theorem tiltedBudget {ι : Type*} (s : Finset ι) (x : ι → ℝ)
    (a : ℝ) (ha : 0 < a) (hx : ∀ i ∈ s, 0 ≤ x i)
    (h : ∑ i ∈ s, x i ≤ 2*a) :
    (∑ i ∈ s, (x i)^2/(8*a^2)) ≤ 1/2 := by
  rw [← sum_div]
  apply (div_le_iff₀ (by positivity : 0 < 8*a^2)).mpr
  have hn : 0 ≤ ∑ i ∈ s, x i := sum_nonneg hx
  have h₁ := (sumSquares s x hx).trans (pow_le_pow_left₀ hn h 2)
  linarith

theorem productResidual {ι : Type*} (s : Finset ι) (x : ι → ℝ)
    (hx : ∀ i, 0 ≤ x i) :
    (∏ i ∈ s, (1+x i))*(1-∑ i ∈ s, x i) ≤ 1 := by
  classical
  induction s using Finset.induction_on with
  | empty => simp
  | @insert i s hi ih =>
    rw [prod_insert hi, sum_insert hi]
    have hs : 0 ≤ ∑ j ∈ s, x j := sum_nonneg fun _ _ => hx _
    have hp : 0 ≤ ∏ j ∈ s, (1+x j) :=
      prod_nonneg fun j _ => add_nonneg zero_le_one (hx j)
    have h : 0 ≤ (∏ j ∈ s, (1+x j))*x i*(x i+∑ j ∈ s, x j) :=
      mul_nonneg (mul_nonneg hp (hx i)) (add_nonneg (hx i) hs)
    linarith

theorem allSubsets {ι : Type*} (s : Finset ι) (x : ι → ℝ)
    (hx : ∀ i, 0 ≤ x i) (h : ∑ i ∈ s, x i ≤ 1/2) :
    ∑ C ∈ s.powerset, ∏ i ∈ C, x i ≤ 2 := by
  rw [← prod_one_add]
  have hp : 0 ≤ ∏ j ∈ s, (1+x j) :=
    prod_nonneg fun j _ => add_nonneg zero_le_one (hx j)
  linarith [productResidual s x hx, mul_le_mul_of_nonneg_left h hp]

theorem noEmptySet {ι : Type*} [DecidableEq ι] (s : Finset ι) (x : ι → ℝ)
    (hx : ∀ i, 0 ≤ x i) (h : ∑ i ∈ s, x i ≤ 1/2) :
    ∑ C ∈ s.powerset.erase ∅, ∏ i ∈ C, x i ≤ 1 := by
  have hm : (∅ : Finset ι) ∈ s.powerset := mem_powerset.mpr (empty_subset s)
  have hp := allSubsets s x hx h
  rw [← add_sum_erase _ _ hm, prod_empty] at hp
  linarith

theorem seamPenalty (t s R k c : ℝ)
    (h : k*((t-s)/2-2*s-c)-R ≤ s) :
    k*(t/2-c)-((5/2)*k+1)*s ≤ R := by linarith

theorem badMass {ι : Type*} (s : Finset ι) (ω a b : ι → ℝ)
    (hω : ∀ i ∈ s, 0 ≤ ω i) (h : ∀ i ∈ s, a i ≤ b i) :
    ∑ i ∈ s, ω i*a i ≤ ∑ i ∈ s, ω i*b i :=
  sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (h i hi) (hω i hi)

theorem manyMoved (r m b g : ℝ) (hm : r ≤ m) (hb : b ≤ r/2) (h : m ≤ b+g) :
    r/2 ≤ g := by linarith

theorem movedMoment {ι : Type*} (s : Finset ι) (p g f : ι → ℝ)
    (r b : ℝ) (hr : 0 < r) (hp : ∀ i ∈ s, 0 ≤ p i)
    (hg : ∀ i ∈ s, r/2 * f i ≤ g i) (h : ∑ i ∈ s, p i*g i ≤ b) :
    ∑ i ∈ s, p i*f i ≤ 2*b/r := by
  have hc : (r/2)*(∑ i ∈ s, p i*f i) ≤ b := by
    rw [mul_sum]
    refine le_trans (sum_le_sum fun i hi => ?_) h
    rw [mul_left_comm]
    exact mul_le_mul_of_nonneg_left (hg i hi) (hp i hi)
  exact (le_div_iff₀ hr).mpr (by linarith)

theorem restrictedThreshold (d r U s n : ℝ) (hd : 0 ≤ d) (hr : 0 ≤ r)
    (hs : 0 ≤ s) (hu : 4*s ≤ U) (hn : d*r/4 ≤ n)
    (h : 144*s+64 < d*r*U) :
    16*(d*r*U/128) < n*(U-s)-9*s-4 := by
  have h₁ := mul_le_mul_of_nonneg_right hn (show 0 ≤ U-s by linarith)
  have h₂ := mul_le_mul_of_nonneg_left hu (mul_nonneg hd hr)
  linarith

theorem subkernelTail (p u k a : ℝ) (hp : 0 ≤ p) (hu : u ≤ k) :
    p * max 0 (u-a) ≤ p * max 0 (k-a) :=
  mul_le_mul_of_nonneg_left (max_le_max le_rfl (sub_le_sub_right hu a)) hp

theorem centeredWitness (x y p q : ℝ) :
    p*(x-(x+y)/2)-q*(y-(x+y)/2) = (p+q)*(x-y)/2 := by ring

theorem weightedSeparation (x y p q d v : ℝ) (hp : 0 ≤ p) (hq : 0 ≤ q)
    (hd : d ≤ x-y) (hv : p*(x-(x+y)/2)-q*(y-(x+y)/2) ≤ v) :
    d*(p+q)/2 ≤ v := by
  rw [centeredWitness] at hv
  linarith [mul_le_mul_of_nonneg_left hd (add_nonneg hp hq)]

theorem absorbFailure (d p q e f : ℝ) (hd : 0 < d)
    (h : d*p ≤ 2*q+e) (hq : q ≤ d*p/4+f) :
    p ≤ (2*e+4*f)/d :=
  (le_div_iff₀ hd).mpr (by linarith)

theorem weightedSquare {ι : Type*} (s : Finset ι) (p x : ι → ℝ)
    (hp : ∑ i ∈ s, (p i)^2 = 1) :
    (∑ i ∈ s, (p i)^2*x i)^2 ≤ ∑ i ∈ s, (p i)^2*(x i)^2 := by
  simpa only [mul_pow, ← mul_assoc, ← pow_two] using sqrtMean s p x hp

theorem weightedSixteen {ι : Type*} (s : Finset ι) (p x : ι → ℝ)
    (hp : ∑ i ∈ s, (p i)^2 = 1) :
    (∑ i ∈ s, (p i)^2*x i)^16 ≤ ∑ i ∈ s, (p i)^2*(x i)^16 := by
  have h₁ := weightedSquare s p x hp
  have h₂ := (pow_le_pow_left₀ (sq_nonneg _) h₁ 2).trans
    (weightedSquare s p (fun i => (x i)^2) hp)
  have h₃ := (pow_le_pow_left₀ (sq_nonneg _) h₂ 2).trans
    (weightedSquare s p (fun i => ((x i)^2)^2) hp)
  have h₄ := (pow_le_pow_left₀ (sq_nonneg _) h₃ 2).trans
    (weightedSquare s p (fun i => (((x i)^2)^2)^2) hp)
  norm_num only [← pow_mul] at h₄
  exact h₄

theorem mixtureRatio {ι : Type*} (s : Finset ι) (r q : ι → ℝ)
    (i : ι) (hi : i ∈ s) (h : ∀ j ∈ s, 0 ≤ r j * q j)
    (k : ℝ) (hk : 0 ≤ k) (hi' : 0 < r i*q i) :
    k / (∑ j ∈ s, r j*q j) ≤ k / (r i*q i) :=
  div_le_div_of_nonneg_left hk hi' (single_le_sum h hi)

theorem labelFee (A B U z c : ℝ) (hz : z < A*U) (hc : c ≤ (1+B)*U) :
    z+c < (A+B+1)*U := by linarith

theorem diagonalMixture (x r q : ℝ) :
    (x+r)^2+(q-1)*r^2 = x^2+2*x*r+q*r^2 := by ring

theorem bothDirections {ι : Type*} (s : Finset ι) (x : ι → ℝ) (a : ℝ)
    (hx : ∀ i ∈ s, 0 ≤ x i) (h : ∑ i ∈ s, x i ≤ 2*a) :
    (∑ i ∈ s, ((x i)^2+(x i)^2)) ≤ 8*a^2 := by
  rw [sum_add_distrib]
  have hn : 0 ≤ ∑ i ∈ s, x i := sum_nonneg hx
  have h₁ := (sumSquares s x hx).trans (pow_le_pow_left₀ hn h 2)
  linarith

theorem shortInterval (lo hi l r : ℕ) (hl : l ≤ lo) (hr : hi ≤ r) :
    hi+1-lo ≤ r+1-l := by omega

theorem meanLength (p e N b z : ℝ) (hN : 0 < N) (hp : 0 ≤ p)
    (h : z ≤ b+N*e) (hb : b ≤ 1+(N-1)*p) :
    z/N ≤ 1/N+p+e := by
  apply (div_le_iff₀ hN).mpr
  rw [add_mul, add_mul, div_mul_cancel₀ _ hN.ne']
  linarith

theorem rawCutoff (A U c : ℝ) (h : 16*c < 9*U) :
    A*U < ((2*A+2)*U-U/8)/2-3*(U/8)-c := by linarith

#print axioms normalizeSum
#print axioms normalizeMass
#print axioms normChange
#print axioms openError
#print axioms twoEnds
#print axioms weightedCauchy
#print axioms oddDifference
#print axioms oddProjection
#print axioms screenedSquare
#print axioms heatSecond
#print axioms projectionChange
#print axioms dyadicLower
#print axioms periodChange
#print axioms fourSlots
#print axioms extrapolationOrder
#print axioms recurrenceLeft
#print axioms recurrenceRight
#print axioms stageSum
#print axioms relativeCost
#print axioms translationLoss
#print axioms highLoss
#print axioms tailThreshold
#print axioms highCount
#print axioms trialNormalized
#print axioms trialToJoint
#print axioms chamberBudget
#print axioms massAfterLoss
#print axioms densityTail
#print axioms pairedDensity
#print axioms pairedLower
#print axioms addCaps
#print axioms localBayes
#print axioms cutoffSum
#print axioms sixteenCuts
#print axioms badSum
#print axioms independentFailure
#print axioms binomialVariance
#print axioms twoTails
#print axioms fourthPower
#print axioms floorLoss
#print axioms actualTarget
#print axioms truncation
#print axioms transferSplit
#print axioms singleFactor
#print axioms crossCancel
#print axioms partnerMarginal
#print axioms reversedMarginal
#print axioms acceptanceBound
#print axioms markovBound
#print axioms twoStrong
#print axioms directExchange
#print axioms replaceTwo
#print axioms pairMean
#print axioms parentExchange
#print axioms martingaleStep
#print axioms sqrtMean
#print axioms matchedTail
#print axioms pairException
#print axioms atMostOne
#print axioms moveDestination
#print axioms fixedCoordinate
#print axioms backwardDensity
#print axioms proposalComparison
#print axioms proposalSupport
#print axioms slotCost
#print axioms groupCost
#print axioms menuCost
#print axioms menuSelect
#print axioms failureCost
#print axioms twoMarkov
#print axioms sourceCost
#print axioms rankBound
#print axioms constantRight
#print axioms constantCross
#print axioms uniformRefresh
#print axioms receivingWeight
#print axioms receiverSum
#print axioms sharpStep
#print axioms sharpSeries
#print axioms signedScreen
#print axioms powerLabels
#print axioms conformalGap
#print axioms conformalPositive
#print axioms compactAbelian
#print axioms threeCopies
#print axioms longitudinal
#print axioms fixedShape
#print axioms magneticRatio
#print axioms betaPolynomial
#print axioms candidateStep
#print axioms candidateProduct
#print axioms candidateBound
#print axioms candidateFailure
#print axioms largeSide
#print axioms interiorFails
#print axioms interiorCard
#print axioms twoArms
#print axioms sumSquares
#print axioms tiltedBudget
#print axioms productResidual
#print axioms allSubsets
#print axioms noEmptySet
#print axioms seamPenalty
#print axioms badMass
#print axioms manyMoved
#print axioms movedMoment
#print axioms restrictedThreshold
#print axioms subkernelTail
#print axioms centeredWitness
#print axioms weightedSeparation
#print axioms absorbFailure
#print axioms weightedSquare
#print axioms weightedSixteen
#print axioms mixtureRatio
#print axioms labelFee
#print axioms diagonalMixture
#print axioms bothDirections
#print axioms shortInterval
#print axioms meanLength
#print axioms rawCutoff

end Strand194
