import Mathlib.Analysis.MeanInequalities
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- EPK201. 只核有限和、加权表、卷积与实标量。 -/
noncomputable section
namespace Packet201
open Finset
variable {ι κ : Type*}

section HeatAndMoments

theorem threeTimes (a b m n : ℝ) :
    (m*a+n*b)*(m*a^3+n*b^3)-(m*a^2+n*b^2)^2 = m*n*a*b*(a-b)^2 := by
  ring

theorem shortHeatDifference (s : Finset ι) (y : ι → ℝ) :
    (∑ i ∈ s, y i^2) - 2*(∑ i ∈ s, y i^3) + (∑ i ∈ s, y i^4) =
    ∑ i ∈ s, y i^2*(y i-1)^2 := by
  rw [mul_sum, ← sum_sub_distrib, ← sum_add_distrib]
  exact sum_congr rfl fun _ _ => by ring

theorem oneRoot (s : Finset ι) (y : ι → ℝ) (j : ι) (hj : j ∈ s) :
    y j^2*(y j-1)^2 ≤
      (∑ i ∈ s, y i^2) - 2*(∑ i ∈ s, y i^3) + (∑ i ∈ s, y i^4) := by
  rw [shortHeatDifference]
  exact single_le_sum (f := fun i => y i^2*(y i-1)^2)
    (fun i _ => mul_nonneg (sq_nonneg _) (sq_nonneg _)) hj

theorem squareSum (s : Finset ι) (a : ι → ℝ) (ha : ∀ i ∈ s, 0 ≤ a i) :
    ∑ i ∈ s, a i ^ 2 ≤ (∑ i ∈ s, a i)^2 := by
  rw [pow_two, mul_sum]
  refine sum_le_sum fun i hi => ?_
  rw [pow_two]
  exact mul_le_mul_of_nonneg_right (single_le_sum ha hi) (ha i hi)

theorem squareRootEnvelope (s : Finset ι) (a : ι → ℝ) (p : ℝ)
    (ha : ∀ i ∈ s, 0 ≤ a i) (hp : p ≤ ∑ i ∈ s, a i) :
    Real.sqrt p ≤ ∑ i ∈ s, Real.sqrt (a i) := by
  refine (Real.sqrt_le_iff).mpr ⟨sum_nonneg fun _ _ => Real.sqrt_nonneg _, hp.trans ?_⟩
  have hh := squareSum s (fun i => Real.sqrt (a i)) (fun i _ => Real.sqrt_nonneg _)
  exact (le_of_eq (sum_congr rfl (fun i hi => (Real.sq_sqrt (ha i hi)).symm))).trans hh

theorem signedSquare (s : Finset ι) (a : ι → ℝ) :
    Real.sqrt (|∑ i ∈ s, a i|) ≤ ∑ i ∈ s, Real.sqrt |a i| :=
  squareRootEnvelope s (fun i => |a i|) _ (fun _ _ => abs_nonneg _)
    (abs_sum_le_sum_abs _ _)

theorem weightedCauchy (s : Finset ι) (p a b : ι → ℝ) (hp : ∀ i ∈ s, 0 ≤ p i) :
    (∑ i ∈ s, p i*a i*b i)^2 ≤
      (∑ i ∈ s, p i*a i^2)*(∑ i ∈ s, p i*b i^2) := by
  have h := sum_mul_sq_le_sq_mul_sq s
    (fun i => Real.sqrt (p i)*a i) (fun i => Real.sqrt (p i)*b i)
  have u : ∑ i ∈ s, Real.sqrt (p i)*a i*(Real.sqrt (p i)*b i) =
      ∑ i ∈ s, p i*a i*b i := by
    exact sum_congr rfl fun i hi => by
      rw [show Real.sqrt (p i)*a i*(Real.sqrt (p i)*b i) =
        (Real.sqrt (p i))^2*a i*b i by ring, Real.sq_sqrt (hp i hi)]
  have v (x : ι → ℝ) : ∑ i ∈ s, (Real.sqrt (p i)*x i)^2 =
      ∑ i ∈ s, p i*x i^2 :=
    sum_congr rfl fun i hi => by rw [mul_pow, Real.sq_sqrt (hp i hi)]
  rwa [u, v, v] at h

theorem marginalRoot (s : Finset ι) (a b : ι → ℝ)
    (ha : ∀ i ∈ s, 0 ≤ a i) (hb : ∀ i ∈ s, 0 ≤ b i)
    (h : ∑ i ∈ s, a i ≤ 1) (g : ∑ i ∈ s, b i ≤ 1) :
    ∑ i ∈ s, Real.sqrt (a i)*Real.sqrt (b i) ≤ 1 := by
  have u : ∀ i ∈ s, 2*(Real.sqrt (a i)*Real.sqrt (b i)) ≤ a i+b i := by
    intro i hi
    nlinarith only [sq_nonneg (Real.sqrt (a i)-Real.sqrt (b i)),
        Real.sq_sqrt (ha i hi), Real.sq_sqrt (hb i hi)]
  have v := sum_le_sum u
  rw [← mul_sum, sum_add_distrib] at v
  linarith

theorem tensorSum (s : Finset ι) (t : Finset κ) (a : ι → ℝ) (b : κ → ℝ) :
    ∑ i ∈ s, ∑ j ∈ t, a i*b j = (∑ i ∈ s, a i)*(∑ j ∈ t, b j) := by
  rw [sum_mul_sum]

theorem powerHolder (s : Finset ι) (t : Finset κ) (p : ι → ℝ)
    (w : κ → ℝ) (a : ι → κ → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hw : ∀ j ∈ t, 0 ≤ w j)
    (hw' : ∑ j ∈ t, w j = 1) (ha : ∀ i ∈ s, ∀ j ∈ t, 0 ≤ a i j)
    (h : ∀ j ∈ t, ∑ i ∈ s, p i*a i j ≤ 1) :
    ∑ i ∈ s, p i * (∏ j ∈ t, (a i j) ^ w j) ≤ 1 := by
  calc
    _ ≤ ∑ i ∈ s, p i*(∑ j ∈ t, w j*a i j) := by
      refine sum_le_sum fun i hi => mul_le_mul_of_nonneg_left ?_ (hp i hi)
      exact Real.geom_mean_le_arith_mean_weighted t w (a i) hw hw' (ha i hi)
    _ = ∑ j ∈ t, w j*(∑ i ∈ s, p i*a i j) := by
      simp_rw [mul_sum]
      rw [sum_comm]
      exact sum_congr rfl fun _ _ => sum_congr rfl fun _ _ => by ring
    _ ≤ ∑ j ∈ t, w j := by
      refine sum_le_sum fun j hj => ?_
      simpa using mul_le_mul_of_nonneg_left (h j hj) (hw j hj)
    _ = 1 := hw'

theorem projectionIntegral (s : Finset ι) (p q z : ι → ℝ) (c : ℝ)
    (hz : ∀ i ∈ s, 0 ≤ z i) (h : ∀ i ∈ s, p i ≤ c*q i) :
    ∑ i ∈ s, p i*z i ≤ c*(∑ i ∈ s, q i*z i) := by
  rw [mul_sum]
  refine sum_le_sum fun i hi => ?_
  rw [← mul_assoc]
  exact mul_le_mul_of_nonneg_right (h i hi) (hz i hi)

theorem forwardProjection (s : Finset ι) (p q a : ι → ℝ) (c : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hq : ∀ i ∈ s, 0 < q i)
    (h : ∀ i ∈ s, a i ≤ c*q i) (hs : ∑ i ∈ s, p i = 1) :
    ∑ i ∈ s, a i*(p i/q i) ≤ c := by
  have g := projectionIntegral s a q (fun i => p i/q i) c
    (fun i hi => div_nonneg (hp i hi) (hq i hi).le) h
  have w : ∑ i ∈ s, q i*(p i/q i) = ∑ i ∈ s, p i :=
    sum_congr rfl fun i hi => by field_simp [(hq i hi).ne']
  rwa [w, hs, mul_one] at g

theorem reverseProjection (s : Finset ι) (p q : ι → ℝ)
    (hp : ∀ i ∈ s, 0 < p i) (hs : ∑ i ∈ s, q i = 1) :
    ∑ i ∈ s, p i*(q i/p i) = 1 := by
  calc
    _ = ∑ i ∈ s, q i := sum_congr rfl fun i hi => by field_simp [(hp i hi).ne']
    _ = 1 := hs

theorem chainDensity (x y z a b c : ℝ) (hx : x ≠ 0) (hy : y ≠ 0)
    (hz : z ≠ 0) (ha : a ≠ 0) (hb : b ≠ 0) (hc : c ≠ 0) :
    (x*y*a)*(b*z*c)/((x*b)*(a*c)*(y*z)) = 1 := by
  field_simp

theorem coverTransfers (a b c d e k t m : ℝ)
    (ha : a ≠ 0) (hb : b ≠ 0) (hc : c ≠ 0) (hd : d ≠ 0)
    (hk : k ≠ 0) (hm : m ≠ 0) :
    (a*b*c*d*e)/(m*a^2*b*c*d^2*k)*t = e*t/(m*k*a*d) := by
  field_simp

theorem fourPlusFour (p q r s u v w z b t h : ℝ)
    (ht : t-b = p+q+r+s-u-v-w-z) :
    t-4*h = (p-h)+(q-h)+(r-h)+(s-h)-u-v-w-z+b := by
  linarith

theorem pressureBook (Z N T B : ℝ) :
    Z+4*(N-Z)/10+2*(-Z/2+B+2*T)/10 = Z/2+2*N/5+B/5+2*T/5 := by
  ring

theorem pressureTail (d h a g : ℝ) (hd : 0 ≤ d) (hh : h ≤ d/100000)
    (ha : d/20 ≤ a) (hg : g ≤ d/1000) :
    d/400 ≤ (a-4*h)/10-g := by
  linarith

theorem thermalPower : (3:ℚ)*(8/9)-2/3 = 2 := by norm_num
theorem packetPower : (2:ℚ)+2/3 = 8/3 := by norm_num
theorem dualPower : (2:ℚ)+2/3+8/9 = 32/9 := by norm_num
theorem costPower : (2:ℚ)/3-5/4+1/3 = -1/4 := by norm_num

end HeatAndMoments

section Likelihood

theorem squareWeightCount (s : Finset ι) (p : ι → ℝ)
    (h : 1/2 ≤ ∑ i ∈ s, p i) :
    1/4 ≤ (s.card : ℝ)*(∑ i ∈ s, (p i)^2) := by
  have g := sum_mul_sq_le_sq_mul_sq s (fun _ => (1:ℝ)) p
  simp at g
  nlinarith

theorem tailMass (s : Finset ι) (p a : ι → ℝ) (t : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (h : ∀ i ∈ s, t ≤ a i) :
    t*(∑ i ∈ s, p i) ≤ ∑ i ∈ s, p i * a i := by
  rw [mul_sum]
  refine sum_le_sum fun i hi => ?_
  rw [mul_comm]
  exact mul_le_mul_of_nonneg_left (h i hi) (hp i hi)

theorem massToRatio (p q t e : ℝ) (ht : 1 < t) (h : t*q ≤ p)
    (he : p-q ≤ e) : p ≤ e/(1-1/t) := by
  have ht0 : 0 < t := by linarith
  have hg : 0 < 1-1/t := by
    rw [sub_pos, div_lt_iff₀ ht0]
    linarith
  rw [le_div_iff₀ hg, mul_sub, mul_one, ← mul_div_assoc, mul_one]
  have h' : q ≤ p/t := (le_div_iff₀ ht0).mpr (by linarith)
  linarith

theorem tiltedProject (p a b s e c : ℝ) (hc : 0 < c) (h : p ≤ a+b)
    (ha : a ≤ c*s) (hb : b ≤ e) (hs : s ≤ 1/c) : p ≤ e+1 := by
  have hu := mul_le_mul_of_nonneg_left hs hc.le
  rw [mul_one_div, div_self hc.ne'] at hu
  linarith

theorem transitionSqueeze (p e z a : ℝ)
    (h : p ≤ a+e+z) (ha : a ≤ p/4) (hz : z ≤ p/4+e) :
    p ≤ 4*e := by
  linarith

theorem scoreToArm (d L u v : ℝ) (hL : 8*d ≤ L)
    (hu : u ≤ d/2) (hv : v ≤ d/2) :
    7*d ≤ L-u-v := by linarith

theorem scoreFourMargins (d b u a c e f : ℝ)
    (h : 7*d ≤ b) (hu : 4*u ≤ d)
    (ha : -u ≤ a) (hc : -u ≤ c) (he : e ≤ u) (hf : f ≤ u) :
    6*d ≤ b+a+c-e-f := by linarith

theorem oneRowArm (d a b c e f : ℝ)
    (hd : 0 ≤ d) (ha : 6*d ≤ a) (hb : -d/8 ≤ b) (hc : -d/8 ≤ c)
    (he : e ≤ d/8) (hf : f ≤ d/8) : 5*d ≤ a+b+c-e-f := by linarith

theorem chainRatio (abc ab bc b ac a c h : ℝ)
    (hab : ab ≠ 0) (hbc : bc ≠ 0) (hb : b ≠ 0) (hac : ac ≠ 0)
    (ha : a ≠ 0) (hc : c ≠ 0) (hh : h ≠ 0) :
    abc*b/(ab*bc) = ac*h/(a*c) * (abc*a/(ab*ac)) / (bc*h/(b*c)) := by
  field_simp

theorem pairEnlarge (d h b x y z : ℝ)
    (hb : 5*d ≤ b) (hx : -h ≤ x) (hy : -h ≤ y) (hz : -h ≤ z) :
    5*d-3*h ≤ b+x+y+z := by linarith

theorem oneExchange (a b c d h : ℝ)
    (hg : a = b+c-d) (hb : b ≤ h) (hd : -h ≤ d) :
    a-2*h ≤ c := by linarith

theorem twoExchanges (d h s x y : ℝ) (hd : 0 ≤ d) (hh : h = d/20)
    (hs : 5*d-3*h ≤ s) (hx : s-2*h ≤ x) (hy : x-2*h ≤ y) :
    4*d ≤ y := by linarith

theorem dualContribution (d a b : ℝ)
    (hd : 0 ≤ d) (ha : 4*d ≤ a) (hb : -d/20 ≤ b) :
    3*d ≤ a+b := by linarith

theorem dualTable (s : Finset ι) (x y : ι → ℝ) (d : ℝ)
    (hy : ∀ i ∈ s, x i ≥ y i+3*d) :
    (s.card : ℝ)*(3*d) ≤ (∑ i ∈ s, x i) - ∑ i ∈ s, y i := by
  have h := sum_le_sum hy
  rw [sum_add_distrib, sum_const, nsmul_eq_mul] at h
  linarith

theorem conditionalPosterior (s : Finset ι) (p a : ι → ℝ) (t b : ℝ)
    (ht : 0 < t) (hp : ∀ i ∈ s, 0 ≤ p i) (ha : ∀ i ∈ s, t ≤ a i)
    (hb : ∑ i ∈ s, p i * a i ≤ b) :
    ∑ i ∈ s, p i ≤ b/t := by
  rw [le_div_iff₀ ht, mul_comm]
  exact (tailMass s p a t hp ha).trans hb

theorem realConditionalRows (a b c d x y z w h t : ℝ)
    (ha : |a| ≤ t) (hb : |b| ≤ t) (hc : |c| ≤ t) (hd : |d| ≤ t)
    (hx : |x| ≤ t) (hy : |y| ≤ t) (hz : |z| ≤ t) (hw : |w| ≤ t)
    (hh : h = a+b+c+d-x-y-z-w) : |h| ≤ 8*t := by
  obtain ⟨ha₁,ha₂⟩ := abs_le.mp ha
  obtain ⟨hb₁,hb₂⟩ := abs_le.mp hb
  obtain ⟨hc₁,hc₂⟩ := abs_le.mp hc
  obtain ⟨hd₁,hd₂⟩ := abs_le.mp hd
  obtain ⟨hx₁,hx₂⟩ := abs_le.mp hx
  obtain ⟨hy₁,hy₂⟩ := abs_le.mp hy
  obtain ⟨hz₁,hz₂⟩ := abs_le.mp hz
  obtain ⟨hw₁,hw₂⟩ := abs_le.mp hw
  rw [abs_le]
  constructor <;> linarith

theorem longLow (d a e : ℝ) (hd : 0 ≤ d)
    (ha : a ≤ d/20) (he : e ≤ 24*d/100000) : a+e ≤ d/10 := by linarith

theorem longHigh (d a e : ℝ) (hd : 0 ≤ d)
    (ha : 4*d ≤ a) (he : -24*d/100000 ≤ e) : 3*d ≤ a+e := by linarith

theorem longDual (k d a e : ℝ) (hk : 0 ≤ k) (hd : 0 ≤ d)
    (ha : 3*k*d ≤ a) (he : -24*k*d/100000 ≤ e) : 2*k*d ≤ a+e := by
  nlinarith only [ha, he, mul_nonneg hk hd]

theorem rankBalance (n t a : ℝ) (hn : 0 < n) :
    a-(t-(t-n*a)/(n+1))/n = -((t-n*a)/(n+1)) := by
  field_simp
  ring

theorem productRankLoss (k d r a : ℝ) (hk : 1 ≤ k) (hd : 0 ≤ d)
    (hr : r ≤ (k+1)*d/2) (ha : a ≤ d/4) :
    (r+(k+2)*a-2*(k+1)*d)/(k+3) ≤ -d/2 := by
  rw [div_le_iff₀ (by linarith : 0 < k+3)]
  nlinarith only [hr, hd, mul_le_mul_of_nonneg_left ha (by linarith : 0 ≤ k+2),
    mul_le_mul_of_nonneg_right hk hd]

end Likelihood

section Convolution

/- 有限状态卷积下，单位目标概率 p 的平方路径和至少 2*p-1。
   到固定新目标的转移概率列为 a。对任意有限群这列是新步分布的排列。 -/
theorem complementSquare (s : Finset ι) (a : ι → ℝ)
    (h : ∑ i ∈ s, a i = 1) (ha : ∀ i ∈ s, 0 ≤ a i)
    (j : ι) (hj : j ∈ s) :
    2*a j*(1-a j) ≤ 1-∑ i ∈ s, a i^2 := by
  classical
  have he := sum_erase_add _ a hj
  have he₂ := sum_erase_add _ (fun i => a i^2) hj
  have hq := squareSum (s.erase j) a (fun i hi => ha i (mem_of_mem_erase hi))
  have ht : ∑ i ∈ s.erase j, a i = 1 - a j := by linarith
  rw [ht] at hq
  nlinarith

theorem columnLoss (s : Finset ι) (p a : ι → ℝ)
    (hp : ∑ i ∈ s, p i = 1) (ha : ∑ i ∈ s, a i = 1)
    (hp0 : ∀ i ∈ s, 0 ≤ p i) (ha0 : ∀ i ∈ s, 0 ≤ a i) :
    ∑ i ∈ s, p i * (2*a i*(1-a i)) ≤ 1 - ∑ i ∈ s, a i^2 := by
  calc
    _ ≤ ∑ i ∈ s, p i * (1-∑ j ∈ s, a j^2) :=
      sum_le_sum fun i hi => mul_le_mul_of_nonneg_left
        (complementSquare s a ha ha0 i hi) (hp0 i hi)
    _ = _ := by rw [← sum_mul, hp, one_mul]

theorem convolutionStep (s : Finset ι) (p r a : ι → ℝ)
    (hp : ∑ i ∈ s, p i = 1) (ha : ∑ i ∈ s, a i = 1)
    (hp0 : ∀ i ∈ s, 0 ≤ p i) (ha0 : ∀ i ∈ s, 0 ≤ a i)
    (hr : ∀ i ∈ s, 2*p i-1 ≤ r i) :
    2*(∑ i ∈ s, p i*a i)-1 ≤ ∑ i ∈ s, r i*(a i)^2 := by
  have h := columnLoss s p a hp ha hp0 ha0
  have k : ∑ i ∈ s, (2*(p i*a i) - r i*a i^2) ≤
      ∑ i ∈ s, (p i*(2*a i*(1-a i))+a i^2) := by
    refine sum_le_sum fun i hi => ?_
    nlinarith only [mul_le_mul_of_nonneg_right (hr i hi) (sq_nonneg (a i))]
  rw [sum_sub_distrib, ← mul_sum, sum_add_distrib] at k
  linarith

theorem convolutionWalk (s : Finset ι) (p r : ℕ → ι → ℝ) (a : ℕ → ι → ι → ℝ)
    (hp : ∀ k, ∑ i ∈ s, p k i = 1) (hp0 : ∀ k, ∀ i ∈ s, 0 ≤ p k i)
    (ha : ∀ k, ∀ j ∈ s, ∑ i ∈ s, a k j i = 1)
    (ha0 : ∀ k, ∀ j ∈ s, ∀ i ∈ s, 0 ≤ a k j i)
    (hr0 : ∀ i ∈ s, r 0 i = (p 0 i)^2)
    (hstep : ∀ k, ∀ j ∈ s, p (k+1) j = ∑ i ∈ s, p k i*a k j i)
    (hstep2 : ∀ k, ∀ j ∈ s, r (k+1) j = ∑ i ∈ s, r k i*(a k j i)^2)
    (q : ℕ) : ∀ j ∈ s, 2*p q j-1 ≤ r q j := by
  induction q with
  | zero =>
    intro j hj
    rw [hr0 j hj]
    nlinarith [sq_nonneg (p 0 j - 1)]
  | succ q ih =>
    intro j hj
    rw [hstep q j hj, hstep2 q j hj]
    exact convolutionStep s (p q) (r q) (a q j) (hp q) (ha q j hj)
      (hp0 q) (ha0 q j hj) ih

theorem unnormalize (e o h : ℝ) (hz : 0 < e+o)
    (h' : 2*(e/(e+o))-1 ≤ h/(e+o)^2) :
    e^2-h ≤ o^2 := by
  have hv := (le_div_iff₀ (by positivity : 0 < (e+o)^2)).mp h'
  have he : (2*(e/(e+o))-1)*(e+o)^2 = e^2-o^2 := by
    field_simp
    ring
  linarith

theorem orbitSum (s : Finset ι) (a : ι → ℝ) (e o : ℝ)
    (ha : ∑ i ∈ s, a i = e) (he : 0 < e) (ho : 0 ≤ o)
    (hh : e^2-(∑ i ∈ s, a i^2) ≤ o^2) :
    ∑ i ∈ s, ((a i)/e * (1-(a i)/(e+o))) ≤ o/e := by
  have hz : 0 < e + o := by positivity
  calc
    _ = ∑ i ∈ s, (a i/e-a i^2/(e*(e+o))) := by
      refine sum_congr rfl fun i _ => ?_
      field_simp
    _ = e/e - (∑ i ∈ s, a i^2)/(e*(e+o)) := by
      rw [sum_sub_distrib, ← sum_div, ← sum_div, ha]
    _ ≤ o/e := by
      have hv := (le_div_iff₀ he).mpr
        (show (e/e-(∑ i ∈ s, a i^2)/(e*(e+o)))*e ≤ o from by
          have h' : (e/e-(∑ i ∈ s, a i^2)/(e*(e+o)))*e =
              e-(∑ i ∈ s, a i^2)/(e+o) := by field_simp
          rw [h', sub_le_comm]
          rw [le_div_iff₀ hz]
          nlinarith)
      exact hv

theorem productAdds (s : Finset ι) (a : ι → ℝ) (ha : ∀ i ∈ s, 0 ≤ a i) :
    1 + (∑ i ∈ s, a i) ≤ ∏ i ∈ s, (1+a i) := by
  classical
  induction s using Finset.induction_on with
  | empty => simp
  | @insert i s h ih =>
    rw [sum_insert h, prod_insert h]
    have h0 : ∀ j ∈ s, 0 ≤ a j := fun j hj => ha j (mem_insert_of_mem hj)
    have hi := ha i (mem_insert_self i s)
    have hsum := sum_nonneg h0
    have hh := mul_le_mul_of_nonneg_left (ih h0) (by linarith : 0 ≤ 1+a i)
    nlinarith only [hh, mul_nonneg hi hsum]

theorem chargeAnyPartition (s : Finset ι) (a : ι → ℝ) (t : ℝ)
    (ha : ∀ i ∈ s, 0 ≤ a i) (ht : 0 < t) (hs : t ≤ ∑ i ∈ s, a i) :
    t/(1+t) ≤ 1-1/(∏ i ∈ s, (1+a i)) := by
  have hp : 1+t ≤ ∏ i ∈ s, (1+a i) :=
    (add_le_add_right hs 1).trans (productAdds s a ha)
  have hb := one_div_le_one_div_of_le (by linarith : 0 < 1+t) hp
  have h : t/(1+t) = 1-1/(1+t) := by field_simp; ring
  linarith

theorem partitionTail (b t r : ℝ) (ht : 0 < t) (h : b*(t/(1+t)) ≤ r) :
    b ≤ (1+1/t)*r := by
  have hh := mul_le_mul_of_nonneg_left h (by positivity : 0 ≤ 1+1/t)
  have he : (1+1/t)*(b*(t/(1+t))) = b := by field_simp; ring
  rwa [he] at hh

theorem stageDefect (q r b : ℝ) (hq : 0 < q) (hq' : q ≤ 1) (hr : r ≤ q^2)
    (hb : b ≤ (1+1/q)*r) : b ≤ 2*q := by
  have h := mul_le_mul_of_nonneg_left hr (by positivity : 0 ≤ 1+1/q)
  have he : (1+1/q)*q^2 = q^2+q := by field_simp
  nlinarith

end Convolution

section Pairing

theorem sixNegativeTails (s : Finset ι) (y : ι → ℝ) (d b : ℝ)
    (hs : s.card = 6) (hb : 5*d ≤ b) (hy : ∀ i ∈ s, -d/6 ≤ y i) :
    4*d ≤ b+∑ i ∈ s, y i := by
  have g := sum_le_sum hy
  rw [sum_const, hs, nsmul_eq_mul] at g
  norm_num at g
  linarith

theorem productReduced (l r x y z a b c d : ℝ) (hl : l ≠ 0)
    (hr : r ≠ 0) (hx : x ≠ 0) (hy : y ≠ 0) (hz : z ≠ 0)
    (hc : c ≠ 0) (hd : d ≠ 0) :
    (l*x*a/z)*(r*y*b/z)/((l*y*c/z)*(r*x*d/z)) = a*b/(c*d) := by
  field_simp

theorem normalizedCross (p q r s a b c d : ℝ)
    (ha : a ≠ 0) (hb : b ≠ 0) (hc : c ≠ 0) (hd : d ≠ 0)
    (hr : r ≠ 0) (hs : s ≠ 0) :
    (p/(a*c))*(q/(b*d))/((r/(a*d))*(s/(b*c))) = p*q/(r*s) := by
  field_simp

theorem posteriorDisjoint (d x y u v : ℝ)
    (hx : 4*d ≤ x) (hy : 4*d ≤ y) (hu : u ≤ d) (hv : v ≤ d) :
    6*d ≤ x+y-u-v := by linarith

theorem oneOfSix (s : Finset ι) (a : ι → ℝ) (d : ℝ) (hs : s.card = 6)
    (ha : 6*d ≤ ∑ i ∈ s, a i) : ∃ i ∈ s, d ≤ a i := by
  by_contra h
  have hn : s.Nonempty := card_pos.mp (by omega)
  have ht : ∑ i ∈ s, a i < ∑ _i ∈ s, d := by
    exact sum_lt_sum_of_nonempty hn fun i hi =>
      lt_of_not_ge fun hu => h ⟨i,hi,hu⟩
  rw [sum_const, hs, nsmul_eq_mul] at ht
  norm_num at ht
  linarith

theorem spectralTail (s : Finset ι) (q : ι → ℝ) (b : ℝ)
    (hh : ∀ i ∈ s, q i ^ 2 ≤ b ^ 2) :
    ∑ i ∈ s, (q i)^2 ≤ (s.card : ℝ)*b^2 := by
  simpa [nsmul_eq_mul] using sum_le_sum hh

theorem purityBound (s : Finset ι) (q : ι → ℝ) (u : ℝ)
    (hu : ∀ i ∈ s, (q i)^2 ≤ u) (hn : ∑ i ∈ s, (q i)^2 = 1) :
    ∑ i ∈ s, (q i)^4 ≤ u := by
  calc
    _ ≤ ∑ i ∈ s, u*(q i)^2 := by
      refine sum_le_sum fun i hi => ?_
      nlinarith only [mul_le_mul_of_nonneg_right (hu i hi) (sq_nonneg (q i))]
    _ = u := by rw [← mul_sum, hn, mul_one]

theorem fidelityIdentity (x y : ℝ) (hx : 0 < x) (hy : 0 < y) :
    ((x+y)/2)*(2*Real.sqrt (x*y)/(x+y)) = Real.sqrt (x*y) := by
  field_simp

theorem twoOrders (s : Finset ι) (p q f : ι → ℝ) :
    (∑ i ∈ s, p i*f i) - ∑ i ∈ s, q i*f i =
      ∑ i ∈ s, (p i-q i)*f i := by
  simp_rw [sub_mul, sum_sub_distrib]

theorem stageApproxBudget (d m : ℝ) (hd : 0 < d) (hm : m ≤ d/32) :
    m+(d+6*(d/10)) < 4*d-6*(d/10) := by linarith

theorem diagonalExcess (s : Finset ι) (u v : ι → ℝ) (d : ℝ)
    (hu : ∀ i ∈ s, |u i| ≤ v i) (hv : ∑ i ∈ s, v i < |d|) :
    d+∑ i ∈ s, u i ≠ 0 := by
  intro h
  have g := (abs_sum_le_sum_abs u s).trans (sum_le_sum hu)
  have ha : ∑ i ∈ s, u i = -d := by linarith
  rw [ha, abs_neg] at g
  linarith

theorem absolutePerturbation (s : Finset ι) (p a b : ι → ℝ) (l h : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i)
    (hl : ∀ i ∈ s, l*a i ≤ b i) (hh : ∀ i ∈ s, b i ≤ h*a i) :
    l*(∑ i ∈ s, p i*a i) ≤ ∑ i ∈ s, p i*b i ∧
    ∑ i ∈ s, p i*b i ≤ h*(∑ i ∈ s, p i*a i) := by
  constructor
  · rw [mul_sum]
    exact sum_le_sum fun i hi => by
      rw [mul_left_comm]
      exact mul_le_mul_of_nonneg_left (hl i hi) (hp i hi)
  · rw [mul_sum]
    exact sum_le_sum fun i hi => by
      rw [mul_left_comm h]
      exact mul_le_mul_of_nonneg_left (hh i hi) (hp i hi)

theorem innerCrossRatio (s : Finset ι) (p q : ι → ℝ) (b c : ℝ)
    (hp : ∀ i ∈ s, 0 < p i) (hc : 0 < c)
    (hq : ∑ i ∈ s, q i = b) :
    ∑ i ∈ s, (p i/c)*(q i/p i) = b/c := by
  calc
    _ = ∑ i ∈ s, q i/c := sum_congr rfl fun i hi => by field_simp [(hp i hi).ne']
    _ = b/c := by rw [← sum_div, hq]

theorem ratioPermutation (s : Finset ι) (a q : ι → ℝ)
    (d : ℝ) (hd : d ≠ 0) :
    (d+∑ i ∈ s, a i*q i)/d - 1 = ∑ i ∈ s, a i*q i/d := by
  rw [← sum_div, add_div, div_self hd]
  ring

theorem pressureEntropy (d z h : ℝ) (hh : 4*d*(1-z)-1 ≤ h) :
    8*d*(1-z)-2 ≤ 2*h := by linarith

end Pairing

section Anchor

theorem dtnComplete (u v m k l : ℝ) (hl : 0 < l) (h : l = m^2+k^2) :
    (v-k*u)^2+m^2*u^2 = l*(u-k*v/l)^2 + m^2/l*v^2 := by
  field_simp
  rw [h]
  ring

theorem dtnSplit (x y z a b c d : ℝ) (hd : d ≠ 0) (h : d = a+b) :
    a*(x^2+y^2) + b*(y^2+z^2)-2*y*c =
      a*x^2 + b*z^2 + d*(y-c/d)^2-c^2/d := by
  field_simp
  rw [h]
  ring

theorem normalizedTwoSides (u v a t : ℝ)
    (ht : |t| ≤ a) : (1-a)*(u^2+v^2) ≤ u^2+v^2-2*t*u*v := by
  have hy := abs_le.mp ht
  nlinarith only [mul_nonneg (sub_nonneg.mpr hy.2) (sq_nonneg (u+v)),
    mul_nonneg (by linarith : 0 ≤ a+t) (sq_nonneg (u-v))]

theorem anchoredInteraction (x y u v c : ℝ) :
    c*x*u + c*y*v - c*x*v - c*y*u = c*(x-y)*(u-v) := by ring

theorem jointVariance (s : Finset ι) (p a b : ι → ℝ) (v : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i)
    (ha : ∑ i ∈ s, p i*(a i)^2 ≤ v)
    (hb : ∑ i ∈ s, p i*(b i)^2 ≤ v) :
    ∑ i ∈ s, p i*|a i*b i| ≤ v := by
  have h : ∑ i ∈ s, 2*(p i*|a i*b i|) ≤
      ∑ i ∈ s, (p i*(a i)^2+p i*(b i)^2) := by
    refine sum_le_sum fun i hi => ?_
    have hu := sq_nonneg (|a i|-|b i|)
    rw [sub_sq, sq_abs, sq_abs] at hu
    rw [abs_mul]
    nlinarith only [mul_nonneg (hp i hi) hu]
  rw [← mul_sum, sum_add_distrib] at h
  linarith

theorem anchorLower (s : Finset ι) (p a : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hn : ∑ i ∈ s, p i = 1) :
    1-(∑ i ∈ s, p i*|a i|)/2 ≤ ∑ i ∈ s, p i*Real.exp (-a i/2) := by
  have g : ∑ i ∈ s, (p i-p i*|a i|/2) ≤
      ∑ i ∈ s, p i*Real.exp (-a i/2) := by
    refine sum_le_sum fun i hi => ?_
    have hz := Real.add_one_le_exp (-a i/2)
    have hu : 1-|a i|/2 ≤ Real.exp (-a i/2) := by linarith [le_abs_self (a i)]
    nlinarith only [mul_le_mul_of_nonneg_left hu (hp i hi)]
  rwa [sum_sub_distrib, ← sum_div, hn] at g

theorem squareFlux : ((2:ℚ)^2/3)^3 = 64/27 := by norm_num

theorem formalZero : (2:ℚ)-40*(1/20) = 0 := by norm_num

end Anchor


section TubeSelection

theorem canceledEnds (f g u v z : ℝ) (hf : f ≠ 0) (hg : g ≠ 0)
    (hz : z ≠ 0) (hu : u ≠ 0) : (f*u*g/z)*(v/u) = f*v*g/z := by
  field_simp

theorem tailProduct (s : Finset ι) (a b : ι → ℝ)
    (ha : ∀ i ∈ s, 0 ≤ a i) (hb : ∀ i ∈ s, 0 ≤ b i) :
    (∑ i ∈ s, Real.sqrt (a i*b i))^2 ≤
      (∑ i ∈ s, a i)*(∑ i ∈ s, b i) := by
  have h := sum_mul_sq_le_sq_mul_sq s (fun i => Real.sqrt (a i)) (fun i => Real.sqrt (b i))
  have h1 : ∑ i ∈ s, (Real.sqrt (a i))^2 = ∑ i ∈ s, a i :=
    sum_congr rfl fun i hi => Real.sq_sqrt (ha i hi)
  have h2 : ∑ i ∈ s, (Real.sqrt (b i))^2 = ∑ i ∈ s, b i :=
    sum_congr rfl fun i hi => Real.sq_sqrt (hb i hi)
  have h3 : ∑ i ∈ s, Real.sqrt (a i)*Real.sqrt (b i) =
      ∑ i ∈ s, Real.sqrt (a i*b i) :=
    sum_congr rfl fun i hi => (Real.sqrt_mul (ha i hi) (b i)).symm
  rwa [h1, h2, h3] at h

theorem weightedRankCharge (s : Finset ι) (q u : ι → ℝ)
    (hu : ∀ i ∈ s, 0 < u i) (R B : ℝ)
    (hR : ∑ i ∈ s, q i^2/u i ≤ R)
    (hB : ∑ i ∈ s, u i ≤ B) :
    (∑ i ∈ s, q i)^2 ≤ R*B := by
  have h := sum_mul_sq_le_sq_mul_sq s
    (fun i => q i/Real.sqrt (u i)) (fun i => Real.sqrt (u i))
  have h1 : ∑ i ∈ s, (q i/Real.sqrt (u i))^2 = ∑ i ∈ s, q i^2/u i :=
    sum_congr rfl fun i hi => by rw [div_pow, Real.sq_sqrt (hu i hi).le]
  have h2 : ∑ i ∈ s, (Real.sqrt (u i))^2 = ∑ i ∈ s, u i :=
    sum_congr rfl fun i hi => Real.sq_sqrt (hu i hi).le
  have h3 : ∑ i ∈ s, q i/Real.sqrt (u i)*Real.sqrt (u i) = ∑ i ∈ s, q i :=
    sum_congr rfl fun i hi => div_mul_cancel₀ _ (Real.sqrt_pos.mpr (hu i hi)).ne'
  rw [h1,h2,h3] at h
  have hr0 : 0 ≤ R :=
    (sum_nonneg fun i hi => div_nonneg (sq_nonneg _) (hu i hi).le).trans hR
  exact h.trans (mul_le_mul hR hB (sum_nonneg fun i hi => (hu i hi).le) hr0)

theorem restrictedRoots (a b q r : ℝ)
    (ha : a^2 ≤ 2*q^2) (hb : b^2 ≤ r^2)
    (hr : q ≤ r) (hq : 0 ≤ q) :
    a+b ≤ 3*r := by
  have h1 : a ≤ 2*q := by nlinarith
  have h2 : b ≤ r := by nlinarith
  linarith

theorem trialRanks : (6:ℚ)/12 = 1/2 := by norm_num
theorem rootPower : ((1:ℚ)/2)/4-1/2 = -3/8 := by norm_num
theorem tubePower : -(3:ℚ)/8+6/20 = -3/40 := by norm_num
theorem interpolatedPower : (10:ℚ)/11/20 = 1/22 := by norm_num
theorem testMargin : 0 < (1:ℚ)/22-2/128-1/64 := by norm_num

theorem logLower (x y : ℝ) (hx : 0 < x) (hy : 0 < y) :
    (y-x)/x-(y-x)^2/(x*y) ≤ Real.log y - Real.log x := by
  have h := Real.log_le_sub_one_of_pos (div_pos hx hy)
  rw [Real.log_div hx.ne' hy.ne'] at h
  have hh : (y-x)/x-(y-x)^2/(x*y) = 1-x/y := by field_simp; ring
  linarith

theorem potentialLower (g b t l : ℝ) (hg : 0 ≤ g) (hb : 0 ≤ b)
    (hl : 0 < l) (ht : 0 ≤ t) (ht' : t ≤ 1) :
    t*(b-g)/(l+g) - t^2*(b-g)^2/l^2 ≤
      Real.log (l+g+t*(b-g)) - Real.log (l+g) := by
  have hn : 0 ≤ g+t*(b-g) := by
    nlinarith only [mul_nonneg (sub_nonneg.mpr ht') hg, mul_nonneg ht hb]
  have hy : l ≤ l+g+t*(b-g) := by linarith
  have h := logLower (l+g) (l+g+t*(b-g)) (by positivity) (hl.trans_le hy)
  rw [add_sub_cancel_left, mul_pow] at h
  refine le_trans ?_ h
  apply sub_le_sub_left
  exact div_le_div_of_nonneg_left (by positivity) (by positivity)
    (by rw [pow_two]; exact mul_le_mul (by linarith) hy hl.le (by positivity))

theorem secondMomentCost (s : Finset ι) (p b g : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i)
    (hb : ∀ i ∈ s, 0 ≤ b i) (hg : ∀ i ∈ s, 0 ≤ g i)
    (hb2 : ∑ i ∈ s, p i*(b i)^2 ≤ 1)
    (hg2 : ∑ i ∈ s, p i*(g i)^2 ≤ 1) :
    ∑ i ∈ s, p i*(b i-g i)^2 ≤ 2 := by
  have h : ∑ i ∈ s, p i*(b i-g i)^2 ≤
      ∑ i ∈ s, (p i*(b i)^2 + p i*(g i)^2) := by
    refine sum_le_sum fun i hi => ?_
    nlinarith only [mul_nonneg (hp i hi) (mul_nonneg (hb i hi) (hg i hi))]
  rw [sum_add_distrib] at h
  linarith

theorem potentialAverage (s : Finset ι) (p b g : ι → ℝ) (t l : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hb : ∀ i ∈ s, 0 ≤ b i) (hg : ∀ i ∈ s, 0 ≤ g i)
    (hl : 0 < l) (ht : 0 ≤ t) (ht' : t ≤ 1) :
    t*(∑ i ∈ s, p i*((b i-g i)/(l+g i))) -
      t^2/l^2*(∑ i ∈ s, p i*(b i-g i)^2) ≤
    ∑ i ∈ s, p i*(Real.log (l+g i+t*(b i-g i))-Real.log (l+g i)) := by
  rw [mul_sum, mul_sum, ← sum_sub_distrib]
  refine sum_le_sum fun i hi => ?_
  have h := mul_le_mul_of_nonneg_left
    (potentialLower (g i) (b i) t l (hg i hi) (hb i hi) hl ht ht') (hp i hi)
  convert h using 1
  ring

theorem potentialRatio (s m l : ℝ) (hl : 0 < l) (hm : m ≤ 2)
    (h : l^2/4*s - (l^2/4)^2/l^2*m ≤ l^2/8) :
    s ≤ 1 := by
  have hh : (l^2/4)^2/l^2 = l^2/16 := by field_simp; norm_num
  rw [hh] at h
  apply le_of_mul_le_mul_left _ (show 0 < l^2 by positivity)
  nlinarith only [h, mul_le_mul_of_nonneg_left hm (sq_nonneg l)]

theorem smallMask (s : Finset ι) (p b g : ι → ℝ) (l : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hb : ∀ i ∈ s, 0 ≤ b i)
    (hg : ∀ i ∈ s, 0 ≤ g i) (hm : ∀ i ∈ s, g i ≤ l) (hl : 0 < l)
    (h : ∑ i ∈ s, p i*b i/(l+g i) ≤ 2) :
    ∑ i ∈ s, p i*b i ≤ 4*l := by
  calc
    _ ≤ (∑ i ∈ s, p i*b i/(l+g i))*(2*l) := by
      rw [sum_mul]
      refine sum_le_sum fun i hi => ?_
      have hv := div_mul_cancel₀ (p i*b i) (show l+g i ≠ 0 by linarith [hg i hi])
      exact (le_of_eq hv.symm).trans (mul_le_mul_of_nonneg_left
        (by linarith [hm i hi]) (div_nonneg (mul_nonneg (hp i hi) (hb i hi))
        (by linarith [hg i hi])))
    _ ≤ 4*l := by nlinarith

theorem maskedSecond (s : Finset ι) (p a : ι → ℝ) (A : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (ha : ∀ i ∈ s, 0 ≤ a i) (hA : 0 < A)
    (h1 : ∑ i ∈ s, p i*a i ≤ A^11)
    (h12 : ∑ i ∈ s, p i*a i^12 ≤ 1) :
    ∑ i ∈ s, p i*a i^2 ≤ A^10 := by
  have young (x : ℝ) (hx : 0 ≤ x) : 11*A*x^2 ≤ 10*x+A^11*x^12 := by
    have base (y : ℝ) (hy : 0 ≤ y) : 11*y ≤ 10 + y^11 := by
      have hpoly : 0 ≤ y^9+2*y^8+3*y^7+4*y^6+5*y^5+6*y^4+7*y^3+8*y^2+9*y+10 :=
        by positivity
      nlinarith only [mul_nonneg (sq_nonneg (y-1)) hpoly]
    have hh := mul_le_mul_of_nonneg_left (base (A*x) (by positivity)) hx
    rw [mul_pow] at hh
    linarith
  have h : ∑ i ∈ s, 11*A*(p i*a i^2) ≤
      ∑ i ∈ s, (10*(p i*a i)+A^11*(p i*a i^12)) := by
    refine sum_le_sum fun i hi => ?_
    nlinarith only [mul_le_mul_of_nonneg_left (young (a i) (ha i hi)) (hp i hi)]
  rw [sum_add_distrib, ← mul_sum, ← mul_sum, ← mul_sum] at h
  apply le_of_mul_le_mul_left _ (show 0 < 11*A by positivity)
  nlinarith only [h, h1, mul_le_mul_of_nonneg_left h12 (by positivity : 0 ≤ A^11)]

theorem basisCharge (s : Finset ι) (x a : ι → ℝ)
    (hx : ∀ i ∈ s, |x i| ≤ 1) :
    (∑ i ∈ s, x i*a i)^2 ≤ (s.card : ℝ)*(∑ i ∈ s, a i^2) := by
  have h := sum_mul_sq_le_sq_mul_sq s x a
  refine h.trans (mul_le_mul_of_nonneg_right ?_ (sum_nonneg fun _ _ => sq_nonneg _))
  have g : ∀ i ∈ s, x i^2 ≤ 1 := by
    intro i hi
    nlinarith [abs_le.mp (hx i hi) |>.1, abs_le.mp (hx i hi) |>.2]
  simpa using sum_le_sum g

end TubeSelection


section ExposeOneEnd

theorem conditionalRootCost (h r a : ℝ) (ha : a = (h-r)/4) :
    -a/2 = -(h-r)/8 ∧ r/4-h/4+a/2 = -(h-r)/8 := by
  constructor <;> linarith

/- 对数边缘 s 是全联合，a,b 为两整侧，c 为公共底。
   x,y,u,v 是给定各单端、一对及其与另一整侧的联合项。 -/
theorem doubleChain (s a b c x y z u v : ℝ) :
    s+c-a-b = (z+c-x-y)+(s+x-a-u)+(s+y-v-b)-(s+z-v-u) := by
  ring

theorem treeBudget (d r ell j h : ℝ) (hd : 0 < d) (hr' : r ≤ 64)
    (hell : ell ≤ 15*d/4) (hj : j ≤ r*d/1024) (hh : h ≤ r*d/1024) :
    ell+j+h < 4*d := by
  nlinarith only [hd, hell, hj, hh, mul_le_mul_of_nonneg_right hr' hd.le]

theorem leafSizes : ∀ k : ℕ, k ≤ 5 →
    (15:ℚ)/(4*2^k) ≥ 15*(6-k)/128 := by
  intro k hk
  have hu : k=0 ∨ k=1 ∨ k=2 ∨ k=3 ∨ k=4 ∨ k=5 := by omega
  rcases hu with h|h|h|h|h|h <;> subst k <;> norm_num

theorem inactiveCost (n d h : ℝ) (hn : 0 ≤ n) (hd : 0 ≤ d)
    (hh : 15*n*d/128 ≤ h) :
    n*d/1024 ≤ (h-n*d/12)/8 - n*d/320 := by
  nlinarith only [hh, mul_nonneg hn hd]

theorem individualMargin : 0 < (1:ℚ)/352 - 2/4096 - 1/1024 := by norm_num

theorem fixedPair (x y z s d : ℝ) (hx : d/1024 ≤ x) (hy : -d/4096 ≤ y)
    (hz : z ≤ d/4096) (hs : s ≤ d/4096) :
    d/4096 ≤ x+y-z-s := by linarith

theorem selectionCount : (1:ℕ)+3+3^2+3^3+3^4+3^5 = 364 := by norm_num

theorem repeatedSquares (s : Finset ι) (p a : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (ha : ∀ i ∈ s, 0 ≤ a i)
    (hs : ∑ i ∈ s, p i = 1) (n : ℕ) :
    (∑ i ∈ s, p i*a i)^(2^n) ≤ ∑ i ∈ s, p i*(a i)^(2^n) := by
  induction n with
  | zero => simp
  | succ n ih =>
    have h0 : 0 ≤ ∑ i ∈ s, p i*a i :=
      sum_nonneg fun i hi => mul_nonneg (hp i hi) (ha i hi)
    have h1 := pow_le_pow_left₀ (pow_nonneg h0 (2^n:ℕ)) ih 2
    have hc := weightedCauchy s p (fun i => a i^(2^n:ℕ)) (fun _ => 1) hp
    simp only [one_pow, mul_one, hs] at hc
    simpa only [pow_succ, pow_mul] using h1.trans hc

theorem maskAfterPower (k r l b : ℝ) (hr : r ≤ k/2) (hl : k ≤ l)
    (hb : l-b ≤ r) : k/2 ≤ b := by linarith

theorem mainMarkMass (n e : ℝ) :
    1+e^2+2*(n-1)*e = (1-e)^2+2*n*e := by ring

theorem binaryDensity (a b : ℝ) (ha : 0 < a) (hb : 0 ≤ b) :
    2*a/(a+b) ≤ 2 := by
  rw [div_le_iff₀ (by linarith : 0 < a+b)]
  linarith

theorem menusWeighted (s : Finset ι) (w p : ι → ℝ) (c : ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hs : ∑ i ∈ s, w i = 1)
    (hc : ∀ i ∈ s, p i ≤ c) :
    ∑ i ∈ s, w i*p i ≤ c := by
  calc
    _ ≤ ∑ i ∈ s, w i*c := sum_le_sum fun i hi => mul_le_mul_of_nonneg_left
      (hc i hi) (hw i hi)
    _ = _ := by rw [← sum_mul, hs, one_mul]

end ExposeOneEnd


section JointChoice

theorem stageRecursion (a d : ℝ) :
    ((4+2/1024)*a*d-2*d/1024-2*d/1024)/2 =
      (4+2/1024)*(a/2)*d-2*d/1024 := by ring

theorem levels : ∀ k : ℕ, k ≤ 5 →
    ((4:ℚ)+2/1024)/2^k-2/1024 ≥ 15*(6-k)/128 := by
  intro k hk
  have hu : k=0 ∨ k=1 ∨ k=2 ∨ k=3 ∨ k=4 ∨ k=5 := by omega
  rcases hu with h|h|h|h|h|h <;> subst k <;> norm_num

theorem residualCross (d n h a b c : ℝ) (hd : 0 ≤ d) (hn : 1 ≤ n)
    (hh : 15*n*d/128 ≤ h) (ha : -d/1024 ≤ a) (hb : b ≤ d/1024)
    (hc : c ≤ d/1024) : n*d/10 ≤ h+a-b-c := by
  nlinarith only [hh,ha,hb,hc,hd,mul_le_mul_of_nonneg_right hn hd]

theorem chooseChild (h d a b c x : ℝ) (hi : h = a+b+c-x)
    (ha : a ≤ d/1024) (hx : -d/1024 ≤ x) :
    (h-2*d/1024)/2 ≤ b ∨ (h-2*d/1024)/2 ≤ c := by
  by_contra! H
  linarith [H.1,H.2]

theorem oneLargeProbability (s : Finset ι) (p : ι → ℝ) (hs : s.card ≤ 6)
    (hh : 6/7 < ∑ i ∈ s, p i) :
    ∃ i ∈ s, 1/7 ≤ p i := by
  by_contra h
  have hu : ∀ i ∈ s, p i ≤ 1/7 :=
    fun i hi => (lt_of_not_ge fun ht => h ⟨i,hi,ht⟩).le
  have hw := sum_le_sum hu
  rw [sum_const, nsmul_eq_mul] at hw
  have hc : (s.card : ℝ) ≤ 6 := by exact_mod_cast hs
  linarith

theorem secondGivenFirst (r a b c : ℝ)
    (hr : 1/7 ≤ r) (ha : a ≤ 1/70) (hb : b ≤ 1/70)
    (hc : r-a-b ≤ c) : 1/10 ≤ c := by linarith

theorem jointOptions : 6*(3:ℕ)^5 = 1458 := by norm_num

theorem stagesSimultaneous : -(1:ℚ)/20+1/80 = -3/80 := by norm_num

end JointChoice


section Insertions

theorem lowerClipped (r : ℝ) (hr : 1/10 ≤ r) : min 1 (10*r) = 1 := by
  apply min_eq_left
  linarith

theorem complementaryPass (r : ℝ) (hr : 1/10 ≤ r) (hr' : r ≤ 1) (n : ℕ) :
    1-(9/10:ℝ)^n ≤ 1-(1-r)^n := by
  exact sub_le_sub_left
    (pow_le_pow_left₀ (by linarith : 0 ≤ 1-r) (by linarith : 1-r ≤ (9/10:ℝ)) n) _

theorem gateAverage (s : Finset ι) (p f : ι → ℝ) (u : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hf : ∀ i ∈ s, f i ≤ u)
    (hn : ∑ i ∈ s, p i = 1) :
    ∑ i ∈ s, p i*f i ≤ u := menusWeighted s p f u hp hn hf

theorem offDiagonalFrame (s : Finset ι) (a b c : ι → ℝ)
    (ha : ∀ i ∈ s, 0 ≤ a i) (h : ∀ i ∈ s, a i ≤ b i+c i) :
    (∑ i ∈ s, a i^2) ≤ 2*(∑ i ∈ s, b i^2) + 2*(∑ i ∈ s, c i^2) := by
  rw [mul_sum, mul_sum, ← sum_add_distrib]
  refine sum_le_sum fun i hi => ?_
  nlinarith only [sq_nonneg (b i-c i), pow_le_pow_left₀ (ha i hi) (h i hi) 2]

theorem deletedBudget (s : Finset ι) (a : ι → ℝ) (e C : ℝ)
    (he : 0 < e) (h : ∀ i ∈ s, e ≤ a i)
    (hC : ∑ i ∈ s, a i^2 ≤ C) : (s.card : ℝ) ≤ C/e^2 := by
  rw [le_div_iff₀ (by positivity : 0 < e^2)]
  have hv := sum_le_sum (fun i hi => pow_le_pow_left₀ he.le (h i hi) 2)
  rw [sum_const, nsmul_eq_mul] at hv
  exact hv.trans hC

theorem restrictedCoefficient (s : Finset ι) (a y : ι → ℝ) (b e r : ℝ)
    (hb : ∀ i ∈ s, b ≤ a i) (hr : -e*(∑ i ∈ s, y i^2) ≤ r) :
    (b-e)*(∑ i ∈ s, y i^2) ≤ (∑ i ∈ s, a i*y i^2)+r := by
  have h := sum_le_sum (fun i hi => mul_le_mul_of_nonneg_right (hb i hi) (sq_nonneg (y i)))
  rw [← mul_sum] at h
  linarith

theorem singularCharge (x y v g b e : ℝ) (he : 0 ≤ e) (hb : e ≤ b)
    (hx : 0 < x) (hxy : x*y ≥ v) (hv : v ≥ (b-e)*g) (hg : x^2 ≤ (1+e)*g) :
    (b-e)/(1+e)*x ≤ y := by
  apply le_of_mul_le_mul_left _ hx
  have h := mul_le_mul_of_nonneg_left hg (sub_nonneg.mpr hb)
  rw [mul_left_comm, div_mul_eq_mul_div]
  rw [div_le_iff₀ (by linarith : 0 < 1+e)]
  nlinarith only [h, mul_le_mul_of_nonneg_right (le_trans hv hxy)
    (by linarith : 0 ≤ 1+e)]

theorem nearOne (e b : ℝ) (he : 0 ≤ e) (hb : 1-e ≤ b) :
    1-3*e ≤ (b-e)/(1+e) := by
  rw [le_div_iff₀ (by linarith : 0 < 1+e)]
  nlinarith

theorem manyGates (e : ℝ) (hl : e ≤ 1) (m : ℕ) :
    1-(m : ℝ)*e ≤ (1-e)^m := by
  induction m with
  | zero => simp
  | succ m ih =>
    rw [pow_succ, Nat.cast_succ]
    have h := mul_le_mul_of_nonneg_right ih (sub_nonneg.mpr hl)
    nlinarith only [h, mul_nonneg (Nat.cast_nonneg (α := ℝ) m) (sq_nonneg e)]

theorem unitPressurePower : (2:ℚ)/3-5/4 = -7/12 := by norm_num

end Insertions


section CommonWindow

theorem columnOverlap (z : ℝ) (hz : 0 ≤ z) (hh : z ≤ 1) :
    2*(1-z) ≤ 2*(1-z^2) := by
  nlinarith

theorem switchedCoefficients (a b c d : ℝ) (ha : a = d) (hb : b = c) :
    a-b-c+d = 2*(a-b) ∧ a+b+c+d = 2*(a+b) := by
  constructor <;> linarith

theorem twoSigns (x y z : ℝ) (hy : |y| ≤ z) :
    x-z ≤ x-y ∧ x-z ≤ x+y := by
  constructor <;> linarith [(abs_le.mp hy).1,(abs_le.mp hy).2]

theorem simultaneousDeletion (n a b t : ℝ)
    (ha : a ≤ n/4) (hb : b ≤ n/4) (ht : n-a-b ≤ t) :
    n/2 ≤ t := by linarith

theorem windowScale (e W C : ℝ) (hW : 0 < W) (hC : 0 < C) :
    e/(C/W)^2 = e*W^2/C^2 := by field_simp

theorem twistDifference (s : Finset ι) (a e : ι → ℝ) :
    ((∑ i ∈ s, a i) - ∑ i ∈ s, e i*a i)/2 =
      ∑ i ∈ s, ((1-e i)/2)*a i := by
  rw [← sum_sub_distrib, sum_div]
  exact sum_congr rfl fun _ _ => by ring

theorem evenTraceLower (s : Finset ι) (a : ι → ℝ) (b : ℝ) (k : ℕ)
    (hb : 0 ≤ b) (ha : ∀ i ∈ s, b ≤ a i) :
    (s.card : ℝ)*b^(2*k) ≤ ∑ i ∈ s, a i^(2*k) := by
  have h := sum_le_sum (fun i hi => pow_le_pow_left₀ hb (ha i hi) (2*k))
  rw [sum_const, nsmul_eq_mul] at h
  exact h

theorem manyWindowsScale : (2:ℚ)*(5/4) = 5/2 := by norm_num

end CommonWindow

#print axioms threeTimes
#print axioms shortHeatDifference
#print axioms oneRoot
#print axioms squareSum
#print axioms squareRootEnvelope
#print axioms signedSquare
#print axioms weightedCauchy
#print axioms marginalRoot
#print axioms tensorSum
#print axioms powerHolder
#print axioms projectionIntegral
#print axioms forwardProjection
#print axioms reverseProjection
#print axioms chainDensity
#print axioms coverTransfers
#print axioms fourPlusFour
#print axioms pressureBook
#print axioms pressureTail
#print axioms thermalPower
#print axioms packetPower
#print axioms dualPower
#print axioms costPower
#print axioms squareWeightCount
#print axioms tailMass
#print axioms massToRatio
#print axioms tiltedProject
#print axioms transitionSqueeze
#print axioms scoreToArm
#print axioms scoreFourMargins
#print axioms oneRowArm
#print axioms chainRatio
#print axioms pairEnlarge
#print axioms oneExchange
#print axioms twoExchanges
#print axioms dualContribution
#print axioms dualTable
#print axioms conditionalPosterior
#print axioms realConditionalRows
#print axioms longLow
#print axioms longHigh
#print axioms longDual
#print axioms rankBalance
#print axioms productRankLoss
#print axioms complementSquare
#print axioms columnLoss
#print axioms convolutionStep
#print axioms convolutionWalk
#print axioms unnormalize
#print axioms orbitSum
#print axioms productAdds
#print axioms chargeAnyPartition
#print axioms partitionTail
#print axioms stageDefect
#print axioms sixNegativeTails
#print axioms productReduced
#print axioms normalizedCross
#print axioms posteriorDisjoint
#print axioms oneOfSix
#print axioms spectralTail
#print axioms purityBound
#print axioms fidelityIdentity
#print axioms twoOrders
#print axioms stageApproxBudget
#print axioms diagonalExcess
#print axioms absolutePerturbation
#print axioms innerCrossRatio
#print axioms ratioPermutation
#print axioms pressureEntropy
#print axioms dtnComplete
#print axioms dtnSplit
#print axioms normalizedTwoSides
#print axioms anchoredInteraction
#print axioms jointVariance
#print axioms anchorLower
#print axioms squareFlux
#print axioms formalZero
#print axioms canceledEnds
#print axioms tailProduct
#print axioms weightedRankCharge
#print axioms restrictedRoots
#print axioms trialRanks
#print axioms rootPower
#print axioms tubePower
#print axioms interpolatedPower
#print axioms testMargin
#print axioms logLower
#print axioms potentialLower
#print axioms secondMomentCost
#print axioms potentialAverage
#print axioms potentialRatio
#print axioms smallMask
#print axioms maskedSecond
#print axioms basisCharge
#print axioms conditionalRootCost
#print axioms doubleChain
#print axioms treeBudget
#print axioms leafSizes
#print axioms inactiveCost
#print axioms individualMargin
#print axioms fixedPair
#print axioms selectionCount
#print axioms repeatedSquares
#print axioms maskAfterPower
#print axioms mainMarkMass
#print axioms binaryDensity
#print axioms menusWeighted
#print axioms stageRecursion
#print axioms levels
#print axioms residualCross
#print axioms chooseChild
#print axioms oneLargeProbability
#print axioms secondGivenFirst
#print axioms jointOptions
#print axioms stagesSimultaneous
#print axioms lowerClipped
#print axioms complementaryPass
#print axioms gateAverage
#print axioms offDiagonalFrame
#print axioms deletedBudget
#print axioms restrictedCoefficient
#print axioms singularCharge
#print axioms nearOne
#print axioms manyGates
#print axioms unitPressurePower
#print axioms columnOverlap
#print axioms switchedCoefficients
#print axioms twoSigns
#print axioms simultaneousDeletion
#print axioms windowScale
#print axioms twistDifference
#print axioms evenTraceLower
#print axioms manyWindowsScale

end Packet201
