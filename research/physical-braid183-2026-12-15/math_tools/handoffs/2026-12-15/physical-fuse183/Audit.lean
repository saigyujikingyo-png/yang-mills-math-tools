import Mathlib.Analysis.MeanInequalities
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- The finite inequalities used in the cut, exchange and orbit arguments.
   The Wilson gluing, spectral input and passage to the limits are in the text. -/
noncomputable section
namespace Fuse183
open Finset

theorem capLength (k : ℕ) :
    (13-3)*k + (35-13)*k + 2*(11-9)*k = 36*k ∧
    (29-19)*k + (19+3)*k + 2*(11-9)*k = 36*k := by
  constructor <;> ring

theorem separatingGap (h a b : ℝ) (hp : 0 ≤ h) (ha : 9*h ≤ a) (hb : b ≤ 11*h)
    (hc : 9*h ≤ b) (hd : a ≤ 11*h) : 10*h ≤ min (a+b) (32*h-(a+b)) := by
  exact le_min (by linarith) (by linarith)

theorem undoJoin {G : Type*} [AddCommGroup G] (x y v w : G) :
    (x+v)-(y+w) = (x-y)+(v-w) := by simp [sub_eq_add_neg, add_comm, add_left_comm, add_assoc]

theorem cycleAM (s u v : ℝ) (h : s^2 = u*v) (hu : 0 ≤ u) (hv : 0 ≤ v) :
    2*s ≤ u+v := by
  nlinarith [sq_nonneg (u-v)]

theorem integralCycle {ι : Type*} (s : Finset ι) (x l r : ι → ℝ)
    (h : ∀ i ∈ s, (x i)^2 = l i*r i)
    (hl : ∀ i ∈ s, 0 ≤ l i) (hr : ∀ i ∈ s, 0 ≤ r i)
    (he : ∑ i ∈ s, l i = ∑ i ∈ s, r i) :
    ∑ i ∈ s, x i ≤ ∑ i ∈ s, l i := by
  have h' := sum_le_sum (s := s) fun i hi => cycleAM (x i) (l i) (r i)
    (h i hi) (hl i hi) (hr i hi)
  rw [← mul_sum, sum_add_distrib, ← he] at h'
  linarith

theorem orbitSum {ι : Type*} (s : Finset ι) (x : ι → ℝ) (h : ∀ i ∈ s, 0 ≤ x i) :
    (∑ i ∈ s, x i ^ 2) ≤ (∑ i ∈ s, x i)^2 := by
  rw [sq (∑ i ∈ s, x i), sum_mul]
  refine sum_le_sum fun i hi => ?_
  rw [sq]
  exact mul_le_mul_of_nonneg_left (single_le_sum h hi) (h i hi)

theorem orbitRoot (q h z : ℝ) (hp : 0 ≤ h) (hz : 0 ≤ z)
    (he : q^2 ≤ h*z^2) : q ≤ Real.sqrt h * z := by
  have hx : (Real.sqrt h*z)^2 = h*z^2 := by rw [mul_pow, Real.sq_sqrt hp]
  nlinarith [mul_nonneg (Real.sqrt_nonneg h) hz]

theorem orbitOperator (a b g z : ℝ) (hg : 0 ≤ g)
    (hb : 0 ≤ b) (h : b ≤ Real.sqrt g * a) (h' : a^2 ≤ z) : b^2 ≤ g*z := by
  have h₁ := pow_le_pow_left₀ hb h 2
  rw [mul_pow, Real.sq_sqrt hg] at h₁
  exact h₁.trans (mul_le_mul_of_nonneg_left h' hg)

theorem halfMoment (a b c d : ℝ) :
    (a*b*c*d)^2 = (a^2*b^2)*(c^2*d^2) := by ring

theorem quarterMoment (a b c d : ℝ) :
    (a^3*b*c*d^3)^4 = (a^4*d^4)^3*(b^4*c^4) := by ring

theorem twoCauchy (x y z : ℝ) (hx : x^2 ≤ z) (hy : y^2 ≤ z) :
    x*y ≤ z := by nlinarith [sq_nonneg (x-y)]

theorem rowCauchy {ι : Type*} (s : Finset ι) (a b : ι → ℝ)
    (ha : ∑ i ∈ s, a i ^ 4 = 1) :
    (∑ i ∈ s, a i ^ 3 * b i)^2 ≤ ∑ i ∈ s, a i ^ 2*b i ^ 2 := by
  have h := sum_mul_sq_le_sq_mul_sq s (fun i => a i ^ 2) (fun i => a i * b i)
  simp only [mul_pow, ← pow_mul, show 2 * 2 = 4 from rfl, ha, one_mul] at h
  have e : (∑ i ∈ s, a i ^ 3 * b i) = ∑ i ∈ s, a i^2*(a i*b i) := by
    exact sum_congr rfl fun _ _ => by ring
  rw [e]
  exact h

theorem exchangeRows {ι : Type*} (s : Finset ι) (a b : ι → ℝ)
    (ha : ∑ i ∈ s, a i ^ 4 = 1) (hb : ∑ i ∈ s, b i ^ 4 = 1) :
    (∑ i ∈ s, a i^3*b i)*(∑ i ∈ s, b i^3*a i) ≤ ∑ i ∈ s, a i^2*b i^2 := by
  have h := rowCauchy s b a hb
  simp_rw [mul_comm (b _ ^ 2) (a _ ^ 2)] at h
  exact twoCauchy _ _ _ (rowCauchy s a b ha) h

theorem exchangeSum {ι κ : Type*} (s : Finset ι) (t : Finset κ)
    (p : ι → ℝ) (a : ι → κ → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (ha : ∀ i ∈ s, ∑ j ∈ t, a i j ^ 4 = 1) :
    (∑ i ∈ s, ∑ k ∈ s, p i*p k*
      ((∑ j ∈ t, a i j ^ 3 * a k j) * (∑ j ∈ t, a k j ^ 3 * a i j))) ≤
    ∑ j ∈ t, (∑ i ∈ s, p i*a i j ^ 2)^2 := by
  calc
    _ ≤ ∑ i ∈ s, ∑ k ∈ s, p i*p k*(∑ j ∈ t, a i j ^ 2 * a k j ^ 2) := by
      exact sum_le_sum fun i hi => sum_le_sum fun k hk =>
        mul_le_mul_of_nonneg_left (exchangeRows t (a i) (a k) (ha i hi) (ha k hk))
          (mul_nonneg (hp i hi) (hp k hk))
    _ = _ := by
      simp_rw [mul_sum]
      have hc (x : ι) :
          (∑ k ∈ s, ∑ j ∈ t, p x*p k*(a x j ^ 2 * a k j ^ 2)) =
          ∑ j ∈ t, ∑ k ∈ s, p x*p k*(a x j ^ 2 * a k j ^ 2) := sum_comm
      simp_rw [hc]
      rw [sum_comm]
      refine sum_congr rfl fun j _ => ?_
      rw [sq, sum_mul]
      refine sum_congr rfl fun i _ => ?_
      rw [mul_sum]
      exact sum_congr rfl fun _ _ => by ring

theorem rankObstruction {ι : Type*} (s : Finset ι) (z : ι → ℝ) (q : ℝ)
    (hp : ∑ i ∈ s, z i ^ 2 ≤ q) :
    (∑ i ∈ s, z i)^2 ≤ (s.card : ℝ)*q := by
  have h : (∑ i ∈ s, z i)^2 ≤ (s.card : ℝ)*(∑ i ∈ s, z i ^ 2) := by
    simpa using sum_mul_sq_le_sq_mul_sq s (fun _ => (1 : ℝ)) z
  exact h.trans (mul_le_mul_of_nonneg_left hp (by positivity))

theorem thresholdBound (x a : ℝ) (ha : 0 ≤ a)
    (h : x^4 ≤ a^4) : min 1 (x^4) ≤ a := by
  by_cases h' : 1 ≤ a
  · exact (min_le_left _ _).trans h'
  apply (min_le_right _ _).trans
  calc
    _ ≤ a^4 := h
    _ ≤ a := by
      have u : a^2 ≤ a := by nlinarith
      nlinarith [pow_le_pow_left₀ (sq_nonneg a) u 2]

theorem twoLoss (a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    max 0 (1-a*b) ≤ max 0 (1-a) + max 0 (1-b) := by
  rcases le_total 1 a with h|h
  · exact max_le (by positivity) (by
      nlinarith [le_max_right (0:ℝ) (1-b), le_max_left (0:ℝ) (1-a)])
  rcases le_total 1 b with k|k
  · exact max_le (by positivity) (by
      nlinarith [le_max_right (0:ℝ) (1-a), le_max_left (0:ℝ) (1-b)])
  exact max_le (by positivity) (by
    nlinarith [le_max_right (0:ℝ) (1-a), le_max_right (0:ℝ) (1-b),
      mul_nonneg (sub_nonneg.mpr h) (sub_nonneg.mpr k)])

theorem threeLoss (a b c : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c) :
    max 0 (1-a*b*c) ≤ max 0 (1-a)+max 0 (1-b)+max 0 (1-c) :=
  (twoLoss (a*b) c (mul_nonneg ha hb) hc).trans
    (add_le_add_left (twoLoss a b ha hb) _)

theorem weightedRatio {ι : Type*} (s : Finset ι) (p q : ι → ℝ) (k : ℝ) :
    max 0 ((∑ i ∈ s, p i)-k*(∑ i ∈ s, q i)) ≤
      ∑ i ∈ s, max 0 (p i-k*q i) := by
  rw [mul_sum, ← sum_sub_distrib]
  exact max_le (sum_nonneg fun _ _ => le_max_left _ _)
    (sum_le_sum fun _ _ => le_max_right _ _)


theorem bridgeDistance (u v : ℝ) (hu : 0 ≤ u) (hv : 0 ≤ v) :
    (Real.sqrt (u*v)-v)^2 ≤ (u-v)^2 := by
  rw [Real.sqrt_mul hu]
  have q := Real.sqrt_nonneg u
  have r := Real.sqrt_nonneg v
  calc
    _ = (Real.sqrt u-Real.sqrt v)^2 * (Real.sqrt v)^2 := by
      rw [← mul_pow, sub_mul, ← sq, Real.sq_sqrt hv]
    _ ≤ (Real.sqrt u-Real.sqrt v)^2 * (Real.sqrt u+Real.sqrt v)^2 := by
      exact mul_le_mul_of_nonneg_left
        (pow_le_pow_left₀ r (by linarith) 2) (sq_nonneg _)
    _ = (u-v)^2 := by rw [← mul_pow, mul_comm, ← sq_sub_sq, Real.sq_sqrt hu, Real.sq_sqrt hv]

theorem traceDeficit (w g h a b d : ℝ) (hx : 2*a ≤ w+g)
    (hy : 2*b = h+g-d) : 2*(a-b) ≤ w-h+d := by linarith

theorem openAffinity {ι : Type*} (s : Finset ι) (a b c d : ι → ℝ) :
    (∑ i ∈ s, (a i*b i)*(c i*d i))^2 ≤
      (∑ i ∈ s, (a i*d i)^2)*(∑ i ∈ s, (c i*b i)^2) := by
  have h := sum_mul_sq_le_sq_mul_sq s (fun i => a i*d i) (fun i => c i*b i)
  have e : (∑ i ∈ s, (a i*b i)*(c i*d i)) =
      ∑ i ∈ s, (a i*d i)*(c i*b i) :=
    sum_congr rfl fun _ _ => by ring
  rw [e]
  exact h

theorem productFromSides (x y z : ℝ) (h : x^2 ≤ y*z) : 2*x^2 ≤ y^2+z^2 := by
  nlinarith [sq_nonneg (y-z)]

theorem orbitGram {ι : Type*} (s : Finset ι) (a : ι → ℝ) (x g : ℝ)
    (hx : 0 ≤ x) (ha : x ≤ ∑ i ∈ s, a i) (hg : 0 < g)
    (hc : (s.card : ℝ) = g) :
    x^2/g ≤ ∑ i ∈ s, a i ^ 2 := by
  rw [div_le_iff₀ hg, mul_comm, ← hc]
  apply (pow_le_pow_left₀ hx ha 2).trans
  simpa using sum_mul_sq_le_sq_mul_sq s (fun _ => (1:ℝ)) a

theorem totalGramCost {ι : Type*} (s : Finset ι) (u v : ι → ℝ) (C D : ℝ)
    (hu : ∑ i ∈ s, u i^2 ≤ C) (hv : ∑ i ∈ s, (v i-u i)^2 ≤ D) :
    (∑ i ∈ s, v i^2) ≤ 2*C+2*D := by
  have h := sum_le_sum (s := s) (f := fun i => v i^2)
    (g := fun i => 2*u i^2+2*(v i-u i)^2) fun i _ => by
      nlinarith [sq_nonneg (v i-2*u i)]
  rw [sum_add_distrib, ← mul_sum, ← mul_sum] at h
  linarith

theorem bayesPair (p q a b : ℝ) (hp : 0 ≤ p) (hq : 0 ≤ q) (ha : 0 ≤ a)
    (hb : 0 ≤ b) (h : p*a^2 ≤ q*b^2) :
    p*a^2 ≤ Real.sqrt p * Real.sqrt q * (a*b) := by
  have hx : (Real.sqrt p * a)^2 ≤ (Real.sqrt q*b)^2 := by
    rwa [mul_pow, mul_pow, Real.sq_sqrt hp, Real.sq_sqrt hq]
  have hx' : Real.sqrt p * a ≤ Real.sqrt q * b := by
    nlinarith [mul_nonneg (Real.sqrt_nonneg q) hb]
  have hy := mul_le_mul_of_nonneg_left hx' (mul_nonneg (Real.sqrt_nonneg p) ha)
  calc
    _ = Real.sqrt p*a*(Real.sqrt p*a) := by rw [← sq, mul_pow, Real.sq_sqrt hp]
    _ ≤ _ := hy.trans (le_of_eq (by ring))

theorem priorCeiling (x y a b u : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hp : 0 ≤ u) (h : x*y ≤ u) : 2*(x*y*(a*b)) ≤ u*(a^2+b^2) := by
  have hs := mul_le_mul_of_nonneg_right h (mul_nonneg ha hb)
  nlinarith [mul_nonneg hp (sq_nonneg (a-b))]

theorem crossReject (a b x y r k : ℝ) (hx : 0 < x) (hy : 0 < y)
    (hr : 0 < r) (hk : 0 < k) (hu : k ≤ a) (hv : k ≤ b)
    (hx' : x ≤ r) (hy' : y ≤ r) : k^2/r^2 ≤ a*b/(x*y) := by
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  have hp : x*y ≤ r^2 := by rw [sq]; exact mul_le_mul hx' hy' hy.le hr.le
  have hq : k^2 ≤ a*b := by rw [sq]; exact mul_le_mul hu hv hk.le (hk.le.trans hu)
  exact mul_le_mul hq hp (by positivity) ((sq_nonneg _).trans hq)

theorem heavyEvent (x y z k : ℝ) (hp : 0 < k) (hy : 1 < y)
    (hx : k*y ≤ x) (hz : z = 1-k/x) : 1-1/y ≤ z := by
  have hy' : 0 < y := by linarith
  have hx' : 0 < x := lt_of_lt_of_le (by positivity) hx
  rw [hz]
  exact sub_le_sub_left ((div_le_div_iff₀ hx' hy').mpr (by linarith)) _

theorem hashLoss (a u : ℝ) (ha : 0 ≤ a) (h : a ≤ u) : a^2 ≤ u*a := by
  rw [sq]
  exact mul_le_mul_of_nonneg_right h ha

theorem hashVariance {ι : Type*} (s : Finset ι) (a : ι → ℝ) (u : ℝ)
    (hu : 0 ≤ u) (ha : ∀ i ∈ s, 0 ≤ a i) (h : ∀ i ∈ s, a i ≤ u)
    (ht : ∑ i ∈ s, a i ≤ 1) : ∑ i ∈ s, a i^2 ≤ u := by
  have q := sum_le_sum fun i hi => hashLoss (a i) u (ha i hi) (h i hi)
  rw [← mul_sum] at q
  exact q.trans (by nlinarith)

theorem posteriorMoment (p b : ℝ) (hp : 0 < p) (hb : 0 < b) :
    p*(1/Real.sqrt p) = Real.sqrt p ∧
      (p/b)*(b/Real.sqrt p) = Real.sqrt p := by
  have h₁ : 0 < Real.sqrt p := Real.sqrt_pos.mpr hp
  constructor <;> field_simp <;> nlinarith [Real.sq_sqrt hp.le]

theorem positiveChannel (m : ℝ) (hm : 2 < m) :
    (m-1)/m + (m-1)*(1/(m*(m-1))) = 1 ∧
    (((m-1)/m)/(1/(m*(m-1))))^2 = (m-1)^4 := by
  have hp : 0 < m := by linarith
  have hq : 0 < m-1 := by linarith
  constructor <;> field_simp
  ring

theorem twoSpectralWeights (m v : ℝ) :
    (1+(m-1)*v)*(1+(m-1)*v^3)-(1+(m-1)*v^2)^2 =
      (m-1)*v*(1-v)^2 := by ring

theorem twoExponentials (a b x y : ℝ) :
    (a+b)*(a*x^2+b*y^2)-(a*x+b*y)^2 = a*b*(x-y)^2 := by ring

theorem longitudinalPower : ((4:ℝ)/3)^3 = 64/27 := by norm_num

theorem frameCloseness (x b : ℝ) (hx : b ≤ x) (hb : 0 ≤ b) :
    (x-b)^2 ≤ x^2-b^2 := by nlinarith

theorem polarLift (x : ℝ) (h : 0 ≤ x) : (Real.sqrt x-1)^2 ≤ (x-1)^2 := by
  simpa using bridgeDistance x 1 h (by norm_num)

theorem singularRounding (x a b : ℝ)
    (h : (x-b)^2 ≤ (x-a)^2) (h' : 1/4 ≤ |a-b|) : 1 ≤ 64*(x-a)^2 := by
  have he := pow_le_pow_left₀ (by norm_num : (0 : ℝ) ≤ 1/4) h' 2
  rw [sq_abs] at he
  nlinarith [sq_nonneg (2*x-a-b)]

theorem purityBound (x y C : ℝ) (hu : 0 ≤ C) (h : x^2+y^2 ≤ C) :
    (x^4-y^4)^2 ≤ 2*C^3*(x-y)^2 := by
  have hl : (x+y)^2 ≤ 2*C := by nlinarith [sq_nonneg (x-y)]
  calc
    _ = (x+y)^2*(x^2+y^2)^2*(x-y)^2 := by ring
    _ ≤ (2*C)*C^2*(x-y)^2 := by
      exact mul_le_mul_of_nonneg_right
        (mul_le_mul hl (pow_le_pow_left₀ (by positivity) h 2) (sq_nonneg _) (by positivity))
        (sq_nonneg _)
    _ = _ := by ring

theorem orbitMass (n s : ℝ) (hn : 0 ≤ n) (hs : 0 ≤ s) :
    (Real.sqrt (n*s)-Real.sqrt n)^2 ≤ n*(s-1)^2 := by
  rw [Real.sqrt_mul hn]
  have h : Real.sqrt n*Real.sqrt s-Real.sqrt n = Real.sqrt n*(Real.sqrt s-1) := by ring
  rw [h, mul_pow, Real.sq_sqrt hn]
  exact mul_le_mul_of_nonneg_left (polarLift s hs) hn

theorem offDiagonalSum {ι : Type*} (s : Finset ι) (a b : ι → ℝ) (h : ℝ)
    (h₁ : ∑ i ∈ s, (a i)^2 ≤ h) (h₂ : ∑ i ∈ s, (b i)^2 ≤ h) :
    ∑ i ∈ s, a i*b i ≤ h := by
  have u := sum_le_sum (s := s) (f := fun i => 2*(a i*b i))
    (g := fun i => (a i)^2+(b i)^2)
    fun i _ => by nlinarith [sq_nonneg (a i-b i)]
  rw [← mul_sum, sum_add_distrib] at u
  linarith

theorem hashTrace {ι : Type*} [DecidableEq ι] (s : Finset ι) (f : ι → ι → ℝ) (b : ℝ) :
    (∑ i ∈ s, ∑ j ∈ s, (if i=j then b else 1)*f i j) =
    (∑ i ∈ s, ∑ j ∈ s, f i j)+(b-1)*(∑ i ∈ s, f i i) := by
  rw [mul_sum, ← sum_add_distrib]
  refine sum_congr rfl fun i hi => ?_
  have eq (j : ι) : (if i=j then b else 1)*f i j =
      f i j + (if i=j then (b-1)*f i j else 0) := by
    by_cases e : i = j <;> simp [e]
    ring
  simp_rw [eq, sum_add_distrib]
  simp [hi]

theorem criticalIndicator (s d r : ℝ) (h : r ≠ 0) :
    (s/r)*(1-(d+1/r)*(s-r))*(1+d*(s-r))-1 =
     -(s-r)^2*((d+1/r)^2-d/r+(s-r)*(d+1/r)*d/r) := by
  field_simp
  ring

theorem derivativeCancellation (x y : ℝ) (h : y ≠ 0) :
    x-(x/y)*y = 0 := by simp [h]

theorem initialGap (x y u : ℝ) (hu : 0 ≤ u) (h : 1/8 ≤ |x-y|) :
    u ≤ 64*u*(x-y)^2 := by
  have e := pow_le_pow_left₀ (by norm_num : (0:ℝ) ≤ 1/8) h 2
  rw [sq_abs] at e
  nlinarith [mul_le_mul_of_nonneg_left e hu]

theorem oddSplit (a b p q : ℝ) :
    ((a*p+b*q)/2-(b*p+a*q)/2) = ((a-b)/2)*(p-q) ∧
    ((a*p+b*q)/2+(b*p+a*q)/2) = ((a+b)/2)*(p+q) := by
  constructor <;> ring

theorem signEnergy (a b : ℝ) (hp : a^2+b^2 = 2) :
    ((a-b)/2)^2+((a+b)/2)^2 = 1 := by nlinarith

theorem oddPair (a b : ℝ) :
    2*((a-b)/2)^2 ≤ a^2+b^2 := by nlinarith [sq_nonneg (a+b)]

theorem representativeSwitch (p q s t w : ℝ) (hs : s^2 = 1)
    (ht : t^2 = 1) (hw : w^2 = 1) :
    (s*t*p)*(s*w*q) = t*w*(p*q) ∧ (t*w)^2 = 1 := by
  constructor
  · calc
      _ = s^2*(t*w*(p*q)) := by ring
      _ = _ := by rw [hs, one_mul]
  · rw [mul_pow, ht, hw, one_mul]

theorem fanoInverse (a u v C : ℝ) (h : u = 2*a+C) (h' : v = 3*C) :
    (u-v/3)/2 = a := by linarith

theorem orbitIdentity (a b c d : ℝ) :
    (a+2*b+4*c+8*d)-(a+b+c+d) = b+3*c+7*d := by ring

theorem majorityError (x y z : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) (hz : 0 ≤ z) :
    x*y*(1-z)+y*z*(1-x)+z*x*(1-y)+x*y*z ≤ x^2+y^2+z^2 := by
  nlinarith [sq_nonneg (x-y), sq_nonneg (y-z), sq_nonneg (z-x),
    mul_nonneg (mul_nonneg hx hy) hz]

theorem absoluteTest (r a : ℝ) (ha : a = 0 ∨ a = 1)
    (he : abs (|r| - a) < 1/2) : 1/2 < |r| ↔ a = 1 := by
  have h := abs_lt.mp he
  rcases ha with h' | h'
  · constructor <;> intro ht <;> linarith
  · constructor <;> intro ht <;> linarith

theorem posteriorSquare (r b : ℝ) (h : r^2+b^2 = 1) (hb : 0 ≤ b) :
    r^2/4 ≤ (1-b)/2 ∧ (1-b)/2 ≤ r^2/2 := by
  have h' : b ≤ 1 := by nlinarith [sq_nonneg r]
  constructor <;> nlinarith [sq_nonneg (1-b)]

theorem cosetError (x y d t : ℝ) (ht : 0 ≤ t)
    (h : t ≤ x+y+d) (hd : d ≤ 1) (hd' : 0 ≤ d) :
    t^2 ≤ 3*(x^2+y^2+d) := by
  have hl := pow_le_pow_left₀ ht h 2
  nlinarith [sq_nonneg (x-y), sq_nonneg (x-d), sq_nonneg (y-d)]

theorem subsetTally (a b : ℝ) (ha : 0 ≤ a) (h : 1/4 ≤ a ∨ b = 0)
    (hb : b ≤ 1) : b ≤ 4*a := by rcases h with h | h <;> linarith

theorem resampleGuess (s p : ℝ) (h : p^2 ≤ s) :
    1-s ≤ 2*(1-p) := by nlinarith [sq_nonneg (1-p)]

theorem distanceTransfer (d p q a b : ℝ) (ha : 0 ≤ a)
    (hp : p ≤ d) (h : d ≤ p+a) (h' : |q-p| ≤ b) : |q-d| ≤ a+b := by
  rcases abs_le.mp h' with ⟨hl, hr⟩
  exact abs_le.mpr ⟨by linarith, by linarith⟩

theorem contrastOverlap (a b p : ℝ) (ha : 0 < a) (hb : 0 < b) :
    min (p^2/a) (p^2/b) = p^2/max a b := by
  rcases le_total a b with h | h
  · rw [max_eq_right h, min_eq_right (div_le_div_of_nonneg_left (sq_nonneg p) ha h)]
  · rw [max_eq_left h, min_eq_left (div_le_div_of_nonneg_left (sq_nonneg p) hb h)]

end Fuse183

#print axioms Fuse183.capLength
#print axioms Fuse183.separatingGap
#print axioms Fuse183.undoJoin
#print axioms Fuse183.cycleAM
#print axioms Fuse183.integralCycle
#print axioms Fuse183.orbitSum
#print axioms Fuse183.orbitRoot
#print axioms Fuse183.orbitOperator
#print axioms Fuse183.halfMoment
#print axioms Fuse183.quarterMoment
#print axioms Fuse183.twoCauchy
#print axioms Fuse183.rowCauchy
#print axioms Fuse183.exchangeRows
#print axioms Fuse183.exchangeSum
#print axioms Fuse183.rankObstruction
#print axioms Fuse183.thresholdBound
#print axioms Fuse183.twoLoss
#print axioms Fuse183.threeLoss
#print axioms Fuse183.weightedRatio
#print axioms Fuse183.bridgeDistance
#print axioms Fuse183.traceDeficit
#print axioms Fuse183.openAffinity
#print axioms Fuse183.productFromSides
#print axioms Fuse183.orbitGram
#print axioms Fuse183.totalGramCost
#print axioms Fuse183.bayesPair
#print axioms Fuse183.priorCeiling
#print axioms Fuse183.crossReject
#print axioms Fuse183.heavyEvent
#print axioms Fuse183.hashLoss
#print axioms Fuse183.hashVariance
#print axioms Fuse183.posteriorMoment
#print axioms Fuse183.positiveChannel
#print axioms Fuse183.twoSpectralWeights
#print axioms Fuse183.twoExponentials
#print axioms Fuse183.longitudinalPower
#print axioms Fuse183.frameCloseness
#print axioms Fuse183.polarLift
#print axioms Fuse183.singularRounding
#print axioms Fuse183.purityBound
#print axioms Fuse183.orbitMass
#print axioms Fuse183.offDiagonalSum
#print axioms Fuse183.hashTrace
#print axioms Fuse183.criticalIndicator
#print axioms Fuse183.derivativeCancellation
#print axioms Fuse183.initialGap
#print axioms Fuse183.oddSplit
#print axioms Fuse183.signEnergy
#print axioms Fuse183.oddPair
#print axioms Fuse183.representativeSwitch
#print axioms Fuse183.fanoInverse
#print axioms Fuse183.orbitIdentity
#print axioms Fuse183.majorityError
#print axioms Fuse183.absoluteTest
#print axioms Fuse183.posteriorSquare
#print axioms Fuse183.cosetError
#print axioms Fuse183.subsetTally
#print axioms Fuse183.resampleGuess
#print axioms Fuse183.distanceTransfer
#print axioms Fuse183.contrastOverlap
