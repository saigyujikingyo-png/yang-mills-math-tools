import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/- Finite sums for split bridges, escape costs and path cancellation. -/
noncomputable section
namespace Escape211
open Finset

variable {ι κ : Type*}

theorem posteriorPair (v w a : ℝ) (ha : 1/2 ≤ a) (hw : v+w ≤ 1) :
    2*(a-1/2)^2 ≤ (v-a)^2 + (w-a)^2 := by
  nlinarith [sq_nonneg (v-w), mul_nonneg (show 0 ≤ 1-v-w by linarith)
    (show 0 ≤ 4*a-1-v-w by linarith)]

theorem survivalFloor (x y : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) :
    1-(1-x)*(1-y) ≤ x+y := by nlinarith

theorem orbitImbalance (s : Finset ι) (b r : ι → ℝ)
    (hb : ∀ i ∈ s, 0 ≤ b i) (hr : ∀ i ∈ s, 0 ≤ r i) :
    max (2*(∑ i ∈ s, b i*r i) - (∑ i ∈ s, b i)*(∑ i ∈ s, r i)) 0 ≤
    ∑ i ∈ s, max (2*b i-∑ j ∈ s, b j) 0 * max (2*r i-∑ j ∈ s, r j) 0 := by
  classical
  have nn : ∀ i ∈ s, 0 ≤ max (2*b i-∑ j ∈ s, b j) 0 * max (2*r i-∑ j ∈ s, r j) 0 :=
    fun _ _ => mul_nonneg (le_max_right _ _) (le_max_right _ _)
  refine max_le ?_ (sum_nonneg nn)
  by_cases hi : ∃ i ∈ s, (∑ j ∈ s, r j) < 2*r i
  · obtain ⟨i, hi, hh⟩ := hi
    have h : (∑ j ∈ s.erase i, b j*r j) ≤
        ((∑ j ∈ s, b j)-b i)*((∑ j ∈ s, r j)-r i) := by
      rw [← sum_erase_eq_sub hi, ← sum_erase_eq_sub hi, sum_mul]
      refine sum_le_sum fun j hj => mul_le_mul_of_nonneg_left ?_ (hb j (mem_of_mem_erase hj))
      exact single_le_sum (fun k hk => hr k (mem_of_mem_erase hk)) hj
    have hj := sum_erase_eq_sub (f := fun j => b j*r j) hi
    have h1 : 0 ≤ 2*r i - ∑ j ∈ s, r j := sub_nonneg.mpr hh.le
    apply le_trans _ (single_le_sum nn hi)
    rw [max_eq_left h1]
    apply le_trans _ (mul_le_mul_of_nonneg_right (le_max_left _ 0) h1)
    linarith
  · have hh : ∀ i ∈ s, 2*r i ≤ (∑ j ∈ s, r j) :=
      fun i hmem => le_of_not_gt (fun h => hi ⟨i,hmem,h⟩)
    have h : 2*(∑ i ∈ s, b i*r i) ≤ (∑ i ∈ s, b i)*(∑ i ∈ s, r i) := by
      rw [mul_sum, sum_mul]
      refine sum_le_sum fun i hi => ?_
      rw [mul_left_comm]
      exact mul_le_mul_of_nonneg_left (hh i hi) (hb i hi)
    exact le_trans (sub_nonpos.mpr h) (sum_nonneg nn)

theorem productCharge (x y p : ℝ) (h : x ≤ y) (hp : 0 ≤ p) :
    1-p*y ≤ 1-p*x := by nlinarith

theorem revealSplit (s : Finset ι) (w y : ι → ℝ) (p z : ℝ)
    (hw : (∑ i ∈ s, w i)=1) (hp : 0 ≤ p)
    (hy : z ≤ ∑ i ∈ s, w i * y i) :
    (∑ i ∈ s, w i * (1-p*y i)) ≤ 1-p*z := by
  simp_rw [mul_sub, mul_one, mul_left_comm (w _) p]
  rw [sum_sub_distrib, hw, ← mul_sum]
  exact productCharge _ _ _ hy hp

theorem maximalEvent (s : Finset ι) (w y u : ι → ℝ) (t d : ℝ)
    (ht : 0 < t) (hw : ∀ i ∈ s, 0 ≤ w i) (h : ∀ i ∈ s, t*u i ≤ y i)
    (hy : (∑ i ∈ s, w i * y i) ≤ d) :
    (∑ i ∈ s, w i * u i) ≤ d/t := by
  rw [le_div_iff₀ ht, mul_comm, mul_sum]
  refine le_trans (sum_le_sum fun i hi => ?_) hy
  rw [mul_left_comm]
  exact mul_le_mul_of_nonneg_left (h i hi) (hw i hi)

theorem sumRisk (s : Finset ι) (w y : ι → ℝ) (b : ℝ)
    (h : ∀ i ∈ s, w i ≤ b*y i) :
    (∑ i ∈ s, w i) ≤ b*(∑ i ∈ s, y i) := by
  rw [mul_sum]
  exact sum_le_sum h

theorem retainedLoss (g u d b : ℝ) (hg : g ≤ 1) (h : u ≤ b*d)
    (hu : 0 ≤ u) : g-b*d ≤ g*(1-u) := by nlinarith

theorem fractionalCover (s : Finset ι) (t : Finset κ)
    (c : ι → κ → ℝ) (w : ι → ℝ) (x : κ → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hx : ∀ j ∈ t, 0 ≤ x j)
    (hit : ∀ i ∈ s, 1 ≤ ∑ j ∈ t, c i j*x j)
    (cap : ∀ j ∈ t, (∑ i ∈ s, w i*c i j) ≤ 1) :
    (∑ i ∈ s, w i) ≤ ∑ j ∈ t, x j := by
  calc
    _ ≤ ∑ i ∈ s, w i * ∑ j ∈ t, c i j*x j :=
      sum_le_sum fun i hi => le_mul_of_one_le_right (hw i hi) (hit i hi)
    _ = ∑ j ∈ t, (∑ i ∈ s, w i*c i j) * x j := by
      simp_rw [mul_sum, sum_mul, mul_assoc]
      rw [sum_comm]
    _ ≤ _ := sum_le_sum fun j hj => mul_le_of_le_one_left (hx j hj) (cap j hj)

theorem crossMargin (a b c d t : ℝ) (ha : 2*t < a) (hb : 2*t < b)
    (hc : c ≤ t) (hd : d ≤ t) : 2*t < a+b-c-d := by linarith

theorem squareMask (s : Finset ι) (w p : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (h : (∑ i ∈ s, w i)=1) :
    (∑ i ∈ s, w i*p i)^2 ≤ ∑ i ∈ s, w i*(p i)^2 := by
  let a := ∑ i ∈ s, w i*p i
  have hs : 0 ≤ ∑ i ∈ s, (w i*(p i)^2 - 2*a*(w i*p i) + a^2*w i) := by
    refine sum_nonneg fun i hi => ?_
    nlinarith [mul_nonneg (hw i hi) (sq_nonneg (p i - a))]
  rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, ← mul_sum, h] at hs
  unfold a at hs
  nlinarith

theorem survivorStep (p s r : ℝ) (hp : 0 ≤ p) (hs : 0 ≤ s)
    (h : p*s ≤ 1-p) (hr : 0 ≤ r) :
    p * max (1-r) 0 * (s+r) ≤ 1-p*max (1-r) 0 := by
  rcases le_total r 1 with hr1 | hr1
  · rw [max_eq_left (sub_nonneg.mpr hr1)]
    nlinarith [mul_nonneg (mul_nonneg hp hr) hs, mul_nonneg hp (sq_nonneg r)]
  · rw [max_eq_right (sub_nonpos.mpr hr1)]
    norm_num

theorem surviveAll (s : Finset ι) (r : ι → ℝ) (hr : ∀ i, 0 ≤ r i) :
    (∏ i ∈ s, max (1-r i) 0) * (∑ i ∈ s, r i) ≤
    1-(∏ i ∈ s, max (1-r i) 0) := by
  classical
  induction s using Finset.induction_on with
  | empty => simp
  | @insert k s hk ih =>
    rw [prod_insert hk, sum_insert hk, mul_comm (max _ _), add_comm (r k)]
    exact survivorStep _ _ _ (prod_nonneg fun i _ => le_max_right _ _)
      (sum_nonneg fun i _ => hr i) ih (hr k)

theorem tangentExp (u a : ℝ) :
    Real.exp a * (1 + (u-a)) ≤ Real.exp u := by
  rw [add_comm 1]
  have h := mul_le_mul_of_nonneg_left (Real.add_one_le_exp (u-a)) (Real.exp_pos a).le
  rwa [← Real.exp_add, add_sub_cancel] at h

theorem weightedExp (s : Finset ι) (w x : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (a m : ℝ)
    (hm : (∑ i ∈ s, w i) = m) (ha : (∑ i ∈ s, w i*x i) = m*a) :
    m * Real.exp a ≤ ∑ i ∈ s, w i * Real.exp (x i) := by
  have ht := sum_le_sum (s := s) fun i hi =>
    mul_le_mul_of_nonneg_left (tangentExp (x i) a) (hw i hi)
  have h : (∑ i ∈ s, w i*(Real.exp a*(1+(x i-a)))) = m*Real.exp a := by
    calc
      _ = ∑ i ∈ s, (w i*Real.exp a + (w i*x i)*Real.exp a -
          w i*(a*Real.exp a)) := sum_congr rfl fun _ _ => by ring
      _ = _ := by rw [sum_sub_distrib, sum_add_distrib, ← sum_mul, ← sum_mul,
                    ← sum_mul, hm, ha]; ring
  rwa [h] at ht

theorem negativeTail (x : ℝ) : max (-x) 0 ≤ 2*Real.exp (-x/2) := by
  refine max_le ?_ (by positivity)
  linarith [Real.add_one_le_exp (-x/2)]

theorem weightedUpper (x z : ℝ) (hz : 0 ≤ z) (hu : z ≤ 1) :
    z*x ≤ x+max (-x) 0 := by
  rcases le_total 0 x with h | h
  · nlinarith [le_max_right (-x) 0]
  · nlinarith [le_max_left (-x) 0]

theorem budgetTerm (s a x k t : ℝ) (hs : 0 < s) (h : a ≤ x+k)
    (ht : s*Real.exp (-a/s) ≤ t) :
    s*Real.exp (-x/s) ≤ Real.exp (k/s)*t := by
  calc
    _ ≤ s*Real.exp (k/s + -a/s) := by
      refine mul_le_mul_of_nonneg_left (Real.exp_le_exp.mpr ?_) hs.le
      rw [← add_div]
      exact div_le_div_of_nonneg_right (by linarith) hs.le
    _ = Real.exp (k/s) * (s*Real.exp (-a/s)) := by rw [Real.exp_add]; ring
    _ ≤ _ := mul_le_mul_of_nonneg_left ht (Real.exp_pos _).le

theorem budgetAll (s : Finset ι) (x r : ι → ℝ) (m c d : ℝ)
    (hm : 0 < m) (hc : 0 ≤ c) (hd : (∑ i ∈ s, r i) ≤ d)
    (h : ∀ i ∈ s, m*Real.exp (-x i/m) ≤ c*r i) :
    (∑ i ∈ s, Real.exp (-x i/m)) ≤ c*d/m := by
  rw [le_div_iff₀ hm, mul_comm, mul_sum]
  refine le_trans (sum_le_sum h) ?_
  rw [← mul_sum]
  exact mul_le_mul_of_nonneg_left hd hc

theorem tinyTerm (s : Finset ι) (x : ι → ℝ) (m t : ℝ) (i : ι)
    (hi : i ∈ s) (h : (∑ j ∈ s, Real.exp (-x j/m)) < 1)
    (hm : 0 < m) (ht : 0 < t) (htm : t ≤ m) :
    Real.exp (-x i/t) ≤ Real.exp (-x i/m) := by
  have p := lt_of_le_of_lt (single_le_sum (fun j _ => (Real.exp_pos (-x j/m)).le) hi) h
  have h0 := Real.exp_lt_one_iff.mp p
  have hn : 0 ≤ x i := by
    by_contra! hneg
    exact (not_le_of_gt h0) (div_nonneg (by linarith) hm.le)
  rw [Real.exp_le_exp, div_le_div_iff₀ ht hm]
  nlinarith

theorem maskBound (s p u : ℝ) (hp : 0 ≤ p) (hu2 : u ≤ p^2)
    (hs : 0 < s) (h : u ≤ s^2) : u / p ≤ s := by
  rcases hp.eq_or_lt with e | hp'
  · simp [← e, hs.le]
  rw [div_le_iff₀ hp']
  rcases le_total p s with hps | hps <;> nlinarith

theorem polarize (a b c d : ℝ) :
    (a-c)*(b-d) = ((a+b)-(c+d))^2/4 - ((a-b)-(c-d))^2/4 := by ring

theorem variancePair (s : Finset ι) (p x : ι → ℝ) :
    (∑ i ∈ s, ∑ j ∈ s, p i*p j*(x i-x j)^2) =
    2*(∑ i ∈ s, p i)*(∑ i ∈ s, p i*(x i)^2)-2*(∑ i ∈ s, p i*x i)^2 := by
  calc
    _ = ∑ i ∈ s, ∑ j ∈ s,
      (p i*(x i)^2*p j + p i*(p j*(x j)^2) - 2*(p i*x i)*(p j*x j)) :=
        sum_congr rfl fun _ _ => sum_congr rfl fun _ _ => by ring
    _ = _ := by
      simp_rw [sum_sub_distrib, sum_add_distrib, ← mul_sum, ← sum_mul]
      rw [← mul_sum]
      ring

theorem pairVarianceBound (a b c p : ℝ) (hp : 0 < p)
    (h : a = 2*p*b-2*c^2) : a/p ≤ 2*b := by
  rw [div_le_iff₀ hp]
  nlinarith [sq_nonneg c]

theorem swapEqual (a b : ℝ) : max (a-b) 0 - max (b-a) 0 = a-b := by
  rcases le_total a b with h | h
  · rw [max_eq_right (by linarith), max_eq_left (by linarith)]
    ring
  · rw [max_eq_left (by linarith), max_eq_right (by linarith)]
    ring

theorem residualOdds (a b : ℝ) (ha : 0 < a) :
    a*(1-min 1 (b/a)) = max (a-b) 0 := by
  rcases le_total a b with h | h
  · rw [min_eq_left ((one_le_div ha).mpr h), max_eq_right (by linarith)]
    ring
  · rw [min_eq_right ((div_le_one ha).mpr h), max_eq_left (by linarith)]
    rw [mul_sub, mul_div_cancel₀ _ ha.ne', mul_one]

theorem residualCap (a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    max (a-b) 0 ≤ a := max_le (by linarith) ha

theorem glueDifference (a b c d u v x y : ℝ)
    (hl : a-b = u-v) (hr : c-d = x-y) :
    a*c+b*d-(a*d+b*c) = u*x+v*y-(u*y+v*x) := by
  calc
    _ = (a-b)*(c-d) := by ring
    _ = _ := by rw [hl, hr]; ring

theorem glueSum (s : Finset ι) (a b c d u v x y : ι → ℝ)
    (hl : ∀ i ∈ s, a i-b i = u i-v i)
    (hr : ∀ i ∈ s, c i-d i = x i-y i) :
    (∑ i ∈ s, (a i*c i+b i*d i)) - (∑ i ∈ s, (a i*d i+b i*c i)) =
    (∑ i ∈ s, (u i*x i+v i*y i)) - (∑ i ∈ s, (u i*y i+v i*x i)) := by
  rw [← sum_sub_distrib, ← sum_sub_distrib]
  exact sum_congr rfl fun i hi => glueDifference _ _ _ _ _ _ _ _ (hl i hi) (hr i hi)

theorem cancelSum [Fintype ι] (a b : ι → ℝ) (f : Equiv.Perm ι) :
    (∑ i, max (a i - b (f i)) 0) - (∑ j, max (b j - a (f.symm j)) 0) =
    (∑ i, a i) - ∑ j, b j := by
  rw [← Equiv.sum_comp f (fun j => max (b j - a (f.symm j)) 0)]
  simp only [Equiv.symm_apply_apply]
  rw [← sum_sub_distrib, ← Equiv.sum_comp f b, ← sum_sub_distrib]
  exact sum_congr rfl fun _ _ => swapEqual _ _

theorem survivorMass (a b f g : ℝ) (ha : 0 < a) (hf : 0 ≤ f) (hg : 0 ≤ g)
    (h : f-g = a-b) : 1-f/a ≤ min 1 (b/a) := by
  refine le_min (by linarith [div_nonneg hf ha.le]) ?_
  rw [sub_le_iff_le_add, ← add_div, one_le_div ha]
  linarith

theorem cancellationTerm (w s t : ℝ) :
    (w*s)*(1-t) = w*(s*(1-t)) := by ring

theorem reverseProjection (s : Finset ι) (t : Finset κ)
    (w : ι → ℝ) (p : ι → κ → ℝ) (u : κ → ℝ)
    (hw : (∑ i ∈ s, w i)=1)
    (hp : ∀ i ∈ s, ∀ j ∈ t, p i j ≤ u j)
    (hn : ∀ i ∈ s, 0 ≤ w i) :
    (∑ i ∈ s, w i*(∑ j ∈ t, p i j)) ≤ ∑ j ∈ t, u j := by
  have h := sum_le_sum (s := s) fun i hi =>
    mul_le_mul_of_nonneg_left (sum_le_sum (hp i hi)) (hn i hi)
  rwa [← sum_mul, hw, one_mul] at h

theorem inverseBudget (s : Finset ι) (r p : ι → ℝ) (k : ℝ)
    (hk : 0 < k) (hr : ∀ i ∈ s, 0 ≤ r i) (hp : ∀ i ∈ s, p i ≤ 1)
    (hs : (∑ i ∈ s, r i) ≤ k) :
    (∑ i ∈ s, p i*r i/k) ≤ 1 := by
  simp_rw [div_eq_mul_inv]
  rw [← sum_mul, ← div_eq_mul_inv, div_le_one hk]
  exact le_trans (sum_le_sum fun i hi => mul_le_of_le_one_left (hr i hi) (hp i hi)) hs

theorem reverseMass (a b w z : ℝ) (ha : 0 < a) (h : a*w ≤ b*z) :
    w ≤ (b/a)*z := by
  rw [div_mul_eq_mul_div, le_div_iff₀ ha, mul_comm]
  exact h

theorem weightDirection (a b t : ℝ) (ha : 0 < a) (hb : 0 < b) (ht : 0 < t) :
    t ≤ b/a ↔ a/b ≤ 1/t := by
  rw [le_div_iff₀ ha, div_le_div_iff₀ hb ht]
  simp [mul_comm]

theorem detourTotal (n e : ℝ) (hn : 0 < n) :
    n*(e/n) = e ∧ (e/n)*n = e := by
  constructor <;> field_simp

theorem selectedTie (n t : ℝ) (hn : 0 < n) :
    (t/n)/(1/n) = t := by field_simp

theorem pathUnion (n t : ℝ) (ht : 0 < t) (hn : 0 < n) :
    n*(t/n)/t=1 := by field_simp

theorem reflectedBlock (s : ℝ) : (1+s)^2-(1+2*s)=s^2 := by ring

theorem collisionBound (n k : ℝ) :
    (n*(n-1)/2)/k = n*(n-1)/(2*k) := by ring
theorem classifierRisk (a b d t : ℝ) (h : a=d*t) (hh : b*t=d) (ht : 0 < t) :
    a/t+b*t=2*d := by
  rw [h,hh,mul_div_cancel_right₀ _ ht.ne']
  ring

theorem disjointCharge (r p q d : ℝ) (hp : 0 ≤ p) (hq : 0 ≤ q) (hd : 0 ≤ d)
    (h : r^2 ≤ d^2*p*q) : r ≤ d*(p+q)/2 := by
  have h1 : 0 ≤ d*(p+q) := mul_nonneg hd (add_nonneg hp hq)
  have h2 : (2*r)^2 ≤ (d*(p+q))^2 := by
    nlinarith [sq_nonneg (d*(p-q))]
  nlinarith

theorem twoDecoders (s : Finset ι) (w r p q : ι → ℝ) (d : ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hp : ∀ i ∈ s, 0 ≤ p i) (hq : ∀ i ∈ s, 0 ≤ q i)
    (hd : 0 ≤ d) (h : ∀ i ∈ s, (r i)^2 ≤ d^2*p i*q i)
    (h1 : (∑ i ∈ s, w i*p i) ≤ 1) (h2 : (∑ i ∈ s, w i*q i) ≤ 1) :
    (∑ i ∈ s, w i*r i) ≤ d := by
  calc
    _ ≤ ∑ i ∈ s, d/2*(w i*p i+w i*q i) := by
      refine sum_le_sum fun i hi => ?_
      refine le_trans (mul_le_mul_of_nonneg_left
        (disjointCharge _ _ _ _ (hp i hi) (hq i hi) hd (h i hi)) (hw i hi)) ?_
      exact le_of_eq (by ring)
    _ ≤ _ := by
      rw [← mul_sum, sum_add_distrib]
      nlinarith

theorem twoDecoderTail (u b d p : ℝ) (hu : 0 < u) (hb : b ≤ 2*d)
    (h : u*(p-b) ≤ d) : p ≤ (2+1/u)*d := by
  rw [add_mul, one_div, inv_mul_eq_div]
  have hh : p-b ≤ d/u := (le_div_iff₀ hu).mpr (by linarith)
  linarith

theorem factorTwoCost (x s : ℝ) : -(x/2)/s = -x/(2*s) := by ring

theorem maskedMean (u p d : ℝ) (hp : 0 < p) (h : u ≤ p^2*d) :
    u/p ≤ p*d := by
  rw [div_le_iff₀ hp]
  linarith

theorem rootMean (s : Finset ι) (z : ι → ℝ) (r : ℝ)
    (hz : ∀ i ∈ s, 0 ≤ z i) (h : r^s.card ≤ ∏ i ∈ s, z i) :
    (s.card : ℝ)*r ≤ ∑ i ∈ s, z i := by
  rcases le_or_gt r 0 with hr | hr
  · exact le_trans (mul_nonpos_of_nonneg_of_nonpos (by positivity) hr) (sum_nonneg hz)
  have hp : ∀ i ∈ s, 0 < z i := by
    intro i hi
    rcases (hz i hi).eq_or_lt with he | he
    · rw [prod_eq_zero hi he.symm] at h
      exact False.elim ((not_le_of_gt (pow_pos hr s.card)) h)
    exact he
  have hl := Real.log_le_log (pow_pos hr s.card) h
  rw [Real.log_pow, Real.log_prod (fun i hi => (hp i hi).ne')] at hl
  have ht : ∀ i ∈ s, r*(Real.log (z i)-Real.log r) ≤ z i-r := by
    intro i hi
    rw [← Real.log_div (hp i hi).ne' hr.ne']
    have ht0 := Real.log_le_sub_one_of_pos (div_pos (hp i hi) hr)
    refine le_trans (mul_le_mul_of_nonneg_left ht0 hr.le) ?_
    rw [mul_sub, mul_div_cancel₀ _ hr.ne', mul_one]
  have hs := sum_le_sum ht
  rw [← mul_sum, sum_sub_distrib, sum_const, nsmul_eq_mul, sum_sub_distrib,
    sum_const, nsmul_eq_mul] at hs
  nlinarith

theorem hybridSum (s : Finset ι) (t : Finset κ) (w r : κ → ℝ) (p : ι → κ → ℝ)
    (hs : 0 < s.card) (hw : ∀ j ∈ t, 0 ≤ w j)
    (hp : ∀ j ∈ t, ∀ i ∈ s, 0 ≤ p i j)
    (h : ∀ j ∈ t, (r j)^s.card ≤ ∏ i ∈ s, p i j)
    (hcap : ∀ i ∈ s, (∑ j ∈ t, w j*p i j) ≤ 1) :
    (∑ j ∈ t, w j*r j) ≤ 1 := by
  have hpos : 0 < (s.card : ℝ) := by exact_mod_cast hs
  apply le_of_mul_le_mul_left _ hpos
  calc
    _ = ∑ j ∈ t, w j*((s.card : ℝ)*r j) := by
      rw [mul_sum]
      exact sum_congr rfl (fun _ _ => by ring)
    _ ≤ ∑ j ∈ t, w j * ∑ i ∈ s, p i j := sum_le_sum fun j hj =>
      mul_le_mul_of_nonneg_left (rootMean s (fun i => p i j) (r j) (hp j hj) (h j hj)) (hw j hj)
    _ = ∑ i ∈ s, ∑ j ∈ t, w j*p i j := by simp_rw [mul_sum]; rw [sum_comm]
    _ ≤ ∑ _i ∈ s, (1 : ℝ) := sum_le_sum hcap
    _ = _ := by simp

theorem hybridConditional (p q a z g : ℝ) (hp : 0 < p)
    (h : q*a = z) (h0 : p*g ≤ z) : g ≤ (q/p)*a := by
  rw [div_mul_eq_mul_div, le_div_iff₀ hp, mul_comm, h]
  exact h0

theorem adaptiveWeights (s : Finset ι) (t : Finset κ) (w : ι → κ → ℝ) (a : ι → ℝ)
    (ha : ∀ i ∈ s, 0 ≤ a i) (ht : (∑ i ∈ s, a i)=1)
    (hw : ∀ i ∈ s, (∑ j ∈ t, w i j) ≤ 1) :
    (∑ j ∈ t, ∑ i ∈ s, a i*w i j) ≤ 1 := by
  rw [sum_comm]
  simp_rw [← mul_sum]
  exact le_trans (sum_le_sum fun i hi => mul_le_of_le_one_right (ha i hi) (hw i hi)) ht.le

#print axioms posteriorPair
#print axioms survivalFloor
#print axioms orbitImbalance
#print axioms productCharge
#print axioms revealSplit
#print axioms maximalEvent
#print axioms sumRisk
#print axioms retainedLoss
#print axioms fractionalCover
#print axioms crossMargin
#print axioms squareMask
#print axioms survivorStep
#print axioms surviveAll
#print axioms tangentExp
#print axioms weightedExp
#print axioms negativeTail
#print axioms weightedUpper
#print axioms budgetTerm
#print axioms budgetAll
#print axioms tinyTerm
#print axioms maskBound
#print axioms polarize
#print axioms variancePair
#print axioms pairVarianceBound
#print axioms swapEqual
#print axioms residualOdds
#print axioms residualCap
#print axioms glueDifference
#print axioms glueSum
#print axioms cancelSum
#print axioms survivorMass
#print axioms cancellationTerm
#print axioms reverseProjection
#print axioms inverseBudget
#print axioms reverseMass
#print axioms weightDirection
#print axioms detourTotal
#print axioms selectedTie
#print axioms pathUnion
#print axioms reflectedBlock
#print axioms collisionBound
#print axioms classifierRisk
#print axioms disjointCharge
#print axioms twoDecoders
#print axioms twoDecoderTail
#print axioms factorTwoCost
#print axioms maskedMean
#print axioms rootMean
#print axioms hybridSum
#print axioms hybridConditional
#print axioms adaptiveWeights
end Escape211
