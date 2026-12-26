import Mathlib.Analysis.MeanInequalities
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Real scalar and finite-kernel checks. Counting measure, with any density
   of the base included in the sums. -/
noncomputable section
namespace Cardinal218
open Finset
variable {ι κ μ : Type*}

-- Open paths and coarse cells.
theorem splitFactor (q a b x y : ℝ) (ha : 0 < a) (hb : 0 < b)
    (hx : 0 < x) (hy : 0 < y) :
    (q*a*b) / ((x*a)*(y*b)) = q/(x*y) := by
  field_simp

theorem crossRatio (k l h r a b c d : ℝ) :
    (a*k*b)*(c*l*d)*(h*r) = (a*h*d)*(c*r*b)*(k*l) := by ring

theorem cellBound (k k' a a' b b' c : ℝ) (hk' : 0 ≤ k')
    (ha : 0 < a) (ha' : 0 < a') (hb : 0 < b) (hb' : 0 < b')
    (hc : 0 ≤ c) (hl : k ≤ c^2*k') (hu : a' ≤ c*a) (hv : b' ≤ c*b) :
    k/(a*b) ≤ c^4*(k'/(a'*b')) := by
  rw [← mul_div_assoc, div_le_div_iff₀ (by positivity) (by positivity)]
  have hi := mul_le_mul hl (mul_le_mul hu hv hb'.le (by positivity)) (by positivity)
    (by positivity)
  nlinarith only [hi]

theorem averageBound (s : Finset ι) (w a : ι → ℝ) (x c : ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hh : ∀ i ∈ s, x ≤ c*a i) :
    x*(∑ i ∈ s, w i) ≤ c*(∑ i ∈ s, a i*w i) := by
  rw [mul_sum, mul_sum]
  apply sum_le_sum
  intro i hi
  rw [← mul_assoc]
  exact mul_le_mul_of_nonneg_right (hh i hi) (hw i hi)

theorem liftMarginal (s : Finset ι) (p : ι → ℝ) (r c : ℝ)
    (hr : 0 < r) (hs : ∑ i ∈ s, p i = r) :
    ∑ i ∈ s, (c/r)*p i = c := by
  rw [← mul_sum, hs]
  field_simp

theorem cellMarkov (u v r a b p : ℝ) (ha : 0 < a) (hb : 0 < b)
    (hu : 0 < u) (hv : 0 < v) :
    ((r/u) / ((p/a)*(v/b))) = (r/(u*v))/(p/(a*b)) := by
  by_cases hp : p = 0
  · simp [hp]
  field_simp

theorem productBound (s : Finset ι) (a b : ι → ℝ) (c : ℝ)
    (ha : ∀ i ∈ s, 0 ≤ a i) (hb : ∀ i ∈ s, a i ≤ c*b i) :
    ∏ i ∈ s, a i ≤ c^s.card * ∏ i ∈ s, b i := by
  simpa only [prod_mul_distrib, prod_const] using prod_le_prod ha hb

theorem retainSingle (q b : ℝ) (hq : 0 < q) : q*(b/q) = b := by field_simp

theorem retainStep (u v : ℝ) (hu : u ≤ 1) (hv : v ≤ 1) :
    1-u*v ≤ (1-u)+(1-v) := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hu) (sub_nonneg.mpr hv)]

theorem retainPath (s : Finset ι) (u : ι → ℝ) (hu : ∀ i ∈ s, 0 ≤ u i)
    (hv : ∀ i ∈ s, u i ≤ 1) :
    1 - ∏ i ∈ s, u i ≤ ∑ i ∈ s, (1-u i) := by
  classical
  induction s using Finset.induction_on with
  | empty => simp
  | @insert a s ha ih =>
    have hs : ∀ i ∈ s, 0 ≤ u i := fun i hi => hu i (mem_insert_of_mem hi)
    have ht : ∀ i ∈ s, u i ≤ 1 := fun i hi => hv i (mem_insert_of_mem hi)
    rw [prod_insert ha, sum_insert ha]
    exact (retainStep _ _ (hv a (mem_insert_self a s)) (prod_le_one hs ht)).trans
      (add_le_add (le_refl _) (ih hs ht))

theorem chainGlue (l r a b c : ℝ) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) :
    (l/(a*b))*(r/(b*c)) = (l*r/b^2)/(a*c) := by field_simp

theorem maskedGlue (l r h k b : ℝ) :
    (l*h)*(r*k)/b = (l*r/b)*(h*k) := by ring

theorem cauchy (s : Finset ι) (a b c : ι → ℝ)
    (ha : ∀ i ∈ s, 0 ≤ a i) (hb : ∀ i ∈ s, 0 ≤ b i)
    (hc : ∀ i ∈ s, (c i)^2 ≤ a i*b i) :
    (∑ i ∈ s, c i)^2 ≤ (∑ i ∈ s, a i)*(∑ i ∈ s, b i) :=
  sum_sq_le_sum_mul_sum_of_sq_le_mul s ha hb hc

theorem maskedPair (s : Finset ι) (p b g h : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hb : ∀ i ∈ s, 0 ≤ b i) (hbp : ∀ i ∈ s, b i ≤ p i) :
    (∑ i ∈ s, b i*g i*h i)^2 ≤
      (∑ i ∈ s, p i*(g i)^2)*(∑ i ∈ s, p i*(h i)^2) := by
  apply cauchy
  · intro i hi
    exact mul_nonneg (hp i hi) (sq_nonneg _)
  · intro i hi
    exact mul_nonneg (hp i hi) (sq_nonneg _)
  · intro i hi
    have hq : (b i)^2 ≤ (p i)^2 := by nlinarith [hb i hi, hbp i hi]
    nlinarith only [mul_le_mul_of_nonneg_right hq (sq_nonneg (g i*h i))]

-- Inertia, the two wall directions, and omitted thermal coordinates.
theorem inertiaCell (m n u v t b : ℝ) :
    t*((m*u)^2+(n*v)^2)-2*(m*n*b)*u*v =
      t*(m^2*u^2+n^2*v^2)-2*b*(m*u)*(n*v) := by ring

theorem plusMinus (u v t s : ℝ) :
    2*(t*(u^2+v^2)-2*s*u*v) = (t-s)*(u+v)^2+(t+s)*(u-v)^2 := by ring

theorem positiveBelow (u v t s : ℝ) (hs : 0 ≤ s) (ht : s ≤ t) :
    0 ≤ t*(u^2+v^2)-2*s*u*v := by
  nlinarith [mul_nonneg (sub_nonneg.mpr ht) (sq_nonneg (u+v)),
    mul_nonneg (show 0 ≤ t+s by linarith) (sq_nonneg (u-v))]

theorem negativeAbove (t s u : ℝ) (ht : t < s) (hu : u ≠ 0) :
    t*(u^2+u^2)-2*s*u*u < 0 := by
  nlinarith [mul_pos (sub_pos.mpr ht) (sq_pos_of_ne_zero hu)]

theorem thermalSplit (s : Finset ι) [DecidableEq ι] (a : Finset ι) (h : a ⊆ s)
    (x y : ι → ℝ) :
    ∑ i ∈ s, x i*y i =
      (∑ i ∈ a, x i*y i)+(∑ i ∈ s \ a, x i*y i) := by
  rw [add_comm, sum_sdiff h]

theorem residualPair (s : Finset ι) (x y : ι → ℝ)
    (u v t : ℝ) (hx : ∑ i ∈ s, (x i)^2 ≤ t*u)
    (hy : ∑ i ∈ s, (y i)^2 ≤ t*v) :
    2*(∑ i ∈ s, x i*y i) ≤ t*(u+v) := by
  have hb : ∑ i ∈ s, 2*(x i*y i) ≤ ∑ i ∈ s, ((x i)^2+(y i)^2) :=
    sum_le_sum fun i _ => by nlinarith [sq_nonneg (x i-y i)]
  rw [← mul_sum, sum_add_distrib] at hb
  linarith

theorem liftPreserves (s : Finset ι) (x y : ι → ℝ) (a : ℝ) (ha : a ≠ 0) :
    ∑ i ∈ s, (a*x i)*(y i/a) = ∑ i ∈ s, x i*y i := by
  apply sum_congr rfl
  intro i _
  field_simp

theorem sameLow (n d : ℕ) : min n d+(n-d) = n := by omega

-- Products prefix by prefix, then the dyadic window.

theorem goodSubproduct (s a : Finset ι) [DecidableEq ι] (ha : a ⊆ s)
    (u : ι → ℝ) (t : ℝ)
    (hu : ∀ i ∈ s, 0 ≤ u i) (hv : ∀ i ∈ s, u i ≤ 1)
    (ht : ∀ i ∈ a, u i ≤ t) : ∏ i ∈ s, u i ≤ t^a.card := by
  have h₁ : ∏ i ∈ s \ a, u i ≤ 1 :=
    prod_le_one (fun i hi => hu i (mem_sdiff.mp hi).1)
      (fun i hi => hv i (mem_sdiff.mp hi).1)
  have h₂ : 0 ≤ ∏ i ∈ a, u i := prod_nonneg fun i hi => hu i (ha hi)
  have h₃ : ∏ i ∈ a, u i ≤ ∏ _ ∈ a, t :=
    prod_le_prod (fun i hi => hu i (ha hi)) ht
  rw [prod_const] at h₃
  rw [← prod_sdiff ha]
  exact (mul_le_of_le_one_left h₂ h₁).trans h₃

theorem halfProduct (u t : ℝ) (j : ℕ) (hu : 0 ≤ u) (ht : u ≤ t^j) :
    u^2 ≤ t^(2*j) := by
  rw [mul_comm 2, pow_mul]
  nlinarith

theorem medianWitness (a b m : ℕ) (hm : m = 2*b)
    (ha : a < b) : b < m-a := by omega

theorem dyadicDifference (j : ℕ) :
    (1/2 : ℝ)^j-(1/2 : ℝ)^(j+1) = (1/2 : ℝ)^(j+1) := by
  rw [pow_succ]
  ring

theorem dyadicTotal (n : ℕ) :
    ∑ j ∈ range n, (1/2 : ℝ)^(j+1) = 1-(1/2 : ℝ)^n := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [sum_range_succ, ih]
    linarith [dyadicDifference n]

theorem dyadicIndicator (x : ℝ) (n : ℕ) (hx : x ≤ 1) :
    x ≤ (1/2 : ℝ)^n + ∑ j ∈ range n,
      (if (1/2 : ℝ)^(j+1) < x then (1/2 : ℝ)^(j+1) else 0) := by
  induction n with
  | zero => simpa using hx
  | succ n ih =>
    rw [sum_range_succ]
    split
    · linarith [dyadicDifference n]
    · have h : 0 ≤ ∑ j ∈ range n,
           (if (1/2 : ℝ)^(j+1) < x then (1/2 : ℝ)^(j+1) else 0) :=
        sum_nonneg fun i _ => by split <;> positivity
      linarith

theorem dyadicUpper (x : ℝ) (n : ℕ) (hx : 0 ≤ x) :
    ∑ j ∈ range n,
      (if (1/2 : ℝ)^(j+1) < x then (1/2 : ℝ)^(j+1) else 0) ≤ 2*x := by
  let f : ℕ → ℝ := fun i => min x ((1/2 : ℝ)^(i+1))
  have h : ∀ j ∈ range n, (if (1/2 : ℝ)^(j+1) < x then
      (1/2 : ℝ)^(j+1) else 0) ≤ 2 * (f j - f (j+1)) := by
    intro j _
    unfold f
    have hj := dyadicDifference (j+1)
    have hn : 0 < (1/2 : ℝ)^(j+1+1) := by positivity
    split
    · rename_i ht
      rw [min_eq_right ht.le, min_eq_right (by linarith)]
      linarith
    · have hv := min_le_min_left x
        (show (1/2 : ℝ)^(j+1+1) ≤ (1/2 : ℝ)^(j+1) by linarith)
      linarith
  refine (sum_le_sum h).trans ?_
  rw [← mul_sum, sum_range_sub']
  have h0 : 0 ≤ f n := le_min hx (by positivity)
  have h1 : f 0 ≤ x := min_le_left _ _
  linarith

theorem dyadicCounts (s : Finset ι) (a : ι → ℝ) (t : ℝ) :
    (∑ i ∈ s, if t < a i then t else 0) =
      t*((s.filter fun i => t < a i).card : ℝ) := by
  rw [← sum_filter]
  simp [mul_comm]

theorem totalHeat (s : Finset ι) (a : ι → ℝ) (n : ℕ)
    (ha : ∀ i ∈ s, 0 ≤ a i) :
    ∑ j ∈ range n, (1/2 : ℝ)^(j+1) *
       ((s.filter fun i => (1/2 : ℝ)^(j+1) < a i).card : ℝ)
       ≤ 2*∑ i ∈ s, a i := by
  simp_rw [← dyadicCounts]
  rw [sum_comm, mul_sum]
  exact sum_le_sum fun i hi => dyadicUpper (a i) n (ha i hi)

theorem excessBound (u v t : ℝ) (ht : 0 ≤ t) :
    t*u ≤ t*v + t*max (u-v) 0 := by
  rw [← mul_add]
  exact mul_le_mul_of_nonneg_left (by linarith [le_max_left (u-v) 0]) ht

theorem thermalJoin (h e z r c u : ℝ) (hh : h ≤ r+u) (hr : r ≤ 1)
    (hu : u ≤ c+e) (hc : c ≤ 2*z) : h ≤ 1+2*z+e := by linarith

theorem feeWeight (n : ℕ) :
    (1 : ℝ)/((n+1)*(n+2)) = 1/(n+1)-1/(n+2) := by
  field_simp
  ring

theorem feeTotal (n : ℕ) :
    ∑ j ∈ range n, (1 : ℝ)/((j+1)*(j+2)) = 1-1/(n+1) := by
  induction n with
  | zero => norm_num
  | succ n ih =>
    rw [sum_range_succ, ih, feeWeight]
    push_cast
    ring

theorem feeWitness (n : ℕ) (u : ℕ → ℝ) (c : ℝ) (hc : 0 ≤ c)
    (h : c < ∑ j ∈ range n, u j) :
    ∃ i ∈ range n, c*(1/((i+1)*(i+2))) < u i := by
  by_contra! hn
  have h₁ := sum_le_sum hn
  rw [← mul_sum, feeTotal] at h₁
  exact (not_le.mpr h) (h₁.trans (mul_le_of_le_one_right hc (by
    have : 0 ≤ (1 : ℝ)/(n+1) := by positivity
    linarith)))

-- Three-factor transfer to the true endpoint law.
theorem rootProduct (x a b c : ℝ) (hx : 0 ≤ x) (ha : 0 ≤ a)
    (hb : 0 ≤ b) (hc : 0 ≤ c) (h : x^3 ≤ a*b*c) :
    x^2 ≤ Real.sqrt (a*b)*Real.sqrt (x*c) := by
  have hu : (x^2)^2 ≤ (Real.sqrt (a*b)*Real.sqrt (x*c))^2 := by
    rw [mul_pow, Real.sq_sqrt (by positivity), Real.sq_sqrt (by positivity)]
    nlinarith only [mul_le_mul_of_nonneg_left h hx]
  nlinarith [show 0 ≤ Real.sqrt (a*b)*Real.sqrt (x*c) by positivity]

theorem sumTriple (s : Finset ι) (x a b c : ι → ℝ)
    (hx : ∀ i ∈ s, 0 ≤ x i) (ha : ∀ i ∈ s, 0 ≤ a i)
    (hb : ∀ i ∈ s, 0 ≤ b i) (hc : ∀ i ∈ s, 0 ≤ c i)
    (h : ∀ i ∈ s, (x i)^3 ≤ a i*b i*c i) :
    (∑ i ∈ s, x i)^3 ≤ (∑ i ∈ s, a i)*(∑ i ∈ s, b i)*(∑ i ∈ s, c i) := by
  have h₁ := cauchy s (fun i => Real.sqrt (a i*b i))
      (fun i => Real.sqrt (x i*c i)) x (fun _ _ => Real.sqrt_nonneg _)
      (fun _ _ => Real.sqrt_nonneg _)
      (fun i hi => rootProduct _ _ _ _ (hx i hi) (ha i hi) (hb i hi) (hc i hi) (h i hi))
  have h₂ := cauchy s a b (fun i => Real.sqrt (a i*b i)) ha hb
    (fun i hi => le_of_eq (Real.sq_sqrt (mul_nonneg (ha i hi) (hb i hi))))
  have h₃ := cauchy s x c (fun i => Real.sqrt (x i*c i)) hx hc
    (fun i hi => le_of_eq (Real.sq_sqrt (mul_nonneg (hx i hi) (hc i hi))))
  have h₄ := mul_le_mul h₂ h₃ (sq_nonneg _) (mul_nonneg (sum_nonneg ha) (sum_nonneg hb))
  have h₅ := pow_le_pow_left₀ (sq_nonneg _) h₁ 2
  rw [mul_pow] at h₅
  have h₆ := h₅.trans h₄
  rcases (sum_nonneg hx).eq_or_lt with ht|ht
  · rw [← ht, zero_pow (by decide)]
    exact mul_nonneg (mul_nonneg (sum_nonneg ha) (sum_nonneg hb)) (sum_nonneg hc)
  apply le_of_mul_le_mul_left _ ht
  nlinarith only [h₆]

theorem markedMoment (d p x y u v : ℝ) (hd : 0 ≤ d) (hdp : d ≤ p)
    (hx : 0 < x) (hy : 0 < y) (hu : 0 < u) (hv : 0 < v) :
    d^3*(p/(x*y)) ≤ (d^2/(u*v))*(p*u/x)*(p*v/y) := by
  field_simp
  nlinarith [mul_le_mul_of_nonneg_left hdp (show 0 ≤ d^2*p from
    mul_nonneg (sq_nonneg _) (hd.trans hdp))]

theorem markedHS (d a k u v : ℝ) (hd : 0 ≤ d) (hk : d ≤ k*a*u*v)
    (hu : 0 < u) (hv : 0 < v) :
    d^2/(u*v) ≤ k^2*(a^2*u*v) := by
  rw [div_le_iff₀ (by positivity)]
  nlinarith [show d^2 ≤ (k*a*u*v)^2 by nlinarith]

theorem couplingSum (s : Finset ι) (p : ι → ℝ) (a b : ℝ)
    (hb : 0 < b) (h : ∑ i ∈ s, p i = b) :
    ∑ i ∈ s, p i*a/b = a := by
  simp_rw [div_eq_mul_inv]
  rw [← sum_mul, ← sum_mul, h]
  field_simp

theorem densityChange (u c p q : ℝ) (hp : 0 < p) :
    p^3*(u*(c*q/p)^2) = u*c^2*q^2*p := by field_simp

theorem clipHS (p a b c : ℝ) (hp : 0 ≤ p) (ha : 0 < a) (hb : 0 < b)
    (h : p ≤ c*a*b) : p^2/(a*b) ≤ c*p := by
  field_simp
  nlinarith [mul_le_mul_of_nonneg_left h hp]

theorem gradedLoss (x c d : ℝ) (hc : 0 < c) (h : c < d) (hx : 0 ≤ x) :
    x ≤ x*d/c := by
  rw [le_div_iff₀ hc]
  exact mul_le_mul_of_nonneg_left h.le hx

theorem cellJensen (s : Finset ι) (x a : ι → ℝ)
    (ha : ∀ i ∈ s, 0 ≤ a i) :
    (∑ i ∈ s, x i)^2 ≤ (∑ i ∈ s, a i)*(∑ i ∈ s, x i^2/a i)
      ∨ ∃ i ∈ s, a i = 0 := by
  by_cases h : ∃ i ∈ s, a i = 0
  · exact Or.inr h
  push Not at h
  left
  apply cauchy
  · exact ha
  · intro i hi
    exact div_nonneg (sq_nonneg _) (ha i hi)
  · intro i hi
    have hz := h i hi
    field_simp
    exact le_rfl

theorem occupiedCount (q n e : ℝ) (hn : 0 < n) (h : q/n ≤ e) : q ≤ n*e := by
  rw [div_le_iff₀ hn] at h
  nlinarith

theorem freeMass (k w a h : ℝ) (h₀ : w = 2*k*(a-1)) :
    k+w/2+k*h = k*(a+h) := by linarith

theorem freeComparison (a b u v t : ℝ) (ha : t ≤ a*u) (hb : t ≤ b*v)
    (ht : 0 ≤ t) :
    t^2 ≤ (a*u)*(b*v) := by
  have h := mul_le_mul ha hb ht (ht.trans ha)
  nlinarith

theorem convexPair (a b t : ℝ) (ht : 0 ≤ t) (h : b ≤ a) :
    b ≤ t*a + (1-t)*b := by
  nlinarith [mul_nonneg ht (sub_nonneg.mpr h)]

theorem scalarGap (rho a c : ℝ) (hc : 0 ≤ c) (hr : rho < 1)
    (ha : 1 ≤ a*(1+c)) : rho*a+(1-a) ≤ 1-(1-rho)/(1+c) := by
  rw [le_sub_comm, div_le_iff₀ (by positivity)]
  nlinarith [mul_nonneg (sub_nonneg.mpr hr.le) (sub_nonneg.mpr ha)]

theorem pinning (s : Finset ι) (u v : ι → ℝ) :
    ∑ i ∈ s, (u i)^2 ≤ 2*∑ i ∈ s, ((u i-v i)^2+(v i)^2) := by
  rw [mul_sum]
  apply sum_le_sum
  intro i _
  nlinarith [sq_nonneg (u i-2*v i)]

theorem rareMode (q x : ℝ) (hq : 0 < q) :
    q*(x/q)^2 = x^2/q := by field_simp

theorem twoScale (a b u v : ℝ) :
    (a+b)*(a*u^2+b*v^2)-(a*u+b*v)^2 = a*b*(u-v)^2 := by ring

theorem jointResidual (s : Finset ι) (x y : ι → ℝ) :
    4*(∑ i ∈ s, x i*y i) ≤ ∑ i ∈ s, (x i+y i)^2 := by
  rw [mul_sum]
  apply sum_le_sum
  intro i _
  nlinarith [sq_nonneg (x i-y i)]

theorem separateResidual (s : Finset ι) (x y : ι → ℝ) :
    (∑ i ∈ s, (x i+y i)^2) ≤ 2*((∑ i ∈ s, (x i)^2)+(∑ i ∈ s, (y i)^2)) := by
  rw [← sum_add_distrib, mul_sum]
  apply sum_le_sum
  intro i _
  nlinarith [sq_nonneg (x i-y i)]

theorem residualPass (r t x y z : ℝ) (hr : t*r < 2*x)
    (hx : 4*x ≤ y) (hz : y = z) : 2*t*r < z := by linarith

theorem balancedPlus (x y s t : ℝ) :
    2*(s*(x+y)^2-2*t*(x^2+y^2)) = 2*(s-t)*(x+y)^2-2*t*(x-y)^2 := by ring

theorem balancedMissing (u v s t : ℝ) (hs : s ≤ t) (ht : 0 ≤ t) :
    s*(u+v)^2-2*t*(u^2+v^2) ≤ 0 := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hs) (sq_nonneg (u+v)),
    mul_nonneg ht (sq_nonneg (u-v))]

theorem schurSum (s : Finset ι) (t : Finset κ) (a : ι → κ → ℝ)
    (h : ∀ i ∈ s, ∑ j ∈ t, a i j ≤ 1) :
    (∑ i ∈ s, ∑ j ∈ t, a i j) ≤ s.card := by
  simpa using sum_le_sum h

theorem rectangularSum (s : Finset ι) (t : Finset κ) (a : ι → κ → ℝ)
    (h : ∀ i ∈ s, ∑ j ∈ t, a i j ≤ 1) (g : ∀ j ∈ t, ∑ i ∈ s, a i j ≤ 1) :
    (∑ i ∈ s, ∑ j ∈ t, a i j) ≤ min (s.card : ℝ) (t.card : ℝ) := by
  refine le_min (schurSum s t a h) ?_
  rw [sum_comm]
  exact schurSum t s (fun j i => a i j) g

theorem overlapExpansion (s : Finset ι) (t : Finset κ) (a : ι → κ → ℝ) (x y : ℝ) :
    (∑ i ∈ s, ∑ j ∈ t, x*y*a i j) = x*y*(∑ i ∈ s, ∑ j ∈ t, a i j) := by
  simp_rw [mul_sum]

theorem eraseRight (p q x y a : ℝ) (hq : 0 < q) (hx : 0 < x) (hy : 0 < y)
    (ha : 0 < a) :
    (p/(x*y))/(q/(a*y)) = (p*a)/(x*q) := by field_simp

theorem informationLoss (u v a b t : ℝ) (h : v = u-a-b)
    (ha : -t ≤ a) (hb : -t ≤ b) : v ≤ u+2*t := by linarith

theorem matchingFraction (N m n a d e : ℝ) (hm : 0 < m)
    (h₁ : N*(1-d-e) ≤ a+(N-a)*(1-1/(2*m))) (hn : n = N-a) :
    n ≤ 2*m*N*(d+e) := by
  field_simp at h₁
  nlinarith

theorem countThreshold (N e d A : ℝ) (h : N-d ≤ A)
    (hr : A ≤ e*N) : (1-e)*N ≤ d := by nlinarith

theorem springShift (k v a t : ℝ) (ha : a ≠ 0) :
    k-k^2/a + v + t = (k*a-k^2+v*a+t*a)/a := by field_simp

theorem heatDeterminant (x u : ℝ) :
    (1+u*x)*(1-u*x) = 1-u^2*x^2 := by ring

theorem thermalModeLog (a b : ℝ) (hb : a ≤ b) (hc : b < 1) :
    1/(1-a) ≤ 1/(1-b) := by
  apply one_div_le_one_div_of_le
  · linarith
  · linarith

theorem transferCube (x y u v b : ℝ) (hu : 0 < u) (hv : 0 < v) :
    (x*y)^3*(b/(u*v)) = (x^3/u)*(y^3/v)*b := by field_simp

-- A finite proof of the all-threshold shift test including ties.
def rankAbove (n : ℕ) (x : ℕ → ℝ) (u : ℝ) :=
  ((range n).filter (fun k => u < x k)).card

theorem rankIndex (n i : ℕ) (x : ℕ → ℝ) (u : ℝ) (hx : Antitone x) :
    i < rankAbove n x u ↔ i < n ∧ u < x i := by
  unfold rankAbove
  constructor
  · intro h
    have hin : i < n := by
      have ht := card_filter_le (s := range n) (p := fun k => u < x k)
      rw [card_range] at ht
      omega
    refine ⟨hin, ?_⟩
    by_contra! hh
    have sub : ((range n).filter (fun k => u < x k)) ⊆ range i := by
      intro k hk
      apply mem_range.mpr
      by_contra! hv
      exact (not_le.mpr (mem_filter.mp hk).2) ((hx hv).trans hh)
    have ht := card_le_card sub
    rw [card_range] at ht
    omega
  · rintro ⟨hin, hi⟩
    have sub : range (i+1) ⊆ ((range n).filter (fun k => u < x k)) := by
      intro k hk
      have hki : k ≤ i := Nat.le_of_lt_succ (mem_range.mp hk)
      exact mem_filter.mpr ⟨mem_range.mpr (hki.trans_lt hin), hi.trans_le (hx hki)⟩
    have ht := card_le_card sub
    rw [card_range] at ht
    omega

theorem shiftCounts (n r : ℕ) (x y : ℕ → ℝ) (hx : Antitone x)
    (hy : Antitone y) (h0 : ∀ i, 0 ≤ y i) :
    (∀ i, i+r < n → x (i+r) ≤ y i) ↔
       ∀ u : ℝ, 0 < u → rankAbove n x u ≤ rankAbove n y u + r := by
  constructor
  · intro h u _
    by_contra! hn
    obtain ⟨ha, hb⟩ := (rankIndex n (rankAbove n y u + r) x u hx).mp hn
    have hi : rankAbove n y u < n := by omega
    have ht := (rankIndex n (rankAbove n y u) y u hy).mpr
      ⟨hi, hb.trans_le (h _ ha)⟩
    exact (lt_irrefl _) ht
  · intro h i hi
    by_contra! hn
    let u := (x (i+r)+y i)/2
    have hu : 0 < u := by unfold u; linarith [h0 i]
    have h₁ : i+r < rankAbove n x u :=
      (rankIndex n (i+r) x u hx).mpr ⟨hi, by unfold u; linarith⟩
    have h₂ : i < rankAbove n y u := by
      have h₃ := h u hu
      omega
    have h₄ := ((rankIndex n i y u hy).mp h₂).2
    unfold u at h₄
    linarith

theorem exactBudget (n r : ℕ) (x y : ℕ → ℝ) (hx : Antitone x)
    (hy : Antitone y) (h0 : ∀ i, 0 ≤ y i) :
    (∀ i, i+r < n → x (i+r) ≤ y i) ↔
       ∀ u : ℝ, 0 < u → rankAbove n x u - rankAbove n y u ≤ r := by
  rw [shiftCounts n r x y hx hy h0]
  constructor <;> intro h u hu <;> have hh := h u hu <;> omega

theorem matrixSquare (d a x : ℝ) (hd : 0 < d) :
    d*x^2+2*a*x = d*(x+a/d)^2 - a^2/d := by field_simp; ring

theorem sumSquare (s : Finset ι) (d a x : ι → ℝ) (hd : ∀ i ∈ s, 0 < d i) :
    ∑ i ∈ s, (d i*(x i)^2+2*a i*x i) =
    (∑ i ∈ s, d i*(x i+a i/d i)^2) - ∑ i ∈ s, (a i)^2/d i := by
  rw [← sum_sub_distrib]
  exact sum_congr rfl fun i hi => matrixSquare _ _ _ (hd i hi)

theorem noLoss (s : Finset ι) (x y : ι → ℝ)
    (h : ∑ i ∈ s, x i*y i = 1)
    (hu : ∑ i ∈ s, (x i+y i)^2 ≤ 4) :
    ∑ i ∈ s, (x i-y i)^2 = 0 := by
  have eq : ∑ i ∈ s, (x i+y i)^2 =
      ∑ i ∈ s, ((x i-y i)^2+4*(x i*y i)) :=
    sum_congr rfl fun i _ => by ring
  rw [sum_add_distrib, ← mul_sum, h] at eq
  have hp : 0 ≤ ∑ i ∈ s, (x i-y i)^2 := sum_nonneg fun i _ => sq_nonneg _
  linarith

theorem squareProduct (x y z w : ℝ) : (x*y)*(z*w) = (x*w)*(z*y) := by ring

theorem tripleMinor (a b c d u v w z : ℝ) (h₁ : a*d = b*c) (h₂ : u*z = v*w) :
    (a*u)*(d*z) = (b*v)*(c*w) := by
  calc
    _ = (a*d)*(u*z) := by ring
    _ = (b*c)*(v*w) := by rw [h₁, h₂]
    _ = _ := by ring

theorem mixedFace (a b c d t : ℝ) (ht : t ≠ 0) :
    ((a*c)*t)*((b*d)*t) = t^4 * (((a*d)/t)*((b*c)/t)) := by field_simp

-- The quantitative product-vector obstruction and the one-wall mixture.
theorem spectralDefect (s q x y : ℝ) (hq : q ≤ 1) (hx : x ≤ s^2)
    (hy : y ≤ x+q*(1-x)) : y ≤ 1-(1-s^2)*(1-q) := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hx) (sub_nonneg.mpr hq)]

theorem heatSlack (s d u : ℝ) (hs : 0 ≤ s) (hd : d < 1)
    (hu : u ≤ 1-d) (h : 1 ≤ s*u) : 1/(1-d) ≤ s := by
  rw [div_le_iff₀ (by linarith)]
  exact h.trans (mul_le_mul_of_nonneg_left hu hs)

theorem columnMix (s : Finset ι) (p w : ι → ℝ) (a : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (h : ∑ i ∈ s, p i = 1)
    (h₁ : ∀ i ∈ s, w i ≤ a) : ∑ i ∈ s, p i*w i ≤ a := by
  calc
    _ ≤ ∑ i ∈ s, p i*a := sum_le_sum fun i hi =>
      mul_le_mul_of_nonneg_left (h₁ i hi) (hp i hi)
    _ = a := by rw [← sum_mul, h, one_mul]

theorem trialWeight (s : Finset ι) (x y : ι → ℝ) (a : ℝ)
    (ha : a = ∑ i ∈ s, (y i)^2) (h₁ : 0 < a)
    (h : ∑ i ∈ s, x i*y i = 1) : 1/a ≤ ∑ i ∈ s, (x i)^2 := by
  rw [div_le_iff₀ h₁, ha]
  have hu := cauchy s (fun i => x i ^ 2) (fun i => y i ^ 2)
    (fun i => x i*y i) (fun _ _ => sq_nonneg _) (fun _ _ => sq_nonneg _)
    (fun _ _ => by rw [mul_pow])
  rw [h, one_pow] at hu
  exact hu

theorem smallCell (u v x y a b s : ℝ) (hu : u^2 ≤ s*a) (hv : v^2 ≤ s*b) :
    (u*x+v*y)^2 ≤ 2*s*(a*x^2+b*y^2) := by
  nlinarith [sq_nonneg (u*x-v*y), mul_le_mul_of_nonneg_right hu (sq_nonneg x),
    mul_le_mul_of_nonneg_right hv (sq_nonneg y)]

theorem cellWeight (a b s x y : ℝ) (ha : a ≤ b) :
    a*(s*x+y)^2 ≤ b*(s*x+y)^2 :=
  mul_le_mul_of_nonneg_right ha (sq_nonneg _)

theorem shiftedSquared (s : Finset ι) (x y : ι → ℝ) (a : ℝ)
    (hx : ∀ i ∈ s, 0 ≤ x i) (h : ∀ i ∈ s, x i ≤ a*y i) :
    ∏ i ∈ s, x i^2 ≤ a^(2*s.card)*∏ i ∈ s, y i^2 := by
  have ht : ∀ i ∈ s, (x i)^2 ≤ a^2*(y i)^2 := by
    intro i hi
    rw [← mul_pow]
    exact pow_le_pow_left₀ (hx i hi) (h i hi) 2
  rw [pow_mul]
  exact productBound s _ _ _ (fun _ _ => sq_nonneg _) ht

theorem deficitPower (h a : ℕ) (p t : ℝ) (ha : a ≤ h) (hp : 0 ≤ p)
    (ht : p ≤ t) : p^h ≤ t^(h-a)*p^a := by
  have hh : p^h = p^(h-a)*p^a := by rw [← pow_add, Nat.sub_add_cancel ha]
  rw [hh]
  exact mul_le_mul_of_nonneg_right (pow_le_pow_left₀ hp ht _) (pow_nonneg hp _)

-- Factorial-moment estimate with marks generated from the true endpoints.
theorem markedPermutation (s : Finset ι) (p w b : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hb : ∀ i ∈ s, 0 ≤ b i)
    (hu : ∀ i ∈ s, b i ≤ 1) :
    (∑ i ∈ s, p i*w i*b i)^2 ≤
      (∑ i ∈ s, p i*(w i)^2)*(∑ i ∈ s, p i*b i) := by
  apply cauchy
  · intro i hi
    exact mul_nonneg (hp i hi) (sq_nonneg _)
  · intro i hi
    exact mul_nonneg (hp i hi) (hb i hi)
  · intro i hi
    have h : (b i)^2 ≤ b i := by nlinarith [hb i hi, hu i hi]
    nlinarith only [mul_le_mul_of_nonneg_left h (sq_nonneg (p i*w i))]

theorem threeHalves (s : Finset ι) (a : ι → ℝ)
    (ha : ∀ i ∈ s, 0 ≤ a i) :
    ∑ i ∈ s, a i*Real.sqrt (a i) ≤
           (∑ i ∈ s, a i)*Real.sqrt (∑ i ∈ s, a i) := by
  rw [sum_mul]
  apply sum_le_sum
  intro i hi
  exact mul_le_mul_of_nonneg_left
    (Real.sqrt_le_sqrt (single_le_sum ha hi)) (ha i hi)

theorem comparisonMixture (p q t : ℝ) (ht : 0 ≤ t) (hu : t ≤ 1) :
    ((1-t)*p+t*q)^2 ≤ (1-t)*p^2+t*q^2 := by
  nlinarith only [mul_nonneg (mul_nonneg ht (sub_nonneg.mpr hu)) (sq_nonneg (p-q))]

theorem rareComparison (e r : ℝ) (he : 0 ≤ e) (h : e ≤ 1)
    (hr : r*e^2 = 1) : 4*(1-e)^2+4*r*e^2 ≤ 8 := by
  nlinarith

theorem repeatedSwap (a b c q : ℝ) (hb : b ≤ q) (hc : c ≤ q) :
    a-b-c ≥ a-2*q := by linarith

#print axioms splitFactor
#print axioms crossRatio
#print axioms cellBound
#print axioms averageBound
#print axioms liftMarginal
#print axioms cellMarkov
#print axioms productBound
#print axioms retainSingle
#print axioms retainStep
#print axioms retainPath
#print axioms chainGlue
#print axioms maskedGlue
#print axioms cauchy
#print axioms maskedPair
#print axioms inertiaCell
#print axioms plusMinus
#print axioms positiveBelow
#print axioms negativeAbove
#print axioms thermalSplit
#print axioms residualPair
#print axioms liftPreserves
#print axioms sameLow
#print axioms goodSubproduct
#print axioms halfProduct
#print axioms medianWitness
#print axioms dyadicDifference
#print axioms dyadicTotal
#print axioms dyadicIndicator
#print axioms dyadicUpper
#print axioms dyadicCounts
#print axioms totalHeat
#print axioms excessBound
#print axioms thermalJoin
#print axioms feeWeight
#print axioms feeTotal
#print axioms feeWitness
#print axioms rootProduct
#print axioms sumTriple
#print axioms markedMoment
#print axioms markedHS
#print axioms couplingSum
#print axioms densityChange
#print axioms clipHS
#print axioms gradedLoss
#print axioms cellJensen
#print axioms occupiedCount
#print axioms freeMass
#print axioms freeComparison
#print axioms convexPair
#print axioms scalarGap
#print axioms pinning
#print axioms rareMode
#print axioms twoScale
#print axioms jointResidual
#print axioms separateResidual
#print axioms residualPass
#print axioms balancedPlus
#print axioms balancedMissing
#print axioms schurSum
#print axioms rectangularSum
#print axioms overlapExpansion
#print axioms eraseRight
#print axioms informationLoss
#print axioms matchingFraction
#print axioms countThreshold
#print axioms springShift
#print axioms heatDeterminant
#print axioms thermalModeLog
#print axioms transferCube
#print axioms rankIndex
#print axioms shiftCounts
#print axioms exactBudget
#print axioms matrixSquare
#print axioms sumSquare
#print axioms noLoss
#print axioms squareProduct
#print axioms tripleMinor
#print axioms mixedFace
#print axioms spectralDefect
#print axioms heatSlack
#print axioms columnMix
#print axioms trialWeight
#print axioms smallCell
#print axioms cellWeight
#print axioms shiftedSquared
#print axioms deficitPower
#print axioms markedPermutation
#print axioms threeHalves
#print axioms comparisonMixture
#print axioms rareComparison
#print axioms repeatedSwap

end Cardinal218
