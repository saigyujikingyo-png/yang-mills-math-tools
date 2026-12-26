import Mathlib.Analysis.MeanInequalities
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite statements for the ordered transfer and the two-ended test. -/
noncomputable section
namespace Channels219
open Finset
variable {ι κ μ ν ξ : Type*}

-- A bounded readout with a quadratic budget.
theorem squareSum (s : Finset ι) (a b d : ι → ℝ)
    (ha : ∀ i ∈ s, 0 ≤ a i) (hb : ∀ i ∈ s, 0 ≤ b i)
    (hd : ∀ i ∈ s, d i ^ 2 ≤ a i * b i) :
    (∑ i ∈ s, d i)^2 ≤ (∑ i ∈ s, a i) * ∑ i ∈ s, b i :=
  sum_sq_le_sum_mul_sum_of_sq_le_mul s ha hb hd

theorem clipCost (x : ℝ) (h : 0 ≤ x) : (min 1 x)^2 ≤ x := by
  rcases le_total 1 x with hx | hx
  · rw [min_eq_left hx]
    simpa only [one_pow] using hx
  · rw [min_eq_right hx]
    nlinarith

theorem budgetCell (u p c : ℝ) (hu : 0 < u) (hp : 0 ≤ p) (hc : 0 ≤ c) :
    u*(min 1 (c*p/u))^2 ≤ c*p := by
  calc
    u*(min 1 (c*p/u))^2 ≤ u*(c*p/u) :=
      mul_le_mul_of_nonneg_left (clipCost _ (by positivity)) hu.le
    _ = c*p := by field_simp

theorem budget (s : Finset ι) (u p : ι → ℝ) (c : ℝ) (hc : 0 ≤ c)
    (hu : ∀ i ∈ s, 0 < u i) (hp : ∀ i ∈ s, 0 ≤ p i) (ht : ∑ i ∈ s, p i ≤ 1) :
    ∑ i ∈ s, u i*(min 1 (c*p i/u i))^2 ≤ c := by
  apply (sum_le_sum fun i hi => budgetCell _ _ _ (hu i hi) (hp i hi) hc).trans
  rw [← mul_sum]
  exact mul_le_of_le_one_right hc ht

theorem clipOptimalCell (p u c x : ℝ) (hu : 0 < u) (hx : x ≤ 1) :
    2*c*p*(x - min 1 (c*p/u)) ≤ u*(x^2 - (min 1 (c*p/u))^2) := by
  rcases le_total 1 (c*p/u) with h | h
  · rw [min_eq_left h]
    rw [le_div_iff₀ hu] at h
    nlinarith [mul_nonneg (show 0 ≤ c*p-u by linarith) (sub_nonneg.mpr hx),
      mul_nonneg hu.le (sq_nonneg (x-1))]
  · rw [min_eq_right h]
    have hh : u * (c*p/u) = c*p := by field_simp
    nlinarith only [congrArg (· * (x-c*p/u)) hh, mul_nonneg hu.le (sq_nonneg (x-c*p/u))]

theorem clipOptimal (s : Finset ι) (p u x : ι → ℝ) (c : ℝ) (hc : 0 < c)
    (hu : ∀ i ∈ s, 0 < u i) (hx : ∀ i ∈ s, x i ≤ 1)
    (h : ∑ i ∈ s, u i*(x i)^2 ≤ ∑ i ∈ s, u i*(min 1 (c*p i/u i))^2) :
    ∑ i ∈ s, p i*x i ≤ ∑ i ∈ s, p i*min 1 (c*p i/u i) := by
  have hk := sum_le_sum fun i hi => clipOptimalCell (p i) _ c _ (hu i hi) (hx i hi)
  simp only [mul_sub, sum_sub_distrib, mul_assoc, ← mul_sum] at hk
  apply le_of_mul_le_mul_left _ (show 0 < 2*c by positivity)
  simp only [mul_assoc]
  linarith

theorem lowCost (s : Finset ι) (p u h : ι → ℝ) (a t : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hu : ∀ i ∈ s, 0 ≤ u i)
    (ha : 0 ≤ a) (hl : ∀ i ∈ s, p i ≤ a*u i)
    (hm : ∑ i ∈ s, p i ≤ 1) (ht : ∑ i ∈ s, u i*(h i)^2 ≤ t^2) :
    (∑ i ∈ s, p i*h i)^2 ≤ a*t^2 := by
  have h₁ : ∀ i ∈ s, (p i*h i)^2 ≤ p i*(a*(u i*(h i)^2)) := by
    intro i hi
    nlinarith only [mul_le_mul_of_nonneg_right (hl i hi)
      (mul_nonneg (hp i hi) (sq_nonneg (h i)))]
  have h₂ : ∀ i ∈ s, 0 ≤ a*(u i*(h i)^2) :=
    fun i hi => mul_nonneg ha (mul_nonneg (hu i hi) (sq_nonneg _))
  apply (squareSum _ _ _ _ hp h₂ h₁).trans
  apply (mul_le_of_le_one_left (sum_nonneg h₂) hm).trans
  rw [← mul_sum]
  exact mul_le_mul_of_nonneg_left ht ha

theorem saturated (p q l r x y t e : ℝ)
    (he : 0 < e) (hx : 0 < x) (hy : 0 < y)
    (hl : e*x ≤ l) (hr : e*y ≤ r) (hp : l*r ≤ t^2 * e^2 * p)
    (hq : p ≤ q) : min 1 (t^2*q/(x*y)) = 1 := by
  apply min_eq_left
  rw [le_div_iff₀ (by positivity), one_mul]
  apply le_of_mul_le_mul_left _ (show 0 < e^2 by positivity)
  have := mul_le_mul hl hr (by positivity) (le_trans (by positivity) hl)
  nlinarith only [this, hp, mul_le_mul_of_nonneg_left hq (sq_nonneg (t*e))]

theorem rareMarginal (s : Finset ι) (p q : ι → ℝ) (e : ℝ) (he : 0 ≤ e)
    (h : ∀ i ∈ s, p i ≤ e*q i) (hq : ∑ i ∈ s, q i ≤ 1) :
    ∑ i ∈ s, p i ≤ e := by
  apply (sum_le_sum h).trans
  rw [← mul_sum]
  exact mul_le_of_le_one_right he hq

theorem twoErrors (q x y u v : ℝ) (hy : 0 ≤ y)
    (hu : 0 ≤ u) (h : q ≤ x*y) (hl : x ≤ u) (hr : y ≤ v) :
    q ≤ u*v := h.trans (mul_le_mul hl hr hy hu)

theorem markUnion (x y z : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) (hz : 0 ≤ z)
    (hu : z ≤ 1) : 1-(1-x)*(1-y)*(1-z) ≤ x+y+z := by
  nlinarith only [mul_nonneg (mul_nonneg hx hy) (sub_nonneg.mpr hu),
    mul_nonneg (add_nonneg hx hy) hz]

theorem markGap (x y z : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (hu : y ≤ 1) (hz : 0 ≤ z) : x*(1-y)*(1-z) ≤ x :=
  (mul_le_of_le_one_right (mul_nonneg hx (sub_nonneg.mpr hu)) (by linarith)).trans
    (mul_le_of_le_one_right hx (by linarith))

theorem foldedArc (u v a b : ℝ) : (u*v)*(a*b) = (u*a)*(v*b) := by ring

theorem scaleCell (p u v c d : ℝ) (hu : 0 < u) (hv : 0 < v)
    (hc : 0 < c) (hd : 0 < d) :
    ((p*c*d) / ((u*c)*(v*d))) = p/(u*v) := by field_simp

theorem stepLoss (x y u v a b : ℝ) (hu : 0 < u) (hv : 0 < v)
    (ha : 0 < a) (hb : 0 < b) :
    (x/(u*a))*(y/(a*v))*(a*b) = (x*y*b/a)/(u*v) := by field_simp

theorem boundTransfer (p q a c : ℝ) (ha : 0 ≤ a)
    (hq : q ≤ c*p) : q*a ≤ c*(p*a) := by
  rw [← mul_assoc]
  exact mul_le_mul_of_nonneg_right hq ha

-- A return-kernel approximation on the same observation.
theorem heatApprox (s : Finset ι) (p x y h : ι → ℝ) (e : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (h₀ : ∀ i ∈ s, 0 ≤ h i) (h₁ : ∀ i ∈ s, h i ≤ 1)
    (he : 0 ≤ e) (hb : ∀ i ∈ s, |x i-y i| ≤ e) (hm : ∑ i ∈ s, p i ≤ 1) :
    |(∑ i ∈ s, p i*x i*h i) - (∑ i ∈ s, p i*y i*h i)| ≤ e := by
  rw [← sum_sub_distrib]
  apply (abs_sum_le_sum_abs _ _).trans
  apply le_trans _ (show ∑ i ∈ s, p i*e ≤ e by
    rw [← sum_mul]
    exact mul_le_of_le_one_left he hm)
  apply sum_le_sum
  intro i hi
  rw [← sub_mul, ← mul_sub, abs_mul, abs_mul, abs_of_nonneg (hp i hi),
    abs_of_nonneg (h₀ i hi)]
  apply (mul_le_of_le_one_right (mul_nonneg (hp i hi) (abs_nonneg _)) (h₁ i hi)).trans
  exact mul_le_mul_of_nonneg_left (hb i hi) (hp i hi)

theorem heatRank (s : Finset ι) (p : ι → ℝ) (t z : ℝ)
    (ht : ∀ i ∈ s, t ≤ p i) (hz : ∑ i ∈ s, p i ≤ z) :
    ↑s.card*t ≤ z := by simpa only [sum_const, nsmul_eq_mul] using (sum_le_sum ht).trans hz

-- Exact transmission at an arbitrary cut. The rectangular spaces may differ.
section MatrixSteps
variable [Fintype ι] [Fintype κ] [Fintype μ] [Fintype ν] [Fintype ξ]
open Matrix

theorem cyclicTrace (L : Matrix ι κ ℝ) (R : Matrix κ μ ℝ) (H : Matrix μ ι ℝ) :
    trace (R*H*L) = trace (L*R*H) := trace_mul_cycle R H L

theorem inwardTrace (L : Matrix ι κ ℝ) (B : Matrix κ μ ℝ) (R : Matrix μ ν ℝ)
    (H : Matrix ν ι ℝ) : trace (B*(R*H*L)) = trace (L*B*R*H) := by
  rw [← Matrix.mul_assoc, trace_mul_comm]
  simp only [Matrix.mul_assoc]

theorem transferIdempotent (L : Matrix ι κ ℝ) (R : Matrix κ μ ℝ)
    (A : Matrix μ ι ℝ) (ha : A*(L*R)*A = A) :
    (R*A*L)*(R*A*L) = R*A*L := by
  calc
    _ = R*(A*(L*R)*A)*L := by simp only [Matrix.mul_assoc]
    _ = _ := by rw [ha]

theorem transferCommutes (L : Matrix ι κ ℝ) (B : Matrix κ μ ℝ) (R : Matrix μ ν ℝ)
    (A : Matrix ν ι ℝ) :
    (B*R*A*L)*B = B*(R*A*(L*B)) := by simp only [Matrix.mul_assoc]

theorem traceResolved (L : Matrix ι κ ℝ) (R : Matrix κ μ ℝ)
    (A H : Matrix μ ι ℝ) :
    trace ((R*A*L)*(R*H*L)) = trace ((L*R)*A*(L*R)*H) := by
  rw [← Matrix.mul_assoc, trace_mul_comm]
  simp only [Matrix.mul_assoc]

theorem projectOnce (L : Matrix ι κ ℝ) (R : Matrix κ μ ℝ)
    (A : Matrix μ ι ℝ) : L*(R*A*L)*R = (L*R)*A*(L*R) := by
  simp only [Matrix.mul_assoc]

theorem jointExpansion (U : Matrix ι κ ℝ) (V : Matrix κ μ ℝ)
    (H : Matrix μ ι ℝ) (s : κ → ℝ) [DecidableEq κ] :
    trace ((U*diagonal s*V)*H) = ∑ a, s a * (V*H*U) a a := by
  rw [Matrix.mul_assoc U, Matrix.mul_assoc U, trace_mul_comm]
  simp only [Matrix.mul_assoc, trace, diag_apply, diagonal_mul]

theorem selection (U : Matrix ι κ ℝ) (V : Matrix κ μ ℝ) (A : Matrix μ ι ℝ)
    (s : κ → ℝ) [DecidableEq κ] (h : V*A*U = diagonal s) :
    (U*V)*A*(U*V) = U*diagonal s*V := by rw [← h]; simp only [Matrix.mul_assoc]

theorem leftInverseBand (X : Matrix ι κ ℝ) (Y : Matrix κ ι ℝ)
    [DecidableEq κ] (h : Y*X = 1) :
    (X*Y)*(X*Y) = X*Y := by
  rw [← Matrix.mul_assoc, Matrix.mul_assoc X Y X, h, Matrix.mul_one]

theorem upperMul [LinearOrder ι] (A B : Matrix ι ι ℝ)
    (ha : ∀ i j, j < i → A i j = 0) (hb : ∀ i j, j < i → B i j = 0) :
    ∀ i j, j < i → (A*B) i j = 0 := by
  intro i j hj
  rw [Matrix.mul_apply]
  apply sum_eq_zero
  intro k _
  rcases lt_or_ge k i with hk | hk
  · rw [ha _ _ hk, zero_mul]
  · rw [hb _ _ (hj.trans_le hk), mul_zero]

theorem upperDiag [LinearOrder ι] (A B : Matrix ι ι ℝ)
    (ha : ∀ i j, j < i → A i j = 0) (hb : ∀ i j, j < i → B i j = 0) (i : ι) :
    (A*B) i i = A i i * B i i := by
  rw [Matrix.mul_apply]
  apply sum_eq_single_of_mem i (mem_univ _)
  intro k _ hk
  rcases lt_or_gt_of_ne hk with h | h
  · rw [ha _ _ h, zero_mul]
  · rw [hb _ _ h, mul_zero]

theorem orderedDiag [LinearOrder ι] (l : List (Matrix ι ι ℝ))
    (h : ∀ A ∈ l, ∀ i j, j < i → A i j = 0) (i : ι) :
    (∀ a b, b < a → l.prod a b = 0) ∧
      l.prod i i = (l.map (fun A => A i i)).prod := by
  induction l with
  | nil =>
    constructor
    · intro a b hb
      simp [hb.ne']
    · simp
  | cons A l ih =>
    have ha := h A (List.mem_cons_self ..)
    obtain ⟨hb, hd⟩ := ih fun B hB => h B (List.mem_cons_of_mem A hB)
    rw [List.prod_cons, List.map_cons, List.prod_cons]
    exact ⟨upperMul _ _ ha hb, by rw [upperDiag _ _ ha hb, hd]⟩

omit [Fintype ι] in
theorem joinFrames (A : Matrix ι κ ℝ) (B : Matrix κ μ ℝ)
    (U : Matrix ι ν ℝ) (W : Matrix κ ν ℝ) (V : Matrix μ ν ℝ)
    (L R : Matrix ν ν ℝ) (ha : A*W = U*L) (hb : B*V = W*R) :
    (A*B)*V = U*(L*R) := by rw [Matrix.mul_assoc, hb, ← Matrix.mul_assoc, ha, Matrix.mul_assoc]

theorem frameGram (A : Matrix ι κ ℝ) (U : Matrix ι μ ℝ) (V : Matrix κ μ ℝ)
    (B : Matrix μ μ ℝ) [DecidableEq μ] (h : Uᵀ*U = 1) (ha : A*V = U*B) :
    Uᵀ*A*V = B := by rw [Matrix.mul_assoc, ha, ← Matrix.mul_assoc, h, Matrix.one_mul]

end MatrixSteps

theorem bessel (s : Finset ι) (r : Finset κ) (p : ι → ℝ) (f : κ → ι → ℝ)
    (u : κ → ℝ)
    (h₁ : ∀ a ∈ r, ∑ i ∈ s, p i * f a i = u a)
    (h₂ : ∀ a ∈ r, ∑ i ∈ s, f a i * (∑ b ∈ r, u b * f b i) = u a) :
    (∑ a ∈ r, (u a)^2) ≤ ∑ i ∈ s, (p i)^2 := by
  let g (i : ι) := ∑ a ∈ r, u a * f a i
  have hp : ∑ i ∈ s, p i*g i = ∑ a ∈ r, (u a)^2 := by
    simp only [g, mul_sum]
    rw [sum_comm]
    apply sum_congr rfl
    intro a ha
    simp_rw [show ∀ i, p i*(u a * f a i) = u a * (p i * f a i) from fun i => by ring]
    rw [← mul_sum, h₁ a ha, sq]
  have hg : ∑ i ∈ s, (g i)^2 = ∑ a ∈ r, (u a)^2 := by
    simp_rw [sq, g, sum_mul, mul_assoc]
    rw [sum_comm]
    apply sum_congr rfl
    intro a ha
    rw [← mul_sum, h₂ a ha]
  have h := sum_nonneg (s := s) fun i _ => sq_nonneg (p i - g i)
  simp only [sub_sq, sum_add_distrib, sum_sub_distrib, mul_assoc, ← mul_sum] at h
  linarith

theorem takingOrthogonal (s : Finset ι) (r : Finset κ) [DecidableEq κ]
    (f : κ → ι → ℝ) (u : κ → ℝ)
    (h : ∀ a ∈ r, ∀ b ∈ r, ∑ i ∈ s, f a i * f b i = if a = b then 1 else 0) :
    ∀ a ∈ r, ∑ i ∈ s, f a i * (∑ b ∈ r, u b * f b i) = u a := by
  intro a ha
  simp only [mul_sum]
  rw [sum_comm, sum_eq_single_of_mem a ha]
  · simp_rw [show ∀ i, f a i*(u a*f a i) = u a*(f a i*f a i) from fun i => by ring]
    rw [← mul_sum, h a ha a ha, if_pos rfl, mul_one]
  · intro b hb hab
    simp_rw [show ∀ i, f a i*(u b*f b i) = u b*(f a i*f b i) from fun i => by ring]
    rw [← mul_sum, h a ha b hb, if_neg (Ne.symm hab), mul_zero]

-- Local loss and a sparse quadratic form. No denominator involving an eigenvalue.
theorem sparseCompletion (p a l b z : ℝ) :
    p + 2*l*(a-b) = p + ((l+z*(a-b))^2-(l-z*(a-b))^2)/(2*z) ∨ z = 0 := by
  by_cases h : z = 0
  · exact Or.inr h
  left
  field_simp
  ring

theorem sparseClear (state pred mult : ℝ) :
    state^2 - pred^2 + 2*mult*(state-pred) =
       (state-pred)*(state+pred+2*mult) := by ring

theorem sparsePair (p a b y : ℝ) :
    p + 2*y*(a-b) = p + ((y+a-b)^2 - (y-a+b)^2)/2 := by ring

theorem lossProduct (s : Finset ι) (b : ι → ℝ)
    (hb : ∀ i ∈ s, 0 < b i) :
    -(Real.log ((∏ i ∈ s, b i)^2)) = ∑ i ∈ s, -(2*Real.log (b i)) := by
  rw [Real.log_pow, Real.log_prod (fun i hi => (hb i hi).ne'), sum_neg_distrib, ← mul_sum]
  norm_num

theorem stepMovement (x : ℝ) (h : 0 < x) :
    2*(1-x) ≤ -(2*Real.log x) := by linarith [Real.log_le_sub_one_of_pos h]

theorem stepBudget (s : Finset ι) (b : ι → ℝ) (h : ∀ i ∈ s, 0 < b i) :
    (∑ i ∈ s, 2*(1-b i)) ≤ -Real.log ((∏ i ∈ s, b i)^2) := by
  rw [lossProduct s b h]
  exact sum_le_sum fun i hi => stepMovement _ (h i hi)

theorem costIdentity (s : Finset ι) (p u v : ι → ℝ)
    (ha : ∑ i ∈ s, p i*(u i)^2 = 1) (hb : ∑ i ∈ s, p i*(v i)^2 = 1) :
    ∑ i ∈ s, p i*(u i-v i)^2 = 2*(1-∑ i ∈ s, p i*u i*v i) := by
  simp_rw [show ∀ i, p i*(u i-v i)^2 =
    p i*(u i)^2 + p i*(v i)^2 - 2*(p i*u i*v i) from fun i => by ring]
  rw [sum_sub_distrib, sum_add_distrib, ha, hb, ← mul_sum]
  ring

theorem sparseCut (s : Finset ι) (x t c : ι → ℝ)
    (h : ∀ i ∈ s, c i = (x i)^2 - (t i)^2) :
    ∑ i ∈ s, c i = (∑ i ∈ s, (x i)^2) - ∑ i ∈ s, (t i)^2 := by
  rw [sum_congr rfl h, sum_sub_distrib]

theorem sparsePath (n : ℕ) (x : ℕ → ℝ) :
    ∑ i ∈ range n, (x (i+1)-x i) = x n-x 0 := by
  induction n with
  | zero => simp
  | succ n ih => rw [sum_range_succ, ih]; ring

theorem ordinalExcess (b v q : ℝ) (hb : b ≤ 2*q) (hv : 2*v < b) : v < q :=
  by linarith

theorem rankLoss (r m c a b : ℝ) (ha : 0 ≤ a)
    (hb : 0 < b) (hm : m ≤ r) (hr : 0 < r) (h : (r-m)*(c*a+b) ≤ r*a) :
    (c-1)*r < c*m := by
  by_contra! h₁
  have h₂ : 0 < r-m := by
    by_contra! h₂
    have he : r = m := by linarith
    rw [he] at hr h₁
    nlinarith
  nlinarith only [h, mul_le_mul_of_nonneg_right h₁ ha, mul_pos h₂ hb]

-- Uniform tails of the polynomial approximation.
theorem kernelRatio (k z l r c : ℝ) (hl : 0 < l) (hr : 0 < r)
    (hz : 0 ≤ z) (hc : 0 ≤ c) (hk : k ≤ c) (hu : z ≤ c)
    (ha : 1 ≤ l*c) (hb : 1 ≤ r*c) : k*z/(l*r) ≤ c^4 := by
  rw [div_le_iff₀ (by positivity)]
  have h₁ := mul_le_mul hk hu hz hc
  have h₂ := mul_le_mul ha hb (by norm_num) (by positivity)
  nlinarith only [h₁, mul_le_mul_of_nonneg_left h₂ (sq_nonneg c)]

theorem densityNorm (s : Finset ι) (p u : ι → ℝ) (c : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i)
    (hb : ∀ i ∈ s, p i/u i ≤ c) (hs : ∑ i ∈ s, p i = 1) :
    ∑ i ∈ s, (p i)^2 / u i ≤ c := by
  calc
    _ ≤ ∑ i ∈ s, p i*c := by
      apply sum_le_sum
      intro i hi
      rw [sq, mul_div_assoc]
      exact mul_le_mul_of_nonneg_left (hb i hi) (hp i hi)
    _ = _ := by rw [← sum_mul, hs, one_mul]

theorem relativeApprox (s : Finset ι) (p a : ι → ℝ) (e b : ℝ)
    (hl : ∀ i ∈ s, a i ≤ p i) (hu : ∀ i ∈ s, p i-a i ≤ e*p i)
    (hp : ∑ i ∈ s, (p i)^2 ≤ b) :
    ∑ i ∈ s, (p i-a i)^2 ≤ e^2*b := by
  apply le_trans _ (mul_le_mul_of_nonneg_left hp (sq_nonneg e))
  rw [mul_sum]
  apply sum_le_sum
  intro i hi
  rw [← mul_pow]
  exact pow_le_pow_left₀ (sub_nonneg.mpr (hl i hi)) (hu i hi) _

theorem positiveSeries (s : Finset ι) (p w : ι → ℝ) (c : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hc : ∀ i ∈ s, c ≤ w i) :
    c*(∑ i ∈ s, p i) ≤ ∑ i ∈ s, w i*p i := by
  rw [mul_sum]
  exact sum_le_sum fun i hi => mul_le_mul_of_nonneg_right (hc i hi) (hp i hi)

theorem taylorCharge (g j : ℝ) (h : 4*g ≤ j*Real.log 2) :
    (Real.exp (2*g - j*Real.log 2))^2 * Real.exp (4*g) ≤ 1 := by
  rw [sq, ← Real.exp_add, ← Real.exp_add, Real.exp_le_one_iff]
  linarith

theorem effectiveRoots (s : Finset ι) (p : ι → ℝ) (a : ℝ)
    (ha : ∀ i ∈ s, (p i)^2 ≤ a)
    (hm : (s.card : ℝ)*a ≤ 1) : ∑ i ∈ s, (p i)^2 ≤ 1 := by
  apply (sum_le_sum ha).trans
  simpa only [sum_const, nsmul_eq_mul] using hm

theorem pressureCauchy (s : Finset ι) (p h : ι → ℝ) (b t : ℝ)
    (hp : ∑ i ∈ s, (p i)^2 ≤ b) (hh : ∑ i ∈ s, (h i)^2 ≤ t^2) :
    (∑ i ∈ s, p i*h i)^2 ≤ b*t^2 := by
  have hs := sum_mul_sq_le_sq_mul_sq s p h
  have hb : 0 ≤ b := (sum_nonneg (fun i _ => sq_nonneg (p i))).trans hp
  exact hs.trans (mul_le_mul hp hh (sum_nonneg fun i _ => sq_nonneg _) hb)

theorem discardSmall (n j a x y t : ℝ)
    (ha : 0 < a)
    (h₁ : x ≤ n*j) (h₂ : n*j*t^2*a ≤ y) : x*t^2 ≤ y/a := by
  rw [le_div_iff₀ ha]
  exact le_trans (mul_le_mul_of_nonneg_right
    (mul_le_mul_of_nonneg_right h₁ (sq_nonneg t)) ha.le) h₂

theorem seriesUnit (n : ℕ) :
    (1 : ℝ)/((n+1)*(n+2)) = 1/(n+1)-1/(n+2) := by field_simp; ring

theorem seriesBound (n : ℕ) :
    ∑ j ∈ range n, (1 : ℝ)/((j+1)*(j+2)) ≤ 1 := by
  have h : ∑ j ∈ range n, (1 : ℝ)/((j+1)*(j+2)) = 1-1/(n+1) := by
    induction n with
    | zero => norm_num
    | succ n ih =>
      rw [sum_range_succ, ih, seriesUnit]
      push_cast
      ring
  rw [h]
  exact sub_le_self _ (by positivity)

theorem bandWitness (n : ℕ) (z : ℕ → ℝ) (c : ℝ)
    (hc : 0 ≤ c) (h : c < ∑ j ∈ range n, z j) :
    ∃ j ∈ range n, c/((j+1)*(j+2)) < z j := by
  by_contra! he
  have hu := sum_le_sum he
  simp_rw [div_eq_mul_one_div c] at hu
  rw [← mul_sum] at hu
  exact (not_le.mpr h) (hu.trans (mul_le_of_le_one_right hc (seriesBound n)))

theorem priceUpper (s g d a b : ℝ) (h : s ≤ g+a+b)
    (hs : d ≤ s) (hd : 0 < d) (ha : a^2 ≤ d^2/16) (hb : b^2 ≤ d^2/16) :
    d/2 ≤ g := by
  have ha' : a ≤ d/4 := by nlinarith
  have hb' : b ≤ d/4 := by nlinarith
  linarith

theorem countAndReadout (n : ℕ) (p z : ℕ → ℝ) (d t : ℝ) (hd : 0 < d)
    (hz : d/2 ≤ ∑ j ∈ range n, z j)
    (hc : ∀ j ∈ range n, 0 < z j →
      d^2*2^(j:ℕ) ≤ 16*t^2*((j:ℝ)+1)*((j:ℝ)+2)*p j) :
    ∃ j ∈ range n, d/(3*((j:ℝ)+1)*((j:ℝ)+2)) < z j ∧
      d^2*2^(j:ℕ) ≤ 16*t^2*((j:ℝ)+1)*((j:ℝ)+2)*p j := by
  obtain ⟨j,hj,hw⟩ := bandWitness n z (d/3) (by positivity) (by linarith)
  refine ⟨j,hj,?_,hc j hj ((by positivity : 0 < d/3/((j+1)*(j+2))).trans hw)⟩
  convert hw using 1
  field_simp

-- Scaling and finite spectral tests.
theorem opposingArcs (a b c d : ℝ) (ha : a ≠ 0) (hb : b ≠ 0)
    (h : c/a = d/b) (hab : a+b ≠ 0) : (c+d)/(a+b) = c/a := by
  rw [div_eq_div_iff ha hb] at h
  rw [div_eq_div_iff hab ha]
  nlinarith

theorem harmonicElimination (u b v m : ℝ) (hm : 0 < m) :
    u^2 + (v-b*u)^2/m =
      v^2/(m+b^2) + (m+b^2)/m*(u-b*v/(m+b^2))^2 := by
  field_simp
  ring

theorem gaussianMoment (r : ℝ) (h₁ : 0 < 1-r) (h₂ : 0 < 1+r) :
    (2/(1+r)-1)*(2/(1-r)-1) = 1 := by
  field_simp
  ring


theorem tiltCompare (z u v a d : ℝ) (h : u ≤ a+d) (ha : 0 ≤ v)
    (hz : 0 ≤ z) : z*Real.exp (v*u) ≤ z*Real.exp (v*a + v*d) := by
  apply mul_le_mul_of_nonneg_left _ hz
  rw [Real.exp_le_exp]
  nlinarith [mul_le_mul_of_nonneg_left h ha]

theorem densityBalance (a q : ℝ) (hq : 0 < q) (h : q^4=3*a) :
    q + a/q^3 = 4*q/3 := by
  field_simp
  linarith

theorem sphereFrequency (v y z : ℝ) :
    (2*v)^2 + y^2 + (z/4)^2 = 4*(v^2+(y/2)^2+(z/8)^2) := by ring

theorem dilation (a u v : ℝ) (ha : a ≠ 0) (hu : u ≠ 0) : (v/a)*(a/u) = v/u := by
  field_simp

theorem doubleMode (a b u v : ℝ) :
    (a+b)*(u^2*a+v^2*b) - (u*a+v*b)^2 = a*b*(u-v)^2 := by ring

-- Direct probability bounds holding simultaneously with an arbitrary mark.
theorem sandwich (s : Finset ι) (u p g : ι → ℝ) (c b : ℝ)
    (hc : 0 ≤ c) (hb : 0 ≤ b)
    (hu : ∀ i ∈ s, 0 < u i) (hp : ∀ i ∈ s, 0 ≤ p i)
    (hg : ∀ i ∈ s, 0 ≤ g i) (h₁ : ∀ i ∈ s, g i ≤ 1)
    (hz : ∑ i ∈ s, p i ≤ 1) :
    (∑ i ∈ s with u i ≤ c*p i, g i*p i) ≤
        ∑ i ∈ s, g i*p i*min 1 (c*p i/u i) ∧
    (∑ i ∈ s, g i*p i*min 1 (c*p i/u i)) ≤
        (∑ i ∈ s with b*u i < p i, g i*p i) + c*b := by
  constructor
  · rw [sum_filter]
    apply sum_le_sum
    intro i hi
    have hu' := hu i hi
    have hp' := hp i hi
    have hg' := hg i hi
    split_ifs with h
    · rw [min_eq_left ((le_div_iff₀ hu').mpr (by simpa using h)), mul_one]
    · exact mul_nonneg (mul_nonneg hg' hp') (le_min zero_le_one (by positivity))
  · rw [sum_filter]
    have hs : (∑ i ∈ s, p i*(c*b)) ≤ c*b := by
      rw [← sum_mul]
      exact mul_le_of_le_one_left (by positivity) hz
    apply le_trans _ (add_le_add (le_refl _) hs)
    rw [← sum_add_distrib]
    apply sum_le_sum
    intro i hi
    have hu' := hu i hi
    have hp' := hp i hi
    have hg' := hg i hi
    split_ifs with h
    · exact (mul_le_of_le_one_right (mul_nonneg hg' hp') (min_le_left ..)).trans
        (le_add_of_nonneg_right (by positivity))
    · rw [zero_add]
      have he : c*p i/u i ≤ c*b := by
        rw [div_le_iff₀ hu', mul_assoc]
        exact mul_le_mul_of_nonneg_left (le_of_not_gt h) hc
      exact mul_le_mul (mul_le_of_le_one_left hp' (h₁ i hi)) ((min_le_right ..).trans he)
        (le_min zero_le_one (by positivity)) hp'

theorem openSaturation (q p l r u v k c e : ℝ)
    (hu : 0 < u) (hv : 0 < v) (hc : 0 < c) (he : 0 < e)
    (hp : 0 ≤ p) (hk : e ≤ k) (hl : e*u ≤ l) (hr : e*v ≤ r)
    (hq : k*p = q) (hw : l*r ≤ c*e^3*p) : min 1 (c*q/(u*v)) = 1 := by
  apply min_eq_left
  rw [le_div_iff₀ (by positivity), one_mul]
  apply le_of_mul_le_mul_left _ (show 0 < e^2 by positivity)
  have h₀ := mul_le_mul hl hr (by positivity) (le_trans (by positivity) hl)
  have h₁ := mul_le_mul_of_nonneg_right hk hp
  rw [hq] at h₁
  nlinarith only [h₀, hw, mul_le_mul_of_nonneg_left h₁ (show 0 ≤ e^2*c by positivity)]

theorem independentLabels (a b p q r : ℝ) (ha : 0 < a) (hb : 0 < b)
    (hq : 0 < q) (hr : 0 < r) : (a*b*p) / ((a*q)*(b*r)) = p/(q*r) := by
  field_simp

theorem stableTest (w e a b x y : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (hw : 0 ≤ w) (he : 1 ≤ e) (ha : a ≤ e*b) :
    w*x*y*min 1 a ≤ e*(w*x*y*min 1 b) := by
  rw [mul_left_comm e]
  apply mul_le_mul_of_nonneg_left _ (by positivity)
  rcases le_total 1 b with h | h
  · rw [min_eq_left h, mul_one]
    exact (min_le_left ..).trans he
  · rw [min_eq_right h]
    exact (min_le_right ..).trans ha

theorem occupancy (s : Finset ι) (u : ι → ℝ) (a e : ℝ) (ha : 0 < a)
    (hu : ∀ i ∈ s, u i ≤ e) :
    (s.card : ℝ)*Real.exp (-a*e) ≤ ∑ i ∈ s, Real.exp (-a*u i) := by
  rw [← nsmul_eq_mul, ← sum_const]
  apply sum_le_sum
  intro i hi
  rw [Real.exp_le_exp]
  nlinarith [mul_le_mul_of_nonneg_left (hu i hi) ha.le]

theorem tiltShell (s : Finset ι) (u : ι → ℝ) (a e : ℝ) (ha : 0 < a)
    (hu : ∀ i ∈ s, e ≤ u i) :
    (∑ i ∈ s, Real.exp (-a*u i))*Real.exp (a*e) ≤ (s.card : ℝ) := by
  rw [sum_mul]
  apply le_trans _ (show ∑ _i ∈ s, (1 : ℝ) ≤ (s.card : ℝ) by simp)
  apply sum_le_sum
  intro i hi
  rw [← Real.exp_add, Real.exp_le_one_iff]
  nlinarith [mul_le_mul_of_nonneg_left (hu i hi) ha.le]

theorem tiltedRatio (s : Finset ι) (u : ι → ℝ) (a b : ℝ) :
    ∑ i ∈ s, Real.exp (-a*u i)*Real.exp (b*u i) =
      ∑ i ∈ s, Real.exp (-(a-b)*u i) := by
  apply sum_congr rfl
  intro i _
  rw [← Real.exp_add]
  congr 1
  ring

theorem bridgeConstant (a : ℝ) (ha : 0 < a) :
    (a - (3*a)*a/(4*a))/(a-a*a/(4*a)) = 1/3 := by
  have h : a-a*a/(4*a) = 3*a/4 := by field_simp; ring
  rw [h]
  field_simp
  ring

-- Compatible orthogonal columns across all comparable cuts of a pair of arms.
section CutGrid
open Matrix
variable [Fintype ι] [Fintype κ] [Fintype μ] [Fintype ν]

omit [Fintype ι] in
theorem normalizedTransfer (T : Matrix ι κ ℝ) (V : Matrix κ μ ℝ)
    (U : Matrix ι μ ℝ) (A B Y : Matrix μ μ ℝ) [DecidableEq μ]
    (h : T*(V*B) = U*A) (hY : B*Y = 1) :
    T*V = U*(A*Y) := by
  calc
    _ = T*(V*(B*Y)) := by rw [hY, Matrix.mul_one]
    _ = _ := by rw [← Matrix.mul_assoc V, ← Matrix.mul_assoc T, h, Matrix.mul_assoc U]

theorem cutIndependent (A B Y D : Matrix ι ι ℝ) [DecidableEq ι]
    (hy : Y*B = 1) : (A*Y)*(B*D) = A*D := by
  rw [← Matrix.mul_assoc, Matrix.mul_assoc A Y, hy, Matrix.mul_one]

omit [Fintype ι] in
theorem orderedTransfer (S : Matrix ι κ ℝ) (T : Matrix κ μ ℝ)
    (R : Matrix μ ν ℝ) (V : Matrix ν μ ℝ) :
    S*((T*R)*V) = (S*T)*(R*V) := by simp only [Matrix.mul_assoc]

omit [Fintype κ] in
theorem incrementGram (X Y : Matrix ι κ ℝ) (h : Xᵀ*Y = Xᵀ*X) :
    (Y-X)ᵀ*(Y-X) = Yᵀ*Y-Xᵀ*X := by
  have hh : Yᵀ*X = Xᵀ*X := by
    simpa only [transpose_mul, transpose_transpose] using congrArg Matrix.transpose h
  rw [transpose_sub, Matrix.sub_mul, Matrix.mul_sub, Matrix.mul_sub, h, hh, sub_self, sub_zero]

end CutGrid

theorem gramDifference (s : Finset ι) (u v w : ι → ℝ)
    (h : ∑ i ∈ s, w i*u i*v i = ∑ i ∈ s, w i*(u i)^2) :
    ∑ i ∈ s, w i*(v i-u i)^2 =
      (∑ i ∈ s, w i*(v i)^2) - ∑ i ∈ s, w i*(u i)^2 := by
  simp_rw [show ∀ i, w i*(v i-u i)^2 =
    w i*(v i)^2 + w i*(u i)^2 - 2*(w i*u i*v i) by intro i; ring]
  rw [sum_sub_distrib, sum_add_distrib, ← mul_sum, h]
  ring

theorem lossPotential (x y : ℝ) (hx : 0 < x) (hy : 0 < y) :
    -2*Real.log (x/y) = (-2*Real.log x)-(-2*Real.log y) := by
  rw [Real.log_div hx.ne' hy.ne']
  ring

theorem dynamicBound (n : ℕ) (d w : ℕ → ℝ) (c : ℝ)
    (h : ∀ j ∈ range n, w j ≤ c*(d j-d (j+1))) :
    ∑ j ∈ range n, w j ≤ c*(d 0-d n) := by
  apply (sum_le_sum h).trans
  rw [← mul_sum]
  suffices hs : ∑ j ∈ range n, (d j-d (j+1)) = d 0-d n by rw [hs]
  induction n with
  | zero => simp
  | succ n ih =>
    rw [sum_range_succ, ih (fun j hj => h j (mem_range.mpr ((mem_range.mp hj).trans
      (Nat.lt_succ_self n))))]
    ring

theorem motionPower (s : Finset ι) (u w : ι → ℝ)
    (hu : ∀ i ∈ s, 0 ≤ u i) (hw : ∀ i ∈ s, w i ≤ 1) :
    ∑ i ∈ s, u i*w i ≤ ∑ i ∈ s, u i := by
  exact sum_le_sum fun i hi => mul_le_of_le_one_right (hu i hi) (hw i hi)

theorem twoStop (a w p : ℝ)
    (h₁ : a^2/2 ≤ p) (h₂ : p ≤ w) : a ≤ Real.sqrt (2*w) := by
  exact Real.le_sqrt_of_sq_le (by linarith)

theorem firstStopSquare (s : Finset ι) (p g : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i)
    (hg : ∀ i ∈ s, (∑ j ∈ s with g j ≤ g i, p j) ≤ g i) :
    (∑ i ∈ s, p i)^2/2 ≤ ∑ i ∈ s, p i*g i := by
  let q (i j : ι) := if g j ≤ g i then p i*p j else 0
  have hq : ∀ i ∈ s, (∑ j ∈ s, q i j) ≤ p i*g i := by
    intro i hi
    have h := mul_le_mul_of_nonneg_left (hg i hi) (hp i hi)
    rw [mul_sum, sum_filter] at h
    exact h
  have h : ∀ i ∈ s, ∀ j ∈ s, p i*p j ≤ q i j+q j i := by
    intro i hi j hj
    unfold q
    split_ifs with h₀ h₁
    · exact le_add_of_nonneg_right (mul_nonneg (hp j hj) (hp i hi))
    · simp
    · simp [mul_comm]
    · exfalso; grind
  have htot : (∑ i ∈ s, p i)^2 ≤ ∑ i ∈ s, ∑ j ∈ s, (q i j+q j i) := by
    rw [sq, sum_mul]
    apply sum_le_sum
    intro i hi
    rw [mul_sum]
    exact sum_le_sum (h i hi)
  have hs : (∑ i ∈ s, ∑ j ∈ s, q j i) = ∑ j ∈ s, ∑ i ∈ s, q j i := sum_comm
  simp only [sum_add_distrib] at htot
  rw [hs] at htot
  linarith [sum_le_sum hq]

theorem twoSidedStop (s : Finset ι) (p g : ι → ℝ) (w : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i)
    (hg : ∀ i ∈ s, (∑ j ∈ s with g j ≤ g i, p j) ≤ g i)
    (h : ∑ i ∈ s, p i*g i ≤ w) : (∑ i ∈ s, p i) ≤ Real.sqrt (2*w) :=
  twoStop _ w _ (firstStopSquare s p g hp hg) h

#print axioms squareSum
#print axioms clipCost
#print axioms budgetCell
#print axioms budget
#print axioms clipOptimalCell
#print axioms clipOptimal
#print axioms lowCost
#print axioms saturated
#print axioms rareMarginal
#print axioms twoErrors
#print axioms markUnion
#print axioms markGap
#print axioms foldedArc
#print axioms scaleCell
#print axioms stepLoss
#print axioms boundTransfer
#print axioms heatApprox
#print axioms heatRank
#print axioms cyclicTrace
#print axioms inwardTrace
#print axioms transferIdempotent
#print axioms transferCommutes
#print axioms traceResolved
#print axioms projectOnce
#print axioms jointExpansion
#print axioms selection
#print axioms leftInverseBand
#print axioms upperMul
#print axioms upperDiag
#print axioms orderedDiag
#print axioms joinFrames
#print axioms frameGram
#print axioms bessel
#print axioms takingOrthogonal
#print axioms sparseCompletion
#print axioms sparseClear
#print axioms sparsePair
#print axioms lossProduct
#print axioms stepMovement
#print axioms stepBudget
#print axioms costIdentity
#print axioms sparseCut
#print axioms sparsePath
#print axioms ordinalExcess
#print axioms rankLoss
#print axioms kernelRatio
#print axioms densityNorm
#print axioms relativeApprox
#print axioms positiveSeries
#print axioms taylorCharge
#print axioms effectiveRoots
#print axioms pressureCauchy
#print axioms discardSmall
#print axioms seriesUnit
#print axioms seriesBound
#print axioms bandWitness
#print axioms priceUpper
#print axioms countAndReadout
#print axioms opposingArcs
#print axioms harmonicElimination
#print axioms gaussianMoment
#print axioms tiltCompare
#print axioms densityBalance
#print axioms sphereFrequency
#print axioms dilation
#print axioms doubleMode
#print axioms sandwich
#print axioms openSaturation
#print axioms independentLabels
#print axioms stableTest
#print axioms occupancy
#print axioms tiltShell
#print axioms tiltedRatio
#print axioms bridgeConstant
#print axioms normalizedTransfer
#print axioms cutIndependent
#print axioms orderedTransfer
#print axioms incrementGram
#print axioms gramDifference
#print axioms lossPotential
#print axioms dynamicBound
#print axioms motionPower
#print axioms twoStop
#print axioms firstStopSquare
#print axioms twoSidedStop

end Channels219
