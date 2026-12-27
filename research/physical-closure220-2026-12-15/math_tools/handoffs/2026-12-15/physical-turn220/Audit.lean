import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Analysis.MeanInequalities
import Mathlib.Analysis.SpecialFunctions.Exp
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite identities in the ordered positive chain, with the two Hilbert spaces
   at a cut, and scalar majorants for the stopped trace iteration. -/
noncomputable section
namespace Turn220
open Finset
open scoped InnerProductSpace
variable {ι κ μ ν : Type*}

section Defects
variable {E F : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
  [NormedAddCommGroup F] [InnerProductSpace ℝ F]

theorem jointGram (a b : E) :
    4 * ⟪a, b⟫_ℝ ≤ ‖a+b‖^2 := by
  rw [norm_add_sq_real]
  linarith [norm_sub_sq_real a b, sq_nonneg ‖a-b‖]

theorem compression (a b : E) (s d : ℝ)
    (ha : s * d < ⟪a, b⟫_ℝ) :
    2 * s * (d+d) < ‖a+b‖^2 := by
  linarith [jointGram a b]

theorem defect (P u v : E) (r l g f : F)
    (hu : ‖u‖^2 = ⟪g, r⟫_ℝ)
    (hv : ‖v‖^2 = ⟪g, l⟫_ℝ)
    (hlr : ⟪u, v⟫_ℝ = ⟪r, l⟫_ℝ)
    (hpre : ⟪P, u+v⟫_ℝ = ⟪f, r+l⟫_ℝ)
    (hf : f = g + (2:ℝ)⁻¹ • (r+l)) :
    ‖P‖^2 - ⟪f, r+l⟫_ℝ =
      ‖P-(u+v)‖^2 + ‖r-l‖^2 / 2 := by
  have h : ⟪f, r+l⟫_ℝ = ⟪g,r⟫_ℝ + ⟪g,l⟫_ℝ + ‖r+l‖^2 / 2 := by
    rw [hf, inner_add_left, real_inner_smul_left, real_inner_self_eq_norm_sq,
      inner_add_right]
    ring
  rw [norm_sub_sq_real P, hpre, norm_add_sq_real u, hu, hv, hlr, norm_sub_sq_real r]
  rw [norm_add_sq_real] at h
  linarith

omit [InnerProductSpace ℝ E] [InnerProductSpace ℝ F] in
theorem takeDefect (P u v : E) (r l : F) (s : ℝ)
    (h : ‖P‖^2 - s = ‖P-(u+v)‖^2 + ‖r-l‖^2/2) :
    s + ‖r-l‖^2/2 ≤ ‖P‖^2 := by
  linarith [sq_nonneg ‖P-(u+v)‖]

theorem inverseOrder (a b x y : E) (qa qb : E → ℝ)
    (ha : qa (x-y) = ⟪x, a⟫_ℝ - 2*⟪y,a⟫_ℝ + qa y)
    (hp : 0 ≤ qa (x-y)) (hb : qb y = ⟪y,b⟫_ℝ)
    (hab : qa y ≤ qb y) (he : a=b) :
    ⟪y,b⟫_ℝ ≤ ⟪x,a⟫_ℝ := by
  subst b
  linarith

theorem shorterRoot (u v : E) (q : ℝ) (h : ‖u‖^2 + ‖v‖^2 ≤ q) :
    2*⟪u,v⟫_ℝ ≤ q := by
  linarith [norm_sub_sq_real u v, sq_nonneg ‖u-v‖]

end Defects

section Matrices
open Matrix
variable [Fintype ι] [Fintype κ] [Fintype μ] [Fintype ν]

omit [Fintype μ] in
theorem twoStep (A : Matrix ι κ ℝ) (B : Matrix κ μ ℝ) (W : Matrix κ κ ℝ) :
    (A*W*B)ᵀ * (A*W*B) = Bᵀ * (Wᵀ * (Aᵀ*A) * W) * B := by
  simp only [Matrix.transpose_mul, Matrix.mul_assoc]

theorem traceTurn (A : Matrix ι κ ℝ) (B : Matrix κ μ ℝ)
    (W : Matrix κ κ ℝ) :
    trace ((A*W*B)ᵀ * (A*W*B)) = trace ((Wᵀ*(Aᵀ*A)*W)*(B*Bᵀ)) := by
  rw [twoStep, Matrix.mul_assoc, trace_mul_comm]
  simp only [Matrix.mul_assoc]

theorem diagonalFlip [DecidableEq ι] (U V : Matrix ι ι ℝ) (hu : Uᵀ=U) (hv : Vᵀ=V)
    (j : ℕ) (i : ι) :
    ((U*V)^j) i i = ((V*U)^j) i i := by
  have h : ((U*V)^j)ᵀ = (V*U)^j := by
    simp [Matrix.transpose_pow, hu, hv]
  rw [← h]
  rfl

omit [Fintype ι] in
theorem clockOrder (F : Matrix ι κ ℝ) (D : Matrix κ μ ℝ)
    (A : Matrix μ ν ℝ) (Z : Matrix ν ν ℝ) :
    F*(D*(A*Z)) = ((F*D)*A)*Z := by
  simp only [Matrix.mul_assoc]

omit [Fintype ι] [Fintype μ] in
theorem clockSum (A B : Matrix ι κ ℝ) (C D : Matrix κ μ ℝ) :
    (A+B)*(C+D) = A*C + A*D + (B*C + B*D) := by
  rw [Matrix.add_mul, Matrix.mul_add, Matrix.mul_add]

omit [Fintype ι] [Fintype μ] in
theorem shortDecompose [DecidableEq κ] (A : Matrix ι κ ℝ) (X Y : Matrix κ κ ℝ)
    (B : Matrix κ μ ℝ) (h : X+Y=(1:Matrix κ κ ℝ)) :
    A*X*B + A*Y*B = A*B := by
  rw [← Matrix.add_mul, ← Matrix.mul_add, h, Matrix.mul_one]

theorem traceRotate (A B C D : Matrix ι ι ℝ) :
    trace ((A*B)*(C*D)) = trace ((B*C)*(D*A)) := by
  rw [Matrix.mul_assoc A B (C*D), trace_mul_comm A]
  simp only [Matrix.mul_assoc]

theorem commutatorLoss (A B : Matrix ι ι ℝ) (ha : Aᵀ=A) (hb : Bᵀ=B) :
    trace ((A*B-B*A)ᵀ*(A*B-B*A)) =
      2*(trace ((A*A)*(B*B))-trace ((A*B)*(A*B))) := by
  simp only [Matrix.transpose_sub, Matrix.transpose_mul, ha, hb,
    Matrix.sub_mul, Matrix.mul_sub, Matrix.trace_sub]
  rw [trace_mul_comm (A*B) (B*A), traceRotate B A A B, traceRotate B A B A]
  ring

end Matrices

theorem ratioGauge (a b x y : ℝ) (ha : 0 < a) (hb : 0 < b) :
    x * a * (b*y) / (a*b) = x*y := by
  field_simp

theorem balanceHit (q u v x y : ℝ) (hu : 0 < u) (hv : 0 < v) :
    (x*u) * (q/(u*v)) * (v*y) = x*q*y := by
  field_simp

theorem firstHit (p q w d : ℝ) (hp : 0 ≤ p) (h : w ≤ 1)
    (ht : p + q ≤ d) : q+p*w ≤ d := by
  linarith [mul_le_mul_of_nonneg_left h hp]

theorem clockCoeff (n r : ℕ) :
    n+1-r = (n-r) + (if r ≤ n then 1 else 0) := by
  split <;> omega

theorem clockTail (n m r : ℝ) (h : m > 0) (s : ℝ)
    (hs : m*s ≤ n) (hr : 2*r ≤ m*s) :
    s/2 ≤ max 0 (n-r+1)/m := by
  rw [le_div_iff₀ h]
  linarith [le_max_right (0:ℝ) (n-r+1)]

theorem clockMarks (x y z d : ℝ) (hx : 0 ≤ x) (hy : y ≤ z)
    (h : x*z ≤ d) : x*y ≤ d :=
  (mul_le_mul_of_nonneg_left hy hx).trans h

theorem cauchy (s : Finset ι) (x u v : ι → ℝ)
    (hu : ∀ i ∈ s, 0 ≤ u i) (hv : ∀ i ∈ s, 0 ≤ v i)
    (h : ∀ i ∈ s, (x i)^2 ≤ u i*v i) :
    (∑ i ∈ s, x i)^2 ≤ (∑ i ∈ s, u i)*∑ i ∈ s, v i :=
  sum_sq_le_sum_mul_sum_of_sq_le_mul s hu hv h

theorem clockSchurRow (s : Finset ι) (p x a : ι → ℝ) (b : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (ha : ∀ i ∈ s, 0 < a i)
    (h : ∑ i ∈ s, p i*a i ≤ b) :
    (∑ i ∈ s, p i*x i)^2 ≤ b * ∑ i ∈ s, p i*(x i)^2/a i := by
  have hv : ∀ i ∈ s, 0 ≤ p i*(x i)^2/a i :=
    fun i hi => div_nonneg (mul_nonneg (hp i hi) (sq_nonneg _)) (ha i hi).le
  have hs : ∀ i ∈ s, (p i*x i)^2 ≤ (p i*a i)*(p i*(x i)^2/a i) := by
    intro i hi
    have hai := ha i hi
    exact le_of_eq (by field_simp)
  exact (cauchy s _ _ _ (fun i hi => mul_nonneg (hp i hi) (ha i hi).le)
    hv hs).trans (mul_le_mul_of_nonneg_right h (sum_nonneg hv))

theorem clockSchurSum [Fintype ι] [Fintype κ]
    (s : ι → κ → ℝ) (x a : κ → ℝ) (b : ι → ℝ)
    (hs : ∀ i j, 0 ≤ s i j) (ha : ∀ j, 0 < a j)
    (hrow : ∀ i, ∑ j, s i j*a j ≤ b i)
    (hcol : ∀ j, ∑ i, s i j*b i ≤ a j) :
    (∑ i, (∑ j, s i j*x j)^2) ≤ ∑ j, (x j)^2 := by
  apply le_trans (sum_le_sum (s := univ) fun i _ =>
    clockSchurRow univ (s i) x a (b i) (fun j _ => hs i j) (fun j _ => ha j) (hrow i))
  simp only [mul_sum]
  rw [sum_comm]
  apply sum_le_sum
  intro j _
  calc
    _ = (∑ i, s i j*b i) * ((x j)^2 /a j) := by
      rw [sum_mul]
      exact sum_congr rfl fun i _ => by ring
    _ ≤ a j*((x j)^2/a j) :=
      mul_le_mul_of_nonneg_right (hcol j) (div_nonneg (sq_nonneg _) (ha j).le)
    _ = _ := by have := ha j; field_simp

theorem averageNorm (s : Finset ι) (x y : ι → ℝ) (M : ℝ)
    (hM : 0 < M) (hs : (s.card : ℝ)=M)
    (hy : ∀ i ∈ s, 0 ≤ y i) (h : ∀ i ∈ s, (x i)^2 ≤ y i) :
    ((∑ i ∈ s, x i)/M)^2 ≤ (∑ i ∈ s, y i)/M := by
  have hx := cauchy s x (fun _ => 1) y (fun _ _ => zero_le_one) hy
    (fun i hi => by simpa only [one_mul] using h i hi)
  simp only [sum_const, nsmul_eq_mul, mul_one, hs] at hx
  rw [div_pow, div_le_div_iff₀ (sq_pos_of_pos hM) hM]
  nlinarith only [mul_le_mul_of_nonneg_right hx hM.le]

theorem rootTail (s : Finset ι) (x q L : ι → ℝ)
    (hq : ∀ i ∈ s, 0 ≤ q i) (hL : ∀ i ∈ s, 0 ≤ L i)
    (hm : ∑ i ∈ s, q i*L i ≤ 1) :
    (∑ i ∈ s, q i*x i*Real.sqrt (L i))^2 ≤ ∑ i ∈ s, q i*(x i)^2 := by
  have h : ∀ i ∈ s, (q i*x i*Real.sqrt (L i))^2 ≤ (q i*(x i)^2)*(q i*L i) := by
    intro i hi
    rw [mul_pow, Real.sq_sqrt (hL i hi)]
    exact le_of_eq (by ring)
  have hq' : ∀ i ∈ s, 0 ≤ q i*(x i)^2 :=
    fun i hi => mul_nonneg (hq i hi) (sq_nonneg _)
  exact (cauchy s _ _ _ hq' (fun i hi => mul_nonneg (hq i hi) (hL i hi)) h).trans
    (mul_le_of_le_one_right (sum_nonneg hq') hm)

theorem momentFlag (s : Finset ι) (q x h : ι → ℝ) (d : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ q i) (hx : ∀ i ∈ s, 0 ≤ x i)
    (hsmall : ∀ i ∈ s, d ≤ h i) :
    d*(∑ i ∈ s, q i*x i) ≤ ∑ i ∈ s, q i*x i*h i := by
  rw [mul_sum]
  exact sum_le_sum fun i hi => by
    rw [mul_comm d]
    exact mul_le_mul_of_nonneg_left (hsmall i hi) (mul_nonneg (hp i hi) (hx i hi))

theorem stepBarrier (p : ℕ) (x : ℝ) (h : 0 ≤ x) :
    1+(p:ℝ)*(x-1) ≤ x^p := by
  induction p with
  | zero => simp
  | succ p ih =>
    rw [pow_succ, Nat.cast_succ]
    nlinarith only [mul_le_mul_of_nonneg_right ih h,
      mul_nonneg (Nat.cast_nonneg (α := ℝ) p) (sq_nonneg (x-1))]

theorem interpolateCell (p : ℕ) (s q : ℝ) (hs : 0 ≤ s) (hq : 0 ≤ q) (h1 : q ≤ 1) :
    (p:ℝ) * (s*q) ≤ s^p + ((p:ℝ)-1)*q := by
  nlinarith only [mul_le_mul_of_nonneg_right (stepBarrier p s hs) hq,
    mul_le_mul_of_nonneg_left h1 (pow_nonneg hs p)]

theorem interpolateNorm (p : ℕ) (s : Finset ι) (lam q : ι → ℝ)
    (hlam : ∀ i ∈ s, 0 ≤ lam i) (hq : ∀ i ∈ s, 0 ≤ q i)
    (h1 : ∀ i ∈ s, q i ≤ 1) :
    (p:ℝ)*(∑ i ∈ s, lam i*q i) ≤
      (∑ i ∈ s, lam i^p)+((p:ℝ)-1)*(∑ i ∈ s, q i) := by
  rw [mul_sum, mul_sum, ← sum_add_distrib]
  exact sum_le_sum fun i hi => interpolateCell p _ _ (hlam i hi) (hq i hi) (h1 i hi)

theorem clockThreshold (p : ℕ) (u v w : ℝ) (hp : 1 ≤ (p:ℝ))
    (h : (p:ℝ)*w ≤ u+((p:ℝ)-1)*v) (hu : u ≤ 1) (hv : v ≤ 1) :
    w ≤ 1 := by
  apply le_of_mul_le_mul_left _ (show 0 < (p:ℝ) by linarith)
  nlinarith

theorem nextLevel (t x a : ℝ) (ht : 1 ≤ t) :
    (1-1/t)*x+a/t = a+(1-1/t)*(x-a) := by
  have : 0 < t := by linarith
  field_simp
  ring

theorem blockLevel (b x a : ℝ) (n : ℕ) (hb : 0 ≤ b) (s : ℕ → ℝ)
    (start : s 0 ≤ x) (step : ∀ j, s (j+1) ≤ a+b*(s j-a)) :
    s n ≤ a+b^n*(x-a) := by
  induction n with
  | zero => simpa using start
  | succ n ih =>
    apply (step n).trans
    rw [pow_succ]
    nlinarith only [mul_le_mul_of_nonneg_left ih hb]

theorem geometricBound (p : ℝ) (n : ℕ) (hp : 1 ≤ p) :
    (1-1/p)^n ≤ Real.exp (-(n:ℝ)/p) := by
  have hp' : 0 < p := by linarith
  have hz : 0 ≤ 1-1/p := by rw [sub_nonneg, div_le_iff₀ hp']; linarith
  have h : 1-1/p ≤ Real.exp (-1/p) := by
    simpa [neg_div, sub_eq_add_neg, add_comm] using Real.add_one_le_exp (-1/p)
  have hk := pow_le_pow_left₀ hz h n
  rw [← Real.exp_nat_mul] at hk
  rw [show -(n:ℝ)/p = (n:ℝ)*(-1/p) by ring]
  exact hk

theorem stageLevel (a b x y z : ℝ) (h : y ≤ a + b*x)
    (ha : a ≤ z) (hb : b*x ≤ z) : y ≤ 2*z := by
  linarith

theorem initLevel (b k : ℝ) (h : 1 ≤ k) (c : ℝ) (hc : 0 < c)
    (a : ℝ) (ha : a ≤ c*k^3*b) (hb' : b ≤ k) :
    a ≤ c*k^4 := by
  apply ha.trans
  nlinarith only [mul_le_mul_of_nonneg_left hb' (show 0 ≤ c*k^3 by
    have hk : 0 < k := by linarith
    positivity)]

theorem stageLength (k t p l : ℝ) (hk : 0 < k) (ht : 0 < t)
    (hp : p ≤ k/(t^2)+1) (hl : 0 ≤ l) :
    (l*t*p+1)/k ≤ l/t + (l*t+1)/k := by
  have h := mul_le_mul_of_nonneg_left hp (mul_nonneg hl ht.le)
  field_simp at h ⊢
  nlinarith only [h]

theorem flagUnion (h1 h2 h3 j e u t : ℝ)
    (hu : u ≤ h1+h2+h3+j+9*e)
    (hh : t < u-j-9*e)
    (h12 : h1 ≤ t/3 ∧ h2 ≤ t/3) : t/3 < h3 := by
  linarith [h12.left,h12.right]

theorem probabilityUnion (a b c d e f g : ℝ)
    (h : a ≤ b+c+d+e) (hc : c ≤ f) (hd : d ≤ f) (he : e ≤ f)
    (hg : 3*f ≤ g) : a ≤ b+g := by
  linarith

theorem singleSlice (a b c d p t : ℝ) (ha : 0 ≤ a) (hb : b ≤ 1)
    (hc : c ≤ 1) (hd : d ≤ 1)
    (hp : p ≤ a*(b+c+d)) (ht : a ≤ t) : p ≤ 3*t := by
  nlinarith

theorem sphereLoss (u v : ℝ) (h : u^2 + v^2=1) :
    (1-u)^2 + v^2 = 2*(1-u) := by
  nlinarith

theorem stripEnergy (p : Finset ι) (d : ι → ℝ) (a : ℝ)
    (h : 2 ≤ ∑ i ∈ p, d i) (hs : (p.card:ℝ) ≤ a) :
    4 ≤ a * ∑ i ∈ p, d i^2 := by
  have hh := cauchy p d (fun _ => 1) (fun i => d i^2)
    (fun _ _ => zero_le_one) (fun _ _ => sq_nonneg _)
    (fun i _ => by simp)
  simp only [sum_const, nsmul_eq_mul, mul_one] at hh
  nlinarith only [hh,h,mul_le_mul_of_nonneg_right hs
    (sum_nonneg (s := p) (f := fun i => d i^2) fun i _ => sq_nonneg _)]

theorem codeDifference (b s t x y : ℝ) (ht : 0 < t) (hs : 0 < s) (hb : 0 ≤ b)
    (hx : x ≤ b*s/(100*t)) (hy : b*s/(24*t) ≤ y) :
    b*s/(40*t) ≤ y-x := by
  field_simp at hx hy ⊢
  nlinarith

theorem codeCount (n x y c : ℝ)
    (h : n*c ≤ x + y) (hy : y ≤ n*c/2) :
    n*c/2 ≤ x := by
  linarith

theorem codeGate (d e a b : ℝ) (hd : 0 < d)
    (ha : d ≤ a) (hb : a ≤ b) (he : b ≤ a+e) :
    1-e/d ≤ a/b := by
  have h : 0 < b := by linarith
  field_simp
  nlinarith

theorem attenuation (x c s : ℝ) (hc : 0 ≤ c) (hs : 0 < s)
    (hx : 1 ≤ x) : 1/(x+c*s) ≤ 1/x := by
  exact one_div_le_one_div_of_le (by linarith)
    (le_add_of_nonneg_right (mul_nonneg hc hs.le))

theorem harmonic (x u y : ℝ) (h : 0 ≤ x) (hu : 0 < u) (hy : 0 < y) :
    x/(u+y) ≤ x/u := by
  exact div_le_div_of_nonneg_left h hu (by linarith)

theorem gaussianTrace (a b c x : ℝ) (hb : 0 ≤ b)
    (hc : a ≤ c) (h : x ≤ b*a) : x ≤ b*c :=
  h.trans (mul_le_mul_of_nonneg_left hc hb)


/- Partial sums, the triangular Fourier factor, and singular-value integration. -/
theorem clipCount (m n r : ℕ) (hn : n ≤ m) :
    m+1-r-(m-n) = n+1-r := by omega

theorem clipFilter (m n r : ℕ) (hn : n ≤ m) (hr : 1 ≤ r) (x : ℝ) :
    ((m+1-r-(m-n) : ℕ) : ℝ) * x^(r-1) * x^((n-r)+(r-n)) =
      ((n+1-r : ℕ) : ℝ) * x^(n-1) := by
  rw [clipCount m n r hn]
  by_cases h : r ≤ n
  · rw [mul_assoc, ← pow_add, show r-1+(n-r+(r-n))=n-1 by omega]
  · rw [show n+1-r=0 by omega]
    simp

theorem clipRank (d : ℕ) (s : ℕ → ℝ) (x : ℝ)
    (a : ℕ) (ha : ∀ i, x < s i ↔ i < a) :
    ∑ i ∈ range d, (if x < s i then (1:ℝ) else 0) = (min d a : ℕ) := by
  have he : ((range d).filter fun i => x < s i) = range (min d a) := by
    ext i
    simp [ha]
  rw [←sum_filter, he]
  simp

theorem clipLayers (a : ℕ → ℝ) (d : ℕ) (ha : a d = 0) :
    ∑ j ∈ range d, ((j+1:ℕ):ℝ)*(a j-a (j+1)) = ∑ j ∈ range d, a j := by
  suffices h : ∀ n : ℕ, ∑ j ∈ range n, ((j+1:ℕ):ℝ)*(a j-a (j+1)) =
      (∑ j ∈ range n, a j) - (n:ℝ)*a n by
    rw [h, ha, mul_zero, sub_zero]
  intro n
  induction n with
  | zero => simp
  | succ n ih =>
    rw [sum_range_succ, ih, sum_range_succ, Nat.cast_succ]
    ring

theorem summationByParts (a y : ℕ → ℝ) (n : ℕ) :
    ∑ i ∈ range n, a i*y i =
      (∑ i ∈ range n, a i)*y n +
        ∑ i ∈ range n, (∑ j ∈ range (i+1), a j)*(y i-y (i+1)) := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [sum_range_succ, ih, sum_range_succ, sum_range_succ, sum_range_succ]
    ring

theorem prefixMajorant (a b y : ℕ → ℝ) (n : ℕ)
    (hy : 0 ≤ y n) (hmono : ∀ i < n, y (i+1) ≤ y i)
    (h : ∀ j ≤ n, ∑ i ∈ range j, a i ≤ ∑ i ∈ range j, b i) :
    ∑ i ∈ range n, a i*y i ≤ ∑ i ∈ range n, b i*y i := by
  rw [summationByParts, summationByParts b]
  apply add_le_add (mul_le_mul_of_nonneg_right (h n le_rfl) hy)
  exact sum_le_sum fun i hi => mul_le_mul_of_nonneg_right
    (h (i+1) (mem_range.mp hi)) (sub_nonneg.mpr (hmono i (mem_range.mp hi)))

theorem squaredMajorant (a b : ℕ → ℝ) (n : ℕ)
    (ha : 0 ≤ a n) (hmono : ∀ i < n, a (i+1) ≤ a i)
    (h : ∀ j ≤ n, ∑ i ∈ range j, a i ≤ ∑ i ∈ range j, b i) :
    ∑ i ∈ range n, (a i)^2 ≤ ∑ i ∈ range n, (b i)^2 := by
  have hb := prefixMajorant a b a n ha hmono h
  have hx : ∑ i ∈ range n, 2*(b i*a i) ≤ ∑ i ∈ range n, ((a i)^2+(b i)^2) := by
    apply sum_le_sum
    intro i _
    nlinarith only [sq_nonneg (a i-b i)]
  simp only [←mul_sum, sum_add_distrib] at hx
  simp only [sq] at hx ⊢
  linarith

theorem disjointBranches (a b c d : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hc : 0 ≤ c) (hd : 0 ≤ d) (h : a+b=1) (g : c+d=1) :
    Real.sqrt (a*c) + Real.sqrt (b*d) ≤ 1 := by
  rw [Real.sqrt_mul ha, Real.sqrt_mul hb]
  nlinarith [sq_nonneg (Real.sqrt a - Real.sqrt c),
    sq_nonneg (Real.sqrt b - Real.sqrt d), Real.sq_sqrt ha, Real.sq_sqrt hb,
    Real.sq_sqrt hc, Real.sq_sqrt hd]

theorem polarity (x y u v : ℝ) (h : 0 ≤ u) (g : 0 ≤ v) :
    2*(x*y)*Real.sqrt (u*v) ≤ (x^2*u + y^2*v) := by
  rw [Real.sqrt_mul h]
  nlinarith only [sq_nonneg (x*Real.sqrt u-y*Real.sqrt v),
    congrArg (fun z => x^2*z) (Real.sq_sqrt h),
    congrArg (fun z => y^2*z) (Real.sq_sqrt g)]

theorem hitHinge (x d r m : ℝ) (hm : 0 < m) (hd : r-1 ≤ d*m) :
    max 0 (x/m-d) ≤ max 0 (x-r+1)/m := by
  rw [le_div_iff₀ hm, max_mul_of_nonneg _ _ hm.le, zero_mul, sub_mul, div_mul_cancel₀ _ hm.ne']
  exact max_le_max le_rfl (by linarith)

theorem hitProportion (m r d : ℝ) (hr : 0 < r) (hd : 0 < d) (h : d*m ≤ r)
    (hl : 1 ≤ r) : (m-r+1)/r ≤ 1/d := by
  rw [div_le_div_iff₀ hr hd]
  nlinarith

theorem successObstruction (a b c d : ℝ) (hb : b ≤ 1) (hc : c ≤ 1) :
    1-d ≤ (1-a)+(1-b)+(1-c)+max 0 (a-d) := by
  linarith [le_max_right (0:ℝ) (a-d)]


theorem returnThree (x y z : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) (hz : 0 ≤ z) :
    3*(x*y*z) ≤ x^3+y^3+z^3 := by
  have h := mul_nonneg (add_nonneg (add_nonneg hx hy) hz)
    (add_nonneg (add_nonneg (sq_nonneg (x-y)) (sq_nonneg (y-z))) (sq_nonneg (z-x)))
  linarith only [h]

theorem ordinaryHolder (s : Finset ι) (x y z w : ι → ℝ)
    (hx : ∀ i ∈ s, 0 ≤ x i) (hy : ∀ i ∈ s, 0 ≤ y i)
    (hz : ∀ i ∈ s, 0 ≤ z i) (hw : ∀ i ∈ s, 0 ≤ w i)
    (h1 : ∑ i ∈ s, w i*(x i)^3 ≤ 1) (h2 : ∑ i ∈ s, w i*(y i)^3 ≤ 1)
    (h3 : ∑ i ∈ s, w i*(z i)^3 ≤ 1) :
    ∑ i ∈ s, w i*(x i*y i*z i) ≤ 1 := by
  have h : ∑ i ∈ s, 3*(w i*(x i*y i*z i)) ≤
      ∑ i ∈ s, (w i*(x i)^3+w i*(y i)^3+w i*(z i)^3) := by
    apply sum_le_sum
    intro i hi
    have hh := mul_le_mul_of_nonneg_left
      (returnThree _ _ _ (hx i hi) (hy i hi) (hz i hi)) (hw i hi)
    linarith only [hh]
  simp only [←mul_sum, sum_add_distrib] at h
  linarith only [h, h1, h2, h3]

theorem originalMargins (p w a b : ℝ) :
    p^3*w^2*(p/(a*b)) = (p*w)^2*(p/a)*(p/b) := by
  simp only [div_eq_mul_inv, mul_inv_rev]
  ring

theorem differentTimes (r l n : ℕ) (h : l ≤ n) (h1 : 1 ≤ l) (x : ℝ) :
    x^(l-1)*x^(n-l)*x^r = x^(n-1)*x^r := by
  rw [← pow_add x (l-1), show l-1+(n-l)=n-1 by omega]

theorem clockReciprocal (b p r : ℝ) (h : r=b*p) (hb : 0 < b) :
    b/r = 1/p := by
  rw [h, ← div_div]
  simp [hb.ne']

#print axioms returnThree
#print axioms ordinaryHolder
#print axioms originalMargins
#print axioms differentTimes
#print axioms clockReciprocal
#print axioms traceRotate
#print axioms commutatorLoss
#print axioms clipCount
#print axioms clipFilter
#print axioms clipRank
#print axioms clipLayers
#print axioms summationByParts
#print axioms prefixMajorant
#print axioms squaredMajorant
#print axioms disjointBranches
#print axioms polarity
#print axioms hitHinge
#print axioms hitProportion
#print axioms successObstruction
#print axioms jointGram
#print axioms compression
#print axioms defect
#print axioms takeDefect
#print axioms inverseOrder
#print axioms shorterRoot
#print axioms twoStep
#print axioms traceTurn
#print axioms diagonalFlip
#print axioms clockOrder
#print axioms clockSum
#print axioms shortDecompose
#print axioms ratioGauge
#print axioms balanceHit
#print axioms firstHit
#print axioms clockCoeff
#print axioms clockTail
#print axioms clockMarks
#print axioms cauchy
#print axioms clockSchurRow
#print axioms clockSchurSum
#print axioms averageNorm
#print axioms rootTail
#print axioms momentFlag
#print axioms stepBarrier
#print axioms interpolateCell
#print axioms interpolateNorm
#print axioms clockThreshold
#print axioms nextLevel
#print axioms blockLevel
#print axioms geometricBound
#print axioms stageLevel
#print axioms initLevel
#print axioms stageLength
#print axioms flagUnion
#print axioms probabilityUnion
#print axioms singleSlice
#print axioms sphereLoss
#print axioms stripEnergy
#print axioms codeDifference
#print axioms codeCount
#print axioms codeGate
#print axioms attenuation
#print axioms harmonic
#print axioms gaussianTrace
end Turn220
