import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Data.Real.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.FieldSimp

/- Finite real Gram laws and scalar tests. The Wilson factorization, spectral
   limits, group constructions and integral versions are proved in the note. -/
noncomputable section
namespace Chroma264
open Finset
open scoped Classical

variable {ι α ζ : Type*}

section Moments
variable [Fintype ι] [Fintype α]

def dot (x y : ι → ℝ) : ℝ := ∑ i, x i * y i
def outer (x : ι → ℝ) (ij : ι × ι) : ℝ := x ij.1 * x ij.2
def mean (p : α → ℝ) (x : α → ι → ℝ) (i : ι) : ℝ := ∑ a, p a * x a i
def first (p : α → ℝ) (x : α → ι → ℝ) : ℝ :=
  ∑ a, p a * ∑ b, p b * dot (x a) (x b)
def second (p : α → ℝ) (x : α → ι → ℝ) : ℝ :=
  ∑ a, p a * ∑ b, p b * dot (x a) (x b) ^ 2

theorem dotSwap (x y : ι → ℝ) : dot x y = dot y x :=
  sum_congr rfl fun _ _ => mul_comm _ _

theorem dotNN (x : ι → ℝ) : 0 ≤ dot x x :=
  sum_nonneg fun _ _ => mul_self_nonneg _

theorem dotCS (x y : ι → ℝ) : dot x y ^ 2 ≤ dot x x * dot y y := by
  simpa only [dot, sq] using sum_mul_sq_le_sq_mul_sq univ x y

theorem outerDot (x y : ι → ℝ) :
    dot (outer x) (outer y) = dot x y ^ 2 := by
  unfold dot outer
  rw [Fintype.sum_prod_type, sq, sum_mul]
  apply sum_congr rfl
  intro i _
  rw [mul_sum]
  apply sum_congr rfl
  intro j _
  ring

theorem meanDot (p : α → ℝ) (x : α → ι → ℝ) (v : ι → ℝ) :
    dot (mean p x) v = ∑ a, p a * dot (x a) v := by
  unfold dot mean
  simp_rw [sum_mul, mul_sum]
  rw [sum_comm]
  apply sum_congr rfl
  intro a _
  apply sum_congr rfl
  intro i _
  ring

theorem firstMoment (p : α → ℝ) (x : α → ι → ℝ) :
    dot (mean p x) (mean p x) = first p x := by
  rw [meanDot]
  unfold first
  apply sum_congr rfl
  intro a _
  rw [dotSwap, meanDot]
  congr 1
  apply sum_congr rfl
  intro b _
  rw [dotSwap]

theorem secondMoment (p : α → ℝ) (x : α → ι → ℝ) :
    dot (mean p (outer ∘ x)) (mean p (outer ∘ x)) = second p x := by
  rw [firstMoment]
  simp only [first, second, Function.comp_apply, outerDot]

theorem weightedSquare (p f : α → ℝ) (hp : ∀ a, 0 ≤ p a) (h1 : ∑ a, p a = 1) :
    (∑ a, p a * f a)^2 ≤ ∑ a, p a * (f a)^2 := by
  have h := sum_sq_le_sum_mul_sum_of_sq_le_mul (R := ℝ) univ
      (f := p) (g := fun a => p a * (f a)^2) (r := fun a => p a * f a)
      (fun a _ => hp a) (fun a _ => mul_nonneg (hp a) (sq_nonneg _))
      (fun _ _ => le_of_eq (by ring))
  rwa [h1, one_mul] at h

theorem covariance (p : α → ℝ) (x : α → ι → ℝ)
    (hp : ∀ a, 0 ≤ p a) (h1 : ∑ a, p a = 1) :
    first p x ^ 2 ≤ dot (mean p (outer ∘ x)) (outer (mean p x)) := by
  have h := weightedSquare p (fun a => dot (x a) (mean p x)) hp h1
  rw [← meanDot, firstMoment] at h
  rw [meanDot]
  simpa only [Function.comp_apply, outerDot] using h

theorem deviation (N B : ι → ℝ) (hB : dot B B = 1) (hNB : dot N B = 1) :
    dot (N - B) (N - B) = dot N N - 1 := by
  have h : dot (N-B) (N-B) = dot N N - 2 * dot N B + dot B B := by
    unfold dot
    rw [mul_sum, ← sum_sub_distrib, ← sum_add_distrib]
    apply sum_congr rfl
    intro i _
    simp only [Pi.sub_apply]
    ring
  rw [h, hNB, hB]
  ring

theorem dotSub (N B V : ι → ℝ) : dot (N-B) V = dot N V - dot B V := by
  simp only [dot, Pi.sub_apply, sub_mul, sum_sub_distrib]

theorem scalarSquare {r b c v : ℝ} (hr : 0 ≤ r) (hv : 0 ≤ v)
    (h₁ : r^2 - b*r ≤ c) (h₂ : c^2 ≤ v*r^2) (hb : 0 ≤ b) :
    max (r - b) 0 ^ 2 ≤ v := by
  by_cases hrb : r ≤ b
  · rw [max_eq_right (sub_nonpos.mpr hrb), zero_pow (by decide : 2 ≠ 0)]
    exact hv
  have hbr := lt_of_not_ge hrb
  have hpos : 0 < r := lt_of_le_of_lt hb hbr
  rw [max_eq_left (sub_nonneg.mpr hbr.le)]
  apply le_of_mul_le_mul_right _ (pow_pos hpos 2)
  rw [← mul_pow]
  have hle : (r-b)*r ≤ c := by linarith
  exact (pow_le_pow_left₀ (mul_nonneg (sub_nonneg.mpr hbr.le) hr) hle 2).trans h₂

theorem localMoment (p : α → ℝ) (x : α → ι → ℝ) (B : ι × ι → ℝ) (b : ℝ)
    (hp : ∀ a, 0 ≤ p a) (h1 : ∑ a, p a = 1) (hb : 0 ≤ b)
    (hn : dot B B = 1) (ht : ∀ a, dot (outer (x a)) B = 1)
    (hop : ∀ v : ι → ℝ, dot B (outer v) ≤ b * dot v v) :
    max (first p x - b) 0 ^ 2 ≤ second p x - 1 := by
  let N := mean p (outer ∘ x)
  let m := mean p x
  have hNB : dot N B = 1 := by
    unfold N
    rw [meanDot]
    simpa only [Function.comp_apply, ht, mul_one] using h1
  have hd : dot (N - B) (N - B) = second p x - 1 := by
    rw [deviation N B hn hNB, secondMoment]
  have hr : 0 ≤ first p x := (firstMoment p x) ▸ dotNN (mean p x)
  rw [← hd]
  apply scalarSquare (c := dot (N - B) (outer m)) hr (dotNN _) _ _ hb
  · rw [dotSub]
    exact sub_le_sub (covariance p x hp h1) (by rw [← firstMoment]; exact hop m)
  · have h := dotCS (N - B) (outer m)
    rw [outerDot, firstMoment] at h
    exact h

end Moments

section Mixtures
variable [Fintype ζ]

theorem mixGap (w r b t : ζ → ℝ) (hw : ∀ z, 0 ≤ w z)
    (h : ∀ z, max (r z - b z) 0 ^ 2 ≤ t z - 1) :
    max ((∑ z, w z * r z) - ∑ z, w z * b z) 0 ^ 2 ≤
      (∑ z, w z) * ((∑ z, w z * t z) - ∑ z, w z) := by
  let d := fun z => max (r z - b z) 0
  have hy (z : ζ) : 0 ≤ t z - 1 := (sq_nonneg _).trans (h z)
  have hx : max ((∑ z, w z * r z) - ∑ z, w z * b z) 0 ≤ ∑ z, w z * d z := by
    apply max_le
    · rw [← sum_sub_distrib]
      apply sum_le_sum
      intro z _
      rw [← mul_sub]
      exact mul_le_mul_of_nonneg_left (le_max_left _ _) (hw z)
    · exact sum_nonneg fun z _ => mul_nonneg (hw z) (le_max_right _ _)
  have hy' := sum_sq_le_sum_mul_sum_of_sq_le_mul (R := ℝ) univ
    (f := w) (g := fun z => w z * (t z - 1)) (r := fun z => w z * d z)
    (fun z _ => hw z) (fun z _ => mul_nonneg (hw z) (hy z)) (by
      intro z _
      rw [mul_pow, ← mul_assoc, ← sq]
      exact mul_le_mul_of_nonneg_left (h z) (sq_nonneg _))
  apply (pow_le_pow_left₀ (le_max_right _ _) hx 2).trans
  simpa only [mul_sub, mul_one, sum_sub_distrib] using hy'

theorem gramLeak [Fintype ι] [Fintype α] (w : ζ → ℝ) (p : ζ → α → ℝ)
    (x : ζ → α → ι → ℝ) (B : ζ → ι × ι → ℝ) (b : ζ → ℝ)
    (hw : ∀ z, 0 ≤ w z) (hp : ∀ z a, 0 ≤ p z a) (h1 : ∀ z, ∑ a, p z a = 1)
    (hb : ∀ z, 0 ≤ b z) (hn : ∀ z, dot (B z) (B z) = 1)
    (ht : ∀ z a, dot (outer (x z a)) (B z) = 1)
    (hop : ∀ z (v : ι → ℝ), dot (B z) (outer v) ≤ b z * dot v v) :
    max ((∑ z, w z * first (p z) (x z)) - ∑ z, w z * b z) 0 ^ 2 ≤
      (∑ z, w z) * ((∑ z, w z * second (p z) (x z)) - ∑ z, w z) :=
  mixGap w (fun z => first (p z) (x z)) b (fun z => second (p z) (x z)) hw
    fun z => localMoment (p z) (x z) (B z) (b z) (hp z) (h1 z) (hb z)
      (hn z) (ht z) (hop z)

theorem amplitudeBound {W c g A : ℝ} (hw : 0 < W)
    (h : max (c - g) 0 ^ 2 ≤ W * (A - W)) :
    2 * (c - g) ≤ A := by
  have ht : c - g ≤ max (c - g) 0 := le_max_left _ _
  apply le_of_mul_le_mul_right _ hw
  nlinarith [mul_le_mul_of_nonneg_right ht hw.le, sq_nonneg (max (c-g) 0 - W)]

theorem pairedDrift (G H : ζ → ℝ)
    (hg : dot G G = 1) (hh : dot H G = 1) :
    dot (H-G) (H-G) = dot H H - 1 :=
  deviation H G hg hh

theorem energySum {A x y : ℝ} (hx : 0 ≤ x) (hy : 0 ≤ y)
    (ha : A ≤ x^2 + y^2 + 2*x*y) (hA : 2 ≤ A) (hx' : x ≤ 1) :
    2 ≤ (1 + y)^2 := by
  nlinarith [mul_le_mul_of_nonneg_left hx' hy]

theorem outsidePair {a b c : ℝ} (h : 2 ≤ a+b+c) (h₁ : a+b ≤ 1) : 1 ≤ c :=
  by linarith

end Mixtures

section Character
variable {d δ t w A e c g : ℝ}

theorem largeBranch (ht : 1 ≤ t) (h : 1 ≤ δ * (t+1)) :
    t ≤ 1 + δ*(t^2-1) := by
  nlinarith [mul_nonneg (sub_nonneg.mpr ht) (sub_nonneg.mpr h)]

theorem zeroBranch (h : δ ≤ 1) : 0 ≤ 1 + δ*((0:ℝ)^2-1) := by linarith

theorem oneBranch (h : t^2 = 1) : 1 + δ*(t^2-1) = 1 := by rw [h]; ring

theorem quadraticMoment (hd : 1 < d) :
    (d-2)/(d-1) + (3*d^2 - 2*d)/(d*(d-1)) = 4 := by
  have hd₀ : d ≠ 0 := by linarith
  have hd₁ : d-1 ≠ 0 := by linarith
  field_simp
  ring

theorem secondIdentity (h : t^2 = 1) (h' : δ^2 * d = 1) :
    t^2 + 3*δ^2 = 1 + 3/d := by
  have hd : d ≠ 0 := by intro hz; rw [hz, mul_zero] at h'; norm_num at h'
  rw [h]
  field_simp
  nlinarith

theorem finiteObstruction (hd : 64 ≤ d) (hδ : 0 ≤ δ) (hδ' : δ ≤ 1/8) :
    (1 + 3*δ)^2 - 1 < max (1 - 1/d^2) 0 ^ 2 := by
  have hsq : (64:ℝ)^2 ≤ d^2 := pow_le_pow_left₀ (by norm_num) hd 2
  have ht : (1:ℝ)/d^2 ≤ 1/(64:ℝ)^2 :=
    one_div_le_one_div_of_le (by norm_num) hsq
  have hl : (1 - 1/(64:ℝ)^2)^2 ≤ max (1 - 1/d^2) 0 ^ 2 :=
    pow_le_pow_left₀ (by norm_num) (le_max_of_le_left (by linarith)) 2
  have hu := pow_le_pow_left₀ (show 0 ≤ 1+3*δ by linarith)
    (show 1+3*δ ≤ 1+3*((1:ℝ)/8) by linarith) 2
  linarith

theorem stableGap (hd : 0 < d) (hw : w ≤ 1+e)
    (hc : 1-e ≤ c) (ha : A ≤ 1+4*e) (h : 2*(c-w/d^2) ≤ A) :
    (d^2-2)/(6*d^2+2) ≤ e := by
  rw [div_le_iff₀ (by positivity : 0 < 6*d^2+2)]
  have ht : 2*c ≤ A + 2*(w/d^2) := by linarith
  have hu : (2*c-A)*d^2 ≤ 2*w := by
    apply (le_div_iff₀ (by positivity : 0 < d^2)).mp
    rw [mul_div_assoc]
    linarith
  nlinarith [mul_le_mul_of_nonneg_right hc (sq_nonneg d),
    mul_le_mul_of_nonneg_right ha (sq_nonneg d)]

theorem orthogonalGap {x : ℝ} (h : 2*(1-g) ≤ A) (ha : A ≤ (1+x)^2) :
    2*(1-g) ≤ (1+x)^2 := h.trans ha

theorem orbitCount {m : ℝ} (hm : 0 < m) :
    (m^2 + 2*m*(m-1))/m = 3*m-2 := by
  field_simp
  ring

theorem orbitTail {m u v M : ℝ} (hm : 0 < m) (hM : 0 ≤ M)
    (hm' : w ≤ M/m^2) (hu : 0 ≤ u) (hv : v^2 ≤ w*u) (hu' : u ≤ 3*m-2) :
    v^2 ≤ 3*M/m := by
  have h₀ := mul_le_mul_of_nonneg_right hm' hu
  have h₁ := mul_le_mul_of_nonneg_left (show u ≤ 3*m by linarith)
    (div_nonneg hM (sq_nonneg m))
  refine hv.trans (h₀.trans (h₁.trans_eq ?_))
  field_simp

end Character

section FourArms
variable [Fintype ι]

def UnitBudget (f : ι → ℝ) : Prop := (∀ i, 0 ≤ f i) ∧ (∑ i, f i) ≤ 1

theorem pairBudget (a b : ι → ℝ) (ha : UnitBudget a) (hb : UnitBudget b) :
    UnitBudget (fun i => Real.sqrt (a i * b i)) := by
  refine ⟨fun _ => Real.sqrt_nonneg _, ?_⟩
  have hp := sum_sq_le_sum_mul_sum_of_sq_le_mul univ (r := fun i => Real.sqrt (a i*b i))
    (f := a) (g := b) (fun i _ => ha.1 i) (fun i _ => hb.1 i)
    (fun i _ => (Real.sq_sqrt (mul_nonneg (ha.1 i) (hb.1 i))).le)
  have hq : (∑ i, a i) * (∑ i, b i) ≤ 1*1 :=
    mul_le_mul ha.2 hb.2 (sum_nonneg fun i _ => hb.1 i) zero_le_one
  nlinarith

theorem fourArmBudget (a b c d r : ι → ℝ) {C : ℝ} (hc : 0 ≤ C)
    (ha : UnitBudget a) (hb : UnitBudget b) (hc' : UnitBudget c) (hd : UnitBudget d)
    (hr : ∀ i, (r i)^4 ≤ C^4 * (a i*b i) * (c i*d i)) :
    (∑ i, r i) ≤ C := by
  let x := fun i => Real.sqrt (a i*b i)
  let y := fun i => Real.sqrt (c i*d i)
  have hx : UnitBudget x := pairBudget a b ha hb
  have hy : UnitBudget y := pairBudget c d hc' hd
  let z := fun i => Real.sqrt (x i*y i)
  have hz : UnitBudget z := pairBudget x y hx hy
  apply le_trans _ (show C * (∑ i, z i) ≤ C from mul_le_of_le_one_right hc hz.2)
  rw [mul_sum]
  apply sum_le_sum
  intro i _
  have hzi : z i ^ 4 = (a i * b i) * (c i * d i) := by
    rw [show z i ^ 4 = (z i ^ 2)^2 by ring]
    unfold z
    rw [Real.sq_sqrt (mul_nonneg (hx.1 i) (hy.1 i)), mul_pow]
    unfold x y
    rw [Real.sq_sqrt (mul_nonneg (ha.1 i) (hb.1 i)),
      Real.sq_sqrt (mul_nonneg (hc'.1 i) (hd.1 i))]
  have h4 : r i ^ 4 ≤ (C * z i)^4 := by
    rw [mul_pow, hzi, ← mul_assoc]
    exact hr i
  by_contra! hi
  exact (pow_lt_pow_left₀ hi (mul_nonneg hc (hz.1 i)) (by decide : 4 ≠ 0)).not_ge h4

theorem armLeak (r : ι → ℝ) {u C : ℝ} (hu : 0 ≤ u)
    (hr : ∀ i, 0 ≤ r i) (hb : ∀ i, r i ≤ u) (hC : ∑ i, r i ≤ C) :
    (∑ i, (r i)^2) ≤ u*C := by
  apply le_trans _ (mul_le_mul_of_nonneg_left hC hu)
  rw [mul_sum]
  apply sum_le_sum
  intro i _
  rw [sq]
  exact mul_le_mul_of_nonneg_right (hb i) (hr i)

theorem singerDecay {W c g A e : ℝ} (hw' : W ≤ 1)
    (hx : 0 ≤ A-W) (hA : A-W ≤ 2*e + e^2)
    (h : max (c-g) 0 ^ 2 ≤ W * (A-W)) :
    max (c-g) 0 ^ 2 ≤ 2*e + e^2 := by
  have ht := mul_le_mul hw' hA hx (by norm_num)
  simpa using h.trans ht

end FourArms


section Transpose
variable [Fintype ι] [Fintype α]

/- Contraction of a rank-one projector with its partial transpose,
   before normalizing the vector and without matrix-library conventions. -/
theorem crossedIndices (M : α → ι → ℝ) :
    (∑ a, ∑ b, ∑ i, ∑ j, (M a i*M b j)*(M a j*M b i)) =
      ∑ a, ∑ b, (dot (M a) (M b))^2 := by
  apply sum_congr rfl
  intro a _
  apply sum_congr rfl
  intro b _
  unfold dot
  rw [sq, sum_mul]
  apply sum_congr rfl
  intro i _
  rw [mul_sum]
  apply sum_congr rfl
  intro j _
  ring

theorem transposeBound (M : α → ι → ℝ) {e : ℝ}
    (h : ∀ x : ι → ℝ, ∑ b, (dot x (M b))^2 ≤ e * dot x x) :
    (∑ a, ∑ b, ∑ i, ∑ j, (M a i*M b j)*(M a j*M b i)) ≤
        e * ∑ a, dot (M a) (M a) := by
  rw [crossedIndices, mul_sum]
  exact sum_le_sum fun a _ => h (M a)

theorem halfSum (P Q : ι → ℝ) (hp : dot P P = 1) (hq : dot Q Q = 1) :
    dot (fun i => (P i+Q i)/2) (fun i => (P i+Q i)/2) =
      (1+dot P Q)/2 := by
  have h : dot (fun i => (P i+Q i)/2) (fun i => (P i+Q i)/2) =
       (dot P P + 2*dot P Q + dot Q Q)/4 := by
    unfold dot
    rw [mul_sum, ← sum_add_distrib, ← sum_add_distrib, div_eq_mul_inv, sum_mul]
    apply sum_congr rfl
    intro i _
    ring
  rw [h, hp, hq]
  ring

theorem diagonalBudget (M : α → ι → ℝ) {e : ℝ}
    (h : ∀ a, dot (M a) (M a) ≤ e) :
    (∑ a, (dot (M a) (M a))^2) ≤ e * ∑ a, dot (M a) (M a) := by
  rw [mul_sum]
  apply sum_le_sum
  intro a _
  rw [sq]
  exact mul_le_mul_of_nonneg_right (h a) (dotNN _)

end Transpose

section RealBounds
variable {s b e t r W J L D q c R g A : ℝ}

theorem localTangent (hs : 0 ≤ s) (hb : 0 ≤ b) (ht : 1 ≤ t)
    (he : s*(t^2-1) = e) (h : s ≤ b+t*r) :
    s ≤ b + e/2 + r := by
  have h₁ : 0 ≤ s*((t-1)^2*(t+2)) :=
    mul_nonneg hs (mul_nonneg (sq_nonneg _) (by linarith))
  have h₂ := mul_nonneg hb (sub_nonneg.mpr ht)
  have h₃ := congrArg (fun u : ℝ => u*t) he
  apply le_of_mul_le_mul_left _ (show 0 < t by linarith)
  linarith

theorem realLeakage (hw : 0 ≤ W) (hw' : W ≤ 1) (hl : 0 ≤ L) (hr : L ≤ R-1)
    (hj : J^2 ≤ (1-W)*(R-1-L)) (hq : q^2 ≤ 2*W*L)
    (hc : 0 ≤ c) (h : c ≤ J+q) :
    c^2 ≤ (1+W)*(R-1) := by
  have ht : (J*q)^2 ≤ ((1-W)*L)*(2*W*(R-1-L)) := by
    rw [mul_pow]
    refine (mul_le_mul hj hq (sq_nonneg _) (mul_nonneg (sub_nonneg.mpr hw')
      (sub_nonneg.mpr hr))).trans_eq ?_
    ring
  have hi := two_mul_le_add_of_sq_le_mul (mul_nonneg (sub_nonneg.mpr hw') hl)
    (mul_nonneg (show 0 ≤ 2*W by linarith) (sub_nonneg.mpr hr)) ht
  have hc₂ := pow_le_pow_left₀ hc h 2
  linarith

theorem realThree (hw : W ≤ 1) (hr : 1 ≤ R) (h : 4 ≤ (1+W)*(R-1)) : 3 ≤ R := by
  linarith [mul_le_mul_of_nonneg_right hw (sub_nonneg.mpr hr)]

theorem heatLeakage (h : 2 ≤ J+Real.sqrt 2*q) (hj : J ≤ q) :
    12-8*Real.sqrt 2 ≤ q^2 := by
  have ht := Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 2)
  have hq : 2*(Real.sqrt 2 - 1) ≤ q := by
    apply le_of_mul_le_mul_left _ (show 0 < 1+Real.sqrt 2 by positivity)
    nlinarith
  have h0 := Real.sqrt_nonneg 2
  have h1 : 0 ≤ 2*(Real.sqrt 2-1) := by nlinarith
  nlinarith [pow_le_pow_left₀ h1 hq 2]

theorem sharpProjection (hj : J = 0) (hw : W = 1) (h : 2 ≤ J+q)
    (hq : q^2 ≤ 2*W*L) : 2 ≤ L := by
  rw [hw] at hq
  nlinarith

theorem offDiagonalSaturation (hb : b ≤ 2) (h : 1 ≤ b / 2) : b = 2 := by
  linarith

theorem negativePart (hp : 0 ≤ A) (hk : 0 ≤ t)
    (h : D = A + L + 2*t) : L ≤ D := by linarith

end RealBounds

section FourierBounds
variable {x y z u b v d t a : ℝ}

theorem centeredMode (h : x = 1-y*u) :
    x-(1-u) = -(y-1)*u := by rw [h]; ring

theorem radicalGap (hd : (3:ℝ)/16 ≤ x-y)
    (h : ((v-x)^2 + (v-y)^2)/192 ≤ z) : (3:ℝ)/32768 ≤ z := by
  have ht := pow_le_pow_left₀ (by norm_num : (0:ℝ) ≤ 3/16) hd 2
  nlinarith [sq_nonneg (2*v-x-y)]

theorem residualFrequency (hd : 0 < d)
    (hp : (d/8)^2*b^2 ≤ (1/2)^2) : 2/d*b ≤ 8/d^2 := by
  have h : d*b ≤ 4 := by nlinarith
  apply le_of_mul_le_mul_left _ (pow_pos hd 2)
  field_simp
  nlinarith

theorem residualOrbit (hd : 1 < d) (hn : x ≤ d*(d-1)) :
    d/(d-1)*x*(8/d^2)^2 ≤ 64/d^2 := by
  have h0 : 0 < d := by linarith
  have h1 : 0 < d-1 := by linarith
  have ht := mul_le_mul_of_nonneg_left hn (show 0 ≤ d/(d-1) by positivity)
  refine (mul_le_mul_of_nonneg_right ht (sq_nonneg (8/d^2))).trans_eq ?_
  field_simp
  ring

theorem lostMass (hx : 0 < x) (h : x^2 ≤ x*a) : x ≤ a := by
  rw [sq] at h
  exact le_of_mul_le_mul_left h hx

theorem samePolyn {F : Type*} [Field F] {a b x y : F}
    (h₁ : x+y = a+b) (h₂ : x*y = a*b) : x = a ∨ x = b := by
  have h : (x-a)*(x-b) = 0 := by
    calc
      _ = x*(x-(a+b)) + a*b := by ring
      _ = 0 := by rw [← h₁, ← h₂]; ring
  simpa only [sub_eq_zero] using mul_eq_zero.mp h

end FourierBounds

section TwelvePoints
variable {y c d t r h : ℝ}

theorem polynomialPositive (hy : 0 ≤ y) (hy' : y ≤ 1) :
    1 ≤ y^3-8*y^2+3*y+6 := by
  have h₁ := mul_nonneg hy (sub_nonneg.mpr hy')
  have h₂ := pow_nonneg hy 3
  linarith

theorem polynomialSquare (y : ℝ) :
    (y^3-8*y^2+3*y+6)^2 =
      36+36*y-87*y^2-36*y^3+70*y^4-16*y^5+y^6 := by ring

theorem signedSixth (z e₂ e₄ e₆ : ℝ)
    (h₂ : z^2 = d+2*e₂)
    (h₄ : z^4 = 3*d^2-2*d+(12*d-16)*e₂+24*e₄)
    (h₆ : z^6 = 15*d^3-30*d^2+16*d+(90*d^2-300*d+272)*e₂+
      (360*d-960)*e₄+720*e₆) :
    z^6-8*d*z^4+3*d^2*z^2+6*d^3 =
      -14*d^2+16*d+(-172*d+272)*e₂+(168*d-960)*e₄+720*e₆ := by
  rw [h₆, h₄, h₂]
  ring

theorem witnessNorm :
    (36:ℝ)+36-87*3-36*15+70*105-16*945+10395 = 1896 := by norm_num

theorem witnessLeak (hh : 1/30 ≤ h^2) (hcs : h^2 ≤ 1896*r) :
    1/56880 ≤ r := by linarith

theorem basisTest (hw' : d ≤ 1) (h : max (c-d*t) 0 ^ 2 ≤ d*r)
    (ht : 0 ≤ t) (hr : 0 ≤ r) :
    c ≤ t + Real.sqrt r := by
  have hm := Real.sqrt_nonneg r
  have hn := Real.sq_sqrt hr
  have h₁ := mul_le_of_le_one_left hr hw'
  have h₂ := mul_le_of_le_one_left ht hw'
  have h₃ : max (c-d*t) 0 ≤ Real.sqrt r := by nlinarith
  linarith [le_max_left (c-d*t) 0]

end TwelvePoints

section TenPoints

theorem signedFourth (z d e₂ e₄ : ℝ)
    (h₂ : z^2 = d+2*e₂)
    (h₄ : z^4 = 3*d^2-2*d+(12*d-16)*e₂+24*e₄) :
    z^4-6*d*z^2+3*d^2 = -2*d-16*e₂+24*e₄ := by
  rw [h₄, h₂]
  ring

theorem tenPointSquare (y : ℝ) :
    (y^2-6*y+3)^2 = y^4-12*y^3+42*y^2-36*y+9 := by ring

/- Interpolate the positive part at the two roots of q. Multiplying by
   12(1+y) avoids division, including at either root. -/
theorem secantBound {y : ℝ} (hy : 0 ≤ y) :
    (y^2-6*y+3)^2 ≤
      12*(1+y)*(y^2-6*y+3)*(max (1-y) 0 - (1/2-(3-Real.sqrt 6)*y/6)) := by
  let a := 3-Real.sqrt 6
  let b := 3+Real.sqrt 6
  have hs := Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 6)
  have hn := Real.sqrt_nonneg 6
  have ha : 1/2 < a := by unfold a; nlinarith
  have ha' : a < 1 := by unfold a; nlinarith
  have hb : 1 < b := by unfold b; linarith
  have hab : a*b = 3 := by unfold a b; nlinarith
  have hsum : a+b = 6 := by unfold a b; ring
  have hys : (a+b)*y = 6*y := by rw [hsum]
  have hq : y^2-6*y+3 = (y-a)*(y-b) := by linarith
  rw [hq]
  by_cases h : y ≤ 1
  · rw [max_eq_left (sub_nonneg.mpr h)]
    have he : 1-y-(1/2-a*y/6) = b*(a-y)/6 := by linarith
    rw [he]
    have hp : 0 ≤ (y-a)^2*(b-y)*(b+(2*b+1)*y) := by
      have h₁ : 0 ≤ b-y := by linarith
      have h₂ : 0 ≤ b := by linarith
      positivity
    linarith
  · rw [max_eq_right (sub_nonpos.mpr (le_of_not_ge h))]
    have he : 0-(1/2-a*y/6) = a*(y-b)/6 := by linarith
    rw [he]
    have hp : 0 ≤ (y-b)^2*(y-a)*(3*a+(2*a-1)*y) := by
      have h₁ : 0 ≤ y-a := by linarith
      have h₂ : 0 ≤ 2*a-1 := by linarith
      have h₃ : 0 ≤ a := by linarith
      positivity
    linarith

theorem tenPointMinorant {y : ℝ} (hy : 0 ≤ y) :
    (19-y)*(y^2-6*y+3)^2 ≤
      1200*(y^2-6*y+3)*(max (1-y) 0 - (1/2-(3-Real.sqrt 6)*y/6)) := by
  apply le_of_mul_le_mul_left _ (show 0 < 1+y by linarith)
  linarith [secantBound hy, mul_nonneg (sq_nonneg (y-9)) (sq_nonneg (y^2-6*y+3))]

theorem tenPointMoments :
    ((3:ℝ)-6+3 = 0) ∧ ((15:ℝ)-6*3+3 = 0) ∧
    ((105:ℝ)-12*15+42*3-36+9 = 24) ∧
    ((945:ℝ)-12*105+42*15-36*3+9 = 216) := by norm_num

theorem tenPointLeak {h r : ℝ} (hp : 19*24-216 ≤ 1200*h)
    (hcs : h^2 ≤ 24*r) : 1/600 ≤ r := by
  have h₁ : 1/5 ≤ h := by linarith
  linarith [pow_le_pow_left₀ (by norm_num : (0:ℝ) ≤ 1/5) h₁ 2]

end TenPoints

section AdjacentLayers

theorem endpointCancellation {G : Type*} [AddCommGroup G] (u v z w : G) :
    (v-u+z) - (v-u+w) = z-w := add_sub_add_left_eq_sub _ _ _

theorem labelSubstitution {F : Type*} [Field F] (a x c r s t : F) :
    a*(r*t+s)^2+x*(r*t+s)+c =
      (a*r^2)*t^2 + (r*(2*a*s+x))*t + (a*s^2+x*s+c) := by ring

theorem completedSquare {F : Type*} [Field F] (a x c r s : F) :
    4*(a*r^2)*(a*s^2+x*s+c) - (r*(2*a*s+x))^2 =
      r^2*(4*a*c-x^2) := by ring

end AdjacentLayers


#print axioms dotSwap
#print axioms dotNN
#print axioms dotCS
#print axioms outerDot
#print axioms meanDot
#print axioms firstMoment
#print axioms secondMoment
#print axioms weightedSquare
#print axioms covariance
#print axioms deviation
#print axioms dotSub
#print axioms scalarSquare
#print axioms localMoment
#print axioms mixGap
#print axioms gramLeak
#print axioms amplitudeBound
#print axioms pairedDrift
#print axioms energySum
#print axioms outsidePair
#print axioms largeBranch
#print axioms zeroBranch
#print axioms oneBranch
#print axioms quadraticMoment
#print axioms secondIdentity
#print axioms finiteObstruction
#print axioms stableGap
#print axioms orthogonalGap
#print axioms orbitCount
#print axioms orbitTail
#print axioms pairBudget
#print axioms fourArmBudget
#print axioms armLeak
#print axioms singerDecay
#print axioms crossedIndices
#print axioms transposeBound
#print axioms halfSum
#print axioms diagonalBudget
#print axioms localTangent
#print axioms realLeakage
#print axioms realThree
#print axioms heatLeakage
#print axioms sharpProjection
#print axioms offDiagonalSaturation
#print axioms negativePart
#print axioms centeredMode
#print axioms radicalGap
#print axioms residualFrequency
#print axioms residualOrbit
#print axioms lostMass
#print axioms samePolyn
#print axioms polynomialPositive
#print axioms polynomialSquare
#print axioms signedSixth
#print axioms witnessNorm
#print axioms witnessLeak
#print axioms basisTest
#print axioms signedFourth
#print axioms tenPointSquare
#print axioms secantBound
#print axioms tenPointMinorant
#print axioms tenPointMoments
#print axioms tenPointLeak
#print axioms endpointCancellation
#print axioms labelSubstitution
#print axioms completedSquare

end Chroma264
