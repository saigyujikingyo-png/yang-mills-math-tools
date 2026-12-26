import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/- DT finite identities. All densities and constants here are real numbers. -/
noncomputable section
namespace Ribbon207
open Finset
variable {ι : Type*}

section Closure

theorem prodBound (s : Finset ι) (f g : ι → ℝ)
    (hf : ∀ i ∈ s, 0 ≤ f i) (hle : ∀ i ∈ s, f i ≤ g i) :
    (∏ i ∈ s, f i) ≤ ∏ i ∈ s, g i :=
  prod_le_prod hf hle

theorem splice (s : Finset ι) (f x y : ι → ℝ) :
    (∏ i ∈ s, f i*(x i*y i)) =
    (∏ i ∈ s, f i) * (∏ i ∈ s, x i) * (∏ i ∈ s, y i) := by
  simp only [prod_mul_distrib, mul_assoc]

theorem seamBound (s : Finset ι) (a x y b : ι → ℝ)
    (ha : ∀ i ∈ s, 0 ≤ a i) (hb : ∀ i ∈ s, 0 ≤ b i)
    (h : ∀ i ∈ s, b i ≤ x i*y i) :
    (∏ i ∈ s, a i*b i) ≤
    (∏ i ∈ s, a i)*(∏ i ∈ s, x i)*(∏ i ∈ s, y i) := by
  rw [← splice]
  exact prodBound s _ _ (fun i hi => mul_nonneg (ha i hi) (hb i hi))
    (fun i hi => mul_le_mul_of_nonneg_left (h i hi) (ha i hi))

theorem matchedEdge (m h z c : ℝ) (hh : m ≤ h)
    (hz : 0 ≤ z) (hc : 0 ≤ c) : m*z*c ≤ h*z*c :=
  mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_right hh hz) hc

theorem cauchyLoss (a b : ℝ) : 2*a*b ≤ a^2+b^2 := by
  nlinarith [sq_nonneg (a-b)]

theorem rootFactor (n : ℕ) (x y : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) :
    Real.sqrt (x^n*y^n) = (Real.sqrt x * Real.sqrt y)^n := by
  rw [← mul_pow, ← Real.sqrt_mul hx]
  induction n with
  | zero => simp
  | succ n ih =>
    rw [pow_succ, Real.sqrt_mul (pow_nonneg (mul_nonneg hx hy) n), ih, pow_succ]

theorem posteriorMoment (n : ℕ) (a b f p q : ℝ)
    (hf : 0 < f) (hp : 0 ≤ p) (hq : q ≤ b^n)
    (h : (f^n*a)^2 ≤ p^n*q) :
    a^2 ≤ (p*b/f^2)^n := by
  rw [div_pow, le_div_iff₀ (by positivity), mul_pow, pow_right_comm]
  rw [mul_comm, ← mul_pow]
  exact h.trans (mul_le_mul_of_nonneg_left hq (pow_nonneg hp n))

theorem posteriorMean (p a b t : ℝ) (hp : 0 < p) (ha : 0 ≤ a)
    (hb : 0 ≤ b) (ht : t = Real.sqrt (a*b)/p) :
    2*p*t ≤ a+b := by
  have h := cauchyLoss (Real.sqrt a) (Real.sqrt b)
  rw [Real.sq_sqrt ha, Real.sq_sqrt hb] at h
  rw [ht, Real.sqrt_mul ha]
  field_simp
  linarith

theorem tailRoot (n : ℕ) (r p q : ℝ) (hp : 0 ≤ p) (hq : 0 ≤ q)
    (h : r^2 ≤ p*q^n) : r ≤ Real.sqrt p * Real.sqrt q ^ n := by
  have ht : (Real.sqrt p * Real.sqrt q ^ n)^2 = p*q^n := by
    rw [mul_pow, Real.sq_sqrt hp, pow_right_comm, Real.sq_sqrt hq]
  exact le_of_sq_le_sq (h.trans_eq ht.symm) (by positivity)

end Closure

section Matching

theorem orbitWeight (s : Finset ι) (f : ι → ℝ) (t : ℝ)
    (hf : ∀ i ∈ s, 0 ≤ f i) (h : ∀ i ∈ s, f i ≤ t) :
    (∏ i ∈ s, f i) ≤ t^s.card := by
  simpa using prodBound s f (fun _ => t) hf h

theorem reflection (x y z : ℝ) (n : ℕ) (hz : x^2 ≤ y*z) :
    x^(2*n) ≤ y^n*z^n := by
  rw [pow_mul, ← mul_pow]
  exact pow_le_pow_left₀ (sq_nonneg _) hz _

theorem reflectionChain (u b : ℝ) (x : ℕ → ℝ)
    (h₀ : 0 ≤ b) (hu : u ≤ x 0) (hup : 0 ≤ u)
    (hx : ∀ k, x k ^ 2 ≤ b*x (k+1)) (n : ℕ) :
    b*u^(2^n) ≤ b^(2^n)*x n := by
  induction n with
  | zero => simpa using mul_le_mul_of_nonneg_left hu h₀
  | succ n ih =>
    have d := pow_le_pow_left₀ (by positivity : 0 ≤ b*u^(2^n)) ih 2
    rw [mul_pow, mul_pow] at d
    have e := mul_le_mul_of_nonneg_left (hx n) (sq_nonneg (b^(2^n)))
    rw [pow_succ, pow_mul, pow_mul]
    rcases eq_or_lt_of_le h₀ with h|h
    · subst b
      simp
    apply le_of_mul_le_mul_left _ h
    nlinarith only [d,e]

theorem minMass (a b u v : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hu : 0 ≤ u) (hv : 0 ≤ v) :
    min a b * min u v ≤ min (a*u) (b*v) := by
  exact le_min (mul_le_mul (min_le_left _ _) (min_le_left _ _)
    (le_min hu hv) ha) (mul_le_mul (min_le_right _ _) (min_le_right _ _)
    (le_min hu hv) hb)

theorem overlapCopy (s : Finset ι) (p : ι → ℝ) (r t : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hi : ∀ i ∈ s, p i ≤ r*t) :
    (∏ i ∈ s, p i) ≤ r^s.card*t^s.card := by
  rw [← mul_pow]
  exact orbitWeight s p (r*t) hp hi

theorem eraseExtra (n : ℕ) (a g u z : ℝ) (ha : 0 ≤ a)
    (hag : a ≤ g) (h : a*g^n ≤ u) (hz : u ≤ z) :
    a^(n+1) ≤ z := by
  rw [pow_succ, mul_comm]
  exact (mul_le_mul_of_nonneg_left (pow_le_pow_left₀ ha hag n) ha).trans
    (h.trans hz)

theorem tvTruncate (a f l r : ℝ) (ha : 0 < a) (hf : f ≤ r)
    (hl : a ≤ l) :
    f/l ≤ r/a ∨ f ≤ 0 := by
  rcases le_total f 0 with h|h
  · exact Or.inr h
  left
  rw [div_le_div_iff₀ (ha.trans_le hl) ha]
  exact mul_le_mul hf hl ha.le (h.trans hf)

theorem oneSidedBound (x y z : ℝ) (hz : 0 < z)
    (h : x*z ≤ y) : x ≤ y/z :=
  (le_div_iff₀ hz).mpr h

end Matching

section Graph

theorem diagonalScale (s : Finset ι) (x y z : ι → ℝ)
    (h : ∀ i ∈ s, y i ≠ 0) (he : (∏ i ∈ s, y i) = ∏ i ∈ s, z i) :
    (∏ i ∈ s, (x i * z i / y i)) = ∏ i ∈ s, x i := by
  have hp : (∏ i ∈ s, y i) ≠ 0 := prod_ne_zero_iff.mpr h
  rw [prod_div_distrib, prod_mul_distrib, ← he]
  exact mul_div_cancel_right₀ _ hp

theorem squareRow (a b v w : ℝ) (hv : 0 < v) (hw : 0 < w)
    (h : a^2 ≤ b) :
    (a * (Real.sqrt w / Real.sqrt v))^2 ≤ b*(w/v) := by
  rw [mul_pow, div_pow, Real.sq_sqrt hv.le, Real.sq_sqrt hw.le]
  exact mul_le_mul_of_nonneg_right h (by positivity)

theorem boundedPath (u b z : ℝ) (hb : 0 < b)
    (h : u ≤ b*z) : u/b ≤ z :=
  (div_le_iff₀ hb).mpr (by linarith)

theorem sumPath (s : Finset ι) (a x : ι → ℝ) (b : ℝ)
    (ha : ∀ i ∈ s, 0 ≤ a i) (h : ∀ i ∈ s, x i ≤ b) :
    (∑ i ∈ s, a i * x i) ≤ (∑ i ∈ s, a i)*b := by
  rw [sum_mul]
  exact sum_le_sum (fun i hi => mul_le_mul_of_nonneg_left (h i hi) (ha i hi))

theorem ratioOsc (x y a b q t : ℝ)
    (hx : x ≤ q*t+(1-q)*b) (hy : q*t+(1-q)*a ≤ y) :
    x-y ≤ (1-q)*(b-a) := by
  have : q*t+(1-q)*b - (q*t+(1-q)*a) = (1-q)*(b-a) := by ring
  linarith

theorem invariantTilt (m v u b t : ℝ) (hb : 0 < b) (hu : 0 < u)
    (ht : 0 < t) : ((m*u*b)*(v/b))/(u*t) = m*v/t := by
  field_simp

theorem rowInverse (v w u : ℝ) (hv : 0 < v) (h : w = u*v) :
    w/v = u := by rw [h, mul_div_cancel_right₀ _ hv.ne']

theorem bandPigeonhole (n : ℕ) (f : ℕ → ℝ) (d : ℝ)
    (hn : 1 < n*d) (h : (∑ i ∈ range n, f i) ≤ 1) :
    ∃ i ∈ range n, f i ≤ d := by
  by_contra! hneg
  have hsum : (∑ _i ∈ range n, d) ≤ ∑ i ∈ range n, f i :=
    sum_le_sum (fun i hi => (hneg i hi).le)
  simp only [sum_const, card_range, nsmul_eq_mul] at hsum
  linarith

theorem thresholdFloor (a e t b : ℝ)
    (h : e*(t-t/4) ≤ a+b) (hb : b ≤ e*t/4) :
    e*t/2 ≤ a := by linarith

theorem outDegree (a b c p : ℝ) (hb : 0 ≤ b) (hc : 0 < c)
    (ha : 2*b ≤ a) (h : a ≤ b+c*Real.sqrt p) (hp : 0 ≤ p) :
    (b/c)^2 ≤ p := by
  have u : b/c ≤ Real.sqrt p := (div_le_iff₀ hc).mpr (by linarith)
  exact (pow_le_pow_left₀ (by positivity) u 2).trans_eq (Real.sq_sqrt hp)

theorem shortCycleCost (n : ℕ) (d h p : ℝ) (hd : 0 < d)
    (hu : d^n*p ≤ h) :
    p ≤ h/d^n := (le_div_iff₀ (pow_pos hd _)).mpr (by rwa [mul_comm])

theorem cycleCount (s : Finset ι) (p q : ι → ℝ) (u x : ℝ)
    (hs : ∀ i ∈ s, p i ≤ q i) (hx : x ≤ u+∑ i ∈ s, p i) (hu : u ≤ x/2) :
    x/2 ≤ ∑ i ∈ s, q i := by
  linarith [sum_le_sum hs]

end Graph

section Tests

theorem normalizedPredictor (s : Finset ι) (a b : ι → ℝ)
    (hn : (∑ i ∈ s, a i*b i) ≠ 0) :
    (∑ i ∈ s, a i*b i/(∑ j ∈ s, a j*b j)) = 1 := by
  simp_rw [div_eq_mul_inv]
  rw [← sum_mul]
  exact mul_inv_cancel₀ hn

theorem rowGain (b v x t : ℝ) (hv : 0 < v) (h : x = b/v)
    (ht : b ≤ t*v) : x ≤ t := by
  rw [h]
  exact (div_le_iff₀ hv).mpr ht

theorem crossRatio (a b c d u v r s : ℝ) :
    (a*u*r)*(d*v*s)*(b*c) = (b*u*s)*(c*v*r)*(a*d) := by ring

theorem trueCut (a b c d f g h j : ℝ) (ha : 0 < a) (hd : 0 < d)
    (hf : 0 < f) (hg : 0 < g) (hh : 0 < h) (hj : 0 < j) :
    (b*f*j)*(c*h*g)/((a*f*g)*(d*h*j)) = b*c/(a*d) := by
  field_simp

theorem conditionalOne (s t : Finset ι) (a b : ι → ℝ) :
    (∑ i ∈ s, ∑ j ∈ t, a i*b j) = (∑ i ∈ s, a i)*(∑ j ∈ t, b j) := by
  simp_rw [← mul_sum, ← sum_mul]

theorem directLeak (x a c y t : ℝ)
    (hu : y ≤ 2*t) (h₁ : y+a ≥ x-t) (h₂ : y+c ≥ x-t) :
    x-3*t ≤ min a c := by
  exact le_min (by linarith) (by linarith)

theorem fixedAnchor (x y z : ℝ) (hx : 0 < x) (ht : 0 < y)
    (h : y*z ≤ 1/x) : z ≤ 1/(x*y) := by
  field_simp at h ⊢
  linarith

end Tests

section Model

theorem hiddenExterior (r n : ℝ) :
    r^2+n-1 = n+2*(r-1)+(r-1)^2 := by ring

theorem spinWeights (q m n : ℝ) :
    (q+n-1)*(m+n-1)+(n-1)*(q-1)*(m-1)=n*(q*m+n-1) := by ring

theorem powerMass (n k : ℕ) (a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hu : a ≤ 1) (hv : b ≤ 1) (h : a+(n:ℝ)*b = 1) :
    a^(k+1)+n*b^(k+1) ≤ 1 := by
  have p : a^(k+1) ≤ a := by simpa using
    (pow_le_pow_of_le_one ha hu (Nat.succ_pos k) : a^(k+1) ≤ a^1)
  have q : b^(k+1) ≤ b := by simpa using
    (pow_le_pow_of_le_one hb hv (Nat.succ_pos k) : b^(k+1) ≤ b^1)
  nlinarith [mul_le_mul_of_nonneg_left q (Nat.cast_nonneg (α:=ℝ) n)]

end Model

#print axioms prodBound
#print axioms splice
#print axioms seamBound
#print axioms matchedEdge
#print axioms cauchyLoss
#print axioms rootFactor
#print axioms posteriorMoment
#print axioms posteriorMean
#print axioms tailRoot
#print axioms orbitWeight
#print axioms reflection
#print axioms reflectionChain
#print axioms minMass
#print axioms overlapCopy
#print axioms eraseExtra
#print axioms tvTruncate
#print axioms oneSidedBound
#print axioms diagonalScale
#print axioms squareRow
#print axioms boundedPath
#print axioms sumPath
#print axioms ratioOsc
#print axioms invariantTilt
#print axioms rowInverse
#print axioms bandPigeonhole
#print axioms thresholdFloor
#print axioms outDegree
#print axioms shortCycleCost
#print axioms cycleCount
#print axioms normalizedPredictor
#print axioms rowGain
#print axioms crossRatio
#print axioms trueCut
#print axioms conditionalOne
#print axioms directLeak
#print axioms fixedAnchor
#print axioms hiddenExterior
#print axioms spinWeights
#print axioms powerMass

end Ribbon207
