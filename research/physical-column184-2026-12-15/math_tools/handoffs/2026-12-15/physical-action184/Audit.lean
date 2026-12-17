import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite steps in DAC1–99. The continuous disintegrations, Fourier inversion,
   the Wilson input and the limiting arguments are in README.md. -/

namespace Action184
open Finset

section Half

theorem halfSplit (u v x : ℝ) (h : x = u+v) :
    x^2+(u-v)^2 = 2*(u^2+v^2) := by rw [h]; ring

theorem supportHalf (v β : ℝ) (hv : v ≥ 0) (hb : β ≥ 1) :
    0 ≤ β*v := mul_nonneg (by linarith) hv

theorem priorMean {ι : Type} (s : Finset ι) (p : ι → ℝ) (a : ℝ)
    (hs : ∑ i ∈ s, p i = 1) (hp : ∀ i ∈ s, 0 ≤ p i)
    (hm : ∀ i ∈ s, p i ≤ a) : ∑ i ∈ s, p i ^ 2 ≤ a := by
  calc
    _ ≤ ∑ i ∈ s, p i*a := by
      apply sum_le_sum
      intro i hi
      rw [sq]
      exact mul_le_mul_of_nonneg_left (hm i hi) (hp i hi)
    _ = a := by rw [← sum_mul, hs, one_mul]

theorem posteriorError (a s : ℝ) (ha : s ≤ a) (hb : a^2 ≤ s) :
    1-a ≤ 1-s ∧ 1-s ≤ 2*(1-a) := by constructor <;> nlinarith [sq_nonneg (1-a)]

theorem uniformShare (a : ℝ) (ha : 3 ≤ a) : (2*a)/4 ≤ 2*a-2 := by linarith

theorem rejectBound (w n m t : ℝ) (hw : 0 ≤ w) (hn : 0 ≤ n)
    (hm : m ≤ w*n/4) (ht : 5/8 ≤ t) :
    m-w*t*n/2 ≤ -w*n/16 := by
  have h := mul_le_mul_of_nonneg_right ht (mul_nonneg hw hn)
  linarith

theorem varianceStep (m v : ℝ) (hv : 0 < v) (hm : 16*m ≤ v) :
    m/(6*v) ≤ 1/96 := by
  apply (div_le_iff₀ (by positivity : 0 < 6*v)).mpr
  linarith

theorem centralKernel (b k z : ℝ) (hb : 0 ≤ b) (hk : k ≤ b)
    (hz : 23/24 ≤ z) : k ≤ 2*b*z := by nlinarith

theorem flankKernel (b k z : ℝ) (hb : 1 ≤ b) (hk : k ≤ 2*z)
    (hz : 0 ≤ z) : k ≤ 2*b*z := by nlinarith

theorem subtractRetained (q b : ℝ) :
    2*(q+2*q)+2*b ≤ 6*q+2*b := by linarith

theorem positiveSum {ι κ : Type} (s : Finset ι) (t : Finset κ)
    (p : ι → ℝ) (h : κ → ι → ℝ) (a : ι → ℝ)
    (hh : ∀ i ∈ s, ∑ j ∈ t, h j i = 1) :
    (∑ j ∈ t, ∑ i ∈ s, p i*h j i*a i) = ∑ i ∈ s, p i*a i := by
  rw [sum_comm]
  apply sum_congr rfl
  intro i hi
  rw [← sum_mul, ← mul_sum, hh i hi, mul_one]

theorem mixtureSquares {ι : Type} (s : Finset ι) (p f : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (ht : ∑ i ∈ s, p i = 1) :
    (∑ i ∈ s, p i*f i)^2 ≤ ∑ i ∈ s, p i*(f i)^2 := by
  have h := sum_sq_le_sum_mul_sum_of_sq_le_mul s
    (f := p) (g := fun i => p i*f i^2) (r := fun i => p i*f i)
    hp (fun i hi => mul_nonneg (hp i hi) (sq_nonneg _))
    (fun _ _ => by ring_nf; exact le_rfl)
  rwa [ht, one_mul] at h

theorem boxShift {ι : Type} (s : Finset ι) (u v : ι → ℝ)
    (he : ∑ i ∈ s, v i ^ 2 = ∑ i ∈ s, u i ^ 2) :
    ∑ i ∈ s, u i*v i ≤ ∑ i ∈ s, u i ^ 2 := by
  have h := sum_le_sum (s := s)
    (f := fun i => 2*(u i*v i)) (g := fun i => u i ^ 2+v i ^ 2)
    (fun i _ => by nlinarith [sq_nonneg (u i-v i)])
  rw [← mul_sum, sum_add_distrib, he] at h
  linarith

end Half

section Oscillation

theorem dyadicGap (d a : ℝ) (had : 16 ≤ a*d) (hd : 0 < d) :
    2/d ≤ a/8 := by
  apply (div_le_iff₀ hd).mpr
  linarith

theorem budgetScale (d : ℝ) (hd : 32 ≤ d) :
    0 < 1-2/d ∧ 1-2/d < 1 := by
  have hp : 0 < d := by linarith
  have hm : 2/d < 1 := (div_lt_iff₀ hp).mpr (by linarith)
  constructor <;> linarith [show 0 < 2/d by positivity]

theorem smallBudget (d a e : ℝ) (hd : 32 ≤ d)
    (ha : 16 ≤ a*d) (he : d^3*e ≤ 1/(16*d)) :
    d^3*e ≤ a/256 := by
  have hp : 0 < d := by linarith
  apply he.trans
  apply (div_le_iff₀ (by positivity : 0 < 16*d)).mpr
  linarith

theorem highFraction (u e a h : ℝ) (ha : 0 < a)
    (hu : 3*a/16 ≤ u) (he : e ≤ a/32) (hue : u ≤ h+e) :
    a/8 < h := by linarith

theorem lowFraction (u e a h : ℝ) (ha : 0 < a)
    (hu : u ≤ 13*a/16) (he : e ≤ a/32) (hue : a*h ≤ u+e) :
    1/8 < 1-h := by
  by_contra! hh
  nlinarith

theorem coveringError (a d : ℝ) (hd : 32 ≤ d) (ha : 16 ≤ a*d) :
    3/d^2 < a/8 := by
  have hp : 0 < d := by linarith
  apply (div_lt_iff₀ (by positivity : 0 < d^2)).mpr
  linarith [mul_le_mul_of_nonneg_right ha hp.le]

theorem lowValue (f e a : ℝ) (ha : 0 < a) (he : e ≤ a/256)
    (hf : f ≤ e) : f < a/4 := by linarith

theorem highValue (f e a : ℝ) (ha : 0 < a) (he : e ≤ a/256)
    (hf : a ≤ f+e) : 3*a/4 < f := by linarith

theorem newLowMean (u a t : ℝ) (ha : 0 < a) (ht : 15/16 ≤ t)
    (hu : t*u ≤ a/4) : u ≤ 4*a/15 := by
  by_contra! hh
  nlinarith

theorem newHighMean (u a t e : ℝ) (ha : 0 < a) (ht : t ≤ 1)
    (ht' : 0 < t) (he : e ≤ a/32)
    (hu : 3*a/4-a/8-e ≤ t*u) : a/2 ≤ u := by
  by_contra! hh
  have h := mul_lt_mul_of_pos_left hh ht'
  nlinarith

theorem descendGapHigh (u a : ℝ) (ha : 0 < a) (hu : a/2 ≤ u) :
    a/16 ≤ u-a/4 := by linarith

theorem descendGapLow (u a : ℝ) (ha : 0 < a) (hu : u ≤ 4*a/15) :
    a/16 ≤ 3*a/4-u := by linarith

theorem sineSmallCost (r u v : ℝ) (hr : 0 ≤ r) (hr' : r ≤ 1)
    (hu : |1-u| ≤ r^2/6) (hv : |1-v| ≤ r^2/6) : |u-v| ≤ 2*r := by
  rw [abs_le] at hu hv ⊢
  constructor <;> nlinarith

noncomputable def pot (x : ℝ) : ℝ := if x ≤ 1 then x else 2-1/x

theorem potRange (x : ℝ) (hx : 0 ≤ x) : 0 ≤ pot x ∧ pot x ≤ 2 := by
  unfold pot
  split
  · constructor <;> linarith
  · next h =>
    have hp : 0 < x := by linarith
    have ht := (div_le_iff₀ hp).mpr (show (1:ℝ) ≤ 1*x by linarith)
    constructor <;> linarith [show 0 < 1/x by positivity]

theorem potSmall (d r u : ℝ) (hr : r ≤ 1) (hu : u ≤ r)
    (hs : 2*r ≤ d*(r-u)) : 2*r ≤ d*(pot r-pot u) := by
  simpa only [pot, if_pos hr, if_pos (hu.trans hr)] using hs

theorem potLarge (d r u : ℝ) (hu : 1 < u) (hr : u ≤ r)
    (hs : 2*r ≤ d*(r-u)) : 2/u ≤ d*(pot r-pot u) := by
  have h1 : 1 < r := by linarith
  have hr' : 0 < r := by linarith
  have hu' : 0 < u := by linarith
  simp only [pot, if_neg (not_le.mpr h1), if_neg (not_le.mpr hu)]
  field_simp
  linarith

theorem potCross (d r u : ℝ) (hd : 0 ≤ d) (hu : u ≤ 1) (hr : 1 < r)
    (hs : 2*r ≤ d*(r-u)) : 2 ≤ d*(pot r-pot u) := by
  have hp : 0 < r := by linarith
  simp only [pot, if_neg (not_le.mpr hr), if_pos hu]
  have step : 1-u/r ≤ 2-1/r-u := by
    field_simp
    nlinarith
  have hlow : 2 ≤ d*(1-u/r) := by field_simp; linarith
  exact hlow.trans (mul_le_mul_of_nonneg_left step hd)

theorem stepRearrange (d r u : ℝ) (hd : 0 < d) (h : u ≤ (1-2/d)*r) :
    2*r ≤ d*(r-u) := by
  field_simp at h
  linarith

theorem singleFrequency (d r u cost : ℝ) (hd : 0 < d) (hu : u ≤ r)
    (h : u ≤ (1-2/d)*r)
    (hl : r ≤ 1 → cost ≤ 2*r) (hh : 1 < u → cost ≤ 2/u)
    (hc : u ≤ 1 → 1 < r → cost ≤ 2) : cost ≤ d*(pot r-pot u) := by
  have hs := stepRearrange d r u hd h
  by_cases hr : r ≤ 1
  · exact (hl hr).trans (potSmall d r u hr hu hs)
  by_cases hu' : 1 < u
  · exact (hh hu').trans (potLarge d r u hu' hu hs)
  exact (hc (le_of_not_gt hu') (lt_of_not_ge hr)).trans
    (potCross d r u hd.le (le_of_not_gt hu') (lt_of_not_ge hr) hs)

theorem telescopingDebit (n : ℕ) (d : ℝ) (cost r : ℕ → ℝ) (hd : 0 ≤ d)
    (hr : ∀ i, 0 ≤ r i)
    (hs : ∀ i, cost i ≤ d*(pot (r i)-pot (r (i+1)))) :
    ∑ i ∈ range n, cost i ≤ 2*d := by
  calc
    _ ≤ ∑ i ∈ range n, d*(pot (r i)-pot (r (i+1))) := sum_le_sum (fun i _ => hs i)
    _ = d*(pot (r 0)-pot (r n)) := by
      rw [← mul_sum]
      congr 1
      exact sum_range_sub' (fun i => pot (r i)) n
    _ ≤ 2*d := by
      nlinarith [(potRange (r 0) (hr 0)).2, (potRange (r n) (hr n)).1]

theorem frequencyBudget {ι κ : Type} (steps : Finset ι) (freq : Finset κ)
    (weights : κ → ℝ) (debit : ι → κ → ℝ) (a d : ℝ)
    (hw : ∀ k ∈ freq, 0 ≤ weights k)
    (hd : ∀ k ∈ freq, ∑ i ∈ steps, debit i k ≤ 2*d)
    (hs : ∀ i ∈ steps, a/16 ≤ ∑ k ∈ freq, weights k*debit i k) :
    steps.card * (a/16) ≤ 2*d*(∑ k ∈ freq, weights k) := by
  calc
    _ = ∑ _i ∈ steps, a/16 := by simp
    _ ≤ ∑ i ∈ steps, ∑ k ∈ freq, weights k*debit i k := sum_le_sum hs
    _ = ∑ k ∈ freq, weights k*(∑ i ∈ steps, debit i k) := by
      rw [sum_comm]; simp only [mul_sum]
    _ ≤ _ := by
      rw [mul_sum]
      apply sum_le_sum
      intro k hk
      rw [mul_comm (2*d)]
      exact mul_le_mul_of_nonneg_left (hd k hk) (hw k hk)

theorem abstractDescent {S : Type} (err score : S → ℝ) (cap growth fee : ℝ)
    (hg : 0 ≤ growth) (hs : ∀ x, 0 ≤ score x)
    (step : ∀ x, err x ≤ cap → ∃ y, err y ≤ growth*err x ∧ score y+fee ≤ score x)
    (n : ℕ) (x : S) (h : ∀ i : ℕ, i < n → growth^i*err x ≤ cap) :
    (n : ℝ)*fee ≤ score x := by
  induction n generalizing x with
  | zero => simpa using hs x
  | succ n ih =>
    have hx : err x ≤ cap := by simpa using h 0 (Nat.zero_lt_succ n)
    obtain ⟨y, hy, hs'⟩ := step x hx
    have hnext : ∀ i : ℕ, i < n → growth^i*err y ≤ cap := by
      intro i hi
      apply (mul_le_mul_of_nonneg_left hy (pow_nonneg hg i)).trans
      simpa only [pow_succ, mul_assoc] using h (i+1) (Nat.succ_lt_succ hi)
    have hrec := ih y hnext
    rw [Nat.cast_succ]
    linarith

end Oscillation

section Packing

theorem chooseLevel (K M a c m : ℝ) (hm : 0 < M) (hk : 0 < K)
    (hc : c ≤ a*M/(4*K)) (h : m ≤ c*K/M) : m ≤ a/4 := by
  apply h.trans
  apply (div_le_iff₀ hm).mpr
  have hs := (le_div_iff₀ (by positivity : 0 < 4*K)).mp hc
  linarith

theorem thinLevel (a w x : ℝ) (hw : 0 < w)
    (hx : x ≤ a/(4*w)*w) : x ≤ a/4 := by
  have h : a/(4*w)*w = a/4 := by field_simp
  linarith

theorem coreMass (a u v w : ℝ) (hu : u ≤ a/4) (hv : v ≤ a/4)
    (hw : a ≤ u+v+w) : a/4 ≤ w/2 := by linarith

theorem maximalCoverCost (a e : ℝ) (ha : 0 < a) (he : 0 < e) :
    3*e/(48*e/a) ≤ a/16 := by field_simp; linarith

theorem keptLength (a w b : ℝ) (hw : a/4 ≤ w) (hb : b ≤ a/16) :
    3*a/16 ≤ w-b := by linarith

theorem labelCard (a u m r e : ℝ) (hm : 0 < m) (he : e ≤ a*u/16)
    (h : 3*a*u/16 ≤ r*(5/(4*m))+e) : a*u*m/10 ≤ r := by
  have h' : a*u/8 ≤ r*(5/(4*m)) := by linarith
  field_simp at h'
  linarith

theorem avgUpper (p m w a : ℝ) (hm : 0 < m) (hw : 0 < w) (ha : 0 < a)
    (hp : p ≤ 5/(4*m)) (h : 40/a/m ≤ w) : 2*p/w ≤ a/16 := by
  apply (div_le_iff₀ hw).mpr
  have bounds := mul_le_mul_of_nonneg_left h (show 0 ≤ a/16 by positivity)
  apply le_trans _ bounds
  apply (mul_le_mul_of_nonneg_left hp (show (0:ℝ) ≤ 2 by norm_num)).trans
  field_simp
  linarith

theorem weightSum {ι : Type} (s : Finset ι) (f : ι → ℝ) (c : ℝ)
    (h : ∀ i ∈ s, c ≤ f i) : s.card * c ≤ ∑ i ∈ s, f i := by
  simpa using sum_le_sum (s := s) (f := fun _ => c) h

theorem manyCosts (a u M W d z t n : ℝ)
    (ha : 0 < a) (hu : 0 < u) (hW : 0 < W) (hd : 0 < d)
    (hz : 0 < z) (ht : 0 ≤ t) (hn : a*u*M/10 ≤ n) :
    u^2*a^2*M*t/(1280*d*W*z) ≤ n*(a/(4*W))*(u*t/(32*d*z)) := by
  apply le_trans _ (mul_le_mul_of_nonneg_right
    (mul_le_mul_of_nonneg_right hn (show 0 ≤ a/(4*W) by positivity))
    (show 0 ≤ u*t/(32*d*z) by positivity))
  field_simp
  exact le_of_eq (by ring)

theorem solveBudget (a u M W d z t b q : ℝ)
    (ha : 0 < a) (hu : 0 < u) (hM : 0 < M) (hW : 0 < W)
    (hd : 0 < d) (hz : 0 < z)
    (h : u^2*a^2*M*t/(1280*d*W*z) ≤ 2*b*q) :
    t ≤ (2560*d*b*z/(u^2*a^2))*(W*q/M) := by
  field_simp at h ⊢
  linarith

theorem highSet (p h x y : ℝ) (hp : h < p) (hx : p/2 ≤ x)
    (hy : x ≤ y) : h/2 < y := by linarith

theorem kernelBudget (m w b q h : ℝ) (hw : 0 < w) (hh : 0 < h)
    (hm : m*(h/(2*w)) ≤ 2*b*q) : m ≤ 4*b*w*q/h := by
  field_simp at hm ⊢
  linarith

theorem upperEnvelope (p P a H b : ℝ) (hl : a ≤ p) (hu : p ≤ H)
    (hb : 0 ≤ b) (h₁ : p ≤ P) (h₂ : P ≤ b*p) : a ≤ P ∧ P ≤ b*H :=
  ⟨hl.trans h₁, h₂.trans (mul_le_mul_of_nonneg_left hu hb)⟩

theorem retainedHeight (p P w b : ℝ) (hb : 0 < b) (hl : w/2 ≤ P)
    (h₂ : P ≤ b*p) : w/(2*b) ≤ p := by
  apply (div_le_iff₀ (by positivity : 0 < 2*b)).mpr
  linarith

theorem midpointSquare (a b : ℝ) : a*b = ((a+b)^2-(a-b)^2)/4 := by ring

theorem smallBallTransfer (k q s : ℝ) (hk : k ≤ q) (hq : q ≤ 3*k)
    (hs : s ≤ 5*k) : q/3 ≤ k ∧ s ≤ 5*q := by constructor <;> linarith

theorem doublingWidth (w d q : ℝ) (h : d ≤ w) (hq : 0 ≤ q) :
    d*q ≤ w*q := mul_le_mul_of_nonneg_right h hq

end Packing

section ComplexDisk

theorem trapezoidVariance (w v a : ℝ) (h : w ≤ 2*(v-a)) (ha : 0 ≤ a) :
    w ≤ 2*v := by linarith

theorem realPressureBudget (p r m c : ℝ) (hp : 0 ≤ p)
    (h : p ≤ c*(r*m)^2) (h' : p ≤ c*(r*m)) :
    p+p^2 ≤ (c+c^2)*(r*m)^2 := by
  have hs := mul_self_le_mul_self hp h'
  nlinarith

theorem transformCenter (m x z : ℝ) : z*(x-m) = z*x-z*m := by ring

theorem diskRealPart (a b : ℝ) : -(a^2-b^2)=b^2-a^2 := by ring

theorem coneDrop (x y : ℝ) (h : x ≤ y) :
    max (x-y) 0 = 0 := by rw [max_eq_right]; linarith

theorem feePositive (x y : ℝ) : x-y ≤ max (x-y) 0 := le_max_left _ _

theorem diskSigned (R C Z P N : ℝ) (h : |R^2*C-Z| ≤ 4*(P-N)) :
    R^2*C ≤ 4*P+(Z-4*N) := by
  rw [abs_le] at h
  linarith

theorem angularPositivePart {ι : Type} (s : Finset ι) (z t : ι → ℝ) :
    (∑ j ∈ s, z j)-4*(∑ j ∈ s, t j) ≤ ∑ j ∈ s, max (z j-4*t j) 0 := by
  rw [mul_sum, ← sum_sub_distrib]
  exact sum_le_sum (fun _ _ => le_max_left _ _)

theorem fisherPositivePart {ι : Type} (s : Finset ι) (z t : ι → ℝ)
    (R C P : ℝ)
    (h : |R^2*C-(∑ j ∈ s, z j)| ≤ 4*(P-(∑ j ∈ s, t j))) :
    R^2*C ≤ 4*P+∑ j ∈ s, max (z j-4*t j) 0 :=
  (diskSigned _ _ _ _ _ h).trans (add_le_add_right (angularPositivePart s z t) _)

theorem fisherScale (R C A M T Z : ℝ) (hR : 0 < R)
    (hc : A*M^2*T ≤ C) (hp : R^2*C ≤ R^2*(A*M^2*T/2)+Z) :
    A*M^2*T/2 ≤ Z/R^2 := by
  apply (le_div_iff₀ (sq_pos_of_pos hR)).mpr
  linarith [mul_le_mul_of_nonneg_left hc (sq_nonneg R)]

theorem scaleCost (L m : ℝ) (hL : 0 < L) (hm : 0 < m) :
    (L^2/m^2)*L^2 = (L^2/m^2)^2*m^2 := by field_simp

theorem scaledSlopeCost (L m eta : ℝ) (hm : 0 < m) :
    (L^2*eta/m^2)*L^2*eta = (L^2*eta/m^2)^2*m^2 := by field_simp

end ComplexDisk

section Replicas

/-- Pointwise Schur factors with row and column bounds. The finite weights
    can be absorbed into these factors before applying the lemma. -/
theorem schurFinite {ι κ : Type} (s : Finset ι) (t : Finset κ)
    (a b k : ι → κ → ℝ) (x : κ → ℝ)
    (ha : ∀ i ∈ s, ∀ j ∈ t, 0 ≤ a i j)
    (hb : ∀ i ∈ s, ∀ j ∈ t, 0 ≤ b i j)
    (hk : ∀ i ∈ s, ∀ j ∈ t, k i j ^ 2 ≤ a i j * b i j)
    (hr : ∀ i ∈ s, ∑ j ∈ t, a i j ≤ 1)
    (hc : ∀ j ∈ t, ∑ i ∈ s, b i j ≤ 1) :
    ∑ i ∈ s, (∑ j ∈ t, k i j * x j)^2 ≤ ∑ j ∈ t, x j ^ 2 := by
  calc
    _ ≤ ∑ i ∈ s, ∑ j ∈ t, b i j * x j ^ 2 := by
      apply sum_le_sum
      intro i hi
      have h := sum_sq_le_sum_mul_sum_of_sq_le_mul t
        (f := a i) (g := fun j => b i j * x j ^ 2) (r := fun j => k i j * x j)
        (ha i hi) (fun j hj => mul_nonneg (hb i hi j hj) (sq_nonneg _))
        (fun j hj => by
          rw [mul_pow, ← mul_assoc]
          exact mul_le_mul_of_nonneg_right (hk i hi j hj) (sq_nonneg _))
      apply h.trans
      apply mul_le_of_le_one_left
      · exact sum_nonneg (fun j hj => mul_nonneg (hb i hi j hj) (sq_nonneg _))
      · exact hr i hi
    _ ≤ _ := by
      rw [sum_comm]
      apply sum_le_sum
      intro j hj
      rw [← sum_mul]
      exact mul_le_of_le_one_left (sq_nonneg _) (hc j hj)

theorem kernelLeftHS {ι κ : Type} (s : Finset ι) (t : Finset κ)
    (a f : ι → κ → ℝ)
    (ha : ∀ x : κ → ℝ, ∑ i ∈ s, (∑ j ∈ t, a i j * x j)^2 ≤ ∑ j ∈ t, x j ^ 2) :
    ∑ i ∈ s, ∑ h ∈ s, (∑ j ∈ t, a i j * f h j)^2 ≤
        ∑ h ∈ s, ∑ j ∈ t, f h j ^ 2 := by
  rw [sum_comm]
  exact sum_le_sum (fun h _ => ha (f h))

theorem fourKernelFinite {ι κ : Type} (s : Finset ι) (t : Finset κ)
    (a c f g : ι → κ → ℝ)
    (ha : ∀ x : κ → ℝ, ∑ i ∈ s, (∑ j ∈ t, a i j * x j)^2 ≤ ∑ j ∈ t, x j ^ 2)
    (hc : ∀ x : κ → ℝ, ∑ i ∈ s, (∑ j ∈ t, c i j * x j)^2 ≤ ∑ j ∈ t, x j ^ 2) :
    (∑ i ∈ s, ∑ h ∈ s, (∑ j ∈ t, a i j * f h j) * (∑ j ∈ t, c h j * g i j))^2 ≤
      (∑ h ∈ s, ∑ j ∈ t, f h j ^ 2)*(∑ i ∈ s, ∑ j ∈ t, g i j ^ 2) := by
  let A : ι → ι → ℝ := fun i h => ∑ j ∈ t, a i j * f h j
  let C : ι → ι → ℝ := fun i h => ∑ j ∈ t, c h j * g i j
  have hcs := sum_sq_le_sum_mul_sum_of_sq_le_mul s
    (f := fun i => ∑ h ∈ s, A i h ^ 2)
    (g := fun i => ∑ h ∈ s, C i h ^ 2)
    (r := fun i => ∑ h ∈ s, A i h * C i h)
    (fun _ _ => sum_nonneg (fun _ _ => sq_nonneg _))
    (fun _ _ => sum_nonneg (fun _ _ => sq_nonneg _))
    (fun i _ => sum_mul_sq_le_sq_mul_sq s (A i) (C i))
  apply hcs.trans
  have h₁ := kernelLeftHS s t a f ha
  have h₂ := kernelLeftHS s t c g hc
  rw [sum_comm] at h₂
  exact mul_le_mul h₁ h₂
    (sum_nonneg (fun _ _ => sum_nonneg (fun _ _ => sq_nonneg _)))
    (sum_nonneg (fun _ _ => sum_nonneg (fun _ _ => sq_nonneg _)))

theorem coneOfErrors (d a b : ℝ) (ha : a ≤ d) (hb : b ≤ d) :
    a+b ≤ 2*d := by linarith

theorem fourBridge (d a b c f : ℝ)
    (ha : a ≤ d) (hb : b ≤ d) (hc : c ≤ d) (hf : f ≤ d) :
    a+b+c+f ≤ 4*d := by linarith

theorem crossMoment {ι : Type} (s : Finset ι) (u v : ι → ℝ)
    (P E : ℝ) (hu : ∑ i ∈ s, u i ^ 2 ≤ P) (hv : ∑ i ∈ s, v i ^ 2 ≤ E) :
    (∑ i ∈ s, u i*v i)^2 ≤ P*E := by
  apply (sum_mul_sq_le_sq_mul_sq s u v).trans
  exact mul_le_mul hu hv (sum_nonneg (fun _ _ => sq_nonneg _))
    ((sum_nonneg (fun _ _ => sq_nonneg _)).trans hu)

theorem posteriorRatio {ι : Type} (s : Finset ι) (p q : ι → ℝ)
    (hq : ∀ i ∈ s, 0 ≤ q i) (h : ∑ i ∈ s, q i = 1) :
    ∑ i ∈ s, p i*(q i/p i) ≤ 1 := by
  apply le_trans _ (le_of_eq h)
  apply sum_le_sum
  intro i hi
  by_cases hp : p i = 0
  · simpa only [hp, zero_mul] using hq i hi
  · exact le_of_eq (by field_simp)

theorem mixedFourthMoment (p u v w : ℝ) (h : u^2 ≤ p*v) (h' : v^2 ≤ w) : u^4 ≤ p^2*w := by
  have hs := mul_self_le_mul_self (sq_nonneg u) h
  have h1 := mul_le_mul_of_nonneg_left h' (sq_nonneg p)
  linarith

theorem keepBoth (x y w : ℝ) (hx : x ≤ w) (hy : y ≤ w) :
    x+y ≤ 2*w := by linarith

theorem sameRow (R S t : ℝ) (ht : 0 ≤ t) (hR : t ≤ R) (hS : t ≤ S) :
    t^2 ≤ R*S := by nlinarith

theorem smallErrorCross (a b u v : ℝ) (ha : a ≤ u) (hb : b ≤ u)
    (hv : v ≤ a+b) : v ≤ 2*u := by linarith

theorem oneCrossBound (u v k a b : ℝ) (hu : 0 ≤ u) (hv : 0 ≤ v) (hu' : u ≤ k*a) (hv' : v ≤ k*b) :
    u*v ≤ k^2*(a*b) := by
  have h := mul_le_mul hu' hv' hv (hu.trans hu')
  linarith

theorem mixedBranch (m y q d k a b c : ℝ) (hm : 0 ≤ m) (hq : 0 ≤ q)
    (hy : 0 ≤ y)
    (h₁ : m^4*a ≤ d) (h₂ : c ≤ q*b*y) (h₃ : b ≤ k^2*a) :
    m^4*c ≤ k^2*d*q*y := by
  have p₁ := mul_le_mul_of_nonneg_left h₂ (pow_nonneg hm 4)
  have p₂ := mul_le_mul_of_nonneg_right h₃
    (show 0 ≤ m^4*q*y by positivity)
  have p₃ := mul_le_mul_of_nonneg_right h₁
    (show 0 ≤ k^2*q*y by positivity)
  linarith

theorem resolutionLoss (d b h B : ℝ) (hd : 0 ≤ d) (hb : 0 ≤ b)
    (hh : 0 ≤ h) (hB : 0 ≤ B) : 0 ≤ 4*(d+b+2*B*h) := by positivity

end Replicas

section RedTeam

theorem rampComplement (t : ℝ) : t+(1-t)=1 := by ring

theorem adjacentPosterior (t : ℝ) : 1-(t^2+(1-t)^2)=2*t*(1-t) := by ring

theorem massRecursion (D : ℝ) : (D-1)+D=2*D-1 := by ring

theorem inverseRadii (D : ℝ) (hd : 0 < D) :
    (2-2/D)/2+1 = 2-2/(2*D) := by field_simp; ring

theorem collisionWeight (r : ℝ) (hr : 0 < r) :
    r*(2/r-1/r^2)=2-1/r := by field_simp

theorem totalCollision (D n : ℝ) :
    2*(n+1)-(2-2/D)=2*n+2/D := by ring

theorem sumVariances (a b : ℝ) :
    (a+b)^2+(a-b)^2 = 2*(a^2+b^2) := by ring

theorem noisyPair (e : ℝ) : (1-e)^2+(2*e-e^2)=1 := by ring

theorem conformal (t : ℝ) :
    (1+3*t)*(1+3*t^3)-(1+3*t^2)^2=3*t*(1-t)^2 := by ring

theorem formalBeta : 2-(40:ℝ)*(1/20)=0 := by norm_num

theorem fluxRatio : ((2:ℝ)^2/3)^3=64/27 := by norm_num

theorem twoModes (x y v : ℝ) (h : x^2+y^2=1) :
    2/v*x^2+2/v*y^2 = 2/v := by rw [← mul_add, h, mul_one]

end RedTeam

section Resolution

theorem sameBin (h u : ℝ) (hh : 0 < h) (hu : u ≤ h) :
    max 0 (1-u/h)/h = (h-u)/h^2 := by
  have he := (div_le_iff₀ hh).mpr (show u ≤ 1*h by linarith)
  rw [max_eq_right (by linarith : 0 ≤ 1-u/h)]
  field_simp

theorem separateBins (h u : ℝ) (hh : 0 < h) (hu : h ≤ u) :
    max 0 (1-u/h)/h = 0 := by
  have he := (le_div_iff₀ hh).mpr (show 1*h ≤ u by linarith)
  rw [max_eq_left (by linarith : 1-u/h ≤ 0), zero_div]

theorem smoothedCollision {ι κ : Type} (s : Finset ι) (t : Finset κ)
    (p : ι → ℝ) (u : ι → κ → ℝ) (v : ι → ι → ℝ)
    (hc : ∀ i ∈ s, ∀ j ∈ s, ∑ k ∈ t, u i k*u j k = v i j) :
    ∑ k ∈ t, (∑ i ∈ s, p i*u i k)^2 =
        ∑ i ∈ s, ∑ j ∈ s, p i*p j*v i j := by
  simp only [sq, sum_mul, mul_sum]
  rw [sum_comm]
  apply sum_congr rfl
  intro i hi
  rw [sum_comm]
  apply sum_congr rfl
  intro j hj
  rw [← hc i hi j hj, mul_sum]
  apply sum_congr rfl
  intro k _
  ring

theorem trianglePair (h r : ℝ) (hh : 0 < h) (hr : 0 < r) :
    h/(3*h*r)*(1+4*((1-h/(2*h))*(1-h/(2*r)))) =
    1/r-h/(3*r^2) := by
  field_simp
  ring

theorem triangleCost (h r : ℝ) (hh : 0 ≤ h) (hr : 0 < r) (hx : h ≤ r) :
    2/3 ≤ r*(1/r-h/(3*r^2)) ∧ r*(1/r-h/(3*r^2)) ≤ 1 := by
  constructor <;> field_simp <;> linarith

theorem shiftedLoss (u v x y c : ℝ) (hu : u ≤ v+x)
    (hv : v ≤ c*y) : u ≤ x+c*y := by linarith

theorem shiftExponent (c h r t : ℝ) (hc : 0 ≤ c) (hh : 0 ≤ h)
    (hs : h ≤ r) (ht : 8*c*r^2 ≤ t) : c*(r+h)^2-t ≤ -t/2 := by
  have h₁ := mul_le_mul_of_nonneg_left
    (show (r+h)^2 ≤ 4*r^2 by nlinarith) hc
  linarith

theorem levelGrid (k n a b m : ℝ) (hk : k ≤ b*m)
    (hn : k*n ≤ a*m) : k*(1+n) ≤ (a+b)*m := by linarith

end Resolution

section LowerOnly

theorem lowerOnlyConstants :
    (48:ℝ)/2^11 < 1/8 ∧ (2:ℝ)^11/2^18 = 1/128 ∧
      3/16-(8:ℝ)/2^18 > 1/8 := by norm_num

theorem weightedQuietLow (u x e : ℝ) (hu : 3/16 ≤ u)
    (he : e ≤ 8/2^18) (hx : u ≤ x+e) : 1/8 < x := by linarith

theorem weightedQuietHigh (u x e : ℝ) (hu : u ≤ 13/16)
    (he : e ≤ 8/2^18) (hx : x ≤ u+e) : 1/8 < 1-x := by linarith

theorem weightedPointHigh (u e : ℝ) (he : e ≤ (1+u)/128)
    (hu : 1 ≤ u+e) : 3/4 < u := by linarith

theorem weightedPointLow (u e : ℝ) (he : e ≤ (1+u)/128)
    (hu : u ≤ e) : u < 1/4 := by linarith

theorem shiftedHighCentre (u v : ℝ) (hu : 3/4-1/16 ≤ v)
    (hv : v/2 ≤ 3*u/4) : 11/24 ≤ u ∧ 1/16 ≤ u-1/4 := by
  constructor <;> linarith

theorem shiftedLowCentre (u : ℝ) (hu : 3*u/4 ≤ 1/4) :
    u ≤ 1/3 ∧ 1/16 ≤ 3/4-u := by constructor <;> linarith

theorem weightedRecurrence (u e m l : ℝ) (he : 0 ≤ e) (hl : 0 ≤ l)
    (hm : m ≤ (7/4)*l) (hu : u ≤ 2^11*e*m) : u ≤ 2^12*e*l := by
  linarith [mul_le_mul_of_nonneg_left hm he, mul_nonneg he hl]

theorem chargedSquares {ι : Type} (s : Finset ι) (x y : ι → ℝ) (a : ℝ)
    (hx : ∀ i ∈ s, x i ≤ y i*a) : ∑ i ∈ s, x i ≤ a*(∑ i ∈ s, y i) := by
  rw [mul_comm, sum_mul]
  exact sum_le_sum hx

theorem removedSquared (l z x e W A c M : ℝ) (hM : 0 < M)
    (hl : 0 ≤ l) (hA : 0 ≤ A) (hx : x^2 ≤ l*z)
    (hz : z ≤ 5*A/(4*M)) (hl' : l ≤ 6*e*W/c) :
    x^2 ≤ 15*e/(2*c)*(W*A/M) := by
  apply hx.trans
  apply (mul_le_mul_of_nonneg_left hz hl).trans
  apply (mul_le_mul_of_nonneg_right hl' (show 0 ≤ 5*A/(4*M) by positivity)).trans
  exact le_of_eq (by ring)

theorem oneLabelSegments (x k m a e : ℝ) (hm : 0 < m)
    (hk : k ≤ a*m/8) (hx : x ≤ k*(5/(4*m))+e) :
    x ≤ 5*a/32+e := by
  have h : k*(5/(4*m)) ≤ 5*a/32 := by field_simp; linarith
  linarith

theorem retainPairs (x y z a e : ℝ) (he : e ≤ 3*a/32)
    (hx : x ≤ a/4) (hy : y ≤ 5*a/32+e)
    (hz : a ≤ x+y+z) : a/2 ≤ z := by linarith

theorem pairedCard (a m n e : ℝ) (hm : 0 < m) (he : e ≤ 3*a/16)
    (hn : a/2 ≤ n*(5/(4*m))+e) : a*m/4 ≤ n := by
  have h : 5*a/16 ≤ n*(5/(4*m)) := by linarith
  field_simp at h
  linarith

theorem pairedFees (a m n c W t z : ℝ)
    (hm : 0 < m) (hc : 0 < c) (hW : 0 < W) (ht : 0 ≤ t) (hz : 0 < z)
    (hn : a*m/4 ≤ n) :
    a*c*t/(1024*z) ≤ W/m*(n*(c/W*(t/(256*z)))) := by
  apply le_trans _ (mul_le_mul_of_nonneg_left
    (mul_le_mul_of_nonneg_right hn (show 0 ≤ c/W*(t/(256*z)) by positivity))
    (show 0 ≤ W/m by positivity))
  field_simp
  exact le_of_eq (by ring)

end LowerOnly

section OppositeTilts

theorem oppositeCauchy {ι : Type} (s : Finset ι) (p u v : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) :
    (∑ i ∈ s, p i*(u i*v i))^2 ≤
      (∑ i ∈ s, p i*u i^2)*(∑ i ∈ s, p i*v i^2) := by
  exact sum_sq_le_sum_mul_sum_of_sq_le_mul s
    (f := fun i => p i*u i^2) (g := fun i => p i*v i^2)
    (r := fun i => p i*(u i*v i))
    (fun i hi => mul_nonneg (hp i hi) (sq_nonneg _))
    (fun i hi => mul_nonneg (hp i hi) (sq_nonneg _))
    (fun _ _ => by ring_nf; exact le_rfl)

theorem boundaryModulus (x r : ℝ) (hx : 0 < x) (hr : 2*x ≤ r) :
    3 ≤ r^2/x^2-1 := by
  have h : 4 ≤ r^2/x^2 := by
    apply (le_div_iff₀ (by positivity : 0 < x^2)).mpr
    nlinarith
  linarith

theorem fourthRemainder (a u : ℝ) (ha : 0 ≤ a) (hu : u ≤ 1/4) :
    32*a/(1-u) ≤ 43*a := by
  apply (div_le_iff₀ (show 0 < 1-u by linarith)).mpr
  nlinarith

theorem pairNorm (x u v : ℝ) (h : u^2+v^2=1) :
    (1+x*u)^2+(x*v)^2 = 1+2*x*u+x^2 := by
  linarith [congrArg (fun a => x^2*a) h]

theorem pairAngular (x c d : ℝ) (hx : 0 ≤ x)
    (hc : c ≤ d) (hd : 1 ≤ 2*d^2) :
    1+2*c*x+x^2 ≤ 1+2*d*x+2*d^2*x^2 := by
  linarith [mul_le_mul_of_nonneg_right hc hx,
    mul_le_mul_of_nonneg_right hd (sq_nonneg x)]

theorem pairLoss (x y c d : ℝ) (h : y ≤ 2*d*x) :
    y/2-c*x ≤ (d-c)*x := by linarith

theorem pairFourth (x y c : ℝ) (h : y ≤ 2*c*x+x^2) :
    y/2-c*x ≤ x^2/2 := by linarith

theorem evenDisk (a b t h v f r : ℝ)
    (hh : h ≤ -(v/2+f)*t^2+r*t^4)
    (hu : b ≤ (a+f)*t^2) :
    h+b ≤ -(v/2-a)*t^2+r*t^4 := by linarith

theorem radiusPayment (r a d : ℝ) (hr : 0 < r) (ha : a ≤ d*r^3) :
    r*a/r^4 ≤ d := by
  apply (div_le_iff₀ (by positivity : 0 < r^4)).mpr
  linarith [mul_le_mul_of_nonneg_left ha hr.le]

theorem quadraticWindow (t d a b c y : ℝ)
    (hb : 0 ≤ b) (hs : t^2 ≤ y) (ha : a+b*y ≤ d/2-c) :
    -(d/2-a)*t^2+b*t^4 ≤ -c*t^2 := by
  have h := mul_le_mul_of_nonneg_left hs hb
  have h' : a+b*t^2 ≤ d/2-c := by linarith
  linarith [mul_le_mul_of_nonneg_right h' (sq_nonneg t)]

end OppositeTilts

section RawTriples

def abnormal {α : Type} (c d u v : α) : Prop :=
  (u ≠ c ∧ v ≠ d) ∨ (u ≠ c ∧ u = d) ∨ (v ≠ d ∧ v = c)

theorem crossConflict {α : Type} (c d u v : α) (h : c ≠ d) :
    abnormal c d u v ∨ abnormal c d v u := by
  by_cases hc : u = c
  · exact Or.inr (Or.inr (Or.inr ⟨fun hu => h (hc.symm.trans hu), hc⟩))
  by_cases hd : u = d
  · exact Or.inl (Or.inr (Or.inl ⟨hc, hd⟩))
  by_cases hv : v = d
  · exact Or.inr (Or.inl ⟨fun hh => h (hh.symm.trans hv), hd⟩)
  exact Or.inl (Or.inl ⟨hc, hv⟩)

theorem distinctCosts (e p : ℝ) :
    (2*e)^2+2*(2*e)*(p+e) = 8*e^2+4*e*p := by ring

theorem compareThree (a b c e : ℝ) (ha : a ≤ 2*e)
    (hb : b ≤ 2*e) (hc : c ≤ 2*e) : (a+b+c)/2 ≤ 3*e := by linarith

theorem twoSwaps (a b p e m x y z t : ℝ)
    (hx : x ≤ p+8*e) (hy : y ≤ a*(8*e^2+4*e*m))
    (hz : z ≤ b*(8*e^2+4*e*m)) (ht : t ≤ x+y+z) :
    t ≤ p+8*e+(a+b)*(8*e^2+4*e*m) := by linarith

theorem criticalMedian (m q e p : ℝ) (hm : 0 < m)
    (he : 0 ≤ e) (hq : e ≤ q) (hp : p ≤ 5/(4*m)) :
    8*e^2+4*p*e ≤ 8*q*(q+1/m) := by
  have h₁ : 4*p*e ≤ 5*e/m := by
    apply (mul_le_mul_of_nonneg_right
      (mul_le_mul_of_nonneg_left hp (show (0:ℝ) ≤ 4 by norm_num)) he).trans
    exact le_of_eq (by ring)
  have h₂ : 5*e/m ≤ 8*q/m := by
    apply div_le_div_of_nonneg_right _ hm.le
    linarith
  have h₃ : 8*q*(q+1/m) = 8*q^2+8*q/m := by ring
  rw [h₃]
  nlinarith

theorem combineSwaps (x y z k : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (hk : x ≤ k) (ha : y ≤ k) (hb : z ≤ k) :
    x*max y z ≤ k^2 := by
  rw [sq]
  exact mul_le_mul hk (max_le ha hb) (hy.trans (le_max_left _ _)) (hx.trans hk)

end RawTriples

end Action184

#print axioms Action184.halfSplit
#print axioms Action184.supportHalf
#print axioms Action184.priorMean
#print axioms Action184.posteriorError
#print axioms Action184.uniformShare
#print axioms Action184.rejectBound
#print axioms Action184.varianceStep
#print axioms Action184.centralKernel
#print axioms Action184.flankKernel
#print axioms Action184.subtractRetained
#print axioms Action184.positiveSum
#print axioms Action184.mixtureSquares
#print axioms Action184.boxShift
#print axioms Action184.dyadicGap
#print axioms Action184.budgetScale
#print axioms Action184.smallBudget
#print axioms Action184.highFraction
#print axioms Action184.lowFraction
#print axioms Action184.coveringError
#print axioms Action184.lowValue
#print axioms Action184.highValue
#print axioms Action184.newLowMean
#print axioms Action184.newHighMean
#print axioms Action184.descendGapHigh
#print axioms Action184.descendGapLow
#print axioms Action184.sineSmallCost
#print axioms Action184.potRange
#print axioms Action184.potSmall
#print axioms Action184.potLarge
#print axioms Action184.potCross
#print axioms Action184.stepRearrange
#print axioms Action184.singleFrequency
#print axioms Action184.telescopingDebit
#print axioms Action184.frequencyBudget
#print axioms Action184.abstractDescent
#print axioms Action184.chooseLevel
#print axioms Action184.thinLevel
#print axioms Action184.coreMass
#print axioms Action184.maximalCoverCost
#print axioms Action184.keptLength
#print axioms Action184.labelCard
#print axioms Action184.avgUpper
#print axioms Action184.weightSum
#print axioms Action184.manyCosts
#print axioms Action184.solveBudget
#print axioms Action184.highSet
#print axioms Action184.kernelBudget
#print axioms Action184.upperEnvelope
#print axioms Action184.retainedHeight
#print axioms Action184.midpointSquare
#print axioms Action184.smallBallTransfer
#print axioms Action184.doublingWidth
#print axioms Action184.trapezoidVariance
#print axioms Action184.realPressureBudget
#print axioms Action184.transformCenter
#print axioms Action184.diskRealPart
#print axioms Action184.coneDrop
#print axioms Action184.feePositive
#print axioms Action184.diskSigned
#print axioms Action184.angularPositivePart
#print axioms Action184.fisherPositivePart
#print axioms Action184.fisherScale
#print axioms Action184.scaleCost
#print axioms Action184.scaledSlopeCost
#print axioms Action184.schurFinite
#print axioms Action184.kernelLeftHS
#print axioms Action184.fourKernelFinite
#print axioms Action184.coneOfErrors
#print axioms Action184.fourBridge
#print axioms Action184.crossMoment
#print axioms Action184.posteriorRatio
#print axioms Action184.mixedFourthMoment
#print axioms Action184.keepBoth
#print axioms Action184.sameRow
#print axioms Action184.smallErrorCross
#print axioms Action184.oneCrossBound
#print axioms Action184.mixedBranch
#print axioms Action184.resolutionLoss
#print axioms Action184.rampComplement
#print axioms Action184.adjacentPosterior
#print axioms Action184.massRecursion
#print axioms Action184.inverseRadii
#print axioms Action184.collisionWeight
#print axioms Action184.totalCollision
#print axioms Action184.sumVariances
#print axioms Action184.noisyPair
#print axioms Action184.conformal
#print axioms Action184.formalBeta
#print axioms Action184.fluxRatio
#print axioms Action184.twoModes
#print axioms Action184.sameBin
#print axioms Action184.separateBins
#print axioms Action184.smoothedCollision
#print axioms Action184.trianglePair
#print axioms Action184.triangleCost
#print axioms Action184.shiftedLoss
#print axioms Action184.shiftExponent
#print axioms Action184.levelGrid
#print axioms Action184.lowerOnlyConstants
#print axioms Action184.weightedQuietLow
#print axioms Action184.weightedQuietHigh
#print axioms Action184.weightedPointHigh
#print axioms Action184.weightedPointLow
#print axioms Action184.shiftedHighCentre
#print axioms Action184.shiftedLowCentre
#print axioms Action184.weightedRecurrence
#print axioms Action184.chargedSquares
#print axioms Action184.removedSquared
#print axioms Action184.oneLabelSegments
#print axioms Action184.retainPairs
#print axioms Action184.pairedCard
#print axioms Action184.pairedFees
#print axioms Action184.oppositeCauchy
#print axioms Action184.boundaryModulus
#print axioms Action184.fourthRemainder
#print axioms Action184.pairNorm
#print axioms Action184.pairAngular
#print axioms Action184.pairLoss
#print axioms Action184.pairFourth
#print axioms Action184.evenDisk
#print axioms Action184.radiusPayment
#print axioms Action184.quadraticWindow
#print axioms Action184.crossConflict
#print axioms Action184.distinctCosts
#print axioms Action184.compareThree
#print axioms Action184.twoSwaps
#print axioms Action184.criticalMedian
#print axioms Action184.combineSwaps
