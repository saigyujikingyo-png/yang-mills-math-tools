import Mathlib.Analysis.MeanInequalities
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Nat.Factorial.Basic
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- CLR. Finite inequalities only. The original field, the Hilbert lattice,
   limits of insertions and regular conditional laws are treated in README.md. -/
noncomputable section
namespace Column241
open Finset
variable {ι κ : Type*}

section Cylinder
theorem weightedError (s : Finset ι) (w p f : ι → ℝ)
    (hp : ∀ i ∈ s, w i ≤ p i) :
    ∑ i ∈ s, w i * (f i)^2 ≤ ∑ i ∈ s, p i * (f i)^2 :=
  sum_le_sum fun i hi => mul_le_mul_of_nonneg_right (hp i hi) (sq_nonneg _)

theorem thresholdLeft {x y c d : ℝ} (hd : 0 ≤ d)
    (hx : x ≤ c-d) (hy : c ≤ y) : d^2 ≤ (x-y)^2 := by
  have h := pow_le_pow_left₀ hd (show d ≤ y-x by linarith) 2
  nlinarith

theorem thresholdRight {x y c d : ℝ} (hd : 0 ≤ d)
    (hx : c+d ≤ x) (hy : y ≤ c) : d^2 ≤ (x-y)^2 :=
  pow_le_pow_left₀ hd (by linarith) 2

theorem averageMoment {p n a d : ℝ} (hn : 0 < n)
    (hp : 0 ≤ p) (h : n^2 * d ≤ n*p + (n^2-n)*p*a^2) :
    d - p*a^2 ≤ p/n := by
  apply (le_div_iff₀ hn).2
  apply le_of_mul_le_mul_right _ hn
  nlinarith [mul_nonneg (mul_nonneg hn.le hp) (sq_nonneg a)]

theorem testTwoParts {x y q a b : ℝ}
    (h : |x-y| ≤ a) (h' : |y-q| ≤ b) : |x-q| ≤ a+b := by
  rw [abs_le] at *
  constructor <;> linarith

theorem projectionSupport {a b : ℝ} (h : 0 < a) (h' : a ≤ b) : 0 < b := h.trans_le h'

theorem positiveRectangle (s : Finset ι) (f : ι → ℝ)
    (hf : ∀ i ∈ s, 0 ≤ f i) (i : ι) (hi : i ∈ s) (hp : 0 < f i) :
    0 < ∑ a ∈ s, f a :=
  lt_of_lt_of_le hp (single_le_sum hf hi)

theorem cycleWitness (s : Finset ι) (f g : ι → ℝ)
    (b : ι → ι → ℝ) (hf : ∀ i ∈ s, 0 ≤ f i) (hg : ∀ i ∈ s, 0 ≤ g i)
    (hb : ∀ i ∈ s, ∀ j ∈ s, 0 < b i j)
    (u v : ι) (hu : u ∈ s) (hv : v ∈ s)
    (hf' : 0 < f u) (hg' : 0 < g v) :
    0 < ∑ i ∈ s, ∑ j ∈ s, f i * b i j * g j * b j i := by
  have h₀ (i : ι) (hi : i ∈ s) (j : ι) (hj : j ∈ s) :
      0 ≤ f i * b i j * g j * b j i :=
    mul_nonneg (mul_nonneg (mul_nonneg (hf i hi)
      (hb i hi j hj).le) (hg j hj)) (hb j hj i hi).le
  exact positiveRectangle s _ (fun i hi => sum_nonneg (h₀ i hi)) u hu
    (positiveRectangle s _ (h₀ u hu) v hv
      (mul_pos (mul_pos (mul_pos hf' (hb u hu v hv)) hg') (hb v hv u hu)))

theorem gapPositions {b t : ℝ} (h : b < t/2) :
    0 < t/2-b ∧ b+(t/2-b)+b+(t/2-b)=t := by
  constructor <;> linarith
end Cylinder

section Words
theorem equalityAtMultiple {β : Type*} (u : ℕ → β) (d N : ℕ)
    (hd : d ∣ N) (h : ∀ i ≤ N, u i = u (i+d)) : u 0 = u N := by
  have haux (m : ℕ) (hm : d*m ≤ N) : u 0 = u (d*m) := by
    induction m with
    | zero => simp
    | succ m ih =>
      rw [Nat.mul_succ] at hm ⊢
      have hm' : d*m ≤ N := le_trans (Nat.le_add_right _ _) hm
      exact (ih hm').trans (h _ hm')
  obtain ⟨m, rfl⟩ := hd
  exact haux m le_rfl

theorem noReturn {β : Type*} (u : ℕ → β) (M d : ℕ)
    (h₁ : 0 < d) (h₂ : d ≤ M) (h₃ : u 0 ≠ u M.factorial) :
    ¬(∀ i ≤ M.factorial, u i = u (i+d)) :=
  fun h => h₃ (equalityAtMultiple u d M.factorial (Nat.dvd_factorial h₁ h₂) h)

theorem rareWord {M p : ℝ} (hM : 0 < M) (h : M*p ≤ 1) :
    p ≤ 1/M := (le_div_iff₀ hM).2 (by linarith)

theorem fewHeavy (s : Finset ι) (p : ι → ℝ) (L : ℝ) (hL : 0 < L)
    (h : ∀ i ∈ s, 1/L ≤ p i) (ht : ∑ i ∈ s, p i ≤ 1) :
    (s.card : ℝ) ≤ L := by
  have h' : ∑ _i ∈ s, (1 : ℝ) ≤ ∑ i ∈ s, L * p i := by
    apply sum_le_sum
    intro i hi
    have t := (div_le_iff₀ hL).mp (h i hi)
    linarith
  rw [← Finset.mul_sum] at h'
  simpa using h'.trans (show L * ∑ i ∈ s, p i ≤ L from by
    nlinarith)

theorem heavyUnion (s : Finset ι) (p : ι → ℝ) (M L : ℝ)
    (hM : 0 < M) (hL : (s.card : ℝ) ≤ L)
    (h : ∀ i ∈ s, M*p i ≤ 1) : ∑ i ∈ s, p i ≤ L/M := by
  apply (le_div_iff₀ hM).2
  rw [Finset.sum_mul]
  have h' : ∑ i ∈ s, p i * M ≤ ∑ _i ∈ s, (1 : ℝ) :=
    sum_le_sum fun i hi => by linarith [h i hi]
  simpa using h'.trans (show ∑ _i ∈ s, (1 : ℝ) ≤ L by simpa)

theorem localTail {q α loss tail : ℝ} (hq : 0 < q)
    (h : α ≤ loss + q * tail) : (α-loss)/q ≤ tail :=
  (div_le_iff₀ hq).2 (by linarith)

theorem atLeastAtoms {mass count L : ℝ} (hL : 0 < L)
    (h : mass ≤ count / L) : mass * L ≤ count :=
  (le_div_iff₀ hL).mp h
end Words

section Towers
theorem sumDrop (u e : ℕ → ℝ) (n : ℕ)
    (h : ∀ i < n, e i ≤ u (i+1)-u i) :
    ∑ i ∈ range n, e i ≤ u n - u 0 := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [sum_range_succ]
    have h' := ih fun i hi => h i (Nat.lt_succ_of_lt hi)
    linarith [h n (Nat.lt_succ_self n)]

theorem nestedResidual (u e : ℕ → ℝ) (n : ℕ) (δ : ℝ)
    (h₀ : 0 ≤ u 0) (hn : u n ≤ δ)
    (h : ∀ i < n, e i ≤ u (i+1)-u i) : ∑ i ∈ range n, e i ≤ δ := by
  linarith [sumDrop u e n h]

theorem finiteProjection (s : Finset ι) (p f : ι → ℝ) (a b : ℝ)
    (h : ∑ i ∈ s, p i * (f i-a) = 0) :
    ∑ i ∈ s, p i * (f i-b)^2 = (∑ i ∈ s, p i * (f i-a)^2) +
      (∑ i ∈ s, p i) * (a-b)^2 := by
  calc
    _ = ∑ i ∈ s, (p i * (f i-a)^2 +
        p i * (a-b)^2 + p i * (f i-a) * (2*(a-b))) := by
      apply sum_congr rfl
      intro i _
      ring
    _ = _ := by rw [sum_add_distrib, sum_add_distrib, ← sum_mul, ← sum_mul, h, zero_mul, add_zero]

theorem twoWalls (s : Finset ι) (a b e : ι → ℝ)
    (ha : ∀ i ∈ s, a i ≤ e i) (hb : ∀ i ∈ s, b i ≤ e i) :
    ∑ i ∈ s, (a i+b i) ≤ 2 * ∑ i ∈ s, e i := by
  rw [sum_add_distrib]
  linarith [sum_le_sum ha, sum_le_sum hb]

theorem scaleDefect {width k c e δ : ℝ} (h : c*k ≤ width)
    (hk : 0 < k) (hc : 0 < c) (he : 0 ≤ e)
    (hδ : width^2*e ≤ 2*δ) : k^2*e ≤ 2*δ/c^2 := by
  apply (le_div_iff₀ (by positivity)).2
  have h' := mul_le_mul_of_nonneg_right (pow_le_pow_left₀
    (show 0 ≤ c*k by positivity) h 2) he
  nlinarith

theorem conditionalMarkov {x a p : ℝ} (ha : 0 < a) (h : p*a ≤ x) :
    p ≤ x/a := (le_div_iff₀ ha).2 h

theorem posteriorMass {p a d t : ℝ} (h : p ≤ a+d+t) :
    p-d-t ≤ a := by linarith

theorem posteriorLower {p b z w δ m : ℝ} (hb : b ≤ p)
    (hm : m ≤ z) (hp : 0 ≤ p) (hm' : 0 ≤ m)
    (h : |w-p*z| ≤ δ) : b*m-δ ≤ w := by
  have h' := mul_le_mul hb hm hm' hp
  rw [abs_le] at h
  linarith

theorem differenceSquare (a b : ℝ) : (a-b)^2 ≤ 2*(a^2+b^2) := by
  nlinarith [sq_nonneg (a+b)]

theorem vectorLeak (s : Finset ι) (x f : ι → ℝ)
    (hx : ∑ i ∈ s, (x i)^2 = 1) :
    (∑ i ∈ s, x i*f i)^2 ≤ ∑ i ∈ s, (f i)^2 := by
  simpa only [hx, one_mul] using Finset.sum_mul_sq_le_sq_mul_sq s x f

theorem spectralBound {d e k a p : ℝ} (hk : 0 < k) (ha : 0 < a)
    (he : e*k^2 ≤ d) (hp : p*(a/k^2) ≤ e) : p ≤ d/a := by
  apply (le_div_iff₀ ha).2
  have h : p*a/k^2 ≤ e := by rw [mul_div_assoc]; exact hp
  exact ((div_le_iff₀ (by positivity)).mp h).trans he

theorem rankSurvival {z u v e : ℝ}
    (hu : z ≤ u) (he : 2*e < z)
    (h : u ≤ v+2*e) : 0 < v := by linarith

theorem pairSurvival {r e d θ : ℝ} (ht : 0 < θ)
    (h : 4*e < θ*r) (h' : r ≤ d) : 4*e < θ*d := by
  linarith [mul_le_mul_of_nonneg_left h' ht.le]
end Towers

section Likelihood
theorem independentMatch (s : Finset ι) (p q : ι → ℝ) (t : ℝ)
    (hi : ∀ i ∈ s, p i ≤ t) (hq : ∀ i ∈ s, 0 ≤ q i)
    (ht : 0 ≤ t) (h : ∑ i ∈ s, q i ≤ 1) :
    ∑ i ∈ s, p i*q i ≤ t := by
  calc
    _ ≤ ∑ i ∈ s, t * q i :=
      sum_le_sum fun i h' => mul_le_mul_of_nonneg_right (hi i h') (hq i h')
    _ = _ := (Finset.mul_sum _ _ _).symm
    _ ≤ _ := by nlinarith

theorem trueMass {p a b c d : ℝ} (hp : 0 ≤ p)
    (h : a ≤ b+c) (ht : p*c ≤ d) : p*a-d ≤ p*b := by
  linarith [mul_le_mul_of_nonneg_left h hp]

theorem likelihoodTest {a b c t e : ℝ} (h : a ≤ b + c)
    (hg : c ≤ e*t) : a-e*t ≤ b := by linarith

theorem twoErrors {a b c r : ℝ} (h : a ≤ b + c)
    (hc : c ≤ r) : a-r ≤ b := by linarith
end Likelihood

section OpenSegment

theorem localAverage {n a q : ℝ} (hn : 0 < n)
    (ha : n^2*a ≤ n+(n^2-n)*q) : a - 2*q + q ≤ (1-q)/n := by
  apply (le_div_iff₀ hn).mpr
  apply le_of_mul_le_mul_right _ hn
  nlinarith

theorem smallKernel (s : Finset ι) (v w k : ι → ℝ) {d : ℝ}
    (hd : 0 < d) (hv : ∀ i ∈ s, 0 ≤ v i)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hk : ∀ i ∈ s, v i ≤ k i) :
    d * ∑ i ∈ s, v i ≤ (∑ i ∈ s, v i * w i) +
      d * ∑ i ∈ s, (if w i < d then k i else 0) := by
  rw [mul_sum, mul_sum, ← sum_add_distrib]
  refine sum_le_sum fun i hi => ?_
  split_ifs with h
  · exact le_add_of_nonneg_of_le (mul_nonneg (hv i hi) (hw i hi))
      (mul_le_mul_of_nonneg_left (hk i hi) hd.le)
  · rw [mul_zero, add_zero, mul_comm d]
    exact mul_le_mul_of_nonneg_left (le_of_not_gt h) (hv i hi)

theorem largeKernel (s : Finset ι) (v w k : ι → ℝ) {L : ℝ}
    (hL : 0 < L) (hv : ∀ i ∈ s, 0 ≤ v i)
    (hk : ∀ i ∈ s, v i ≤ k i) :
    (∑ i ∈ s, v i * w i) ≤ L * (∑ i ∈ s, v i) +
      ∑ i ∈ s, (if L < w i then k i * w i else 0) := by
  rw [mul_sum, ← sum_add_distrib]
  refine sum_le_sum fun i hi => ?_
  split_ifs with h
  · exact le_add_of_nonneg_of_le (mul_nonneg hL.le (hv i hi))
      (mul_le_mul_of_nonneg_right (hk i hi) (hL.trans h).le)
  · rw [add_zero, mul_comm L]
    exact mul_le_mul_of_nonneg_left (le_of_not_gt h) (hv i hi)

theorem markedDiagonal {p n a : ℝ} (hn : 0 < n) (hp : 0 < p)
    (h : n^2 * (p*a) ≤ 4*n) : a ≤ 4/(n*p) := by
  apply (le_div_iff₀ (mul_pos hn hp)).mpr
  apply le_of_mul_le_mul_right _ hn
  nlinarith
end OpenSegment

section Reversal
theorem reverseEdge {R : Type*} [CommRing R] (u v l r : R) (h : v*u=1) :
    -v*(r-u*l) = l-v*r := by
  rw [neg_mul, mul_sub, ← mul_assoc, h, one_mul]
  ring

theorem doubleReverse {R : Type*} [CommRing R] (u v t : R) (h : u*v=1) :
    -u*(-v*t) = t := by
  rw [← mul_assoc, neg_mul_neg, h, one_mul]

theorem recurrenceUnique {R : Type*} [CommRing R] [IsDomain R]
    {a x y b : R} (ha : 1 - a ≠ 0)
    (hx : x = a*x+b) (hy : y = a*y+b) : x = y := by
  have hp : (1-a)*(x-y) = 0 := by
    calc
      _ = (x-(a*x+b)) - (y-(a*y+b)) := by ring
      _ = 0 := by simp only [← hx, ← hy, sub_self]
  exact sub_eq_zero.mp ((mul_eq_zero.mp hp).resolve_left ha)

theorem gaussianFourth {a b : ℝ} (h : a ≤ b) (ha : 0 ≤ a) :
    3*a^2 ≤ 3*b^2 := by nlinarith

theorem heatDirection {x : ℝ} : 2*(1-Real.exp (-x)) ≤ 2*x := by
  linarith [Real.add_one_le_exp (-x)]
end Reversal

#print axioms weightedError
#print axioms thresholdLeft
#print axioms thresholdRight
#print axioms averageMoment
#print axioms testTwoParts
#print axioms projectionSupport
#print axioms positiveRectangle
#print axioms cycleWitness
#print axioms gapPositions
#print axioms equalityAtMultiple
#print axioms noReturn
#print axioms rareWord
#print axioms fewHeavy
#print axioms heavyUnion
#print axioms localTail
#print axioms atLeastAtoms
#print axioms sumDrop
#print axioms nestedResidual
#print axioms finiteProjection
#print axioms twoWalls
#print axioms scaleDefect
#print axioms conditionalMarkov
#print axioms posteriorMass
#print axioms posteriorLower
#print axioms differenceSquare
#print axioms vectorLeak
#print axioms spectralBound
#print axioms rankSurvival
#print axioms pairSurvival
#print axioms independentMatch
#print axioms trueMass
#print axioms likelihoodTest
#print axioms twoErrors
#print axioms localAverage
#print axioms smallKernel
#print axioms largeKernel
#print axioms markedDiagonal
#print axioms reverseEdge
#print axioms doubleReverse
#print axioms recurrenceUnique
#print axioms gaussianFourth
#print axioms heatDirection

end Column241
