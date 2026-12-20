import Mathlib.Analysis.Real.Sqrt
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- DDR. Finite sums and scalar deductions. The conditional and operator steps
   are given in README.md. The indices ι and κ may have different types. -/
noncomputable section
namespace Drift198
open Finset
variable {ι κ : Type*}

section Collar

theorem crossedLoss (a b c d t : ℝ) (h : a - b < t) (k : c - d < t) :
    a - d < t ∨ c - b < t := by
  by_cases l : a - d < t
  · exact Or.inl l
  · exact Or.inr (by linarith)

theorem bayesReversal (p q x y : ℝ) (hp : 0 < p) (hq : 0 < q)
    (hx : 0 < x) (hy : 0 < y) :
    (p/q)/(x/y) = (p/x)/(q/y) := by field_simp

theorem fourBays (k x y q : ℝ) (hx : 0 < x) (hy : 0 < y) (hq : 0 < q) :
    k/q = (x/y)*(k/x)*(y/q) := by field_simp

theorem twoNegatives (k x y q t U : ℝ) (hx : t ≤ x-y)
    (hk : -U ≤ k-x) (hq : -U ≤ y-q) : t-2*U ≤ k-q := by linarith

theorem fourThreshold (a b c d t U : ℝ) (h : 10*U < t)
    (ha : a < t/5) (hb : b < t/5) (hc : c < t/5) (hd : d < t/5) :
    a+b+c+d < t-2*U := by linarith

theorem finiteVariance (s : Finset ι) (p x : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hn : ∑ i ∈ s, p i = 1) :
    (∑ i ∈ s, p i*x i)^2 ≤ ∑ i ∈ s, p i*x i^2 := by
  let a := ∑ i ∈ s, p i*x i
  have h : 0 ≤ ∑ i ∈ s, (p i*x i^2-2*a*(p i*x i)+p i*a^2) := by
    apply sum_nonneg
    intro i hi
    nlinarith [mul_nonneg (hp i hi) (sq_nonneg (x i-a))]
  rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, ← sum_mul, hn] at h
  change 0 ≤ (∑ i ∈ s, p i*x i^2)-2*a*a+1*a^2 at h
  change a^2 ≤ _
  nlinarith

theorem fourthPower (s : Finset ι) (p x : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hn : ∑ i ∈ s, p i = 1) :
    (∑ i ∈ s, p i*x i)^4 ≤ ∑ i ∈ s, p i*x i^4 := by
  have h := finiteVariance s p x hp hn
  have h' := finiteVariance s p (fun i => x i^2) hp hn
  simp only [← pow_mul] at h'
  exact le_trans (by rw [show 4 = 2*2 by rfl, pow_mul]
                     simpa only [sq] using mul_self_le_mul_self (sq_nonneg _) h) h'

theorem cutIdentity (x y a b : ℝ) :
    x*a-y*b = x*(a-b)+b*(x-y) := by ring

theorem cutBound (x y a b : ℝ) :
    (x*a-y*b)^2 ≤ 2*x^2*(a-b)^2+2*b^2*(x-y)^2 := by
  nlinarith only [sq_nonneg (x*(a-b)-b*(x-y))]

theorem neighborReplace (x y : ℝ) :
    x^2 ≤ 2*y^2+2*(x-y)^2 := by nlinarith [sq_nonneg (x-2*y)]

theorem triangleCharge (x y z : ℝ) :
    (x+y+z)^2 ≤ 3*(x^2+y^2+z^2) := by
  nlinarith [sq_nonneg (x-y), sq_nonneg (x-z), sq_nonneg (y-z)]

theorem splitMetric (u a b : ℝ) :
    ((1-u)*a+u*b)^2 ≤ (2*(1-u)^2+18*u^2)*(a^2/2+b^2/18) := by
  nlinarith only [sq_nonneg (9*u*a-(1-u)*b)]

theorem angularLower (u : ℝ) :
    9/5 ≤ 2*(1-u)^2+18*u^2 := by nlinarith only [sq_nonneg (10*u-1)]

theorem angularUpper (u : ℝ) (h : 0 ≤ u) (hu : u ≤ 1) :
    2*(1-u)^2+18*u^2 ≤ 18 := by nlinarith

theorem angleChange (u : ℝ) (h : u < 1) :
    (3/(1-u)^2)/(6*(1+(3*u/(1-u))^2))=1/(2*(1-u)^2+18*u^2) := by
  have hv : 0 < 2*(1-u)^2+18*u^2 := by linarith [angularLower u]
  have h1 : 0 < 1-u := by linarith
  have h2 : 0 < 1+(3*u/(1-u))^2 := by positivity
  field_simp
  ring

end Collar

section Positive

theorem scalarSquare (x y w : ℝ) (hw : 0 ≤ w) :
    2*w*x*y ≤ w*x^2+w*y^2 := by nlinarith [mul_nonneg hw (sq_nonneg (x-y))]

theorem firstDefect (f a v : ℝ) (ha : 0 < a) :
    f^2/a-2*f*v+a*v^2 = (f-a*v)^2/a := by field_simp; ring

theorem cauchyBlock (s : Finset ι) (p a f : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (ha : ∀ i ∈ s, 0 < a i)
    (A : ℝ) (hA : ∑ i ∈ s, p i*a i = A) (hpos : 0 < A) :
    (∑ i ∈ s, p i*f i)^2/A ≤ ∑ i ∈ s, p i*(f i^2/a i) := by
  let v := (∑ i ∈ s, p i*f i)/A
  have h : 0 ≤ ∑ i ∈ s, (p i*(f i^2/a i)-2*v*(p i*f i)+p i*a i*v^2) := by
    apply sum_nonneg
    intro i hi
    have ht := div_nonneg (sq_nonneg (f i-a i*v)) (ha i hi).le
    rw [← firstDefect _ _ _ (ha i hi)] at ht
    nlinarith [mul_nonneg (hp i hi) ht]
  rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, ← sum_mul, hA] at h
  dsimp [v] at h
  field_simp at h ⊢
  nlinarith

theorem rankOneEigen (x y e : ℝ) :
    ((x^2+e)*x+x*y*y, y*x*x+(y^2+e)*y) =
      ((x^2+y^2+e)*x, (x^2+y^2+e)*y) := by
  apply Prod.ext <;> simp <;> ring

theorem inverseShift (a b s : ℝ) (ha : 0 ≤ a) (hb : a ≤ b) (hs : 0 < s) :
    1/(s+b) ≤ 1/(s+a) := by
  exact one_div_le_one_div_of_le (by linarith) (by linarith)

theorem entropyLimit (l r e f g : ℝ) (h : -l+r ≤ f-g+e) :
    r+g ≤ l+f+e := by linarith

theorem scalarLogCost (x : ℝ) (h : 0 < x) : 1-x ≤ -(Real.log x) := by
  linarith [Real.log_le_sub_one_of_pos h]

theorem reciprocalLog (x : ℝ) (h : 0 < x) : 1-1/x ≤ Real.log x := by
  have k := Real.log_le_sub_one_of_pos (one_div_pos.mpr h)
  rw [Real.log_div one_ne_zero h.ne', Real.log_one] at k
  linarith

theorem positiveKL (x : ℝ) (hx : 0 ≤ x) :
    x-1 ≤ x * Real.log x := by
  rcases hx.eq_or_lt with h | h
  · rw [← h]
    norm_num
  · have k := mul_le_mul_of_nonneg_left (reciprocalLog x h) h.le
    rw [mul_sub, mul_one, mul_one_div, div_self h.ne'] at k
    exact k

theorem negativePart (x : ℝ) (h : 0 < x) :
    max 0 (-Real.log x) ≤ 1/x := by
  exact max_le (one_div_pos.mpr h).le (by linarith [reciprocalLog x h])

theorem meanLog (s : Finset ι) (p r : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hr : ∀ i ∈ s, 0 < r i)
    (hn : ∑ i ∈ s, p i = 1) (h : ∑ i ∈ s, p i*(1/r i) ≤ 1) :
    0 ≤ ∑ i ∈ s, p i * Real.log (r i) := by
  have k := sum_le_sum (s := s) fun i hi =>
    mul_le_mul_of_nonneg_left (reciprocalLog (r i) (hr i hi)) (hp i hi)
  simp only [mul_sub, mul_one, sum_sub_distrib, hn] at k
  linarith

theorem splitMode (p w Z : ℝ) (hw : 0 < w) (hZ : 0 < Z) :
    p*w/(w/Z) = p*Z := by field_simp

theorem modeNorm (x q : ℝ) (hq : 0 < q) :
    q*(x/Real.sqrt q)^2=x^2 := by
  rw [div_pow, Real.sq_sqrt hq.le]
  field_simp

theorem bridgeNoise (u : ℝ) (hu : 0 < u) (hv : u < 1) :
    4 ≤ 1/(u*(1-u)) := by
  rw [le_div_iff₀ (by positivity : 0 < u*(1-u))]
  nlinarith [sq_nonneg (2*u-1)]

theorem traceNoise (r : ℝ) (hr : 0 ≤ r) (h : r ≤ 1/2) :
    -Real.log (1-r) ≤ 2*r := by
  have t : 0 < 1-r := by linarith
  have k := reciprocalLog (1-r) t
  have j : 1/(1-r) ≤ 2*r+1 := by
    rw [div_le_iff₀ t]; nlinarith
  linarith

theorem augmentedEnergy (s τ C β n a b : ℝ) (hβ : 0 < β)
    (hs : 0 ≤ s) (ha : a ≤ C*n) (hb : b = τ/β*n) :
    s/β*a+b ≤ (s*C+τ)/β*n := by
  rw [hb]
  field_simp
  nlinarith [mul_le_mul_of_nonneg_left ha hs]

end Positive

section Transfer

theorem bridgePDE (u v a b r : ℝ) (hr : 0 < r) :
    2*u/r*a - u^2/r^2*b - (2*(a/r-u*b/r^2)*u + u^2*b/r^2) + v = v := by
  field_simp
  ring

theorem heatRatio (r u D d v f : ℝ) (h : 0 < r) :
    (2*(u/r)*(D-v*u)-u^2/r^2*d) -
        (2*u/r*D-u^2/r^2*d+2*r*f^2) =
    -2*v*(u^2/r)-2*r*f^2 := by
  field_simp
  ring

theorem residualProjection (x y v c : ℝ) (h : x-v*y = 0) :
    2*(x-v*y)*(c*y) = 0 := by rw [h]; ring

theorem gramRatio (r d a v : ℝ) (hr : 0 < r) (h : -d = a+2*v*r) :
    -d/r = a/r+2*v := by rw [h]; field_simp

theorem endContraction (σ k r : ℝ) (hk : 0 < k)
    (hs : σ ≤ k*r) : σ/k ≤ r := by
  rw [div_le_iff₀ hk]; linarith

theorem bridgeLog (a b : ℝ) (ha : 0 < a) (hb : 0 < b) :
    -(Real.log (b/a)) = Real.log a-Real.log b := by
  rw [Real.log_div hb.ne' ha.ne']; ring

theorem telescope (n : ℕ) (r : ℕ → ℝ) :
    (∑ j ∈ range n, (r j-r (j+1))) = r 0-r n := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [sum_range_succ, ih]
    ring

theorem truncationCharge (a c d m e : ℝ)
    (h : d ≤ a-c+4*e*m) : a-c ≥ d-4*e*m := by linarith

theorem potentialCharge (a t e g H δ : ℝ) (ha : 0 ≤ a) (ht : 0 < t)
    (he : 0 ≤ e) (h : a*t ≤ 1) (hk : H ≤ e+g+δ) :
    a*H ≤ e/t + a*g+a*δ := by
  have b := mul_le_mul_of_nonneg_right ((le_div_iff₀ ht).2 h) he
  have b' : a*e ≤ e/t := by
    rw [div_mul_eq_mul_div, one_mul] at b
    exact b
  nlinarith [mul_le_mul_of_nonneg_left hk ha]

theorem columnFlow (s : Finset ι) (a t E g : ι → ℝ)
    (ht : ∀ i ∈ s, 0 < t i) (he : ∀ i ∈ s, 0 ≤ E i)
    (h : ∀ i ∈ s, a i*t i ≤ 1) (cost : ℝ)
    (hcost : ∑ i ∈ s, (E i/t i+a i*g i) ≤ cost) :
    ∑ i ∈ s, a i*(E i+g i) ≤ cost := by
  apply le_trans _ hcost
  apply sum_le_sum
  intro i hi
  have k := mul_le_mul_of_nonneg_right ((le_div_iff₀ (ht i hi)).2 (h i hi)) (he i hi)
  rw [div_mul_eq_mul_div, one_mul] at k
  rw [mul_add]
  linarith

theorem twoSums (s : Finset ι) (t : Finset κ) (a : ι → ℝ) (b : κ → ℝ)
    (g : ι → κ → ℝ) :
    ∑ i ∈ s, a i*(∑ j ∈ t, b j*g i j) =
      ∑ j ∈ t, b j*(∑ i ∈ s, a i*g i j) := by
  simp_rw [mul_sum]
  rw [sum_comm]
  exact sum_congr rfl fun j _ => sum_congr rfl fun i _ => by ring

theorem totalCharge (s : Finset ι) (t : Finset κ) (a δ : ι → ℝ)
    (b L : κ → ℝ) (g : ι → κ → ℝ) (H : ℝ)
    (ha : ∀ i ∈ s, 0 ≤ a i) (hn : ∑ i ∈ s, a i = 1)
    (hb : ∀ j ∈ t, 0 ≤ b j)
    (hrow : ∀ i ∈ s, H ≤ (∑ j ∈ t, b j*g i j) + δ i)
    (hcol : ∀ j ∈ t, ∑ i ∈ s, a i*g i j ≤ L j) :
    H - ∑ j ∈ t, b j*L j ≤ ∑ i ∈ s, a i*δ i := by
  have h1 := sum_le_sum (s := s) fun i hi =>
    mul_le_mul_of_nonneg_left (hrow i hi) (ha i hi)
  simp only [mul_add, sum_add_distrib] at h1
  rw [← sum_mul, hn, one_mul, twoSums s t a b g] at h1
  have h2 := sum_le_sum (s := t) fun j hj =>
    mul_le_mul_of_nonneg_left (hcol j hj) (hb j hj)
  linarith

theorem spectrumIdentity (t : Finset κ) (b z : κ → ℝ) (Z : ℝ)
    (hZ : 0 < Z) (hz : ∀ j ∈ t, 0 < z j)
    (h : ∀ j ∈ t, b j = z j/Z) (hn : ∑ j ∈ t, b j = 1) :
    (-∑ j ∈ t, b j*Real.log (b j)) - (∑ j ∈ t, b j*(-Real.log (z j))) =
      Real.log Z := by
  rw [← sum_neg_distrib, ← sum_sub_distrib]
  have hh : ∀ j ∈ t, -(b j*Real.log (b j))-b j*(-Real.log (z j)) =
      b j*Real.log Z := by
    intro j hj
    rw [h j hj, Real.log_div (hz j hj).ne' hZ.ne']
    ring
  rw [sum_congr rfl hh, ← sum_mul, hn, one_mul]

theorem hsBound (s : Finset ι) (t : Finset κ) (a δ : ι → ℝ) (b z : κ → ℝ)
    (g : ι → κ → ℝ) (Z : ℝ) (hZ : 0 < Z) (hz : ∀ j ∈ t, 0 < z j)
    (hb : ∀ j ∈ t, b j = z j/Z) (hn : ∑ j ∈ t, b j = 1)
    (ha : ∀ i ∈ s, 0 ≤ a i) (hn' : ∑ i ∈ s, a i = 1)
    (hr : ∀ i ∈ s, (-∑ j ∈ t, b j*Real.log (b j)) ≤
      (∑ j ∈ t, b j*g i j) + δ i)
    (hc : ∀ j ∈ t, ∑ i ∈ s, a i*g i j ≤ -Real.log (z j)) :
    Real.log Z ≤ ∑ i ∈ s, a i*δ i := by
  rw [← spectrumIdentity t b z Z hZ hz hb hn]
  exact totalCharge s t a δ b (fun j => -Real.log (z j)) g _
    ha hn' (by intro j hj; rw [hb j hj]; exact (div_pos (hz j hj) hZ).le) hr hc

end Transfer

section Moment

theorem finiteOverlap (s : Finset ι) (p f g : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hu : ∑ i ∈ s, p i*g i^2 = 1) :
    (∑ i ∈ s, p i*(f i*g i))^2 ≤ ∑ i ∈ s, p i*f i^2 := by
  let a := ∑ i ∈ s, p i*(f i*g i)
  have h : 0 ≤ ∑ i ∈ s, (p i*f i^2 - 2*a*(p i*(f i*g i)) + a^2*(p i*g i^2)) := by
    apply sum_nonneg
    intro i hi
    nlinarith [mul_nonneg (hp i hi) (sq_nonneg (f i-a*g i))]
  rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, ← mul_sum, hu] at h
  change 0 ≤ (∑ i ∈ s, p i*f i^2) - 2*a*a + a^2*1 at h
  change a^2 ≤ _
  nlinarith

theorem momentCharge (s : Finset ι) (p f g : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hu : ∑ i ∈ s, p i*g i^2 = 1)
    (d : ℝ) (hd : ∑ i ∈ s, p i*f i^2 ≤ Real.exp d) :
    ∑ i ∈ s, p i*(f i*g i) ≤ Real.exp (d/2) := by
  have k := le_trans (finiteOverlap s p f g hp hu) hd
  have hh : Real.exp d = Real.exp (d/2)^2 := by
    rw [sq, ← Real.exp_add]
    congr 1
    ring
  rw [hh] at k
  nlinarith [Real.exp_pos (d/2)]

theorem exponentialTangent (x y : ℝ) :
    x-y ≤ Real.exp (x-y)-1 := by
  have h := Real.log_le_sub_one_of_pos (Real.exp_pos (x-y))
  rw [Real.log_exp] at h
  exact h

theorem finiteQuotient (s : Finset ι) (f : ι → ℝ) (y : ℝ) :
    (∑ i ∈ s, f i)/y = ∑ i ∈ s, f i/y := by
  simp only [div_eq_mul_inv, sum_mul]

theorem finiteJensen (s : Finset ι) (p f : ι → ℝ) (a : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hn : ∑ i ∈ s, p i = 1)
    (h : ∑ i ∈ s, p i*Real.exp (f i) ≤ Real.exp a) :
    ∑ i ∈ s, p i*f i ≤ a := by
  have hl : ∀ i ∈ s, p i*f i-p i*a ≤
      p i*Real.exp (f i)/Real.exp a - p i := by
    intro i hi
    have h1 := mul_le_mul_of_nonneg_left (exponentialTangent (f i) a) (hp i hi)
    rw [Real.exp_sub, mul_sub, mul_sub, mul_one, ← mul_div_assoc] at h1
    exact h1
  have hs := sum_le_sum hl
  rw [sum_sub_distrib, ← sum_mul, hn, one_mul, sum_sub_distrib,
      ← finiteQuotient, hn] at hs
  have hh : (∑ i ∈ s, p i*Real.exp (f i))/Real.exp a ≤ 1 :=
    (div_le_one (Real.exp_pos a)).2 h
  linarith

theorem informationLower (s : Finset ι) (p f g : ι → ℝ) (δ : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hn : ∑ i ∈ s, p i = 1)
    (h : ∑ i ∈ s, p i*Real.exp ((f i-g i)/2) ≤ Real.exp (δ/2)) :
    (∑ i ∈ s, p i*f i)-δ ≤ ∑ i ∈ s, p i*g i := by
  have H := finiteJensen s p (fun i => (f i-g i)/2) (δ/2) hp hn h
  simp only [← mul_div_assoc, mul_sub, ← finiteQuotient, sum_sub_distrib] at H
  linarith

theorem tailCut (d a w δ z : ℝ) (h : d ≤ w) (hl : a < d-δ-2*z) :
    z+δ/2 < (w-a)/2 := by linarith

theorem exponentialMarkov (P δ z : ℝ)
    (h : P*Real.exp (z+δ/2) ≤ Real.exp (δ/2)) : P ≤ Real.exp (-z) := by
  rw [Real.exp_neg, ← one_div, le_div_iff₀ (Real.exp_pos z)]
  apply le_of_mul_le_mul_right _ (Real.exp_pos (δ/2))
  rw [mul_assoc, ← Real.exp_add, one_mul]
  exact h

theorem normalizedCost (D Δ p q : ℝ)
    (h : p*D-1-Δ ≤ q) (hp : (1-p)*D+Δ < 1) :
    D-2 < q := by nlinarith

theorem capacityNormalize (t Z : ℝ) (ht : 0 < t) (hZ : 1 ≤ Z) :
    (1/t/Z)*t ≤ 1 := by
  have hz : 0 < Z := by linarith
  field_simp
  linarith

theorem capacitySum (s : Finset ι) (v : ι → ℝ) (M : ℝ)
    (h : 0 < M) (hm : ∑ i ∈ s, v i = M) :
    ∑ i ∈ s, v i/M = 1 := by rw [← finiteQuotient, hm, div_self h.ne']

theorem lowOnly (s : Finset ι) (v f : ι → ℝ) (D : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ v i) (hn : ∑ i ∈ s, v i = 1)
    (hl : ∀ i ∈ s, f i ≤ D) :
    ∑ i ∈ s, v i*f i ≤ D := by
  have k := sum_le_sum (s := s) fun i hi =>
    mul_le_mul_of_nonneg_left (hl i hi) (hp i hi)
  rw [← sum_mul, hn, one_mul] at k
  exact k

theorem goodMass (s : Finset ι) (f v : ι → ℝ) (D : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ v i) (hl : ∀ i ∈ s, f i ≤ D)
    (hh : ∀ a : ι → ℝ, (∀ i ∈ s, 0 ≤ a i) →
      (∑ i ∈ s, a i = 1) → (∀ i ∈ s, a i ≤ v i) →
      D < ∑ i ∈ s, a i*f i) :
    ∑ i ∈ s, v i < 1 := by
  by_contra! h
  let M := ∑ i ∈ s, v i
  have hm : 1 ≤ M := h
  have hm' : 0 < M := by linarith
  let a := fun i => v i/M
  have ha : ∀ i ∈ s, 0 ≤ a i :=
    fun i hi => div_nonneg (hp i hi) hm'.le
  have ha' : ∑ i ∈ s, a i = 1 := capacitySum s v M hm' rfl
  have ha'' : ∀ i ∈ s, a i ≤ v i := by
    intro i hi
    exact div_le_self (hp i hi) hm
  exact not_le.mpr (hh a ha ha' ha'') (lowOnly s a f D ha ha' hl)

theorem constantWeight (c s τ : ℝ) (hc : 9/5 ≤ c) (ht : 0 ≤ τ) :
    s*c+τ ≤ (s+5*τ/9)*c := by nlinarith [mul_le_mul_of_nonneg_right hc ht]

theorem countFormula (k s τ π : ℝ) (hπ : 0 < π) (ht : 0 < s+5*τ/9)
    (h : k*(π/12)/(s+5*τ/9) < 1) :
    k < 12/π*(s+5*τ/9) := by
  rw [div_lt_iff₀ ht] at h
  field_simp
  nlinarith

theorem countFour (s τ π : ℝ) (hπ : 37/12 < π) (hs : 20*τ ≤ s)
    (ht : 0 < τ) : 12/π*(s+5*τ/9) < 4*s := by
  have hp : 0 < π := by linarith
  have hs' : 0 < s := by linarith
  field_simp
  nlinarith [mul_lt_mul_of_pos_right hπ hs']

theorem traceLog (x m : ℝ) (h : 0 < x) (hm : 0 < m) :
    Real.log x-Real.log m ≤ x/m-1 := by
  rw [← Real.log_div h.ne' hm.ne']
  exact Real.log_le_sub_one_of_pos (div_pos h hm)

end Moment

section Orbit

theorem gaussianExponent (w n r : ℝ) (hr : 0 < 1-r^2) :
    w^2/2-(w-r*n)^2/(2*(1-r^2)) =
      (2*r*w*n-r^2*(w^2+n^2))/(2*(1-r^2)) := by
  field_simp
  ring

theorem gaussianProduct (x y : ℝ) : |2*x*y| ≤ x^2+y^2 := by
  rw [abs_le]
  constructor <;> nlinarith [sq_nonneg (x-y), sq_nonneg (x+y)]

theorem gaussianScale (w m z n : ℝ)
    (hw : |w| ≤ |n|+2*m) (hz : n^2 ≤ z) :
    w^2 ≤ 2*z+8*m^2 := by
  have h := mul_self_le_mul_self (abs_nonneg _) hw
  rw [← sq, sq_abs, ← sq] at h
  nlinarith [sq_nonneg (|n|-2*m), sq_abs n]

theorem gaussianRemainder (r p q : ℝ) (hr : 0 ≤ r) (hr' : r ≤ 1/2)
    (hp : 0 ≤ p) (hq : |q| ≤ p) :
    |(r*q-r^2*p)/(2*(1-r^2))| ≤ r*p := by
  have hh : 0 < 2*(1-r^2) := by nlinarith
  have hp' := abs_le.mp hq
  rw [abs_div, abs_of_pos hh, div_le_iff₀ hh, abs_le]
  have h1 := mul_le_mul_of_nonneg_left hp'.1 hr
  have h2 := mul_le_mul_of_nonneg_left hp'.2 hr
  have h3 : 2*r^2+r ≤ 1 := by nlinarith
  constructor <;> nlinarith [mul_le_mul_of_nonneg_right h3 (mul_nonneg hr hp),
    mul_nonneg (sq_nonneg r) hp]

theorem payoffMove (a b d E : ℝ) (h : a ≤ b+d) (hd : d ≤ E) :
    a-E ≤ b := by linarith

theorem affineProduct (r s : ℝ) (hr : 0 ≤ r) (hs : 0 ≤ s) :
    min r s ≤ Real.sqrt r*Real.sqrt s := by
  rw [← Real.sqrt_mul hr]
  apply Real.le_sqrt_of_sq_le
  rcases le_total r s with h | h
  · rw [min_eq_left h, sq]; exact mul_le_mul_of_nonneg_left h hr
  · rw [min_eq_right h, sq]; exact mul_le_mul_of_nonneg_right h hs

theorem swapBounds (P R : ℝ) (h : P^2 ≤ R*(2-R)) :
    P^2/2 ≤ R := by nlinarith [sq_nonneg R]

theorem affinityMoment (x I : ℝ) (hx : Real.exp (-I/2) ≤ x) :
    Real.exp (-2*I) ≤ x^4 := by
  have h : Real.exp (-2*I) = Real.exp (-I/2)^4 := by
    rw [← Real.exp_nat_mul]
    norm_num
    ring
  rw [h]
  exact pow_le_pow_left₀ (Real.exp_pos _).le hx 4

end Orbit

section Gaussian

theorem varianceStep (v p b ρ : ℝ) (hp : 0 < p)
    (hb : b^2 = ρ^2*v/p) (hr : v*(1-ρ^2)=1) :
    b^2*p+1=v := by
  rw [hb, div_mul_cancel₀ _ hp.ne']
  nlinarith

theorem sqrtRate (r : ℝ) (hr : 0 < r) (h : r < 1) :
    0 < 1/(1-r^2) := by
  apply one_div_pos.mpr
  nlinarith

theorem energyExpansion (x y b : ℝ) :
    (x-b*y)^2 = x^2+b^2*y^2-2*b*x*y := by ring

theorem renormalizedPair (r x y : ℝ) :
    (1+r)*x^2+(1-r)*y^2-x^2-y^2 = r*(x^2-y^2) := by ring

theorem tailConstant : (1:ℝ)/16-1/30=7/240 := by norm_num

theorem hermiteContraction (r u v : ℝ) (hr : 0 ≤ r) : 2*r*u*v ≤ r*(u^2+v^2) := by
  nlinarith [mul_nonneg hr (sq_nonneg (u-v))]

theorem bandRowEdge (r : ℝ) (hr : 0 ≤ r) (h : r ≤ 1) :
    (1-r)^2 ≤ 1-r := by nlinarith

theorem bandRowInterior (r : ℝ) : 1+r^2-2*r=(1-r)^2 := by ring

theorem gapScale (n r t : ℝ) (hn : 0 < n) (ht : 0 ≤ t)
    (h : t/(4*n) ≤ 1-r) : t^2/(16*n^2) ≤ (1-r)^2 := by
  have h0 : 0 ≤ t/(4*n) := by positivity
  have h' := mul_self_le_mul_self h0 h
  rw [← sq, div_pow, ← sq] at h'
  exact le_trans (by field_simp; norm_num) h'

theorem bandSuppression (n t g : ℝ) (hn : 0 < n) (ht : 0 < t)
    (h : t^2/(16*n^2) ≤ g) : 4*t ≤ (64*n^2/t)*g := by
  field_simp at h ⊢
  nlinarith

theorem thinVariance (x y : ℝ) (hx : 0 < x) (hy : 0 < y)
    (h : x ≤ y) : 1/(2*y) ≤ 1/(x+y) :=
  one_div_le_one_div_of_le (by positivity) (by linarith)

theorem thinGap (n g A v : ℝ) (hn : 0 < n) (hv : 0 < v)
    (h : A*g/(8*n) ≤ 1/v) : A*g/(16*n) ≤ 1/(2*v) := by
  field_simp at h ⊢
  linarith

theorem thinExponent (n g A l : ℝ) (hn : 0 < n) (hg : 0 < g)
    (h : A*g/(16*n) ≤ l) : A - 2*(16*n/g)*l ≤ -A := by
  field_simp at h ⊢
  linarith

theorem threeTraces (a b u v : ℝ) :
    (a*u+b*v)*(a*u^3+b*v^3)-(a*u^2+b*v^2)^2 =
      a*b*u*v*(u-v)^2 := by ring

theorem fluxCheck : (1/3:ℝ)^3 / (1/2)^6 = 64/27 := by norm_num

end Gaussian

section Ordinary

theorem normColumnDiff (r : ℝ) (hr : 1 ≤ r) : 2*(1-1/r) ≤ r^2-1 := by
  have hp : 0 < r := by linarith
  field_simp
  nlinarith [mul_nonneg (sq_nonneg (r-1)) (show 0 ≤ r+2 by linarith)]

theorem normColumnIntegral (d q k : ℝ) (hd : d ≠ 0) (hk : k ≠ 0) :
    d^2/k*((q/d)^2-1) = (q^2-d^2)/k := by field_simp

theorem dominatedSquare (a b : ℝ) (h : a ≤ b) (ha : 0 ≤ a) :
    a*(2-2*(a/b)) ≤ 2*(b-a) := by
  by_cases hb : b = 0
  · subst b
    have : a = 0 := by linarith
    simp [this]
  have hp : 0 < b := lt_of_le_of_ne (ha.trans h) (Ne.symm hb)
  field_simp
  nlinarith [sq_nonneg (b-a)]

theorem lagColumn (a b c d x : ℝ) (ha : a ≤ d) (hb : b ≤ 2*d)
    (hc : c ≤ d) (h : x ≤ 3*(a+b+c)) : x ≤ 12*d := by linarith

theorem oneStepColumn (a b c d : ℝ) (ha : a ≤ 2*d) (hb : b ≤ d)
    (hc : c ≤ 2*(a+b)) : c ≤ 6*d := by linarith

theorem oneStepEnergy (q d e : ℝ) (hq : q ≤ 2*d) (he : e ≤ 24*q) :
    e ≤ 48*d := by linarith

theorem manyStepColumn (a b c d f : ℝ) (ha : a ≤ 6*d) (hb : b ≤ 12*f)
    (hd : d ≤ f) (hc : c ≤ 2*(a+b)) : c ≤ 36*f := by linarith

theorem manyStepEnergy (e d l : ℝ) (hl : 0 < l) (he : l^2*e ≤ 2*l*(48*d)) :
    e ≤ 96*d/l := by
  apply (le_div_iff₀ hl).mpr
  apply (mul_le_mul_iff_right₀ hl).mp
  nlinarith

theorem omittedMass (a b c d f l r : ℝ) (hl : 0 < l) (hr : 0 < r)
    (ha : a ≤ 36*f) (hb : b ≤ 96*d/l) (hc : c ≤ 2*(a+b/r)) :
    c ≤ 72*f+192*d/(l*r) := by
  have hq := div_le_div_of_nonneg_right hb hr.le
  have h : 192*d/(l*r) = 2*(96*d/l/r) := by field_simp; ring
  rw [h]
  linarith

theorem trueLowCount (k n r e : ℝ) (hk : 0 < k) (h : 1-r ≤ n/k) (hr : r ≤ e) :
    k*(1-e) ≤ n := by
  have hn := (le_div_iff₀ hk).mp h
  nlinarith [mul_le_mul_of_nonneg_left hr hk.le]

theorem halfFailure (a : ℝ) (h : a ≤ 1/2) : 1 ≤ 4*(1-a)^2 := by
  nlinarith [sq_nonneg (1/2-a)]

theorem returnFailure (p q a b e z : ℝ)
    (hp : p ≤ 4*a) (hq : q ≤ 4*b) (ha : a ≤ e) (hb : b ≤ z) :
    p+q ≤ 4*e+4*z := by linarith

theorem independentOverlap (u : ℝ) (h : 1/2 ≤ u) : 1 ≤ 4*u^2 := by
  nlinarith [sq_nonneg (u-1/2)]

theorem transferOverlap (p k z : ℝ) (hk : 0 < k) (hz : 0 ≤ z)
    (hp : p ≤ 4/k) : k*z*p ≤ 4*z := by
  have h := (le_div_iff₀ hk).mp hp
  nlinarith [mul_le_mul_of_nonneg_left h hz]

theorem coolVariation (a b c d f l s x : ℝ) (hs : 0 ≤ s)
    (ha : a ≤ 36*f) (hb : b ≤ 96*d/l) (hc : c ≤ 2*s*b)
    (hx : x ≤ 3*(a+a+c)) : x ≤ 216*f+576*s*d/l := by
  have h := mul_le_mul_of_nonneg_left hb hs
  have hq : 576*s*d/l = 6*(s*(96*d/l)) := by ring
  rw [hq]
  linarith

theorem threeBoxLower (a b t z : ℝ) (hz : b+2*(t-1)*(b-a) ≤ z) :
    b-z ≤ 2*(t-1)*(a-b) := by nlinarith

theorem slopeUpper (a b c t j n q : ℝ) (hn : 0 < n) (hj : 0 ≤ j)
    (h : a-b ≤ c*t) (hq : q-b ≤ 2*j/n*(a-b)) :
    q-b ≤ 2*c*t*j/n := by
  have m := mul_le_mul_of_nonneg_left h (show 0 ≤ 2*j/n by positivity)
  apply (hq.trans m).trans
  apply le_of_eq
  field_simp

theorem fibreExponent (g t a n : ℝ) (ha : a ≠ 0) (hn : n ≠ 0) :
    g*t/2 + a*n*(g*t/(4*a*n)) - g*t = -g*t/4 := by field_simp; ring

theorem thinScaling (t n c : ℝ) (hn : n ≠ 0) (ht : t ≠ 0) :
    576*n*(c*t/n)/t^2 = 576*c/t := by field_simp

theorem thickScaling (t n c d q : ℝ) (hn : n ≠ 0) (ht : t ≠ 0)
    (hd : d ≠ 0) :
    576*(q*n^2/t^2)*(c*t/n)/(d*n/t) = 576*q*c/d := by field_simp

theorem weightedSplit (t : ℝ) (ht : 0 ≤ t) :
    3/4*(2/(1+t)^2)*(1+t)^2 = 3/2 := by
  have hp : 0 < 1+t := by linarith
  field_simp; ring

theorem integratedWeights :
    (2-(2:ℝ)/2) = 1 ∧ 1-1/(2:ℝ)^2 = 3/4 ∧
    (2-2/(2:ℝ))-(1-1/2^2) = 1/4 := by norm_num

theorem minimumCharge (u p q a : ℝ) (hp : p = -q)
    (h : |p| ≤ u*a) (k : |q| ≤ (1-u)*a) (ha : 0 ≤ a) :
    |p| ≤ min u (1-u)*a := by
  rw [min_mul_of_nonneg _ _ ha]
  exact le_min h (by rw [hp, abs_neg]; exact k)

theorem temporalCharge (u : ℝ) :
    12*(min u (1-u))^2 = 3*(2*min u (1-u))^2 := by ring

theorem integratedCharge (p q u v r : ℝ) (h : p^2 ≤ 3/4*u)
    (k : q^2 ≤ 1/4*v) (hh : u+v = 2*r) :
    p^2+3*q^2 ≤ 3/2*r := by linarith

theorem sharpEnergy (e d l : ℝ) (hl : 0 < l) (he : l^2*e ≤ 3/2*(2*l*d)) :
    e ≤ 3*d/l := by
  apply (le_div_iff₀ hl).mpr
  apply (mul_le_mul_iff_right₀ hl).mp
  nlinarith

theorem sharpProjection (a b c d f l r : ℝ) (hl : 0 < l) (hr : 0 < r)
    (ha : a ≤ 36*f) (hb : b ≤ 3*d/l) (hc : c ≤ 2*(a+b/r)) :
    c ≤ 72*f+6*d/(l*r) := by
  have hq := div_le_div_of_nonneg_right hb hr.le
  have h : 6*d/(l*r) = 2*(3*d/l/r) := by field_simp; ring
  rw [h]
  linarith

theorem columnDeficiency (q : ℝ) : 1-q^2 ≤ 2*(1-q) := by
  nlinarith [sq_nonneg (1-q)]

theorem entropyShift (x : ℝ) (hx : 0 ≤ x) :
    Real.log (1+x^2) ≤ 2*x := by
  have h : 0 < 1+x := by linarith
  have h1 := Real.log_le_log (show 0 < 1+x^2 by positivity)
    (show 1+x^2 ≤ (1+x)^2 by nlinarith)
  rw [Real.log_pow] at h1
  norm_num at h1
  linarith [Real.log_le_sub_one_of_pos h]

theorem fullEntropy (e a b c d h l w r y v : ℝ)
    (hm : a ≥ h-y-2*l*w) (hb : a ≤ e+b+c)
    (hc : c ≤ l*r) (hd : b ≤ d+2*v) :
    h-e-y-l*(2*w+r)-2*v ≤ d := by linarith

theorem costCancellation (l n d t : ℝ) (hl : 0 < l) :
    3*(t*l*n/3)*d/l = t*(n*d) := by field_simp

theorem thermalGain (p q t z r e : ℝ)
    (ht : 0 ≤ t) (h : q-z ≤ e) (hp : p ≥ r+z-t*q) :
    p ≥ r+(1-t)*z-t*e := by
  nlinarith [mul_le_mul_of_nonneg_left h ht]

theorem threeLayers (n : ℝ) : 1*3*n/3=n := by ring

theorem compressedRank (k n r e h : ℝ) (hk : 0 < k) (hh : 0 < h)
    (ha : h*r ≤ e) (hb : 1-r ≤ n/k) : k*(1-e/h) ≤ n := by
  apply trueLowCount k n r (e/h) hk hb
  rw [le_div_iff₀ hh]
  linarith

theorem wrongPair (p q k d : ℝ) (hd : d < 1) (hk : 0 < k)
    (h : p * (1-d)^2 ≤ q) (hq : q ≤ 1/k) :
    p ≤ 1/(k*(1-d)^2) := by
  have hh : 0 < (1-d)^2 := sq_pos_of_pos (by linarith)
  apply (le_div_iff₀ (mul_pos hk hh)).mpr
  have h1 := (le_div_iff₀ hk).mp (h.trans hq)
  nlinarith

theorem correctPair (p a b d : ℝ) (hd : 0 < d) (h : 2*d*p ≤ a)
    (h1 : a ≤ b) : p ≤ b/(2*d) := by
  apply (le_div_iff₀ (show 0 < 2*d by positivity)).mpr
  nlinarith

theorem boundedError (p q e v k d : ℝ) (h : e ≤ p+q)
    (hp : p ≤ v/(2*d)) (hq : q ≤ 1/(k*(1-d)^2)) :
    e ≤ v/(2*d)+1/(k*(1-d)^2) := by linarith

end Ordinary

#print axioms crossedLoss
#print axioms bayesReversal
#print axioms fourBays
#print axioms twoNegatives
#print axioms fourThreshold
#print axioms finiteVariance
#print axioms fourthPower
#print axioms cutIdentity
#print axioms cutBound
#print axioms neighborReplace
#print axioms triangleCharge
#print axioms splitMetric
#print axioms angularLower
#print axioms angularUpper
#print axioms angleChange
#print axioms scalarSquare
#print axioms firstDefect
#print axioms cauchyBlock
#print axioms rankOneEigen
#print axioms inverseShift
#print axioms entropyLimit
#print axioms scalarLogCost
#print axioms reciprocalLog
#print axioms positiveKL
#print axioms negativePart
#print axioms meanLog
#print axioms splitMode
#print axioms modeNorm
#print axioms bridgeNoise
#print axioms traceNoise
#print axioms augmentedEnergy
#print axioms bridgePDE
#print axioms heatRatio
#print axioms residualProjection
#print axioms gramRatio
#print axioms endContraction
#print axioms bridgeLog
#print axioms telescope
#print axioms truncationCharge
#print axioms potentialCharge
#print axioms columnFlow
#print axioms twoSums
#print axioms totalCharge
#print axioms spectrumIdentity
#print axioms hsBound
#print axioms finiteOverlap
#print axioms momentCharge
#print axioms exponentialTangent
#print axioms finiteQuotient
#print axioms finiteJensen
#print axioms informationLower
#print axioms tailCut
#print axioms exponentialMarkov
#print axioms normalizedCost
#print axioms capacityNormalize
#print axioms capacitySum
#print axioms lowOnly
#print axioms goodMass
#print axioms constantWeight
#print axioms countFormula
#print axioms countFour
#print axioms traceLog
#print axioms gaussianExponent
#print axioms gaussianProduct
#print axioms gaussianScale
#print axioms gaussianRemainder
#print axioms payoffMove
#print axioms affineProduct
#print axioms swapBounds
#print axioms affinityMoment
#print axioms varianceStep
#print axioms sqrtRate
#print axioms energyExpansion
#print axioms renormalizedPair
#print axioms tailConstant
#print axioms hermiteContraction
#print axioms bandRowEdge
#print axioms bandRowInterior
#print axioms gapScale
#print axioms bandSuppression
#print axioms thinVariance
#print axioms thinGap
#print axioms thinExponent
#print axioms threeTraces
#print axioms fluxCheck
#print axioms normColumnDiff
#print axioms normColumnIntegral
#print axioms dominatedSquare
#print axioms lagColumn
#print axioms oneStepColumn
#print axioms oneStepEnergy
#print axioms manyStepColumn
#print axioms manyStepEnergy
#print axioms omittedMass
#print axioms trueLowCount
#print axioms halfFailure
#print axioms returnFailure
#print axioms independentOverlap
#print axioms transferOverlap
#print axioms coolVariation
#print axioms threeBoxLower
#print axioms slopeUpper
#print axioms fibreExponent
#print axioms thinScaling
#print axioms thickScaling
#print axioms weightedSplit
#print axioms integratedWeights
#print axioms minimumCharge
#print axioms temporalCharge
#print axioms integratedCharge
#print axioms sharpEnergy
#print axioms sharpProjection
#print axioms columnDeficiency
#print axioms entropyShift
#print axioms fullEntropy
#print axioms costCancellation
#print axioms thermalGain
#print axioms threeLayers
#print axioms compressedRank
#print axioms wrongPair
#print axioms correctPair
#print axioms boundedError

end Drift198
