import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Group
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/-! EXB. Finite entropy, group and accounting identities. -/
noncomputable section
namespace Budget211
open Finset
variable {ι : Type*}

theorem pathFour (a b c d : ℝ) :
    (a+b+c+d)^2 ≤ 4*(a^2+b^2+c^2+d^2) := by
  nlinarith [sq_nonneg (a-b), sq_nonneg (a-c), sq_nonneg (a-d),
    sq_nonneg (b-c), sq_nonneg (b-d), sq_nonneg (c-d)]

theorem treeDeviation {G : Type*} [Group G] (p q g u : G) :
    p*((p⁻¹*g*p)*u*(q⁻¹*g*q)⁻¹)*q⁻¹ = g*(p*u*q⁻¹)*g⁻¹ := by group

theorem commutator {A : Type*} [Ring A] (a b : A) :
    a*b-b*a = (a-1)*(b-1)-(b-1)*(a-1) := by noncomm_ring

theorem invertRotations {G : Type*} [Group G] (x y u : G) :
    x⁻¹*(x*u*y⁻¹)*y = u := by group

theorem capCharge (v : ℝ) (hv : 1 ≤ v) :
    v^9 / v^10 + v^15 / (v^10)^2 ≤ 2 := by
  have h : 0 < v := by linarith
  have h1 : v^9 ≤ v^10 := by
    rw [pow_succ v 9]
    exact le_mul_of_one_le_right (by positivity) hv
  have h2 : v^15 ≤ (v^10)^2 := by
    calc
      v^15 ≤ v^15 * v^5 := le_mul_of_one_le_right (by positivity) (one_le_pow₀ hv)
      _ = (v^10)^2 := by ring
  linarith [(div_le_one (show 0 < v^10 by positivity)).mpr h1,
    (div_le_one (show 0 < (v^10)^2 by positivity)).mpr h2]

theorem shellJoin (s : Finset ι) (k m : ι → ℝ) (r : ℝ)
    (h : ∀ i ∈ s, r * (k i - 1) ≤ m i) :
    r * ∑ i ∈ s, (k i - 1) ≤ ∑ i ∈ s, m i := by
  rw [mul_sum]
  exact sum_le_sum h

theorem referenceRatio (b r : ℝ) (hb : 0 ≤ b) (hr : 1 ≤ r) :
    (1+b)/(1+b/r^12) ≤ r^12 := by
  have hp : 0 < r := by linarith
  apply (div_le_iff₀ (by positivity)).mpr
  rw [mul_add, mul_one, mul_div_cancel₀ _ (show r^12 ≠ 0 by positivity)]
  linarith [one_le_pow₀ (n := 12) hr]

theorem dyadicSum (m : ℕ) :
    (∑ i ∈ range m, ((i:ℝ)+1)/2^i) = 4 - (2*(m:ℝ)+4)/2^m := by
  induction m with
  | zero => simp
  | succ m ih =>
    rw [sum_range_succ, ih, Nat.cast_succ, pow_succ]
    field_simp
    ring

theorem chooseSeam (s : Finset ι) (w : ι → ℝ) (u : ℝ)
    (hn : s.Nonempty) (h : ∑ i ∈ s, w i ≤ s.card * u) :
    ∃ i ∈ s, w i ≤ u := by
  by_contra he
  have ht : ∀ i ∈ s, u < w i := by
    intro i hi
    exact lt_of_not_ge (fun hl => he ⟨i,hi,hl⟩)
  have hx : ∑ _i ∈ s, u < ∑ i ∈ s, w i := sum_lt_sum_of_nonempty hn ht
  rw [sum_const, nsmul_eq_mul] at hx
  exact not_lt_of_ge h hx

theorem twoCharges (old new both common : ℝ) :
    (old-common)-(new-both) = (old-new)-(common-both) := by ring

theorem twoDirections (x y k : ℝ)
    (hx : 0 ≤ x) (hy : 0 ≤ y) (hX : x ≤ k) (hY : y ≤ k) :
    |x-y| ≤ k := by rw [abs_le]; constructor <;> linarith

theorem negativeDensity (p q : ℝ) (hp : 0 < p) (hq : 0 < q) :
    p * (Real.log q - Real.log p) ≤ q-p := by
  rw [← Real.log_div hq.ne' hp.ne']
  calc
    _ ≤ p*(q/p-1) := mul_le_mul_of_nonneg_left
      (Real.log_le_sub_one_of_pos (div_pos hq hp)) hp.le
    _ = q-p := by field_simp

theorem averageAbs (s : Finset ι) (p u : ι → ℝ) :
    (∑ i ∈ s, p i * |u i|) =
    (∑ i ∈ s, p i * u i) + 2*(∑ i ∈ s, p i * max (-u i) 0) := by
  rw [mul_sum, ← sum_add_distrib]
  apply sum_congr rfl
  intro i _
  rcases le_total (u i) 0 with h | h
  · rw [abs_of_nonpos h, max_eq_left (neg_nonneg.mpr h)]
    ring
  · rw [abs_of_nonneg h, max_eq_right (neg_nonpos.mpr h)]
    ring

theorem conditionLoss (a b c d : ℝ) (h : a-b = c-d)
    (hc : 0 ≤ c) (hd : 0 ≤ d) (f : ℝ) (hC : c ≤ f) (hD : d ≤ f) :
    |a-b| ≤ f := by rw [h]; exact twoDirections _ _ _ hc hd hC hD

theorem heatRate (s : Finset ι) (x : ι → ℝ) (β : ℝ)
    (hb : 0 ≤ β) (h : ∀ i ∈ s, x i ≤ 1) (hn : s.card ≤ 6) :
    3*β * ∑ i ∈ s, x i ≤ 18*β := by
  have h1 : ∑ i ∈ s, x i ≤ ∑ _i ∈ s, (1:ℝ) := sum_le_sum h
  rw [sum_const, nsmul_eq_mul, mul_one] at h1
  have h2 : (s.card:ℝ) ≤ 6 := by exact_mod_cast hn
  linarith [mul_le_mul_of_nonneg_left (h1.trans h2) hb]

theorem stripChain (t old j u v : ℝ) (he : t-old = u-v)
    (hj : old ≤ j) (hv : 0 ≤ v) : t ≤ j+u := by linarith

theorem rawStripEdges (r A : ℝ) :
    2*(r*A+2*(r-1)*A) = 2*(3*r-2)*A := by ring

theorem totalCap (v s j raw cap : ℝ)
    (hs : v ≤ j+s) (hr : s ≤ raw) (hc : s ≤ cap) :
    v ≤ j+min raw cap := by
  exact hs.trans (add_le_add_right (le_min hr hc) _)

theorem arbitraryWidth (x c : ℝ)
    (hc : 0 < c) (hn : 0 ≤ x) (h : ∀ r : ℝ, 0 < r → x ≤ c*r) :
    x = 0 := by
  by_contra hnz
  have hx := lt_of_le_of_ne hn (Ne.symm hnz)
  have ht := h (x/(2*c)) (by positivity)
  rw [show c*(x/(2*c)) = x/2 by field_simp] at ht
  linarith

theorem entropyDerivative (a b : ℝ) : -a^2 ≤ -2*a*b+b^2 := by
  nlinarith [sq_nonneg (a-b)]

theorem faceHessian (m b : ℝ) (hm : 0 ≤ m) (hu : m ≤ 6) (hb : 1 ≤ b) :
    (18*m^2+108*m)*b^2+9*m*b ≤ 225*m*b^2 := by
  have h₁ := mul_nonneg (show 0 ≤ m*(6-m) from
    mul_nonneg hm (sub_nonneg.mpr hu)) (sq_nonneg b)
  have h₂ := mul_nonneg hm (show 0 ≤ b*(b-1) from
    mul_nonneg (by linarith) (sub_nonneg.mpr hb))
  linarith

theorem adjacentBudget (s : Finset ι) (m : ι → ι → ℝ) (t : ι → ℝ)
    (hp : ∀ i ∈ s, ∀ j ∈ s, 0 ≤ m i j)
    (hr : ∀ i ∈ s, ∑ j ∈ s, m i j = 24)
    (hc : ∀ j ∈ s, ∑ i ∈ s, m i j = 24) :
    ∑ i ∈ s, ∑ j ∈ s, m i j * t i * t j ≤ 24 * ∑ i ∈ s, (t i)^2 := by
  have hrow : (∑ i ∈ s, ∑ j ∈ s, m i j * (t i)^2) = 24 * ∑ i ∈ s, (t i)^2 := by
    rw [mul_sum]
    apply sum_congr rfl
    intro i hi
    rw [← sum_mul, hr i hi]
  have hcol : (∑ i ∈ s, ∑ j ∈ s, m i j * (t j)^2) = 24 * ∑ i ∈ s, (t i)^2 := by
    rw [sum_comm, mul_sum]
    apply sum_congr rfl
    intro j hj
    rw [← sum_mul, hc j hj]
  have h : (∑ i ∈ s, ∑ j ∈ s,
      (m i j * (t i)^2+m i j * (t j)^2 - 2*(m i j*t i*t j))) ≥ 0 := by
    apply sum_nonneg
    intro i hi
    apply sum_nonneg
    intro j hj
    linarith [mul_nonneg (hp i hi j hj) (sq_nonneg (t i - t j))]
  simp only [sum_sub_distrib, sum_add_distrib, ← mul_sum] at h
  linarith

theorem jointConstant (a b : ℝ) (hab : a ≤ 24*b) :
    225*a/2 ≤ 2700*b := by linarith

theorem inverseCurvature (a c : ℝ) (ha : 0 < a) (h : 1 ≤ c * a^2) :
    2/a^3 ≤ 2*c/a := by
  apply (div_le_div_iff₀ (by positivity) ha).mpr
  linarith [mul_le_mul_of_nonneg_left h ha.le]

theorem inverseAverage (s : Finset ι) (p a : ι → ℝ) (k : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i)
    (h1 : ∑ i ∈ s, p i = 1) (ha : ∑ i ∈ s, p i * a i = 1)
    (h : ∀ i ∈ s, (a i)⁻¹+a i-2 ≤ k*(a i * Real.log (a i)-a i+1)) :
    ∑ i ∈ s, p i * (a i)⁻¹ ≤ 1+k*∑ i ∈ s, p i * (a i * Real.log (a i)) := by
  have ht : (∑ i ∈ s, p i * ((a i)⁻¹+a i-2)) ≤
      ∑ i ∈ s, k * (p i * (a i * Real.log (a i)-a i+1)) := by
    apply sum_le_sum
    intro i hi
    rw [mul_left_comm k]
    exact mul_le_mul_of_nonneg_left (h i hi) (hp i hi)
  simp only [← mul_sum, mul_add, mul_sub, mul_one, sum_sub_distrib, sum_add_distrib,
    ← sum_mul] at ht
  rw [ha, h1] at ht
  linarith

theorem renyiStep (s : Finset ι) (p b c : ι → ℝ)
    (hp : ∀ i ∈ s, 0 < p i) (hb : ∀ i ∈ s, 0 < b i)
    (hc : ∀ i ∈ s, 0 < c i) (h1 : ∑ i ∈ s, p i = 1)
    (v : ℝ) (hv : 0 < v) (hv' : ∑ i ∈ s, b i ^2 / c i = v) :
    ∑ i ∈ s, p i * (Real.log (p i)-Real.log (c i)) ≤
        2*(∑ i ∈ s, p i * (Real.log (p i)-Real.log (b i))) + Real.log v := by
  have hh : (∑ i ∈ s, p i*(Real.log (p i)-Real.log (c i))) ≤
      ∑ i ∈ s, (2*(p i*(Real.log (p i)-Real.log (b i))) +
            p i*Real.log v + ((b i)^2/c i/v - p i)) := by
    apply sum_le_sum
    intro i hi
    have hh := negativeDensity (p i) ((b i)^2/c i/v) (hp i hi) (by
      have := hb i hi
      have := hc i hi
      positivity)
    rw [Real.log_div (by have := hb i hi; have := hc i hi; positivity) hv.ne',
      Real.log_div (by have := hb i hi; positivity) (hc i hi).ne',
      Real.log_pow] at hh
    norm_num at hh
    linarith
  have hq : ∑ i ∈ s, b i ^2 / c i / v = 1 := by
    simp only [div_eq_mul_inv, ← sum_mul] at hv' ⊢
    rw [hv', mul_inv_cancel₀ hv.ne']
  rw [sum_add_distrib, sum_add_distrib, ← mul_sum, ← sum_mul, h1,
    one_mul, sum_sub_distrib, hq, h1, sub_self, add_zero] at hh
  exact hh

theorem columnSquare (s : Finset ι) (x w : ι → ℝ) (y : ℝ)
    (hw : ∀ i ∈ s, 0 < w i) :
    ∑ i ∈ s, (2*y*x i-y^2*w i) ≤ ∑ i ∈ s, x i ^2/w i := by
  apply sum_le_sum
  intro i hi
  apply (le_div_iff₀ (hw i hi)).mpr
  linarith [sq_nonneg (x i-y*w i)]

theorem maskPair (x y : ℝ) : 2*x*y ≤ x^2+y^2 := by
  nlinarith [sq_nonneg (x-y)]

theorem heavyRate (d : ℝ) (h : 1/2 < d) : 1 ≤ 4*d^2 := by nlinarith

theorem avoidPair (u v : ℝ) (hu : 0 ≤ u) (hv : 0 ≤ v) :
    1-u/(1+u)*(v/(1+v)) ≥ 1/(1+u*v) := by
  have hp : 0 < 1+u := by positivity
  have hq : 0 < 1+v := by positivity
  have hr : 0 < 1+u*v := by positivity
  field_simp
  linarith [mul_nonneg (mul_nonneg hu hv) (add_nonneg hu hv)]

theorem colourStep (b c k t : ℝ) (h : c ≤ 2*b+t) (hb : b ≤ k) :
    c ≤ 2*k+t := by linarith

theorem likelihoodShift (a b c d A B C D : ℝ) :
    (A+D-B-C)-(a+d-b-c) = (A-a)+(D-d)-(B-b)-(C-c) := by ring

theorem likelihoodLower (a b c d A B C D u : ℝ)
    (ha : a-A ≤ u) (hd : d-D ≤ u) (hb : B-b ≤ u) (hc : C-c ≤ u) :
    a+d-b-c ≤ A+D-B-C+4*u := by linarith

theorem threshold (a b c d u : ℝ)
    (h₁ : a-b ≤ 4*u) (h₂ : b-c ≤ u) (h₃ : c-d ≤ u) :
    a ≤ d+6*u := by linarith

theorem screening (m e c d : ℝ) (he : 0 < e) (hm : m*e ≤ d) :
    c+m ≤ c+d/e := by
  exact add_le_add_right ((le_div_iff₀ he).mpr hm) _

theorem covarianceArea (a b c d : ℝ)
    (h : 3*a/4 ≤ b) (h' : 3*b/4 ≤ c) (hc : c ≤ d) :
    9*a/16 ≤ d := by linarith

theorem maskVariance (p : ℝ) : p*(1-p) ≤ p := by nlinarith [sq_nonneg p]

theorem gaugeQuotient {G : Type*} [Group G] (x y u a b : G) :
    (x*a⁻¹)*(a*u*b⁻¹)*(y*b⁻¹)⁻¹ = x*u*y⁻¹ := by group

theorem treeNormalized {G : Type*} [Group G] (x u : G) :
    x*u*(x*u)⁻¹ = 1 := by group

theorem forestInverse {G : Type*} [Group G] (p q u : G) :
    p⁻¹*(p*u*q⁻¹)*q = u := by group

theorem centralHeat {G : Type*} [Group G] (p q u z : G) :
    p*(u*z)*q⁻¹ = (p*u*q⁻¹)*(q*z*q⁻¹) := by group

theorem hiddenMixture (q a : ℝ) :
    (1-q)*a+q*(1/2) = a+q*(1/2-a) := by ring

theorem maskEntropy (p a b : ℝ) :
    (1-p)*a+p*b-a = p*(b-a) := by ring

theorem subsetFactor (m n j : ℝ) (hj : 0 ≤ j) (h : m ≤ n)
    (hj' : j < n) : (m-j)/(n-j) ≤ m/n := by
  apply (div_le_div_iff₀ (sub_pos.mpr hj') (by linarith)).mpr
  linarith [mul_nonneg hj (sub_nonneg.mpr h)]

theorem cappedLoss (x t : ℝ) (ht : 0 < t) :
    x - min x (1/t) ≤ t*x^2 := by
  rcases le_total x (1/t) with h | h
  · rw [min_eq_left h, sub_self]
    exact mul_nonneg ht.le (sq_nonneg x)
  · rw [min_eq_right h]
    have h' : 1 ≤ x*t := (div_le_iff₀ ht).mp h
    have hx : 0 ≤ x := (show 0 ≤ 1/t by positivity).trans h
    linarith [mul_le_mul_of_nonneg_left h' hx, show 0 < 1/t by positivity]

theorem laplaceBracket (s c r : ℝ) (hs : 0 < s)
    (he : s*c = 1/4) (hr : r*c ≤ 1/32) :
    1-s+(4*s*r+s^2/2)*c ≤ 1-3*s/4 := by
  linarith [mul_le_mul_of_nonneg_left hr hs.le, congrArg (s * ·) he]

theorem deficitCross (u v a b : ℝ) (hu : 0 ≤ u) (hv : 0 ≤ v)
    (hx : u ≤ a) (hy : v ≤ b) : u*v ≤ a*b := by
  exact mul_le_mul hx hy hv (hu.trans hx)

theorem capProb (x n m w : ℝ) (hm : 0 < m) (hn : 0 < n)
    (hw : 1/2 ≤ w) (hx : x ≤ n/(4*m)) :
    x/(n*w) ≤ 1/(2*m) := by
  have hw' : 0 < w := by linarith
  apply (div_le_div_iff₀ (by positivity) (by positivity)).mpr
  have hi := (le_div_iff₀ (by positivity : 0 < 4*m)).mp hx
  linarith [mul_le_mul_of_nonneg_left hw hn.le]

theorem conditionalStep (s : Finset ι) (p : ι → ℝ) (z : ℝ)
    (hz : z ≤ 1/2) :
    ∑ i ∈ s, p i / (1-z) * p i ≤ 2*∑ i ∈ s, p i^2 := by
  rw [mul_sum]
  apply sum_le_sum
  intro i _
  rw [div_mul_eq_mul_div]
  apply (div_le_iff₀ (by linarith : 0 < 1-z)).mpr
  linarith [mul_le_mul_of_nonneg_left hz (sq_nonneg (p i))]

theorem collisionSums (m : ℕ) (d : ℝ) :
    (∑ j ∈ range m, 4*(j:ℝ)*d) = 2*(m:ℝ)*((m:ℝ)-1)*d := by
  induction m with
  | zero => simp
  | succ m ih =>
    rw [sum_range_succ, ih, Nat.cast_succ]
    ring

theorem goodSquare (x y n w : ℝ) (hn : 0 < n) (hx : 0 ≤ x)
    (hxy : x ≤ y) (hw : 1/2 ≤ w) :
    (x/(n*w))^2 ≤ 4*y^2/n^2 := by
  have hw' : 0 < w := by linarith
  have hy := hx.trans hxy
  have ht : x/(n*w) ≤ 2*y/n := by
    apply (div_le_div_iff₀ (by positivity) hn).mpr
    linarith [mul_le_mul_of_nonneg_left hw (mul_nonneg hy hn.le),
      mul_le_mul_of_nonneg_right hxy hn.le]
  calc
    _ ≤ (2*y/n)^2 := pow_le_pow_left₀ (by positivity) ht 2
    _ = _ := by ring

theorem blockCost (m n : ℝ) (hm : 1 ≤ m) (hn : m ≤ n) :
    m*(m/n+1/n+m^2/n^2) ≤ 3*(m^2/n) := by
  have hp : 0 < n := by linarith
  have hpm : 0 < m := by linarith
  field_simp
  linarith [mul_nonneg (sub_nonneg.mpr hn) hpm.le,
    mul_nonneg hp.le (sub_nonneg.mpr hm)]

theorem colourLaplace (s c r d : ℝ) (hs : 0 < s)
    (he : s*c = 1/4) (hr : d*r*c ≤ 1/128) :
    1-s+(16*d*s*r+s^2/2)*c ≤ 1-3*s/4 := by
  linarith [mul_le_mul_of_nonneg_left hr hs.le, congrArg (s * ·) he]

theorem noOverlap (x y z : ℝ) (hx : x ≤ 1/8) (hy : y ≤ 1/8)
    (hz : z ≤ 2*(x+y)) : 1/2 ≤ 1-z := by linarith

theorem pairBound (a b p : ℝ) (ha : a ≤ p) (hb : 1/2 ≤ b) (hp : 0 ≤ p) :
    a/b ≤ 2*p := by
  apply (div_le_iff₀ (by linarith : 0 < b)).mpr
  linarith [mul_le_mul_of_nonneg_left hb hp]

theorem revealBound (a b q : ℝ) (ha : a ≤ q) (hb : 3/4 ≤ b) (hq : 0 ≤ q) :
    a/b ≤ 4/3*q := by
  apply (div_le_iff₀ (by linarith : 0 < b)).mpr
  linarith [mul_le_mul_of_nonneg_left hb hq]

theorem conflictLog (p : ℝ) (hp : 0 ≤ p) (hu : p ≤ 1/8) :
    -Real.log (1-2*p) ≤ 4*p := by
  have h : 0 < 1-2*p := by linarith
  have hv := Real.log_le_sub_one_of_pos (inv_pos.mpr h)
  rw [Real.log_inv] at hv
  apply hv.trans
  rw [sub_le_iff_le_add, inv_eq_one_div]
  apply (div_le_iff₀ h).mpr
  linarith [mul_nonneg hp (sub_nonneg.mpr hu)]

theorem chargeCollision (s : Finset ι) (m : ι → ι → ℝ) (x : ι → ℝ) (d : ℝ)
    (hp : ∀ i ∈ s, ∀ j ∈ s, 0 ≤ m i j)
    (hr : ∀ i ∈ s, ∑ j ∈ s, m i j ≤ d)
    (hc : ∀ j ∈ s, ∑ i ∈ s, m i j ≤ d) :
    ∑ i ∈ s, ∑ j ∈ s, m i j * x i * x j ≤ d * ∑ i ∈ s, (x i)^2 := by
  have hrow : (∑ i ∈ s, ∑ j ∈ s, m i j * (x i)^2) ≤ d * ∑ i ∈ s, (x i)^2 := by
    rw [mul_sum]
    apply sum_le_sum
    intro i hi
    rw [← sum_mul]
    exact mul_le_mul_of_nonneg_right (hr i hi) (sq_nonneg (x i))
  have hcol : (∑ i ∈ s, ∑ j ∈ s, m i j * (x j)^2) ≤ d * ∑ i ∈ s, (x i)^2 := by
    rw [sum_comm, mul_sum]
    apply sum_le_sum
    intro j hj
    rw [← sum_mul]
    exact mul_le_mul_of_nonneg_right (hc j hj) (sq_nonneg (x j))
  have h : (∑ i ∈ s, ∑ j ∈ s,
      (m i j * (x i)^2+m i j * (x j)^2 - 2*(m i j*x i*x j))) ≥ 0 := by
    apply sum_nonneg
    intro i hi
    apply sum_nonneg
    intro j hj
    linarith [mul_nonneg (hp i hi j hj) (sq_nonneg (x i - x j))]
  simp only [sum_sub_distrib, sum_add_distrib, ← mul_sum] at h
  linarith

#print axioms colourLaplace
#print axioms noOverlap
#print axioms pairBound
#print axioms revealBound
#print axioms conflictLog
#print axioms chargeCollision
#print axioms subsetFactor
#print axioms cappedLoss
#print axioms laplaceBracket
#print axioms deficitCross
#print axioms capProb
#print axioms conditionalStep
#print axioms collisionSums
#print axioms goodSquare
#print axioms blockCost
#print axioms pathFour
#print axioms treeDeviation
#print axioms commutator
#print axioms invertRotations
#print axioms capCharge
#print axioms shellJoin
#print axioms referenceRatio
#print axioms dyadicSum
#print axioms chooseSeam
#print axioms twoCharges
#print axioms twoDirections
#print axioms negativeDensity
#print axioms averageAbs
#print axioms conditionLoss
#print axioms heatRate
#print axioms stripChain
#print axioms rawStripEdges
#print axioms totalCap
#print axioms arbitraryWidth
#print axioms entropyDerivative
#print axioms faceHessian
#print axioms adjacentBudget
#print axioms jointConstant
#print axioms inverseCurvature
#print axioms inverseAverage
#print axioms renyiStep
#print axioms columnSquare
#print axioms maskPair
#print axioms heavyRate
#print axioms avoidPair
#print axioms colourStep
#print axioms likelihoodShift
#print axioms likelihoodLower
#print axioms threshold
#print axioms screening
#print axioms covarianceArea
#print axioms maskVariance
#print axioms gaugeQuotient
#print axioms treeNormalized
#print axioms forestInverse
#print axioms centralHeat
#print axioms hiddenMixture
#print axioms maskEntropy

end Budget211
