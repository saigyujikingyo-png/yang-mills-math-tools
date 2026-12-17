import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- NQ1–103. Finite sums and scalar steps only. -/
noncomputable section
namespace Squares177
open Finset

-- NQ5–9. The integer-root comparison is at one spectral value.
theorem squaredDifference (a b : ℝ) : (a-b)^2 ≤ 2*a^2+2*b^2 := by
  nlinarith [sq_nonneg (a+b)]

theorem powerGap (n : ℕ) (r s : ℝ) (hr : r^n = s) (h : s ≤ r)
    (hr₁ : r ≤ 1) (hs : 0 ≤ s) (hn : 1 ≤ n) :
    (r-s)^n ≤ s*(1-s) := by
  have hr' : r-s ≤ r*(1-s) := by nlinarith
  have hs' : 0 ≤ 1-s := by linarith
  calc
    _ ≤ (r*(1-s))^n := pow_le_pow_left₀ (by linarith) hr' _
    _ = s*(1-s)^n := by rw [mul_pow, hr]
    _ ≤ s*(1-s) := by
      apply mul_le_mul_of_nonneg_left _ hs
      simpa using pow_le_pow_of_le_one hs' (by linarith : 1-s ≤ 1) hn

theorem earlyGap (p q : ℝ) (hp : 1/4 ≤ p) (hq : q ≤ 1/8) :
    1/8 ≤ p-q := by linarith

theorem doubleTimeGap (x : ℝ) :
    (1-x^2)-(1-x) = x*(1-x) := by ring

theorem pinnedMargin (p q r δ : ℝ) (hp : 1/4 ≤ p) (hq : 2*δ ≤ q-p)
    (hr : q-r ≤ δ) : 1/4+δ ≤ r := by linarith

theorem hodgeSum {ι : Type*} (s : Finset ι) (w z : ι → ℝ) (χ : ℝ)
    (hw : ∑ i ∈ s, w i = 1) (hz : ∀ i ∈ s, z i ≤ χ*w i) :
    ∑ i ∈ s, z i ≤ χ := by
  calc
    _ ≤ ∑ i ∈ s, χ*w i := sum_le_sum hz
    _ = χ := by rw [← mul_sum, hw, mul_one]

theorem reportAllowance (d h δ : ℝ) (h₁ : d ≤ h+δ/3)
    (h₂ : δ < d) : 2*δ/3 < h := by linarith

-- NQ10–18. Perspective variance and empirical samples.
theorem centerOne (x t b : ℝ) (ht : 0 < t) :
    t*b^2-2*b*x+x^2/t = (t*b-x)^2/t := by
  field_simp
  ring

theorem centerVector {ι : Type*} (s : Finset ι) (x b : ι → ℝ)
    (t : ℝ) (ht : 0 < t) :
    t-(∑ i ∈ s, (x i)^2/t)
      ≤ t+∑ i ∈ s, (t*(b i)^2-2*b i*x i) := by
  have h : (0 : ℝ) ≤ ∑ i ∈ s, ((t*(b i)^2-2*b i*x i) + (x i)^2/t) := by
    apply sum_nonneg
    intro i _
    rw [centerOne _ _ _ ht]
    positivity
  rw [sum_add_distrib] at h
  linarith

theorem mergeCenter (x y t u : ℝ) (ht : 0 < t) (hu : 0 < u) :
    x^2/t+y^2/u-(x+y)^2/(t+u) = (u*x-t*y)^2/(t*u*(t+u)) := by
  field_simp
  ring

theorem mergeVariance (x y t u : ℝ) (ht : 0 < t) (hu : 0 < u) :
    (t-x^2/t)+(u-y^2/u) ≤ t+u-(x+y)^2/(t+u) := by
  have h := mergeCenter x y t u ht hu
  have hp : 0 ≤ (u*x-t*y)^2/(t*u*(t+u)) := by positivity
  linarith

theorem meanLower {ι : Type*} (s : Finset ι) (w d : ι → ℝ) (t : ℝ)
    (hw : ∑ i ∈ s, w i = 1) (hp : ∀ i ∈ s, 0 ≤ w i)
    (hd : ∀ i ∈ s, t ≤ d i) : t ≤ ∑ i ∈ s, w i*d i := by
  calc
    t = ∑ i ∈ s, w i*t := by rw [← sum_mul, hw, one_mul]
    _ ≤ _ := sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (hd i hi) (hp i hi)

theorem empiricalPairs (r p : ℝ) (hr : 0 < r) :
    r*(r-1)*p/r^2 = (1-1/r)*p := by field_simp

theorem empiricalDiagonal (r p : ℝ) (hr : 0 < r) :
    (r+r*(r-1)*p)/r^2 = 1/r+(1-1/r)*p := by field_simp

theorem sampleMerge (a b e d : ℝ) (ha : a ≤ b+e) (hb : b ≤ d) :
    a ≤ d+e := by linarith

theorem sampleLower (r p V x ε : ℝ) (hr : 0 < r) (hp : p ≤ 1)
    (he : (1-1/r)*p ≤ V+x+ε) : p ≤ V+x+ε+1/r := by
  have h : p/r ≤ 1/r := div_le_div_of_nonneg_right hp hr.le
  rw [div_eq_mul_inv, div_eq_mul_inv] at h
  simp only [div_eq_mul_inv] at he ⊢
  nlinarith

theorem sampleEscape (p V x ε u δ : ℝ) (h : p ≤ V+x+ε+u)
    (hp : 1/4+δ ≤ p) (hv : V ≤ 1/4+δ/8) (hu : u ≤ δ/4)
    (he : ε ≤ δ/8) : δ/2 ≤ x := by linarith

theorem resetProjection (s t : ℝ) :
    s*(1-t)+(1-s)*t+(1-s)*(1-t) = 1-s*t := by ring

theorem conditionalRefresh (p t ξ : ℝ) (h : 1/4+ξ ≤ p)
    (hp : p ≤ 1) (ht : 0 ≤ t) (he : t ≤ ξ) : 1/4 ≤ (1-t)*p := by
  nlinarith

-- NQ19–28. Euclidean midpoint and the small configurations.
theorem midpointSquare (a b z : ℝ) :
    (z-(a+b)/2)^2 = ((z-a)^2+(z-b)^2)/2-(a-b)^2/4 := by ring

theorem centeredExpansion (x m z : ℝ) :
    (x-z)^2 = (x-m)^2 + 2*(m-z)*(x-m) + (m-z)^2 := by ring

theorem centerSum {ι : Type*} (s : Finset ι) (w x : ι → ℝ) (m z : ℝ)
    (hw : ∑ i ∈ s, w i = 1) (hm : ∑ i ∈ s, w i*x i = m) :
    (∑ i ∈ s, w i*(x i-z)^2) =
      (∑ i ∈ s, w i*(x i-m)^2) + (m-z)^2 := by
  calc
    _ = ∑ i ∈ s, (w i*(x i-m)^2 + (2*(m-z))*(w i*x i) +
                    ((m-z)^2-2*(m-z)*m)*w i) := by
      apply sum_congr rfl
      intro i _
      ring
    _ = _ := by rw [sum_add_distrib, sum_add_distrib, ← mul_sum, ← mul_sum, hw, hm]; ring

theorem triangleLower (a b c : ℝ) (h : 5 ≤ a+b+c) :
    10/9 ≤ 2*(a+b+c)/9 := by linarith

theorem diameterEdge (a b e : ℝ) (he : e ≤ a+b-2/2)
    (hs : a+b ≤ 2) : e ≤ 1 := by linarith

theorem distanceMass (p₀ p₁ p₂ p₃ p₄ : ℝ)
    (hp : p₀+p₁+p₂+p₃+p₄ = 1) (hz : 0 ≤ p₀) (h : 0 ≤ p₃) :
    p₁+2*p₂+3*p₃+4*p₄-1 ≤ p₂+3*(p₃+p₄) := by linarith

theorem hingeCost (a b : ℝ) (h : a ≤ 2) (g : b ≤ 2) :
    a+b-2 ≤ 2 := by linarith

theorem longCost (a b : ℝ) (h : a ≤ 4) (g : b ≤ 4) :
    a+b-2 ≤ 6 := by linarith

theorem hingeSquare (x a b p : ℝ) (hx : 0 ≤ x) (hb : x ≤ 3)
    (ha : 0 ≤ a) (hp : x ≤ p+3*a) (ht : x*p ≤ 2*b+12*a) :
    x^2 ≤ 2*b+21*a := by
  nlinarith [mul_le_mul_of_nonneg_left hp hx, mul_le_mul_of_nonneg_right hb ha]

theorem scalarJensen {ι : Type*} (s : Finset ι) (w x : ι → ℝ)
    (hw : ∑ i ∈ s, w i = 1) (hp : ∀ i ∈ s, 0 ≤ w i)
    (m : ℝ) (hm : ∑ i ∈ s, w i*x i = m) :
    m^2 ≤ ∑ i ∈ s, w i*(x i)^2 := by
  have h := centerSum s w x m 0 hw hm
  simp only [sub_zero] at h
  have he : (0 : ℝ) ≤ ∑ i ∈ s, w i*(x i-m)^2 :=
    sum_nonneg fun i hi => mul_nonneg (hp i hi) (sq_nonneg _)
  linarith

theorem averagedHinge {ι : Type*} (s : Finset ι) (w x a b : ι → ℝ)
    (hw : ∑ i ∈ s, w i = 1) (hp : ∀ i ∈ s, 0 ≤ w i)
    (m γ : ℝ) (hm : ∑ i ∈ s, w i*x i = m)
    (hg : 0 ≤ γ) (hl : 4*γ ≤ m)
    (he : ∀ i ∈ s, x i^2 ≤ 2*b i+21*a i) :
    16*γ^2 ≤ 2*(∑ i ∈ s, w i*b i)+21*(∑ i ∈ s, w i*a i) := by
  calc
    _ ≤ m^2 := by nlinarith
    _ ≤ ∑ i ∈ s, w i*(x i)^2 := scalarJensen s w x hw hp m hm
    _ ≤ ∑ i ∈ s, w i*(2*b i+21*a i) :=
      sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (he i hi) (hp i hi)
    _ = _ := by
      rw [mul_sum, mul_sum, ← sum_add_distrib]
      apply sum_congr rfl
      intro i _
      ring

theorem coverCost (a b h ε : ℝ) (ha : a ≤ 2*h+ε) (hb : b ≤ 3*h+3*ε) :
    2*b+21*a ≤ 48*h+27*ε := by linarith

theorem eitherShape (a b γ : ℝ) (h : 16*γ^2 ≤ 2*b+21*a) :
    16*γ^2/23 ≤ a ∨ 16*γ^2/23 ≤ b := by
  by_cases hx : 16*γ^2/23 ≤ a
  · exact Or.inl hx
  · right
    linarith

theorem greedyLetters (n : ℝ) : 12*(3*5/(4*n)) = 45/n := by ring

theorem binaryTriangle (x y z : ℕ) (hx : x+y = 2)
    (hy : y+z = 2) (hz : z+x = 2) : x = 1 ∧ y = 1 ∧ z = 1 := by omega

theorem binaryTwo (u v : ℝ) :
    2*u*(1-u)+2*v*(1-v) ≤ 1 := by
  nlinarith [sq_nonneg (u-1/2), sq_nonneg (v-1/2)]

-- NQ29–38. Cuboids, positivity and interpolation.
theorem commonBranch (a b x : ℝ) (hx : 0 ≤ x) (ha : x ≤ a) (hb : x ≤ b) :
    x^2 ≤ a*b := by nlinarith [mul_le_mul ha hb hx (le_trans hx ha)]

theorem weightedCauchy (a b p : ℝ) (h : a^2 ≤ p*b)
    (hp : p ≤ 1) (hb : 0 ≤ b) : a^2 ≤ b := by nlinarith

theorem colorRetention : ((3*2*1:ℝ)/3^3)^4 = (2/9)^4 := by norm_num

theorem boxProbability (a b p : ℝ) (ha : a ≤ 3^12*p)
    (hb : (2/9)^4*b ≤ a) : (2/9)^4*b/(3^12) ≤ p := by linarith

theorem squareTwice (a b c : ℝ) (h : a^2 ≤ b) (g : b^2 ≤ c) :
    a^4 ≤ c := by nlinarith [sq_nonneg a, mul_self_le_mul_self (sq_nonneg a) h]

theorem twoErrors (a b d : ℝ) (h : a ≤ b+d) (g : b ≤ d) : a ≤ 2*d := by linarith

theorem tailAllowance (n l a : ℝ) (hn : 0 < l+1)
    (he : 2*n ≤ a*(l+1)^2) : n/(l+1)^2 ≤ a/2 := by
  rw [div_le_iff₀ (by positivity : 0 < (l+1)^2)]
  linarith

theorem polynomialLower (a p M : ℝ) (hM : 0 < M) (h : a ≤ M*p+a/2) :
    a/(2*M) ≤ p := by rw [div_le_iff₀ (by positivity : 0 < 2*M)]; nlinarith

theorem polynomialRecursion (x : ℕ) : 6*7^(x+1)+7^x ≤ 7^(x+2) := by
  rw [pow_succ _ (x+1), pow_succ _ x]
  omega

theorem allTriples (p u e : ℝ) (h : p ≤ 4*u+e) :
    (p-e)/4 ≤ u := by linarith

theorem actualPattern (p u a b : ℝ) (h : p-u ≤ a+a+b) :
    p-2*a-b ≤ u := by linarith


-- NQ39–46. Diameter, collision mass and rank.
theorem spectralTail (q c ε : ℝ) (h : q ≤ c+ε) : q-ε ≤ c := by linarith

theorem fourSquare (a b c d : ℝ) :
    (a+b+c+d)^2 ≤ 4*(a^2+b^2+c^2+d^2) := by
  nlinarith [sq_nonneg (a-b), sq_nonneg (a-c), sq_nonneg (a-d),
             sq_nonneg (b-c), sq_nonneg (b-d), sq_nonneg (c-d)]

theorem starMean (t : ℝ) (hu : t ≤ 1) :
    2*t-t^2/2 ≤ 3/2 := by nlinarith

theorem binaryStar (a b c d : ℝ)
    (hu : a+b+c+d ≤ 1) :
    2*(a*(1-a)+b*(1-b)+c*(1-c)+d*(1-d)) ≤ 3/2 := by
  nlinarith [fourSquare a b c d, starMean _ hu]

theorem threeBits (u v w : ℝ) :
    2*u*(1-u)+2*v*(1-v)+2*w*(1-w) ≤ 3/2 := by
  nlinarith [binaryTwo u v, sq_nonneg (w-1/2)]

theorem noThreeSingle (p x : ℝ) (h : 4*p ≤ 2+x) :
    1/2-x/4 ≤ 1-p := by linarith

theorem noFourSingle (p x : ℝ) (h : 4*p ≤ 3+x) :
    1/4-x/4 ≤ 1-p := by linarith

theorem noThreeBinary (p x : ℝ) (h : 4*p ≤ 3/2+x) :
    5/8-x/4 ≤ 1-p := by linarith

theorem sixPairReturn (q x : ℝ) (h : 1-x ≤ 6*q) :
    (1-x)/6 ≤ q := by linarith

theorem shellCardinal (q : ℕ) : 1+4*q = 4*(q+1)-3 := by omega

theorem finiteCollision {ι : Type*} (s : Finset ι) (w : ι → ℝ)
    (hw : ∑ i ∈ s, w i = 1) (r : ℝ) (hr : 0 < r)
    (hc : (s.card:ℝ) ≤ r) :
    1/r ≤ ∑ i ∈ s, (w i)^2 := by
  have hh : (0 : ℝ) ≤ ∑ i ∈ s, ((w i)^2-2/r*w i+1/r^2) := by
    apply sum_nonneg
    intro i _
    have he : (w i)^2-2/r*w i+1/r^2 = (w i-1/r)^2 := by ring
    rw [he]
    exact sq_nonneg _
  rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, hw, sum_const, nsmul_eq_mul] at hh
  have he : (s.card : ℝ)*(1/r^2) ≤ 1/r := by
    have ht := mul_le_mul_of_nonneg_right hc (by positivity : 0 ≤ 1/r^2)
    have ht' : r*(1/r^2) = 1/r := by field_simp
    exact ht.trans ht'.le
  rw [show (2:ℝ)/r = 2*(1/r) by ring] at hh
  linarith

theorem collisionWithError (p c e r : ℝ) (hr : 0 < r)
    (hp : 0 ≤ p) (hc : c ≤ 1/r+(1-1/r)*p+e) : c-e-1/r ≤ p := by
  have h : 0 ≤ 1/r*p := by positivity
  nlinarith

theorem rankFromAtoms (p c n : ℝ) (hp : 0 < p)
    (h : c ≤ n*p) : c/p ≤ n := (div_le_iff₀ hp).mpr h

-- NQ47–59. Weighted exterior square and the fixed and conditional spectra.
theorem wedgePair (x y a b : ℝ) :
    (x*y-a*b + y*x-b*a)/2 = x*y-a*b := by ring

theorem weightedWedge {ι : Type*} (s : Finset ι) (w z : ι → ℝ)
    (a : ι → ι → ℝ) :
    (∑ i ∈ s, ∑ j ∈ s, w i*w j*(z i*z j-(a i j)^2)) =
      (∑ i ∈ s, w i*z i)^2 -
      ∑ i ∈ s, ∑ j ∈ s, w i*w j*(a i j)^2 := by
  rw [pow_two, sum_mul, ← sum_sub_distrib]
  apply sum_congr rfl
  intro i _
  rw [mul_sum, ← sum_sub_distrib]
  apply sum_congr rfl
  intro j _
  ring

theorem rowCharge {ι : Type*} (s : Finset ι) (w z : ι → ℝ) (p : ℝ)
    (hp : 0 ≤ p) (hw : ∀ i ∈ s, w i ≤ p)
    (hz : ∑ i ∈ s, (z i)^2 ≤ 1) :
    ∑ i ∈ s, w i*(z i)^2 ≤ p := by
  calc
    _ ≤ ∑ i ∈ s, p*(z i)^2 :=
      sum_le_sum fun i hi => mul_le_mul_of_nonneg_right (hw i hi) (sq_nonneg _)
    _ ≤ p := by rw [← mul_sum]; nlinarith

theorem projectionEstimate (f p t : ℝ) (hf : 0 < f)
    (hh : f^2 ≤ p*f+t*f) : f ≤ p+t := by
  nlinarith

theorem projectionSquare (f p t : ℝ) (hz : 0 ≤ f) (hf : f ≤ 1) (hp : 0 ≤ p)
    (ht : 0 ≤ t) (hh : f ≤ p+t) : f^2 ≤ p^2+2*t := by
  by_cases h' : p ≤ f
  · have ha : f-p ≤ t := by linarith
    nlinarith [mul_le_mul ha (show f+p ≤ 2 by linarith)
                 (by linarith : 0 ≤ f+p) ht]
  · nlinarith

theorem fixedCharge (p q t : ℝ) (hp : 0 < p) (hq : 0 < q) :
    2*p*q*(t/(2*p*q)) = t := by field_simp

theorem lowWeight (w p g c f a : ℝ) (hw : c^2-p ≤ g)
    (hg : g ≤ w+f+2*a) : c^2-p-2*a-f ≤ w := by linarith

theorem wideWeight (c e p a f w : ℝ)
    (hc : 1-e/4 ≤ c) (hp : p+2*a+f ≤ e/2)
    (hw : c^2-p-2*a-f ≤ w) : 1-e ≤ w := by
  nlinarith [sq_nonneg (c-1)]

theorem nestedWindows (s l d f : ℝ) :
    s*d+(l-s)*f = (d-f)*s+f*l := by ring

theorem twoWindowsLower (s l d f a b : ℝ)
    (hs : a ≤ s) (hl : b ≤ l) (hd : f ≤ d) (hf : 0 ≤ f) :
    (d-f)*a+f*b ≤ (d-f)*s+f*l := by
  apply add_le_add
  · exact mul_le_mul_of_nonneg_left hs (sub_nonneg.mpr hd)
  · exact mul_le_mul_of_nonneg_left hl hf

theorem strictFinite (b e : ℝ) (hb : b^2 < 1) (he : 0 < e) :
    b^2 < b^2+(1-b^2)/2*e := by
  have h : 0 < (1-b^2)/2*e := by
    have h' := sub_pos.mpr hb
    positivity
  linarith

theorem fourBreaks :
    (1/2:ℝ)^2 = 1/4 ∧ (1/4:ℝ)^2 = 1/16 ∧
    (5/8:ℝ)^2 = 25/64 ∧ (1/8:ℝ)^2 = 1/64 := by norm_num

theorem weightedShell (w θ p d : ℝ) (ht : θ < 1)
    (h : w ≤ θ+(1-θ)*(d+p)) : (w-θ)/(1-θ)-d ≤ p := by
  rw [sub_le_iff_le_add, div_le_iff₀ (by linarith : 0 < 1-θ)]
  linarith

theorem shellMixture (p q c : ℝ) (hp : 0 ≤ p) (hq : q ≤ 1)
    (hc : 0 ≤ c) : 2*(c*p)*q ≤ 2*c*p := by
  nlinarith [mul_le_mul_of_nonneg_left hq (by positivity : 0 ≤ c*p)]

theorem weightedRank (x y z a : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (hz : a ≤ z) : x*y*a ≤ x*y*z :=
  mul_le_mul_of_nonneg_left hz (mul_nonneg hx hy)

-- NQ60–69. The companion kernels and control identities.
theorem nestedReset (r s t u : ℝ) :
    r*s*(t*u+ t*(1-u)+(1-t)*u+(1-t)*(1-u)) = r*s := by ring

theorem symmetricClasses :
    (3/4:ℝ)*(1/2) = 3/8 ∧ (1/2:ℝ)*(1/4) = 1/8 ∧
    (1/4:ℝ)*(1/8) = 1/32 ∧ (3/4:ℝ)*(1/8) = 3/32 := by norm_num

theorem firstCrossings :
    (1-1/3:ℝ)*(3/8) = 1/4 ∧ (1-1/2:ℝ)*(1/2) = 1/4 := by norm_num

theorem loopCount (x y : ℝ) (h : 2*x+2*y < 1) :
    x+y < 1/2 := by linarith

theorem magnetic (a b : ℝ) (h : a ≠ b) :
    4*a*b < (a+b)^2 := by nlinarith [sq_pos_of_ne_zero (sub_ne_zero.mpr h)]

theorem maxwellFlux : ((2:ℝ)^2/3)^3 = 64/27 := by norm_num

theorem formalRoot : (2:ℝ)-40*(1/20) = 0 := by norm_num

theorem thermalConvex (r : ℝ) :
    (1+3*r)*(1+3*r^3)-(1+3*r^2)^2 = 3*r*(1-r)^2 := by ring

theorem mixedRoot (a b u v : ℝ) :
    (a+b)*(a*u^2+b*v^2)-(a*u+b*v)^2 = a*b*(u-v)^2 := by ring


-- NQ70–79. Transfer from the fixed pair to a single ordered path.
theorem twoPartMovement (a b c ω : ℝ) (h : a ≤ b+c) (hb : b ≤ ω)
    (hc : c ≤ ω) : a ≤ 2*ω := by linarith

theorem transportBox (a b d z f : ℝ) (ha : a^2 ≤ b) (hb : b ≤ d)
    (hd : d ≤ z+f) : a^2-f ≤ z := by linarith

theorem colorAveraging (u v c t : ℝ) (hc : 0 < c)
    (he : (u/c)^2 ≤ v/c+t) : u^2/c-c*t ≤ v := by
  field_simp at he ⊢
  nlinarith

theorem lowValue (h δ : ℝ) (hh : h^2 ≤ 2*δ*h)
    (hδ : 0 < δ) : h ≤ 2*δ := by
  by_contra! hn
  nlinarith [mul_pos (by linarith : 0 < h) (by linarith : 0 < h-2*δ)]

theorem pathGoodSet (a m n δ d : ℝ) (h : a ≤ m+n*(2*δ+d)) :
    a-2*n*δ-n*d ≤ m := by linarith

theorem kernelStep (w z u δ : ℝ) (hz : z^2 ≤ u) (hw : δ*w ≤ z)
    (hp : 0 ≤ δ*w) : δ^2*w^2 ≤ u := by
  nlinarith [sq_le_sq₀ hp (by linarith : 0 ≤ z) |>.mpr hw]

theorem pathExponentStep (p : ℕ) (hp : 1 ≤ p) :
    2+2*(3*p-2) = 3*(2*p)-2 := by omega

theorem pathExponentEnd (p : ℕ) (hp : 1 ≤ p) :
    1+(3*p-2) = 3*p-1 := by omega

theorem rowError (x y a b : ℝ) (h : |x-y| ≤ a+b) :
    y-a-b ≤ x ∧ x ≤ y+a+b := by
  rcases abs_le.mp h with ⟨h₁,h₂⟩
  constructor <;> linarith

theorem productError (x y z w a b : ℝ)
    (hxy : |x-y| ≤ a) (hzw : |z-w| ≤ b) (hy : |y| ≤ 1) (hz : |z| ≤ 1) :
    |x*z-y*w| ≤ a+b := by
  calc
    _ = |(x-y)*z+y*(z-w)| := by ring_nf
    _ ≤ |(x-y)*z|+|y*(z-w)| := abs_add_le _ _
    _ ≤ a+b := by
      rw [abs_mul, abs_mul]
      have h₁ := mul_le_mul hxy hz (abs_nonneg _) ((abs_nonneg _).trans hxy)
      have h₂ := mul_le_mul hy hzw (abs_nonneg _) (by norm_num)
      linarith

-- NQ80–93. Three projected orbit weights and the diameter-two and
-- diameter-three optima. The orbit and clique classifications are separate.
theorem orbitDecode (a b g : ℝ) :
    2*((g+a)/2)-g = a ∧ 3/2*(a/2+2*b/3)-3/4*a = b := by
  constructor <;> ring

theorem typeCost (x y : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) :
    2*(1-x-y)*x+4*(1-x-y)*y+2*x*y+3/2*x^2+4/3*y^2 ≤
      2*x+4*y-(x/2+8*y/3)*(x+y) := by
  nlinarith [mul_nonneg hx hy]

theorem splitCost (x y : ℝ) (hx : 0 < x) (hy : 0 < y) :
    x^2/(2*(x/(x+y)))+8*y^2/(3*(1-x/(x+y))) =
      (x/2+8*y/3)*(x+y) := by
  rw [show 1-x/(x+y) = y/(x+y) by field_simp; ring]
  field_simp

theorem firstCurve (u : ℝ) (h : u ≤ 1) : 2*u-u^2/2 ≤ 3/2 := starMean _ h

theorem secondCurve (v : ℝ) : 4*v-8*v^2/3 ≤ 3/2 := by
  nlinarith [sq_nonneg (v-3/4)]

theorem splitMixture (w u v : ℝ) (_hw : 0 < w) (hw' : w < 1) :
    w*(2*u-u^2/2)+(1-w)*(4*v-8*v^2/3) =
    2*(w*u)+4*((1-w)*v)-(w*u)^2/(2*w)-8*((1-w)*v)^2/(3*(1-w)) := by
  have h : 0 < 1-w := by linarith
  field_simp
  ring

theorem orbitCauchy (p q r s : ℝ) (h : p+q+r+s = 1) :
    1-(p^2+q^2+r^2+s^2) ≤ 1-(1-(r+s))^2/2-(r+s)^2/2 := by
  have hh : 1-(r+s) = p+q := by linarith
  rw [hh]
  nlinarith [sq_nonneg (p-q), sq_nonneg (r-s)]

theorem frozenRow (u v w : ℝ) :
    3-((1-u)^2+u^2+(1-v)^2+v^2+(1-w)^2+w^2)/2 ≤
       9/4-(u+v+w-3/2)^2/3 := by
  nlinarith [sq_nonneg (u-v), sq_nonneg (v-w), sq_nonneg (w-u)]

theorem frozenWeights (a b z : ℝ) :
    (a-z)+2*b+3*z = a+2*b+2*z := by ring

theorem frozenProjection (a b z : ℝ)
    (h₁ : a+2*b ≤ z) (h₂ : z ≤ 3*a+2*b) :
    0 ≤ (z-a-2*b)/2 ∧ (z-a-2*b)/2 ≤ a := by
  constructor <;> linarith

theorem saturatedFour (x : ℝ) (h : 3/2 ≤ x) (h' : x ≤ 2) :
    13/6 ≤ 9/4-(x-3/2)^2/3 := by
  nlinarith [mul_nonneg (show 0 ≤ 2-x by linarith) (show 0 ≤ x-1 by linarith)]

theorem belowFour (x r : ℝ) (h : 2*r ≤ x) (h' : x ≤ 3/2) :
    3/2+2*r-4*r^2/3 ≤ 9/4-(3/2-x)^2/3 := by
  nlinarith [mul_nonneg (show 0 ≤ x-2*r by linarith)
                         (show 0 ≤ 3-2*r-x by linarith)]

theorem halfCore (r : ℝ) (h : 1/2 ≤ r) (h' : r ≤ 3/4) :
    13/6 ≤ 3/2+2*r-4*r^2/3 := by
  nlinarith [mul_nonneg (show 0 ≤ r-1/2 by linarith) (show 0 ≤ 1-r by linarith)]

theorem oneClassFour (r : ℝ) :
    8*r*(1-r)+3/20 ≤ 3/2+2*r-4*r^2/3 := by
  nlinarith [sq_nonneg (r-9/20)]

theorem orbitBreaks (g : ℝ) :
    (g ≤ 2/3 → g*(3/2) ≤ 1) ∧ (g ≤ 4/9 → g*(9/4) ≤ 1) := by
  constructor <;> intro h <;> linarith

theorem orbitWedge : ((1:ℝ)-9/16)^2 = 49/256 := by norm_num


-- NQ94–99. Density, rounding and stability.
theorem slabRatio (u v w : ℝ) (hu : 0 < u) (hv : 0 < v) :
    w/u/v = w/(u*v) := by field_simp

theorem rowNear (x y z : ℝ) (hx : x ≤ 1/8) (hy : y ≤ 1/8)
    (h : z ≤ x+y) : z ≤ 1/4 := by linarith

theorem rowFar (x y z : ℝ) (hx : x ≤ 1/8) (hy : y ≤ 1/8)
    (h : 1 ≤ x+y+z) : 3/4 ≤ z := by linarith

theorem rowTransitive (x y z : ℝ) (hx : x ≤ 1/4) (hy : y ≤ 1/4)
    (hz : z ≤ x+y) (hg : z ≤ 1/4 ∨ 3/4 ≤ z) : z ≤ 1/4 := by
  rcases hg with h|h
  · exact h
  · linarith

theorem coverMass (e m q t d : ℝ) (hm : m ≤ 8*e+d)
    (hq : q ≤ m) (ht : t ≤ 2*q+d) : t ≤ 16*e+3*d := by linarith

theorem pairedMass (e t z d : ℝ) (ht : t ≤ 16*e+3*d)
    (hz : z ≤ t+8*e) : z ≤ 24*e+3*d := by linarith

theorem reportingMass (δ p e h : ℝ) (he : e ≤ 2*(δ+p))
    (hh : h ≤ 2*e+2*p) : h ≤ 4*δ+6*p := by linarith


-- NQ100–103. Mismatched changes at two ends and their thresholds.
theorem mixedCount (d h w : ℝ)
    (hc : (d=0 ∧ h=0 ∧ w=0) ∨ (d=1 ∧ h=0 ∧ w=0) ∨
          (d=2 ∧ h=0 ∧ w=0) ∨ (d=3 ∧ h=1 ∧ w=0) ∨ (d=4 ∧ h=4 ∧ w=1)) :
    2*d-3*h ≤ d*(4-d) ∧ d-h ≤ 2*d*(4-d)/3 ∧ d-4*w ≤ d*(4-d) := by
  rcases hc with ⟨rfl,rfl,rfl⟩|⟨rfl,rfl,rfl⟩|⟨rfl,rfl,rfl⟩|⟨rfl,rfl,rfl⟩|⟨rfl,rfl,rfl⟩ <;>
    norm_num

theorem mixedBounds (p u v c d : ℝ)
    (h : c ≤ 12*d) (h₁ : 8*p-12*u ≤ c)
    (h₂ : 4*p-4*u ≤ 2*c/3) (h₃ : 4*p-4*v ≤ c) :
    2*p/3-d ≤ u ∧ p-2*d ≤ u ∧ p-3*d ≤ v := by
  constructor
  · linarith
  constructor <;> linarith

theorem mixedThresholds (p d : ℝ) (hp : 1/4 < p) :
    (d ≤ 1/6 → 0 < 2*p/3-d) ∧ (d ≤ 1/12 → 0 < p-3*d) := by
  constructor <;> intro h <;> linarith

end Squares177
#print axioms Squares177.squaredDifference
#print axioms Squares177.powerGap
#print axioms Squares177.earlyGap
#print axioms Squares177.doubleTimeGap
#print axioms Squares177.pinnedMargin
#print axioms Squares177.hodgeSum
#print axioms Squares177.reportAllowance
#print axioms Squares177.centerOne
#print axioms Squares177.centerVector
#print axioms Squares177.mergeCenter
#print axioms Squares177.mergeVariance
#print axioms Squares177.meanLower
#print axioms Squares177.empiricalPairs
#print axioms Squares177.empiricalDiagonal
#print axioms Squares177.sampleMerge
#print axioms Squares177.sampleLower
#print axioms Squares177.sampleEscape
#print axioms Squares177.resetProjection
#print axioms Squares177.conditionalRefresh
#print axioms Squares177.midpointSquare
#print axioms Squares177.centeredExpansion
#print axioms Squares177.centerSum
#print axioms Squares177.triangleLower
#print axioms Squares177.diameterEdge
#print axioms Squares177.distanceMass
#print axioms Squares177.hingeCost
#print axioms Squares177.longCost
#print axioms Squares177.hingeSquare
#print axioms Squares177.scalarJensen
#print axioms Squares177.averagedHinge
#print axioms Squares177.coverCost
#print axioms Squares177.eitherShape
#print axioms Squares177.greedyLetters
#print axioms Squares177.binaryTriangle
#print axioms Squares177.binaryTwo
#print axioms Squares177.commonBranch
#print axioms Squares177.weightedCauchy
#print axioms Squares177.colorRetention
#print axioms Squares177.boxProbability
#print axioms Squares177.squareTwice
#print axioms Squares177.twoErrors
#print axioms Squares177.tailAllowance
#print axioms Squares177.polynomialLower
#print axioms Squares177.polynomialRecursion
#print axioms Squares177.allTriples
#print axioms Squares177.actualPattern
#print axioms Squares177.spectralTail
#print axioms Squares177.fourSquare
#print axioms Squares177.starMean
#print axioms Squares177.binaryStar
#print axioms Squares177.threeBits
#print axioms Squares177.noThreeSingle
#print axioms Squares177.noFourSingle
#print axioms Squares177.noThreeBinary
#print axioms Squares177.sixPairReturn
#print axioms Squares177.shellCardinal
#print axioms Squares177.finiteCollision
#print axioms Squares177.collisionWithError
#print axioms Squares177.rankFromAtoms
#print axioms Squares177.wedgePair
#print axioms Squares177.weightedWedge
#print axioms Squares177.rowCharge
#print axioms Squares177.projectionEstimate
#print axioms Squares177.projectionSquare
#print axioms Squares177.fixedCharge
#print axioms Squares177.lowWeight
#print axioms Squares177.wideWeight
#print axioms Squares177.nestedWindows
#print axioms Squares177.twoWindowsLower
#print axioms Squares177.strictFinite
#print axioms Squares177.fourBreaks
#print axioms Squares177.weightedShell
#print axioms Squares177.shellMixture
#print axioms Squares177.weightedRank
#print axioms Squares177.nestedReset
#print axioms Squares177.symmetricClasses
#print axioms Squares177.firstCrossings
#print axioms Squares177.loopCount
#print axioms Squares177.magnetic
#print axioms Squares177.maxwellFlux
#print axioms Squares177.formalRoot
#print axioms Squares177.thermalConvex
#print axioms Squares177.mixedRoot
#print axioms Squares177.twoPartMovement
#print axioms Squares177.transportBox
#print axioms Squares177.colorAveraging
#print axioms Squares177.lowValue
#print axioms Squares177.pathGoodSet
#print axioms Squares177.kernelStep
#print axioms Squares177.pathExponentStep
#print axioms Squares177.pathExponentEnd
#print axioms Squares177.rowError
#print axioms Squares177.productError
#print axioms Squares177.orbitDecode
#print axioms Squares177.typeCost
#print axioms Squares177.splitCost
#print axioms Squares177.firstCurve
#print axioms Squares177.secondCurve
#print axioms Squares177.splitMixture
#print axioms Squares177.orbitCauchy
#print axioms Squares177.frozenRow
#print axioms Squares177.frozenWeights
#print axioms Squares177.frozenProjection
#print axioms Squares177.saturatedFour
#print axioms Squares177.belowFour
#print axioms Squares177.halfCore
#print axioms Squares177.oneClassFour
#print axioms Squares177.orbitBreaks
#print axioms Squares177.orbitWedge
#print axioms Squares177.slabRatio
#print axioms Squares177.rowNear
#print axioms Squares177.rowFar
#print axioms Squares177.rowTransitive
#print axioms Squares177.coverMass
#print axioms Squares177.pairedMass
#print axioms Squares177.reportingMass
#print axioms Squares177.mixedCount
#print axioms Squares177.mixedBounds
#print axioms Squares177.mixedThresholds
