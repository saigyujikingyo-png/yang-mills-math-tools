import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Analysis.MeanInequalities
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- 有限壳条件律、半移闭合和乘积截秩。 -/
noncomputable section
namespace Junction227
open Finset
variable {ι κ ω : Type*}

theorem sites (j l : ℕ) : 8*j + 8*l = 8*(j+l) := by ring

theorem radialSlots (j l : ℕ) : (8*j+4) + (8*l+4) = 8*(j+(l+1)) := by ring

theorem cornerArea (j : ℕ) : (2*(j+1))^2 = (2*j)^2 + 8*j + 4 := by ring

theorem pairing (a b d j : ℕ) (h : b = j + d) :
    j + (a+d) = a+b := by rw [h]; ring

theorem halfOrder (f g : ι → ℝ) (s : Finset ι) :
    2 * (∑ i ∈ s, f i*g i) ≤ (∑ i ∈ s, (f i)^2) + ∑ i ∈ s, (g i)^2 := by
  rw [mul_sum, ← sum_add_distrib]
  exact sum_le_sum fun i _ => by nlinarith [sq_nonneg (f i-g i)]

theorem twistEnergy [Fintype ι] (I : ι ≃ ι) (f : ι → ℝ) :
    2*((∑ i, (f i)^2) - ∑ i, f i * f (I i)) =
        ∑ i, (f i - f (I i))^2 := by
  have h : ∀ i, (f i-f (I i))^2=(f i)^2+(f (I i))^2-2*(f i*f (I i)) :=
    fun _ => by ring
  simp_rw [h]
  rw [sum_sub_distrib, sum_add_distrib, ← mul_sum, I.sum_comp (fun i => (f i)^2)]
  ring

theorem twistTrace [Fintype ι] (I : ι ≃ ι) (t : Finset κ) (B : ι → κ → ℝ) :
    (∑ i, ∑ j ∈ t, B i j * B (I i) j) ≤ ∑ i, ∑ j ∈ t, (B i j)^2 := by
  rw [sum_comm, sum_comm (s := (univ : Finset ι)) (t := t) (f := fun i j => (B i j)^2)]
  refine sum_le_sum fun j _ => ?_
  have h := twistEnergy I (fun i => B i j)
  have h0 : 0 ≤ ∑ i, (B i j - B (I i) j)^2 := sum_nonneg fun i _ => sq_nonneg _
  linarith

theorem tensorCap (s : Finset ι) (t : Finset κ) (f : ι → ℝ) (g : κ → ℝ) :
    (∑ i ∈ s, ∑ j ∈ t, f i*g j) = (∑ i ∈ s, f i)*(∑ j ∈ t, g j) := by
  simp_rw [← mul_sum, ← sum_mul]

theorem doublePower (s : Finset ι) (f : ι → ℝ) :
    (∑ i ∈ s, ∑ j ∈ s, f i * f j) = (∑ i ∈ s, f i)^2 := by
  rw [tensorCap, pow_two]

theorem channelMass (s : Finset ι) (t : Finset κ) (a : ι → ℝ) (M : ι → κ → ℝ)
    (h : ∀ i ∈ s, ∑ j ∈ t, M i j = 1) :
    (∑ j ∈ t, ∑ i ∈ s, a i * M i j) = ∑ i ∈ s, a i := by
  rw [sum_comm]
  refine sum_congr rfl fun i hi => ?_
  rw [← mul_sum, h i hi, mul_one]

theorem kernelIdentity (a b c r d : ℝ) (ha : 0 < a) (hb : 0 < b)
    (hc : 0 < c) (hr : 0 < r) (hd : 0 < d) :
    (a*c*b/d) / ((a*r/d)*(b/d)) = d*c/r := by
  field_simp

theorem shellIdentity (a b c r t d : ℝ) (ha : 0 < a) (hb : 0 < b)
    (hc : 0 < c) (hr : 0 < r) (ht : 0 < t) (hd : 0 < d) :
    (a*c*b/d) / ((a*r/d)*(b*t/d)) = d*c/(r*t) := by
  field_simp

theorem closedWeight (a b c r t d z m : ℝ) (ha : 0 < a) (hb : 0 < b)
    (hc : 0 < c) (hr : 0 < r) (ht : 0 < t) (hd : 0 < d)
    (hz : 0 < z) (hm : 0 < m) :
    (a*c*b/d) * (d*c/(r*t)) / ((c^2/m) * ((a*b*z)/(r*t))) = m/z := by
  field_simp

theorem averagedClosure (s : Finset ι) (p l f q : ι → ℝ) (z : ℝ)
    (hs : ∀ i ∈ s, p i * l i / f i = q i / z) :
    (∑ i ∈ s, p i*l i/f i) = (∑ i ∈ s, q i) / z := by
  rw [sum_div]
  exact sum_congr rfl hs

theorem shadowCorrection (p l q : ℝ) (hp : 0 < p) (hl : 0 < l) (hq : 0 < q) :
    Real.log (p*l/q) = Real.log l + Real.log (p/q) := by
  rw [show p*l/q=l*(p/q) by ring, Real.log_mul hl.ne' (div_pos hp hq).ne']

theorem shadowKL (s : Finset ι) (p q : ι → ℝ) (u : ∑ i ∈ s, p i = 1)
    (v : ∑ i ∈ s, q i ≤ 1) (hp : ∀ i ∈ s, 0 < p i) (hq : ∀ i ∈ s, 0 < q i) :
    0 ≤ ∑ i ∈ s, p i*Real.log (p i/q i) := by
  have h (i : ι) (hi : i ∈ s) : p i - q i ≤ p i * Real.log (p i / q i) := by
    have t := Real.log_le_sub_one_of_pos (div_pos (hq i hi) (hp i hi))
    rw [Real.log_div (hp i hi).ne' (hq i hi).ne']
    rw [Real.log_div (hq i hi).ne' (hp i hi).ne'] at t
    have h2 := mul_le_mul_of_nonneg_left t (hp i hi).le
    rw [mul_sub, mul_sub, mul_div_cancel₀ _ (hp i hi).ne', mul_one] at h2
    linarith
  have g := sum_le_sum h
  rw [sum_sub_distrib, u] at g
  linarith

theorem changeInput (s : Finset ι) (p m : ι → ℝ) (Q : ι → κ → ℝ)
    (h : ∀ i ∈ s, 0 < p i) (g : ∀ i ∈ s, 0 < m i) (j : κ) :
    (∑ i ∈ s, p i * Q i j / (p i / m i)) = ∑ i ∈ s, m i * Q i j := by
  refine sum_congr rfl fun i hi => ?_
  have hi1 := h i hi
  have hi2 := g i hi
  field_simp

theorem channelTilt (s : Finset ι) (t : Finset κ) (p m : ι → ℝ)
    (Q : ι → κ → ℝ) (n f : κ → ℝ)
    (h : ∀ i ∈ s, 0 < p i) (g : ∀ i ∈ s, 0 < m i)
    (hh : ∀ j ∈ t, ∑ i ∈ s, m i * Q i j = n j) (norm : ∑ j ∈ t, n j*f j = 1) :
    (∑ i ∈ s, ∑ j ∈ t, (p i * Q i j / (p i / m i)) * f j) = 1 := by
  rw [sum_comm, ← norm]
  refine sum_congr rfl fun j hj => ?_
  rw [← sum_mul, changeInput s p m Q h g, hh j hj]

theorem conditionedChannel (s : Finset ι) (u v : ι → ℝ)
    (M N : ι → κ → ℝ) (i j : κ) :
    (∑ a ∈ s, ∑ b ∈ s, (u a * v b)*(M a i*N b j)) =
       (∑ a ∈ s, u a * M a i)*(∑ b ∈ s, v b * N b j) := by
  rw [← tensorCap]
  exact sum_congr rfl fun _ _ => sum_congr rfl fun _ _ => by ring

theorem twoTilts (s : Finset ι) (p f g : ι → ℝ) (a : ℝ) (hp : ∀ i ∈ s, 0 ≤ p i)
    (hf : ∑ i ∈ s, p i*(f i)^2 ≤ 1) (hg : ∑ i ∈ s, p i*(g i)^2 ≤ a) :
    (∑ i ∈ s, p i*f i*g i)^2 ≤ a := by
  have h := Finset.sum_mul_sq_le_sq_mul_sq s (fun i => Real.sqrt (p i)*f i)
    (fun i => Real.sqrt (p i)*g i)
  have e1 (i : ι) (hi : i ∈ s) :
      Real.sqrt (p i)*f i * (Real.sqrt (p i)*g i) = p i*f i*g i := by
    rw [show Real.sqrt (p i)*f i*(Real.sqrt (p i)*g i) =
       (Real.sqrt (p i))^2*f i*g i by ring, Real.sq_sqrt (hp i hi)]
  have e2 (k : ι → ℝ) : (∑ i ∈ s, (Real.sqrt (p i)*k i)^2) =
      ∑ i ∈ s, p i*(k i)^2 := by
    refine sum_congr rfl fun i hi => ?_
    rw [mul_pow, Real.sq_sqrt (hp i hi)]
  rw [sum_congr rfl e1, e2, e2] at h
  have hn : 0 ≤ ∑ i ∈ s, p i*(g i)^2 :=
    sum_nonneg fun i hi => mul_nonneg (hp i hi) (sq_nonneg _)
  exact h.trans ((mul_le_mul_of_nonneg_right hf hn).trans (by simpa using hg))

theorem normalizedFiber (p q a b : ℝ) :
    p/(q*a/b) = (p/q)/(a/b) := by rw [mul_div_assoc, div_mul_eq_div_div]

theorem radialPrice (d1 d2 c s : ℝ) (h : d1 ≤ c) (h' : d2 ≤ c) (h0 : 2*c ≤ s) :
    d1+d2 ≤ s := by linarith

theorem rankScale (s b y n q : ℝ) (hn : 0 < n) (h : n*s ≤ b-q*y) :
    s ≤ (b-q*y)/n := (le_div_iff₀ hn).mpr (by linarith)

theorem prefixPlus (s : Finset ι) (f g : ι → ℝ)
    (a : ℝ) (h : (∑ i ∈ s.filter (fun i => a < f i), f i) ≤
                  ∑ i ∈ s.filter (fun i => a < f i), g i) :
    (∑ i ∈ s, max (f i-a) 0) ≤ ∑ i ∈ s, max (g i-a) 0 := by
  classical
  let t := s.filter (fun i => a < f i)
  have h1 : (∑ i ∈ s, max (f i-a) 0) = ∑ i ∈ t, (f i-a) := by
    unfold t
    rw [sum_filter]
    exact sum_congr rfl fun i _ => by
      by_cases hi : a < f i
      · rw [if_pos hi, max_eq_left (by linarith)]
      · rw [if_neg hi, max_eq_right (by linarith)]
  have hts : t ⊆ s := filter_subset _ _
  rw [h1, sum_sub_distrib]
  refine (sub_le_sub h le_rfl).trans ?_
  rw [← sum_sub_distrib]
  exact (sum_le_sum fun i _ => le_max_left (g i-a) 0).trans
    (sum_le_sum_of_subset_of_nonneg hts (fun i _ _ => le_max_right _ _))

theorem pairedSpectrum (x y e : ℝ) (hx : 0 < x) (hy : 0 < y)
    (hs : x*x ≤ Real.exp e*y) :
    2*Real.log x ≤ e + Real.log y := by
  have h0 := Real.log_le_log (mul_pos hx hx) hs
  rw [Real.log_mul hx.ne' hx.ne', Real.log_mul (Real.exp_pos _).ne' hy.ne',
    Real.log_exp] at h0
  linarith

theorem singularTail (s : Finset ι) (a : ι → ℝ) (z : ℝ)
    (h : ∀ i ∈ s, z ≤ a i) :
    s.card*z ≤ ∑ i ∈ s, a i := by
  simpa using (sum_le_sum h)

theorem rankBudget (r t h e v d B : ℝ) (hh : 0 < h) (he : 0 < e)
    (hr : 2*r ≥ t+2*(h/e)*(d+v))
    (hz : h/e*B ≤ t/2-r) : B + d ≤ -v := by
  have h0 := div_pos hh he
  exact (mul_le_mul_iff_right₀ h0).mp (by linarith)

theorem entropyPrice (x y h : ℝ) (h1 : x ≤ h) (h2 : y ≤ h) :
    x+y ≤ 2*h := by linarith

theorem filterMargin (p q s zeta : ℝ)
    (h : p ≤ q + zeta) (hs : q ≤ s) : p-zeta ≤ s := by linarith

theorem crossPair (a b c d e f z : ℝ) (ha : 0 < a) (hb : 0 < b)
    (hc : 0 < c) (hd : 0 < d) (he : 0 < e) (hf : 0 < f) (hz : 0 < z) :
    (a*d*b/z) / (c*d/(e*f)) = (a*f)*(b*e)/(z*c) := by
  field_simp

theorem crossSum (s : Finset ι) (t : Finset κ) (u : ι → ℝ) (v : κ → ℝ)
    (p k : ι → κ → ℝ) (z : ℝ)
    (h : ∀ i ∈ s, ∀ j ∈ t, p i j/k i j = (u i*v j)/z) :
    (∑ i ∈ s, ∑ j ∈ t, p i j/k i j) =
      ((∑ i ∈ s, u i)*(∑ j ∈ t, v j))/z := by
  rw [← tensorCap, sum_div]
  refine sum_congr rfl fun i hi => ?_
  exact (sum_congr rfl (h i hi)).trans (sum_div _ _ _).symm

theorem radialGram (s : Finset ι) (x y : ι → ℝ) :
    (∑ i ∈ s, x i*y i)^2 ≤ (∑ i ∈ s, (x i)^2)*(∑ i ∈ s, (y i)^2) :=
  Finset.sum_mul_sq_le_sq_mul_sq s x y

theorem radialLogGram (x a b : ℝ) (hx : 0 < x) (ha : 0 < a) (hb : 0 < b)
    (h : x^2 ≤ a*b) : 2*Real.log x ≤ Real.log a + Real.log b := by
  have e := Real.log_le_log (pow_pos hx 2) h
  rw [Real.log_mul ha.ne' hb.ne', Real.log_pow] at e
  norm_num at e
  exact e

theorem cancelSlope (m n p d v w : ℝ) (he : m = n)
    (h : m = p+d+v) (g : n = p-d+w) :
    m-p = (v+w)/2 := by linarith

theorem mixedBound (f g h p q r V W X : ℝ)
    (hs : 2*p ≤ q+r) (hf : f-p = V) (hg : g-q = W) (hh : h-r = X) :
    f-(g+h)/2 ≤ V-(W+X)/2 := by linarith

theorem crossTilt (s : Finset ι) (t : Finset κ) (x l : ι → ℝ)
    (a : ι → κ → ℝ) (h : ∀ i ∈ s, ∑ j ∈ t, a i j = 1 / l i)
    (norm : ∑ i ∈ s, x i / l i = 1) :
    (∑ i ∈ s, ∑ j ∈ t, x i*a i j) = 1 := by
  rw [← norm]
  refine sum_congr rfl fun i hi => ?_
  rw [← mul_sum, h i hi, mul_one_div]

theorem unionFree (s : Finset ι) (f : ι → ℝ) (i : ι) (hi : i ∈ s)
    (x : ℝ) (h : ∀ j ∈ s, x ≤ f j) : x ≤ s.inf' ⟨i, hi⟩ f :=
  le_inf' _ _ h

theorem mixedEvent (s : Finset ι) (p z d : ι → ℝ) (v a : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i)
    (h : ∀ i ∈ s, v+a ≤ z i ∧ d i ≤ v)
    (m : ∑ i ∈ s, p i*Real.exp (z i - d i) ≤ 1) :
    (∑ i ∈ s, p i) ≤ Real.exp (-a) := by
  rw [Real.exp_neg, ← one_div, le_div_iff₀ (Real.exp_pos _), sum_mul]
  refine (sum_le_sum (s := s) fun i hi => ?_).trans m
  apply mul_le_mul_of_nonneg_left _ (hp i hi)
  exact Real.exp_le_exp.mpr (by linarith [(h i hi).1, (h i hi).2])

theorem rawResponse (x u v a b : ℝ) (h : x^2 ≤ u*v) (hu : 0 ≤ u)
    (hv : 0 ≤ v) (ha : u ≤ a) (hb : v ≤ b) : x^2 ≤ a*b :=
  h.trans (mul_le_mul ha hb hv (hu.trans ha))

theorem centralIdentity (ap am bp bm x y z : ℝ)
    (hap : 0 < ap) (ham : 0 < am) (hbp : 0 < bp) (hbm : 0 < bm)
    (hx : 0 < x) (hy : 0 < y) (hz : 0 < z) :
    (ap*bm/z)^2 * (z^2/(x*y)) / ((ap/am)/(bp/bm)) =
         (ap*am/x)*(bp*bm/y) := by
  field_simp

theorem affinityBound (s : Finset ι) (p q : ι → ℝ)
    (hp : ∑ i ∈ s, (p i)^2 = 1) (hq : ∑ i ∈ s, (q i)^2 = 1) :
    (∑ i ∈ s, p i*q i) ≤ 1 := by
  have h := halfOrder p q s
  linarith

theorem affinityProjection (s : Finset ι) (t : Finset κ) (p q : ι → κ → ℝ) :
    (∑ i ∈ s, ∑ j ∈ t, p i j*q i j) ≤
     ∑ i ∈ s, Real.sqrt ((∑ j ∈ t, (p i j)^2)*(∑ j ∈ t, (q i j)^2)) := by
  refine sum_le_sum fun i _ => ?_
  exact Real.le_sqrt_of_sq_le (radialGram t (p i) (q i))

theorem firstExceed (s : Finset ι) (p m r : ι → ℝ) (t : ℝ)
    (h : ∀ i ∈ s, t*p i ≤ m i)
    (e : ∀ i ∈ s, m i = r i) (mass : ∑ i ∈ s, r i ≤ 1) :
    t*(∑ i ∈ s, p i) ≤ 1 := by
  rw [mul_sum]
  exact (sum_le_sum h).trans ((sum_congr rfl e).le.trans mass)

theorem parityStep (e o t : ℝ) :
    (e+t*o)-(o+t*e) = (1-t)*(e-o) ∧
    (e+t*o)+(o+t*e) = (1+t)*(e+o) := by constructor <;> ring

theorem toggleAverage [Fintype ι] [Fintype κ] (I : ι ≃ κ)
    (p t : ι → ℝ) (q : κ → ℝ) (h : ∀ i, p i*t i = q (I i)) :
    (∑ i, p i*t i)/(∑ i, p i) = (∑ j, q j)/(∑ i, p i) := by
  simp_rw [h]
  rw [I.sum_comp q]

theorem oddError (e o : ℝ) (he : 0 < e) (h : e-o ≤ 1) :
    (e-1)/e ≤ o/e := by
  exact div_le_div_of_nonneg_right (by linarith) he.le

theorem combineStopped (δ fail r : ℝ) (hd : 0 < δ) (hd1 : δ ≤ 1)
    (hf : 0 ≤ fail) (hf1 : fail ≤ 1) (h : δ < r ∨ fail ≤ r) :
    δ * fail ≤ r := by
  rcases h with h|h
  · exact (mul_le_mul_of_nonneg_left hf1 hd.le).trans (by linarith)
  · exact (mul_le_mul_of_nonneg_right hd1 hf).trans (by linarith)

theorem weightedStopping (s : Finset ι) (p z f r : ι → ℝ) (δ : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hf : ∀ i ∈ s, δ*f i ≤ r i)
    (h : ∑ i ∈ s, p i * Real.exp (z i) * r i = 1) :
    δ * (∑ i ∈ s, p i * Real.exp (z i) * f i) ≤ 1 := by
  rw [mul_sum, ← h]
  refine sum_le_sum fun i hi => ?_
  rw [mul_left_comm δ]
  exact mul_le_mul_of_nonneg_left (hf i hi)
      (mul_nonneg (hp i hi) (Real.exp_pos _).le)

theorem sharpTail (δ m v x : ℝ) (hd : 0 < δ) (hm : δ*m ≤ 1)
    (hx : Real.exp v * x ≤ m) : x ≤ Real.exp (-v)/δ := by
  rw [le_div_iff₀ hd, Real.exp_neg, ← one_div, le_div_iff₀ (Real.exp_pos _)]
  calc
    x * δ * Real.exp v = δ * (Real.exp v * x) := by ring
    _ ≤ δ * m := mul_le_mul_of_nonneg_left hx hd.le
    _ ≤ 1 := hm

end Junction227

#print axioms Junction227.sites
#print axioms Junction227.radialSlots
#print axioms Junction227.cornerArea
#print axioms Junction227.pairing
#print axioms Junction227.halfOrder
#print axioms Junction227.twistEnergy
#print axioms Junction227.twistTrace
#print axioms Junction227.tensorCap
#print axioms Junction227.doublePower
#print axioms Junction227.channelMass
#print axioms Junction227.kernelIdentity
#print axioms Junction227.shellIdentity
#print axioms Junction227.closedWeight
#print axioms Junction227.averagedClosure
#print axioms Junction227.shadowCorrection
#print axioms Junction227.shadowKL
#print axioms Junction227.changeInput
#print axioms Junction227.channelTilt
#print axioms Junction227.conditionedChannel
#print axioms Junction227.twoTilts
#print axioms Junction227.normalizedFiber
#print axioms Junction227.radialPrice
#print axioms Junction227.rankScale
#print axioms Junction227.prefixPlus
#print axioms Junction227.pairedSpectrum
#print axioms Junction227.singularTail
#print axioms Junction227.rankBudget
#print axioms Junction227.entropyPrice
#print axioms Junction227.filterMargin
#print axioms Junction227.crossPair
#print axioms Junction227.crossSum
#print axioms Junction227.radialGram
#print axioms Junction227.radialLogGram
#print axioms Junction227.cancelSlope
#print axioms Junction227.mixedBound
#print axioms Junction227.crossTilt
#print axioms Junction227.unionFree
#print axioms Junction227.mixedEvent
#print axioms Junction227.rawResponse
#print axioms Junction227.centralIdentity
#print axioms Junction227.affinityBound
#print axioms Junction227.affinityProjection
#print axioms Junction227.firstExceed
#print axioms Junction227.parityStep
#print axioms Junction227.toggleAverage
#print axioms Junction227.oddError
#print axioms Junction227.combineStopped
#print axioms Junction227.weightedStopping
#print axioms Junction227.sharpTail
