import Mathlib.Data.Real.Basic
import Mathlib.Analysis.MeanInequalities
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite normalization, first exit, root costs and physical controls.
   Conditional integration and the order of the physical limits are in README. -/
noncomputable section
namespace Chamber193
open Finset

theorem prefixBackward {ι : Type*} (s : Finset ι) (f g k : ι → ℝ)
    (h : ∀ x ∈ s, 0 < f x) (d : ℝ) :
    (∑ x ∈ s, (f x*k x/d) * (g x/f x)) = (∑ x ∈ s, g x*k x)/d := by
  rw [sum_div]
  apply sum_congr rfl
  intro x hx
  have hf := h x hx
  rw [div_mul_eq_mul_div]
  congr 1
  field_simp

theorem exitCharge {ι : Type*} (s : Finset ι) (p r : ι → ℝ) (t : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (h : ∀ i ∈ s, t ≤ r i) :
    t * (∑ i ∈ s, p i) ≤ ∑ i ∈ s, p i * r i := by
  rw [mul_sum]
  refine sum_le_sum fun i hi => ?_
  rw [mul_comm]
  exact mul_le_mul_of_nonneg_left (h i hi) (hp i hi)

theorem exitBalance (a b t k : ℝ) (ht : 0 < t) (h : t*k = a) (h' : b*t = k) :
    a/t + b*t = 2*k := by
  rw [← h, h']
  field_simp
  ring

theorem colorBudget (a b t k : ℝ) (h : t*k = a) (h' : b*t = k) :
    a*b = k^2 := by
  calc
    _ = (b*t)*k := by rw [← h]; ring
    _ = k^2 := by rw [h', sq]

theorem swapWeight (a b c d h M N R S : ℝ)
    (ha : 0 < a) (hb : 0 < b) (hR : 0 < R) (hS : 0 < S) :
    h*a*b/(M*N) * (c*d/(a*b)) = (R*S/(M*N)) * (h*c*d/(R*S)) := by
  rw [div_mul_eq_mul_div, div_mul_eq_mul_div]
  congr 1
  field_simp

theorem armProduct (a b c d f g h i : ℝ) :
    (c*h)*(d*i)/((a*f)*(b*g)) = (c*d/(a*b))*(h*i/(f*g)) := by
  rw [div_mul_div_comm]
  congr 1 <;> ring

theorem endpointScale (a b c d l r u v : ℝ)
    (hl : 0 < l) (hr : 0 < r) (hu : 0 < u) (hv : 0 < v) :
    (l*c*v)*(r*d*u)/((l*a*u)*(r*b*v)) = c*d/(a*b) := by
  rw [show l*c*v*(r*d*u) = l*r*u*v*(c*d) by ring,
      show l*a*u*(r*b*v) = l*r*u*v*(a*b) by ring]
  exact mul_div_mul_left _ _ (by positivity)

theorem cutCauchy {ι : Type*} (s : Finset ι) (f g : ι → ℝ) (w : ℝ)
    (h₁ : ∑ i ∈ s, (f i)^2 ≤ 1) (h₂ : ∑ i ∈ s, (g i)^2 ≤ w^2) :
    (∑ i ∈ s, f i*g i)^2 ≤ w^2 := by
  have nn : 0 ≤ ∑ i ∈ s, (g i)^2 := sum_nonneg fun _ _ => sq_nonneg _
  exact (sum_mul_sq_le_sq_mul_sq s f g).trans
    ((mul_le_of_le_one_left nn h₁).trans h₂)

theorem independentExit {ι : Type*} (s : Finset ι) (f g : ι → ℝ)
    (h₁ : ∑ i ∈ s, (f i)^2 ≤ 1) (h₂ : ∑ i ∈ s, (g i)^2 ≤ 1) :
    (∑ i ∈ s, f i*g i) ≤ 1 := by
  have h := cutCauchy s f g 1 h₁ (by simpa using h₂)
  nlinarith

theorem firstSwitch {ι : Type*} (s : Finset ι) (m f g : ι → ℝ) (k : ℝ)
    (hk : 0 ≤ k) (h₁ : ∑ i ∈ s, (f i)^2 ≤ 1) (h₂ : ∑ i ∈ s, (g i)^2 ≤ 1)
    (h : ∀ i ∈ s, m i ≤ k*(f i*g i)) : (∑ i ∈ s, m i) ≤ k := by
  apply (sum_le_sum h).trans
  rw [← mul_sum]
  exact mul_le_of_le_one_right hk (independentExit s f g h₁ h₂)

theorem refineCost {ι : Type*} (s : Finset ι) (a b : ι → ℝ)
    (h : ∀ i ∈ s, b i ≤ a i) : (∑ i ∈ s, b i) ≤ ∑ i ∈ s, a i :=
  sum_le_sum h

theorem stepStopped (paid left newPaid newLeft : ℝ) (h : newPaid + newLeft ≤ left) :
    paid + newPaid + newLeft ≤ paid + left := by linarith

theorem maximalCost (a b t k : ℝ) (ht : 0 < t) (h : a ≤ 2*k) (h' : b*t ≤ k) :
    a+b ≤ 2*k+k/t := add_le_add h ((le_div_iff₀ ht).mpr h')

theorem clippedCharge {ι : Type*} (s : Finset ι) (f : ι → ℝ) (t : ℝ) :
    (∑ i ∈ s, min 1 (t*f i)) ≤ t * (∑ i ∈ s, f i) := by
  rw [mul_sum]
  exact sum_le_sum fun _ _ => min_le_right ..

theorem clippedLeak (n t k good bad : ℝ) (hn : 0 ≤ n)
    (h : good ≤ t*k) (h' : bad ≤ 2*k) :
    good + n*bad ≤ (t+2*n)*k := by
  linarith [mul_le_mul_of_nonneg_left h' hn]

theorem markedReturn (a b c d : ℝ) :
    (a*b/(c*d))⁻¹ = c*d/(a*b) := by rw [inv_div]

theorem conditionalMean {ι : Type*} (s : Finset ι) (p q : ι → ℝ)
    (hp : ∀ i ∈ s, 0 < p i) (hq : ∑ i ∈ s, q i = 1) :
    ∑ i ∈ s, p i * (q i/p i) = 1 := by
  refine Eq.trans ?_ hq
  apply sum_congr rfl
  intro i hi
  have h := hp i hi
  field_simp

theorem pairLower {ι : Type*} (s : Finset ι) (p g : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hn : ∑ i ∈ s, p i = 1) :
    (∑ i ∈ s, p i*g i)^2 ≤ ∑ i ∈ s, p i*(g i)^2 := by
  let u := ∑ i ∈ s, p i*g i
  have nn : 0 ≤ ∑ i ∈ s, p i * (g i-u)^2 :=
    sum_nonneg fun i hi => mul_nonneg (hp i hi) (sq_nonneg _)
  have eq : ∀ i, p i * (g i-u)^2 = p i*(g i)^2 - 2*u*(p i*g i) + u^2*p i :=
    fun i => by ring
  simp_rw [eq, sum_add_distrib, sum_sub_distrib, ← mul_sum, hn] at nn
  change u^2 ≤ _
  change 0 ≤ _ - 2*u*u + u^2*1 at nn
  linarith

theorem pairThreshold (a b L : ℝ) (hL : 0 ≤ L) (ha : L ≤ a) (hb : L ≤ b) :
    L^2 ≤ a*b := by
  rw [sq]
  exact mul_le_mul ha hb hL (hL.trans ha)

theorem pairAM (k a b c d L : ℝ) (hL : 0 ≤ L) (ha : L ≤ a) (hb : L ≤ b)
    (hk : k^2*(a*b) = c*d) (hc : 0 ≤ c) (hd : 0 ≤ d) :
    2*L*k ≤ c+d := by
  have h := mul_le_mul_of_nonneg_left (pairThreshold a b L hL ha hb) (sq_nonneg k)
  nlinarith [sq_nonneg (c-d)]

theorem cheaperArm (k m : ℝ) (hk : 0 ≤ k) (hm : 0 ≤ m) : (min k m)^2 ≤ k*m := by
  rcases le_total k m with h | h
  · rw [min_eq_left h, sq]; exact mul_le_mul_of_nonneg_left h hk
  · rw [min_eq_right h, sq, mul_comm k m]; exact mul_le_mul_of_nonneg_left h hm

theorem calibration (x h p w : ℝ) (hw : 0 < w)
    (hh : p ≤ h) (h' : x^2*h*w ≤ 1) :
    x^2*p*w ≤ 1 := by
  exact (mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left hh (sq_nonneg x)) hw.le).trans h'

theorem retainPair (h b t k : ℝ) (hk : 0 < k)
    (hb : 8*b ≤ h) (ht : 4*t*b ≤ k*h) :
    h/2 ≤ h-2*b-t*b/k := by
  have hd : t*b/k ≤ h/4 := (div_le_iff₀ hk).mpr (by nlinarith)
  linarith

theorem chooseArm (p a b : ℝ) (h : p/2 ≤ a+b) :
    p/4 ≤ a ∨ p/4 ≤ b := by
  rcases le_total a b with h' | h'
  · exact Or.inr (by linarith)
  · exact Or.inl (by linarith)

theorem cutTest (b c e f : ℝ) (h : b ≤ c ∨ b ≤ e ∨ b ≤ f)
    (hc : 0 ≤ c) (he : 0 ≤ e) (hf : 0 ≤ f) : b ≤ c+e+f := by
  rcases h with h | h | h <;> linarith

theorem independentVar (q p : ℝ) (h : q ≤ p) : q-p^2 ≤ p := by nlinarith

theorem cheb (m q : ℝ) (hm : 0 < m) (h : q*(m/2)^2 ≤ m) : q ≤ 4/m := by
  rw [le_div_iff₀ hm]
  apply le_of_mul_le_mul_right _ hm
  nlinarith

theorem trimLoss (r m a b : ℝ) (hr : 0 < r) (hm : 1 ≤ m)
    (ha : a ≤ r/128*(m+1) + r/128)
    (hb : b ≤ r/128*(m+1) + r/128) : 4*(a+b) ≤ (3*r/16)*m := by
  nlinarith [mul_le_mul_of_nonneg_left hm hr.le]

theorem trimContradiction (p r v q : ℝ) (hr : 0 < r)
    (hp : r ≤ p) (hv : v ≤ r/8+r/128) (hq : q ≤ 3*r/16) : v+q < p := by linarith

theorem count (a e m : ℝ) (he : e*m ≤ a)
    (he' : 0 < e) : m ≤ a/e := (le_div_iff₀ he').mpr (by linarith)

theorem absClip (x y : ℝ) : x - min x y = max (x-y) 0 := by
  rcases le_total x y with h | h
  · rw [min_eq_left h, max_eq_right (by linarith)]; ring
  · rw [min_eq_right h, max_eq_left (by linarith)]

theorem marginalClip (x w : ℝ) (hw : w ≤ 1) (hx : 0 ≤ x) : x*w ≤ x :=
  mul_le_of_le_one_right hx hw

theorem doubleClip (x y : ℝ) (hx : x ≤ 1) (hy : y ≤ 1) :
    1-x*y ≤ (1-x)+(1-y) := by nlinarith [mul_nonneg (sub_nonneg.mpr hx) (sub_nonneg.mpr hy)]

theorem preservePair (p a b ξ : ℝ) (hp : 4*ξ ≤ p) (ha : a ≤ ξ) (hb : b ≤ ξ) :
    p/2 ≤ p-a-b := by linarith

theorem compositeTotal (n z L : ℝ) (hn : n ≤ z) (hL : 0 < L) :
    (z+2*n)/L ≤ 3*z/L := (div_le_div_iff_of_pos_right hL).mpr (by linarith)

theorem normalizer (a p t : ℝ) (ha : 0 < a) (hp : 0 < p) :
    a/p * (p*t) / a = t := by field_simp

theorem entropySingle (p q : ℝ) (hp : 0 < p) (hq : 0 < q) :
    p-q ≤ p*Real.log (p/q) := by
  have h := Real.log_le_sub_one_of_pos (div_pos hq hp)
  rw [Real.log_div hq.ne' hp.ne'] at h
  rw [Real.log_div hp.ne' hq.ne']
  have t := mul_le_mul_of_nonneg_left h hp.le
  rw [mul_sub p (q/p), mul_div_cancel₀ _ hp.ne'] at t
  linarith

theorem entropySum {ι : Type*} (s : Finset ι) (p q : ι → ℝ)
    (hp : ∀ i ∈ s, 0 < p i) (hq : ∀ i ∈ s, 0 < q i)
    (hn : ∑ i ∈ s, p i = ∑ i ∈ s, q i) :
    0 ≤ ∑ i ∈ s, p i * Real.log (p i/q i) := by
  have h := sum_le_sum fun i hi => entropySingle (p i) (q i) (hp i hi) (hq i hi)
  rwa [sum_sub_distrib, hn, sub_self] at h

theorem entropyProjection (p q r : ℝ) (hp : 0 < p) (hq : 0 < q) (hr : 0 < r) :
    p * Real.log (p/r) = p * Real.log (p/q) + p * Real.log (q/r) := by
  rw [Real.log_div hp.ne' hr.ne', Real.log_div hp.ne' hq.ne', Real.log_div hq.ne' hr.ne']
  ring

theorem entropyBound {ι : Type*} (s : Finset ι) (p q : ι → ℝ) (m : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (h : ∀ i ∈ s, q i ≤ m) (hn : ∑ i ∈ s, p i = 1) :
    (∑ i ∈ s, p i*q i) ≤ m := by
  calc
    _ ≤ ∑ i ∈ s, p i*m := sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (h i hi) (hp i hi)
    _ = m := by rw [← sum_mul, hn, one_mul]

theorem logLower (x : ℝ) (hx : 0 < x) : 1-x ≤ - Real.log x := by
  linarith [Real.log_le_sub_one_of_pos hx]

theorem halfThreshold (p r : ℝ) (hr : 1 ≤ r) (hp : r ≤ (1+r)*p) :
    0 ≤ p*(1-1/r) - (1-p)*(r-1) := by
  have h : 0 < r := by linarith
  field_simp
  nlinarith [mul_nonneg (sub_nonneg.mpr hr) (sub_nonneg.mpr hp)]

theorem crossGate (v a b L : ℝ) (h : v = a*b) (ha : L ≤ a) (hb : L ≤ b)
    (hL : 0 ≤ L) : L^2 ≤ v := h.symm ▸ pairThreshold a b L hL ha hb

theorem swapPosterior (x y : ℝ) (hx : 0 < x) (hy : 0 < y) :
    y / (x+y) = 1/(1+x/y) := by
  have hs : 0 < x+y := by positivity
  field_simp
  ring

theorem proposalWeight (p q k l a b : ℝ)
    (hp : 0 < p) (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) :
    p/a*k*(q*l/(p*k)) = b/a*(q/b*l) := by field_simp

theorem proposalSum {ι κ : Type*} (s : Finset ι) (t : Finset κ)
    (p : ι → ℝ) (q : κ → ℝ) (k l : ι → κ → ℝ) (a b : ℝ)
    (hp : ∀ i ∈ s, 0 < p i) (hk : ∀ i ∈ s, ∀ j ∈ t, 0 < k i j)
    (ha : 0 < a) (hb : 0 < b) (hq : ∑ j ∈ t, q j = b)
    (hl : ∀ j ∈ t, ∑ i ∈ s, l i j = 1) :
    (∑ i ∈ s, ∑ j ∈ t, p i/a*k i j*(q j*l i j/(p i*k i j))) = b/a := by
  calc
    _ = ∑ i ∈ s, ∑ j ∈ t, b/a*(q j/b*l i j) := by
      apply sum_congr rfl
      intro i hi
      apply sum_congr rfl
      intro j hj
      exact proposalWeight _ _ _ _ _ _ (hp i hi) (hk i hi j hj) ha hb
    _ = b/a := by
      rw [sum_comm]
      simp_rw [← mul_sum]
      have ht : ∀ j ∈ t, q j/b * (∑ i ∈ s, l i j) = q j/b := by
        intro j hj
        rw [hl j hj, mul_one]
      rw [sum_congr rfl ht, ← sum_div, hq, div_self hb.ne', mul_one]

theorem menuLoss {ι : Type*} (s : Finset ι) (p w : ι → ℝ) (e : ℝ)
    (h : ∀ i ∈ s, p i ≤ w i*e) (hw : ∑ i ∈ s, w i = 1) :
    (∑ i ∈ s, p i) ≤ e := by
  apply (sum_le_sum h).trans
  rw [← sum_mul, hw, one_mul]

theorem outerRoot (u v h : ℝ) (hh : 0 < h) (hu : u*h ≤ v) :
    u ≤ v/h := (le_div_iff₀ hh).mpr hu

theorem seamCancel (a b : ℝ) : a+b-(b+a) = 0 := by ring

theorem heatException (t : ℝ) (ht : 0 < t) :
    (1-1/t)/(1+(t^2-1)/t) = (t-1)/(t^2+t-1) := by
  rw [show 1-1/t = (t-1)/t by field_simp,
      show 1+(t^2-1)/t = (t^2+t-1)/t by field_simp; ring]
  exact div_div_div_cancel_right₀ ht.ne' _ _

theorem aliasDeck (p q : ℝ) (hp : 0 ≤ p) (hq : 0 ≤ q) (h : p+q ≤ 1) :
    2*p*q ≤ 1/2 := by nlinarith [sq_nonneg (p-q)]

theorem oppositeArm (a b : ℝ) (ha : 0 < a) (hb : 0 < b) :
    (1-a*b)/(1+a*b) ≤ 1 := by
  have h : 0 < 1+a*b := by positivity
  rw [div_le_iff₀ h]
  nlinarith

theorem chainRatio (r x : ℝ) (hr : 0 < r) (hx : 0 < x) :
    (r+x)/(1+r*x) ≤ r+x := by
  rw [div_le_iff₀ (by positivity : 0 < 1+r*x)]
  nlinarith [mul_nonneg (show 0 ≤ r+x by positivity) (show 0 ≤ r*x by positivity)]

theorem partialProposal (a b q : ℝ) (ha : 0 < a) (hq : q ≤ b) :
    q/a ≤ b/a := div_le_div_of_nonneg_right hq ha.le

theorem maxwell (x y : ℝ) : (x+y)^2 - 4*x*y = (x-y)^2 := by ring

theorem flux : ((4:ℝ)/3)^3 = 64/27 := by norm_num

theorem thermalTrace (p q u v : ℝ) :
    (p*u+q*v)*(p*u^3+q*v^3)-(p*u^2+q*v^2)^2=p*q*u*v*(u-v)^2 := by ring

theorem formalRoot : (2:ℝ)-40*(1/20)=0 := by norm_num

theorem highMode (x : ℝ) (hx : x^2 = 1/2) : 8*x^2=4 := by linarith

theorem priorConditional {ι : Type*} (s : Finset ι) (p : ι → ℝ)
    (d : ι → ι → ℝ) (hn : ∑ i ∈ s, p i = 1)
    (hd : ∀ i ∈ s, ∑ j ∈ s, p j * d i j = 1) :
    (∑ i ∈ s, ∑ j ∈ s, p i * (p j*d i j)) = 1 := by
  simp_rw [← mul_sum]
  refine Eq.trans ?_ hn
  apply sum_congr rfl
  intro i hi
  rw [hd i hi, mul_one]

theorem conditionalGood {ι : Type*} (s : Finset ι) (p f g : ι → ℝ) (k : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hf : ∀ i ∈ s, 2*k*g i ≤ f i)
    (hm : ∑ i ∈ s, p i*f i ≤ 2) :
    k * (∑ i ∈ s, p i*g i) ≤ 1 := by
  have h : 2*k * (∑ i ∈ s, p i*g i) ≤ 2 := by
    apply le_trans _ hm
    rw [mul_sum]
    apply sum_le_sum
    intro i hi
    rw [mul_left_comm]
    exact mul_le_mul_of_nonneg_left (hf i hi) (hp i hi)
  linarith

theorem entropyTensor {ι κ : Type*} (s : Finset ι) (t : Finset κ)
    (p : ι → κ → ℝ) (q : ι → ℝ) (r : κ → ℝ) (a : ι → ℝ) (b : κ → ℝ)
    (hq : ∀ i ∈ s, ∑ j ∈ t, p i j = q i) (hr : ∀ j ∈ t, ∑ i ∈ s, p i j = r j) :
    (∑ i ∈ s, ∑ j ∈ t, p i j * (a i+b j)) =
    (∑ i ∈ s, q i*a i) + ∑ j ∈ t, r j*b j := by
  simp_rw [mul_add, sum_add_distrib]
  congr 1
  · apply sum_congr rfl
    intro i hi
    rw [← sum_mul, hq i hi]
  · rw [sum_comm]
    apply sum_congr rfl
    intro j hj
    rw [← sum_mul, hr j hj]

theorem jointSwitch {ι : Type*} (s : Finset ι) (u v t : ι → ℝ) (k : ℝ)
    (hk : 0 ≤ k) (hu : ∀ i ∈ s, 0 ≤ u i) (hv : ∀ i ∈ s, 0 ≤ v i)
    (h₁ : ∑ i ∈ s, u i ≤ 1) (h₂ : ∑ i ∈ s, v i ≤ 1)
    (h : ∀ i ∈ s, (t i)^2 ≤ k^2*u i*v i) :
    (∑ i ∈ s, t i) ≤ k := by
  let f := fun i => Real.sqrt (u i)
  let g := fun i => Real.sqrt (v i)
  have ef : ∀ i ∈ s, (f i)^2 = u i := fun i hi => Real.sq_sqrt (hu i hi)
  have eg : ∀ i ∈ s, (g i)^2 = v i := fun i hi => Real.sq_sqrt (hv i hi)
  apply firstSwitch s t f g k hk ((sum_congr rfl ef).le.trans h₁) ((sum_congr rfl eg).le.trans h₂)
  intro i hi
  have ht : (t i)^2 ≤ (k*(f i*g i))^2 := by
    rw [mul_pow, mul_pow, ef i hi, eg i hi, ← mul_assoc]
    exact h i hi
  have hn : 0 ≤ k*(f i*g i) := by unfold f g; positivity
  nlinarith

/- EC36–45. Finite-feature identities and the one-column information test. -/
theorem posteriorMass {ι : Type*} (s : Finset ι) (a b : ι → ℝ) (M : ℝ)
    (hM : 0 < M) (h : ∑ i ∈ s, a i*b i = M) :
    (∑ i ∈ s, a i*b i/M) = 1 := by
  rw [← sum_div, h, div_self hM.ne']

theorem crossPairTerms (a b c d : ℝ) : a*b*(c*d) = a*d*(c*b) := by ring

theorem affinity {ι : Type*} (s : Finset ι) (f g a b : ι → ℝ)
    (h : ∀ i ∈ s, f i*g i = a i*b i) :
    (∑ i ∈ s, f i*g i)^2 ≤
      (∑ i ∈ s, (a i)^2) * ∑ i ∈ s, (b i)^2 := by
  rw [sum_congr rfl h]
  exact sum_mul_sq_le_sq_mul_sq s a b

theorem normalizedAffinity (a u d l : ℝ) (hd : 0 < d) (hl : 0 ≤ l)
    (h : a^2 ≤ u) (hn : l^2*d^2 = u) : a/d ≤ l := by
  rw [div_le_iff₀ hd]
  have h' : a^2 ≤ (l*d)^2 := by rw [mul_pow, hn]; exact h
  nlinarith [mul_nonneg hl hd.le]

theorem gramMean {ι κ : Type*} (s : Finset ι) (t : Finset κ)
    (p : ι → ℝ) (v : ι → κ → ℝ) :
    (∑ k ∈ t, (∑ i ∈ s, p i*v i k)^2) =
    ∑ i ∈ s, ∑ j ∈ s, p i*p j*(∑ k ∈ t, v i k*v j k) := by
  calc
    _ = ∑ k ∈ t, ∑ i ∈ s, ∑ j ∈ s, p i*p j*(v i k*v j k) := by
      apply sum_congr rfl
      intro k _
      rw [sq, sum_mul_sum]
      apply sum_congr rfl
      intro i _
      apply sum_congr rfl
      intro j _
      ring
    _ = _ := by
      rw [sum_comm]
      apply sum_congr rfl
      intro i _
      rw [sum_comm]
      apply sum_congr rfl
      intro j _
      rw [← mul_sum]

theorem gramTensor {ι κ : Type*} (s : Finset ι) (t : Finset κ)
    (f g : ι → ℝ) (a b : κ → ℝ) :
    (∑ i ∈ s, ∑ j ∈ t, (f i*a j)*(g i*b j)) =
      (∑ i ∈ s, f i*g i)*(∑ j ∈ t, a j*b j) := by
  rw [sum_mul_sum]
  apply sum_congr rfl
  intro i _
  apply sum_congr rfl
  intro j _
  ring

theorem twoLocalCuts {ι κ : Type*} (s : Finset ι) (t : Finset κ)
    (p u : ι → ℝ) (q v : κ → ℝ) (a b : ℝ)
    (ha : ∑ i ∈ s, p i*(u i)^2 = a^2) (hb : ∑ j ∈ t, q j*(v j)^2 = b^2) :
    (∑ i ∈ s, ∑ j ∈ t, p i*q j*(u i*v j)^2) = (a*b)^2 := by
  rw [mul_pow, ← ha, ← hb, sum_mul_sum]
  apply sum_congr rfl
  intro i _
  apply sum_congr rfl
  intro j _
  ring

theorem boundedFeature {ι : Type*} (s : Finset ι) (f v : ι → ℝ) (R : ℝ)
    (hf : ∑ i ∈ s, (f i)^2 ≤ R^2) :
    (∑ i ∈ s, f i*v i)^2 ≤ R^2*(∑ i ∈ s, (v i)^2) := by
  exact (sum_mul_sq_le_sq_mul_sq s f v).trans
    (mul_le_mul_of_nonneg_right hf (sum_nonneg fun _ _ => sq_nonneg _))

theorem positiveGramSquare (x y : ℝ) (h : 0 ≤ x) (h₁ : x ≤ 1) (h₂ : x ≤ y) :
    0 ≤ x^2 ∧ x^2 ≤ y := by
  exact ⟨sq_nonneg _, (by nlinarith : x^2 ≤ x).trans h₂⟩

theorem columnRate {ι κ : Type*} (s : Finset ι) (t : Finset κ)
    (g : ι → ℝ) (h : κ → ℝ) (R : ℝ)
    (hc : ∀ i ∈ s, ∀ j ∈ t, g i*h j ≤ R) :
    (∑ i ∈ s, g i)*(∑ j ∈ t, h j) ≤ (s.card:ℝ)*t.card*R := by
  rw [sum_mul_sum, mul_assoc]
  calc
    _ ≤ ∑ _i ∈ s, ∑ _j ∈ t, R := sum_le_sum fun i hi => sum_le_sum (hc i hi)
    _ = _ := by simp [nsmul_eq_mul]

theorem bothCounts (d ξ p a b : ℝ) (hd : 0 < d) (hξ : ξ ≤ d/128)
    (hp : d/4 ≤ p) (ha : a ≤ d/32+ξ) (hb : b ≤ d/32+ξ) :
    d/8 ≤ p-a-b := by linarith

theorem rateAfterCount (d n a t r : ℝ) (hn : 0 < n)
    (h : d/8 * (n*a*t/2)^2 ≤ n^2*r) : d*a^2*t^2 ≤ 32*r := by
  apply le_of_mul_le_mul_left _ (sq_pos_of_pos hn)
  nlinarith

theorem numericalRate (d a t r b : ℝ) (hr : 0 ≤ r) (hb : 0 ≤ b)
    (h : d*a^2*t^2 ≤ 32*r*b) : d*(a*t)^2 ≤ 36*r*b := by
  nlinarith [mul_nonneg hr hb]

theorem hellingerTest (p u v t : ℝ) (hu : 0 < u) (h : p*u ≤ t) (ht : t ≤ u*v) :
    p ≤ v := le_of_mul_le_mul_right (h.trans (ht.trans_eq (mul_comm ..))) hu

theorem scaleMarkov (w s : ℝ) (hw : 0 < w) (hs : 0 < s) :
    (w/s^2)*(s/w) = 1/s := by field_simp

theorem thresholdRank (p e r z : ℝ) (hz : 0 < z) (h : p ≤ e+r/z) :
    (p-e)*z ≤ r := (le_div_iff₀ hz).mp (by linarith)

theorem oneRefresh (x t : ℝ) : (x+(1-x)*t) + (1-x)*(1-t) = 1 := by ring

theorem twoNoRefresh (t : ℝ) (ht : 0 ≤ t) :
    1-t^4 ≤ 4*(1-t) := by
  have h : 0 ≤ (1-t)^2*(t^2+2*t+3) := by positivity
  linarith

#print axioms prefixBackward
#print axioms exitCharge
#print axioms exitBalance
#print axioms colorBudget
#print axioms swapWeight
#print axioms armProduct
#print axioms endpointScale
#print axioms cutCauchy
#print axioms independentExit
#print axioms firstSwitch
#print axioms refineCost
#print axioms stepStopped
#print axioms maximalCost
#print axioms clippedCharge
#print axioms clippedLeak
#print axioms markedReturn
#print axioms conditionalMean
#print axioms pairLower
#print axioms pairThreshold
#print axioms pairAM
#print axioms cheaperArm
#print axioms calibration
#print axioms retainPair
#print axioms chooseArm
#print axioms cutTest
#print axioms independentVar
#print axioms cheb
#print axioms trimLoss
#print axioms trimContradiction
#print axioms count
#print axioms absClip
#print axioms marginalClip
#print axioms doubleClip
#print axioms preservePair
#print axioms compositeTotal
#print axioms normalizer
#print axioms entropySingle
#print axioms entropySum
#print axioms entropyProjection
#print axioms entropyBound
#print axioms logLower
#print axioms halfThreshold
#print axioms crossGate
#print axioms swapPosterior
#print axioms proposalWeight
#print axioms proposalSum
#print axioms menuLoss
#print axioms outerRoot
#print axioms seamCancel
#print axioms heatException
#print axioms aliasDeck
#print axioms oppositeArm
#print axioms chainRatio
#print axioms partialProposal
#print axioms maxwell
#print axioms flux
#print axioms thermalTrace
#print axioms formalRoot
#print axioms highMode
#print axioms priorConditional
#print axioms conditionalGood
#print axioms entropyTensor
#print axioms jointSwitch
#print axioms posteriorMass
#print axioms crossPairTerms
#print axioms affinity
#print axioms normalizedAffinity
#print axioms gramMean
#print axioms gramTensor
#print axioms twoLocalCuts
#print axioms boundedFeature
#print axioms positiveGramSquare
#print axioms columnRate
#print axioms bothCounts
#print axioms rateAfterCount
#print axioms numericalRate
#print axioms hellingerTest
#print axioms scaleMarkov
#print axioms thresholdRank
#print axioms oneRefresh
#print axioms twoNoRefresh

end Chamber193
