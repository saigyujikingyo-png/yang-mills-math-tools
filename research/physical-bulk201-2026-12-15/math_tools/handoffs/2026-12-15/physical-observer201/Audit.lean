import Mathlib.Analysis.Real.Sqrt
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Data.Finset.Max
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- DOB. Scalar and finite-array claims only.
   The continuous and Wilson arguments are in README.md. -/
noncomputable section
namespace Observer201
open Finset
variable {ι κ : Type*}

section Jensen

theorem expLine (x a : ℝ) :
    Real.exp a * (1 + x-a) ≤ Real.exp x := by
  have h := mul_le_mul_of_nonneg_left (Real.add_one_le_exp (x-a))
    (Real.exp_pos a).le
  rw [← Real.exp_add, show a+(x-a) = x by ring] at h
  linarith

theorem expAverage (s : Finset ι) (w x : ι → ℝ) (a : ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hm : ∑ i ∈ s, w i = 1)
    (ha : ∑ i ∈ s, w i*x i = a) :
    Real.exp a ≤ ∑ i ∈ s, w i * Real.exp (x i) := by
  calc
    _ = ∑ i ∈ s, Real.exp a * (w i + w i*x i - w i * a) := by
      rw [← mul_sum, sum_sub_distrib, sum_add_distrib, ← sum_mul, hm, ha]
      ring
    _ ≤ _ := by
      apply sum_le_sum
      intro i hi
      nlinarith only [mul_le_mul_of_nonneg_left (expLine (x i) a) (hw i hi)]

theorem logAverage (s : Finset ι) (w x : ι → ℝ) (a : ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hm : ∑ i ∈ s, w i = 1)
    (hx : ∀ i ∈ s, 0 < x i) (ha : ∑ i ∈ s, w i*x i = a) :
    (∑ i ∈ s, w i * Real.log (x i)) ≤ Real.log a := by
  have h := expAverage s w (fun i => Real.log (x i)) _ hw hm rfl
  have he : (∑ i ∈ s, w i * Real.exp (Real.log (x i))) = a := by
    rw [← ha]
    exact sum_congr rfl fun i hi => by rw [Real.exp_log (hx i hi)]
  exact (Real.le_log_iff_exp_le (lt_of_lt_of_le (Real.exp_pos _) (h.trans_eq he))).mpr
    (h.trans_eq he)

theorem subprobMass (s : Finset ι) (w r : ι → ℝ) (p : ℝ)
    (hp : 0 < p) (h : ∑ i ∈ s, w i*r i = p) :
    ∑ i ∈ s, w i*r i/p = 1 := by
  simp only [div_eq_mul_inv, ← sum_mul, h, mul_inv_cancel₀ hp.ne']

theorem quotientSum (s : Finset ι) (x : ι → ℝ) (a : ℝ) :
    (∑ i ∈ s, x i)/a = ∑ i ∈ s, x i/a := by
  simp only [div_eq_mul_inv, sum_mul]

theorem weightedInverse (s : Finset ι) (w r x : ι → ℝ) (p a n : ℝ)
    (hp : 0 < p) (hn : 0 < n) (hw : ∀ i ∈ s, 0 ≤ w i)
    (hr : ∀ i ∈ s, 0 ≤ r i) (hr' : ∀ i ∈ s, r i ≤ 1)
    (hx : ∀ i ∈ s, 0 < x i) (hm : ∑ i ∈ s, w i*r i = p)
    (ha : ∑ i ∈ s, w i*r i*x i = a) :
    p * Real.exp (-Real.log (a/p)/n) ≤
      ∑ i ∈ s, w i*Real.exp (-Real.log (x i)/n) := by
  let q i := w i*r i/p
  have hq : ∀ i ∈ s, 0 ≤ q i :=
    fun i hi => div_nonneg (mul_nonneg (hw i hi) (hr i hi)) hp.le
  have h1 : ∑ i ∈ s, q i = 1 := subprobMass s w r p hp hm
  have h2 : ∑ i ∈ s, q i*x i = a/p := by
    simp only [q, div_mul_eq_mul_div, ← quotientSum, ha]
  have h3 := logAverage s q x _ hq h1 hx h2
  have h4 : ∑ i ∈ s, q i * (-Real.log (x i)/n) =
      -(∑ i ∈ s, q i*Real.log (x i))/n := by
    simp only [← mul_div_assoc, mul_neg, ← quotientSum, sum_neg_distrib]
  have h5 := expAverage s q (fun i => -Real.log (x i)/n) _ hq h1 h4
  apply (mul_le_mul_of_nonneg_left
    ((Real.exp_le_exp.mpr (div_le_div_of_nonneg_right (neg_le_neg h3) hn.le)).trans h5)
    hp.le).trans
  rw [mul_sum]
  apply sum_le_sum
  intro i hi
  have he : p*q i = w i*r i := by
    simp only [q]
    field_simp
  rw [← mul_assoc, he]
  exact mul_le_mul_of_nonneg_right (mul_le_of_le_one_right (hw i hi) (hr' i hi))
    (Real.exp_pos _).le

theorem costLog (p a n r : ℝ) (hp : 0 < p) (ha : 0 < a) (hn : 0 < n)
    (h : p * Real.exp (-Real.log (a/p)/n) ≤ Real.exp (r/n)) :
    (n+1)*Real.log p-r ≤ Real.log a := by
  have h1 := Real.log_le_log (by positivity) h
  rw [Real.log_mul hp.ne' (Real.exp_pos _).ne', Real.log_exp, Real.log_exp,
    Real.log_div ha.ne' hp.ne'] at h1
  field_simp at h1
  nlinarith

theorem powerExtrapolation (s : Finset ι) (w x : ι → ℝ) (θ m : ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (h1 : ∑ i ∈ s, w i = 1)
    (hm : 0 < m) (he : ∑ i ∈ s, w i*Real.exp (x i) = m)
    (ht : 1 ≤ θ) :
    Real.exp (θ*Real.log m) ≤ ∑ i ∈ s, w i*Real.exp (θ*x i) := by
  let q i := w i*Real.exp (x i)/m
  have hq : ∀ i ∈ s, 0 ≤ q i :=
    fun i hi => div_nonneg (mul_nonneg (hw i hi) (Real.exp_pos _).le) hm.le
  have hu : ∑ i ∈ s, q i = 1 := subprobMass s w (fun i => Real.exp (x i)) m hm he
  have hm1 : ∑ i ∈ s, q i*(m/Real.exp (x i)) = 1 := by
    convert h1 using 1
    apply sum_congr rfl
    intro i _
    simp only [q]
    field_simp
  have hl := logAverage s q (fun i => m/Real.exp (x i)) _ hq hu
    (fun i _ => div_pos hm (Real.exp_pos _)) hm1
  simp only [Real.log_div hm.ne' (Real.exp_pos _).ne', Real.log_exp, Real.log_one,
    mul_sub, sum_sub_distrib, ← sum_mul, hu, one_mul] at hl
  let a := ∑ i ∈ s, q i*x i
  have hh : ∑ i ∈ s, q i*((θ-1)*x i) = (θ-1)*a := by
    simp only [a, mul_sum]
    apply sum_congr rfl
    intro i _
    ring
  have hE := expAverage s q (fun i => (θ-1)*x i) _ hq hu hh
  have hL : Real.log m ≤ a := by unfold a; linarith
  calc
    _ = m * Real.exp ((θ-1)*Real.log m) := by
      rw [show θ*Real.log m = Real.log m+(θ-1)*Real.log m by ring,
          Real.exp_add, Real.exp_log hm]
    _ ≤ m*(∑ i ∈ s, q i*Real.exp ((θ-1)*x i)) := by
      exact mul_le_mul_of_nonneg_left ((Real.exp_le_exp.mpr
        (mul_le_mul_of_nonneg_left hL (sub_nonneg.mpr ht))).trans hE) hm.le
    _ = _ := by
      rw [mul_sum]
      apply sum_congr rfl
      intro i _
      have hmq : m*q i = w i*Real.exp (x i) := by
        simp only [q]
        field_simp
      rw [← mul_assoc, hmq, mul_assoc, ← Real.exp_add]
      ring_nf

theorem finiteCS (s : Finset ι) (u v : ι → ℝ)
    (h : ∑ i ∈ s, v i^2 ≤ 1) :
    (∑ i ∈ s, u i*v i)^2 ≤ ∑ i ∈ s, u i^2 := by
  exact (sum_mul_sq_le_sq_mul_sq s u v).trans (mul_le_of_le_one_right
     (sum_nonneg fun i _ => sq_nonneg (u i)) h)

end Jensen

section Contrast

theorem signBound (x y r : ℝ) (hx : -1 ≤ x) (hX : x ≤ 1)
    (hy : -1 ≤ y) (hY : y ≤ 1) (hr : 0 ≤ r) :
    |r*(x-y)/2| ≤ r := by
  apply abs_le.mpr
  constructor
  · nlinarith [mul_nonneg hr (show 0 ≤ x-y+2 by linarith)]
  · nlinarith [mul_nonneg hr (show 0 ≤ 2-x+y by linarith)]

theorem balancedCoin (x y u v : ℝ)
    (hx : |x| ≤ 1) (hy : |y| ≤ 1) (hu : |u| ≤ 1) (hv : |v| ≤ 1) :
    |(x-y-u+v)/4| ≤ 1 := by
  rcases abs_le.mp hx with ⟨hx1,hx2⟩
  rcases abs_le.mp hy with ⟨hy1,hy2⟩
  rcases abs_le.mp hu with ⟨hu1,hu2⟩
  rcases abs_le.mp hv with ⟨hv1,hv2⟩
  exact abs_le.mpr ⟨by linarith, by linarith⟩

theorem sameCoin (f g : ℝ) :
    ((1+f/2)/2)*((1+g/2)/2)+((1-f/2)/2)*((1-g/2)/2)-1/2 = f*g/8 := by
  ring

theorem fourPoint (a b c d e f g h : ℝ) :
    (a-b-c+d)/4*((e-f-g+h)/4)/2 =
     (a*e-a*f-a*g+a*h-b*e+b*f+b*g-b*h-c*e+c*f+c*g-c*h+d*e-d*f-d*g+d*h)/32 := by
  ring

theorem centerMean (s : Finset ι) (w a : ι → ℝ) (q : ℝ)
    (h : ∑ i ∈ s, w i = 1) (hq : ∑ i ∈ s, w i*a i = q) :
    ∑ i ∈ s, w i*((a i-q)/2) = 0 := by
  simp only [← mul_div_assoc, mul_sub, ← quotientSum, sum_sub_distrib, ← sum_mul, h, hq]
  ring

theorem centerNorm (s : Finset ι) (w a : ι → ℝ) (q : ℝ)
    (h : ∑ i ∈ s, w i = 1) (hq : ∑ i ∈ s, w i*a i = q) :
    ∑ i ∈ s, w i*(a i-q)^2 = (∑ i ∈ s, w i*(a i)^2)-q^2 := by
  calc
    _ = ∑ i ∈ s, (w i*a i^2-2*q*(w i*a i)+w i*q^2) := by
      exact sum_congr rfl fun i _ => by ring
    _ = _ := by
      rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, ← sum_mul, hq, h]
      ring

theorem conditionalSign (s : Finset ι) (p a r : ι → ℝ) (b : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hr : ∀ i ∈ s, 0 ≤ r i) (ht : ∀ i ∈ s, r i ≤ 1)
    (ha : ∀ i ∈ s, |a i| ≤ r i) (hb : ∑ i ∈ s, p i*r i = b) :
    ∑ i ∈ s, p i*a i^2 ≤ b := by
  rw [← hb]
  apply sum_le_sum
  intro i hi
  apply mul_le_mul_of_nonneg_left _ (hp i hi)
  have hq := mul_le_mul (ha i hi) (ha i hi) (abs_nonneg _) (hr i hi)
  rw [← sq, sq_abs] at hq
  exact hq.trans (mul_le_of_le_one_right (hr i hi) (ht i hi))

theorem shortPairBound (x u v b : ℝ) (hx : b/2 ≤ x)
    (hu : u ≤ v) : b/4-v ≤ (x-u)/2-v/2 := by linarith

theorem centeredCap (t q k : ℝ) (hq : 0 < q) (hQ : q ≤ 1) (hk : 0 < k) :
    t/4-1/(q*k) ≤ t/4-1/(2*q*k)-1/(2*k) := by
  field_simp
  nlinarith

theorem scalarCost (a h : ℝ) (hh : 0 ≤ h) (ha : h/4 ≤ a) :
    h^2/16 ≤ a^2 := by nlinarith

theorem longContrast (r h x : ℝ) (hr : 0 ≤ r) (hh : 0 ≤ h)
    (hu : r/2 ≤ h) (hx : h^2/16 ≤ x) :
    r^2/64 ≤ x := by nlinarith

theorem nearestMass (r m j : ℝ) (hm : 8*m ≤ r*j) (hj : 0 < j) :
    r/2 ≤ r-4*m/j := by
  field_simp
  linarith

theorem thermalCost (r k : ℝ) (h : r ≤ 10*k/256) : 25*r/2 ≤ 125*k/256 := by
  linarith

theorem thermalGap (k : ℝ) : k-125*k/256 = 131*k/256 := by ring

theorem shiftThreshold (b k : ℝ) (h : b ≤ k/256) : 25*b ≤ 25*k/256 := by linarith

theorem rowSquare (s : Finset ι) (p f : ι → ℝ) (u : ℝ)
    (h : ∀ i ∈ s, p i ≤ u) (hp : ∀ i ∈ s, 0 ≤ p i)
    (hf : ∑ i ∈ s, p i*f i^2 = 1) :
    ∑ i ∈ s, p i^2*f i^2 ≤ u := by
  calc
    _ ≤ ∑ i ∈ s, u*(p i*f i^2) := by
      apply sum_le_sum
      intro i hi
      nlinarith only [mul_le_mul_of_nonneg_right (h i hi)
        (mul_nonneg (hp i hi) (sq_nonneg (f i)))]
    _ = _ := by rw [← mul_sum, hf, mul_one]

theorem nearZero (x e : ℝ) (hx : 0 ≤ x) (he : 0 < e)
    (h : x ≤ 1-e) : x^2 ≤ x*(1-x)/e := by
  rw [le_div_iff₀ he]
  nlinarith [mul_nonneg hx (show 0 ≤ 1-e-x by linarith),
    mul_nonneg (show 0 ≤ x-x^2 by nlinarith) he.le]

theorem nearOne (x e : ℝ) (hx : 1-e ≤ x) (hu : x ≤ 1)
    (ht : e < 1) : 1-x^2 ≤ 2*x*(1-x)/(1-e) := by
  rw [le_div_iff₀ (show 0 < 1-e by linarith)]
  nlinarith only [mul_le_mul_of_nonneg_right hx (show 0 ≤ 1-x^2 by nlinarith),
    mul_nonneg (show 0 ≤ x by linarith) (sq_nonneg (1-x))]

theorem signLoss (a b : ℝ) (h : a^2+b^2 = 2) :
    (a-b)^2/4 = (1-a*b)/2 := by nlinarith

theorem centeredCeiling (q c r : ℝ) (h : q ≤ c) (h' : c ≤ r/2) : q/8 ≤ r/16 := by
  linarith

end Contrast


section Erasure

theorem entropyUpper (x : ℝ) (hx : 0 < x) :
    x*Real.log x ≤ x*(x-1) :=
  mul_le_mul_of_nonneg_left (Real.log_le_sub_one_of_pos hx) hx.le

theorem symmetricEntropyUpper (t : ℝ) (ht : -1 < t) (hu : t < 1) :
    ((1+t)*Real.log (1+t)+(1-t)*Real.log (1-t))/2 ≤ t^2 := by
  nlinarith only [entropyUpper (1+t) (by linarith), entropyUpper (1-t) (by linarith)]

theorem expBoundLog (x y : ℝ) (hx : 0 < x) (hy : Real.log x < y) :
    x < Real.exp y := by
  simpa only [Real.exp_log hx] using Real.exp_lt_exp.mpr hy

theorem rankMass (s : Finset ι) (p f : ι → ℝ) (t : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (ht : 0 ≤ t) :
    ∑ i ∈ s.filter (fun i => (∑ j ∈ s.filter (fun j => f i ≤ f j), p j) ≤ t),
        p i ≤ t := by
  let good := s.filter (fun i => (∑ j ∈ s.filter (fun j => f i ≤ f j), p j) ≤ t)
  change ∑ i ∈ good, p i ≤ t
  rcases good.eq_empty_or_nonempty with h|h
  · rw [h, sum_empty]; exact ht
  obtain ⟨i, hi, hmin⟩ := good.exists_min_image f h
  have hsub : good ⊆ s.filter (fun j => f i ≤ f j) := by
    intro j hj
    exact mem_filter.mpr ⟨(mem_filter.mp hj).1, hmin j hj⟩
  apply le_trans _ (mem_filter.mp hi).2
  exact sum_le_sum_of_subset_of_nonneg hsub
    (fun j hj _ => hp j (mem_filter.mp hj).1)

theorem densityRestriction (s : Finset ι) (p q : ι → ℝ) (a b : ℝ)
    (hq : ∀ i ∈ s, 0 < q i) (hp : ∀ i ∈ s, 0 < p i)
    (hr : ∀ i ∈ s, Real.log (p i/q i) < a)
    (hb : ∑ i ∈ s, q i ≤ b) :
    ∑ i ∈ s, p i ≤ Real.exp a*b := by
  apply le_trans _ (mul_le_mul_of_nonneg_left hb (Real.exp_pos a).le)
  rw [mul_sum]
  apply sum_le_sum
  intro i hi
  have h := expBoundLog _ a (div_pos (hp i hi) (hq i hi)) (hr i hi)
  exact ((div_lt_iff₀ (hq i hi)).mp h).le

theorem projectionSegment (q m r : ℝ) (hr : 0 ≤ r)
    (h : ∀ t : ℝ, 0 ≤ t → t ≤ 1 → 0 ≤ 2*t*(m-q)+t^2*r) :
    q ≤ m := by
  by_contra! hq
  let t := (q-m)/(q-m+r)
  have hp : 0 < q-m+r := by linarith
  have ht : 0 < t := div_pos (by linarith) hp
  have hu : t ≤ 1 := by
    rw [show t = _ by rfl, div_le_iff₀ hp]
    linarith
  have he : t*(q-m+r) = q-m := by
    unfold t
    field_simp
  have hh : 0 < 2*(q-m)-t*r := by
    nlinarith only [he, sub_pos.mpr hq, mul_pos ht (sub_pos.mpr hq)]
  nlinarith only [mul_pos ht hh, h t ht.le hu]

theorem finiteQuad (s : Finset ι) (p u v : ι → ℝ) (t : ℝ) :
    (∑ i ∈ s, p i*((1-t)*u i+t*v i)^2) =
    (∑ i ∈ s, p i*(u i)^2) +
      2*t*((∑ i ∈ s, p i*u i*v i)-(∑ i ∈ s, p i*(u i)^2))+
      t^2*(∑ i ∈ s, p i*(v i-u i)^2) := by
  rw [← sum_sub_distrib, mul_sum, mul_sum, ← sum_add_distrib, ← sum_add_distrib]
  apply sum_congr rfl
  intro i _
  ring

theorem finiteFirstVariation (s : Finset ι) (p u v : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i)
    (h : ∀ t : ℝ, 0 ≤ t → t ≤ 1 →
     (∑ i ∈ s, p i*(u i)^2) ≤ ∑ i ∈ s, p i*((1-t)*u i+t*v i)^2) :
    (∑ i ∈ s, p i*(u i)^2) ≤ ∑ i ∈ s, p i*u i*v i := by
  apply projectionSegment _ _ (∑ i ∈ s, p i*(v i-u i)^2)
    (sum_nonneg (fun i hi => mul_nonneg (hp i hi) (sq_nonneg _)))
  intro t ht hu
  have h1 := h t ht hu
  rw [finiteQuad] at h1
  linarith only [h1]

theorem approxProjection (q r m e : ℝ) (hm : q ≤ m) (he : r ≤ q+e) :
    q+r-2*m ≤ e := by linarith

theorem firstVariationMoment (s : Finset ι) (t : Finset κ) (p : ι → ℝ)
    (q : κ → ℝ) (z : ι → κ → ℝ) (b v : ι → ℝ) (c : κ → ℝ) :
    (∑ i ∈ s, p i*((∑ j ∈ t, z i j*q j*(b i-c j))/2)*v i) =
      ∑ i ∈ s, ∑ j ∈ t, p i*q j*z i j*((b i-c j)*v i/2) := by
  apply sum_congr rfl
  intro i _
  rw [quotientSum, mul_sum, sum_mul]
  apply sum_congr rfl
  intro j _
  ring

theorem trimmedCell (p r q t : ℝ) (hp : 0 < p) (hr : p ≤ r)
    (hq : 0 < q) (ht : q ≤ t) :
    0 ≤ p/r/t ∧ p/r/t ≤ 1/q ∧ p/r/t*t ≤ 1 := by
  have hR : 0 < r := hp.trans_le hr
  have hT : 0 < t := hq.trans_le ht
  have h1 : p/r ≤ 1 := (div_le_one hR).mpr hr
  refine ⟨by positivity, ?_, ?_⟩
  · exact div_le_div₀ (by norm_num) h1 hq ht
  · rw [div_mul_cancel₀ _ hT.ne']
    exact h1

theorem finiteTrim (s : Finset ι) (w : ι → ℝ) (p d : ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hp : 0 < p) (hd : p ≤ d)
    (h : ∑ i ∈ s, w i = d) :
    (∀ i ∈ s, 0 ≤ w i*(p/d)) ∧ (∑ i ∈ s, w i*(p/d)) = p := by
  have hD := hp.trans_le hd
  constructor
  · exact fun i hi => mul_nonneg (hw i hi) (div_nonneg hp.le hD.le)
  · rw [← sum_mul, h]
    field_simp

theorem weightedStrict (s : Finset ι) (p m : ι → ℝ) (u t : ℝ)
    (h : ∀ i ∈ s, m i < t) (hp : ∀ i ∈ s, 0 < p i) (hs : s.Nonempty)
    (hu : ∑ i ∈ s, p i = u) :
    ∑ i ∈ s, p i*m i < u*t := by
  rw [← hu, sum_mul]
  exact sum_lt_sum_of_nonempty hs fun i hi => mul_lt_mul_of_pos_left (h i hi) (hp i hi)

theorem tvFromDifference (x u : ℝ) (h : u ≤ 4*x) : u/4 ≤ x := by linarith

theorem tvTail (p t v : ℝ) (hl : v/4 ≤ t) (h : t ≤ p+v/8) : v/8 ≤ p := by
  linarith

theorem tvKL (m p x : ℝ) (hm : 0 ≤ m) (hp : p ≤ 1) (h : m/4 ≤ x) :
    (1-p)*m^2/8 ≤ (1-p)*(2*x^2) := by
  rw [mul_div_assoc]
  exact mul_le_mul_of_nonneg_left (by nlinarith) (sub_nonneg.mpr hp)

theorem tvIndicator (u t : ℝ) (hu : u < t) :
    1-Real.exp (-u) ≤ t := by linarith [Real.add_one_le_exp (-u)]

theorem conditionalCount (s : Finset ι) (p r : ι → ℝ) (δ : ℝ)
    (hδ : 0 < δ) (h : ∀ i ∈ s, δ ≤ r i) (hp : ∀ i ∈ s, 0 ≤ p i) :
    (∑ i ∈ s, p i) ≤ (∑ i ∈ s, p i*r i)/δ := by
  rw [le_div_iff₀ hδ, sum_mul]
  exact sum_le_sum (fun i hi => mul_le_mul_of_nonneg_left (h i hi) (hp i hi))

theorem bitDensity (p q a : ℝ) (hp : 0 < p) (hq : 0 < q)
    (ha : 0 < a) (h : a ≤ q) :
    Real.log (a/(p*q)) ≤ -Real.log p := by
  rw [Real.log_div ha.ne' (mul_pos hp hq).ne', Real.log_mul hp.ne' hq.ne']
  linarith [Real.log_le_log ha h]

theorem widthFour (u : ℝ) : ((u/2)^2*2)/(4^2) = u^2/32 := by ring

theorem failurePrice (p e q y : ℝ) (hq : 0 < q) (hy : 0 < y) :
    p+(q+e)/(q*y)+1/y = p+(2+e/q)/y := by
  field_simp
  ring

theorem scoreLoss (e q : ℝ) (hq : 0 < q) (h : e ≤ q) :
    2+e/q ≤ 3 := by
  linarith [(div_le_one hq).mpr h]

theorem packetLoss (m e q : ℝ) (hm : 1 ≤ m) (h : e ≤ q) :
    (m-1)*(q+e) ≤ (m-1)*2*q := by nlinarith

theorem clockBound (v n b : ℝ) (hp : 0 ≤ v*n) (hb : v*n/2 ≤ b) :
    v^2/2048*n^2 ≤ b^2/512 := by
  nlinarith only [mul_self_le_mul_self (show 0 ≤ v*n/2 by linarith) hb]

theorem price23 (v k t : ℝ) (ht : 50*v*k ≤ t/4) :
    21*t/100+(25/2)*(4*v*k) ≤ 23*t/50 := by linarith

theorem gap23 (t : ℝ) (ht : 0 < t) : 23*t/50 < t/2 := by linarith

theorem coeff64 (p u : ℝ) (hp : 0 < p) (hu : p ≤ 1)
    (h : 64 ≤ Real.exp u) :
    Real.exp (-2*u) ≤ Real.exp (-u)/(64*p) := by
  rw [le_div_iff₀ (by positivity : 0 < 64*p),
    show -u = -2*u+u by ring, Real.exp_add]
  exact mul_le_mul_of_nonneg_left (by linarith) (Real.exp_pos _).le

theorem profileShift (l t : ℝ) : (l-t)-2*t = l-3*t := by ring

theorem uniformShift (r t : ℝ) : (r+3*t)-2*t = r+t := by ring

theorem fixedClockPrice (r g t : ℝ) (h : r+4*t < g) :
    t < g-(r+3*t) := by linarith

theorem rankRate (q y : ℝ) (hq : 0 < q) :
    Real.log (1/q)-2*y = -Real.log q-2*y := by
  rw [Real.log_div one_ne_zero hq.ne', Real.log_one]
  ring

end Erasure


section Plateau

theorem onOffMean (d p w : ℝ) (hw : w < 1) :
    ((p-w*d)/(1-w))*(1-w)+w*d=p := by
  rw [div_mul_cancel₀ _ (by linarith : 1-w ≠ 0)]
  ring

theorem onMass (p q w : ℝ) (hw : 0 < w) (hu : w < 1) :
    0 ≤ (p-w*min (p/w) (1/q))/(1-w) := by
  apply div_nonneg _ (by linarith)
  apply sub_nonneg.mpr
  have h0 := mul_le_mul_of_nonneg_left (min_le_left (p/w) (1/q)) hw.le
  rw [mul_div_cancel₀ _ hw.ne'] at h0
  exact h0

theorem rowMeanLower (s : Finset ι) (p b : ι → ℝ) (q : ℝ)
    (h : ∑ i ∈ s, p i*b i = q) (hn : ∑ i ∈ s, p i = 1)
    (hp : ∀ i ∈ s, 0 ≤ p i) :
    q^2 ≤ ∑ i ∈ s, p i*b i^2 := by
  have hh := sum_nonneg (s := s) (f := fun i => p i*(b i-q)^2)
    (fun i hi => mul_nonneg (hp i hi) (sq_nonneg _))
  rw [centerNorm s p b q hn h] at hh
  exact sub_nonneg.mp hh

theorem plateauLower (x u v t : ℝ) (ht : 0 < t)
    (hc : v^2 ≤ t*x) (hu : 0 ≤ u) (hv : u ≤ 2*v) :
    u^2/(4*t) ≤ x := by
  rw [div_le_iff₀ (by positivity : 0 < 4*t)]
  nlinarith

theorem plateauUpper (p d w : ℝ) (hw : w < 1) :
    ((p-w*d)/(1-w)/2)^2*(1-w) = (p-w*d)^2/(4*(1-w)) := by
  have h : 0 < 1-w := by linarith
  field_simp
  norm_num

theorem highAdjustment (p d : ℝ) (hp : 0 ≤ p) (hd : p < d) :
    0 ≤ p/d ∧ p/d ≤ 1 ∧ d*(p/d) = p := by
  have h := hp.trans_lt hd
  refine ⟨div_nonneg hp h.le, (div_le_one h).mpr hd.le, ?_⟩
  field_simp

theorem lowAdjustment (p d q : ℝ) (hd : d < p) (hq : p ≤ q) :
    let t := (p-d)/(q-d)
    0 ≤ t ∧ t ≤ 1 ∧ d+(q-d)*t=p := by
  have h : 0 < q-d := by linarith
  refine ⟨div_nonneg (by linarith) h.le, (div_le_one h).mpr (by linarith), ?_⟩
  field_simp
  ring

theorem lossToIndicator (x h : ℝ)
    (hl : x^2 ≤ h) (hh : h ≤ x) : 0 ≤ h-x^2 ∧ h-x^2 ≤ x*(1-x) := by
  constructor <;> nlinarith

theorem envelopeLoss (x h : ℝ) (hu : x ≤ 1)
    (hb : h ≤ x) :
    h*(1-h) ≤ x*(1-x)+(x-h) := by
  nlinarith [mul_nonneg (show 0 ≤ 2-x-h by linarith) (sub_nonneg.mpr hb)]

end Plateau

section Interpolation

theorem planClock (a c w : ℝ) (h : 0 < a) (hu : a ≤ c/8)
    (hw : w ≤ c/4) : 0 < c/2-w ∧ a ≤ (c/2-w)/2 := by
  constructor <;> linarith

theorem staggeredTime (c j k d : ℝ) :
    (c/2+j*d)+(c/2-k*d)=c+(j-k)*d := by ring

theorem shiftSpacing (c j d : ℝ) : (c/2+j*d)+(c/2-j*d)=c := by ring

theorem positiveWindow (x t w d : ℝ) (hx : 0 ≤ x) (hd : 0 < d)
    (hw : w=d*x) : t ≤ t+d*x ∧ t+d*x ≤ t+w := by
  constructor
  · exact le_add_of_nonneg_right (mul_nonneg hd.le hx)
  · linarith

theorem expRemainder (u : ℝ) : 1-Real.exp (-u) ≤ u := by
  linarith [Real.add_one_le_exp (-u)]

theorem termEstimate (a j k : ℝ) (ha : 0 ≤ a) (hj : 0 < j) (h : j ≤ k) :
    1+a/k ≤ 1+a/j := by
  have hk := hj.trans_le h
  rw [add_le_add_iff_left]
  exact (div_le_div_iff₀ hk hj).mpr (mul_le_mul_of_nonneg_left h ha)

theorem smallMultiplier (e s a w j x : ℝ) (he : 0 < e) (hs : a < s)
    (hw : 0 < w) (hj : 0 < j) (h : x ≤ j/(4*e*(s-a+w))) :
    e*(1+(s-a)/w)*(w/j)*x ≤ 1/4 := by
  have hu : 0 < s-a+w := by linarith
  rw [le_div_iff₀ (by positivity : 0 < 4*e*(s-a+w))] at h
  field_simp
  linarith

theorem bigMultiplier (a e s w j x : ℝ) (h : j/(4*e*(s-a+w)) ≤ x)
    (ha : 0 ≤ a) :
    Real.exp (-a*x) ≤ Real.exp (-(a/(4*e*(s-a+w)))*j) := by
  apply Real.exp_le_exp.mpr
  have h0 := mul_le_mul_of_nonneg_left h ha
  rw [← mul_div_assoc, mul_comm a j, mul_div_assoc] at h0
  linarith

theorem geometricTail (m : ℕ) :
    (1/4:ℝ)^(m+1)/(1-1/4) ≤ (1/4:ℝ)^m := by
  rw [pow_succ, div_le_iff₀ (by norm_num : (0:ℝ) < 1-1/4)]
  exact mul_le_mul_of_nonneg_left (by norm_num) (by positivity)

theorem normalizedAtOne (s : Finset ι) (u : ι → ℝ) (b : ℝ)
    (h : ∑ i ∈ s, u i = 1) :
    ∑ i ∈ s, u i*b = b := by rw [← sum_mul, h, one_mul]

theorem scalarSemigroup (a x y : ℝ) :
    Real.exp (-a*x)*Real.exp (-a*y)=Real.exp (-a*(x+y)) := by
  rw [← Real.exp_add]
  ring_nf

theorem twoColumns (s : Finset ι) (t : Finset κ) (u x : ι → ℝ) (v y : κ → ℝ) :
    (∑ i ∈ s, u i*x i)*(∑ j ∈ t, v j*y j) =
       ∑ i ∈ s, ∑ j ∈ t, u i*v j*(x i*y j) := by
  rw [sum_mul]
  apply sum_congr rfl
  intro i _
  rw [mul_sum]
  exact sum_congr rfl fun j _ => by ring

theorem signedBound (s : Finset ι) (x u : ι → ℝ)
    (h : ∀ i ∈ s, |x i| ≤ 1) :
    |∑ i ∈ s, u i*x i| ≤ ∑ i ∈ s, |u i| := by
  apply (abs_sum_le_sum_abs _ _).trans
  apply sum_le_sum
  intro i hi
  rw [abs_mul]
  exact mul_le_of_le_one_right (abs_nonneg _) (h i hi)

theorem twoErrors (a b c d e : ℝ) (ha : |a-c| ≤ e)
    (hb : |b-d| ≤ e) (hc : |c| ≤ 1) (hd : |b| ≤ 1) :
    |a*b-c*d| ≤ 2*e := by
  calc
    _ = |(a-c)*b+c*(b-d)| := by ring_nf
    _ ≤ |(a-c)*b|+|c*(b-d)| := abs_add_le _ _
    _ ≤ e+e := by
      rw [abs_mul, abs_mul]
      exact add_le_add ((mul_le_of_le_one_right (abs_nonneg _) hd).trans ha)
        ((mul_le_of_le_one_left (abs_nonneg _) hc).trans hb)
    _ = _ := by ring

theorem passFan (a b c t : ℝ) (h : 2*t ≤ a) (hu : 0 ≤ t)
    (h1 : |b-a| ≤ t/4) (h2 : |c-b| ≤ t/4) :
    t ≤ c := by linarith [(abs_le.mp h1).1, (abs_le.mp h2).1]

theorem missFan (a b c t : ℝ) (h : t ≤ c)
    (h1 : |b-a| ≤ t/4) (h2 : |c-b| ≤ t/4) :
    t/2 ≤ a := by linarith [(abs_le.mp h1).2, (abs_le.mp h2).2]

theorem fanMarkov (t x : ℝ) : (2*x)/(t/4)=8*x/t := by
  simp only [div_eq_mul_inv, mul_inv_rev]
  ring

theorem fanSquare (n t w u : ℝ) :
    n*(t/4)^2/(2*(w*u)^2)=n*t^2/(32*w^2*u^2) := by
  simp only [div_eq_mul_inv, mul_inv_rev, mul_pow]
  ring

theorem fanExponent (v t r : ℝ) (h : r+4*t ≤ v) : t-v ≤ -(r+3*t) := by linarith

theorem projectionCost (s a : ℝ) (ha : 0 < a) (h : 2*a ≤ s) :
    4*a/(s-a) ≤ 8*a/s := by
  have hs : 0 < s := by linarith
  rw [div_le_div_iff₀ (by linarith) hs]
  nlinarith

theorem logProjectionCost (s a : ℝ) (ha : 0 < a) (h : 2*a ≤ s) :
    Real.log ((s+3*a)/(s-a)) ≤ 8*a/s := by
  have h1 : 0 < s-a := by linarith
  have h2 : 0 < s+3*a := by linarith
  apply (Real.log_le_sub_one_of_pos (div_pos h2 h1)).trans
  have hx : (s+3*a)/(s-a)-1 = 4*a/(s-a) := by field_simp; ring
  rw [hx]
  exact projectionCost s a ha h

theorem singlePole (s a : ℝ) (ha : 0 < a) (h : 2*a ≤ s) :
    1/(4*a)-(1/(s+3*a))^2/(1/(2*s+2*a)) =
         (1/(4*a))*((s-a)/(s+3*a))^2 := by
  have h1 : 0 < s+3*a := by linarith
  rw [one_div (2*s+2*a), div_inv_eq_mul, div_pow, div_pow]
  rw [div_mul_eq_mul_div, mul_div_assoc', sub_eq_iff_eq_add, ← add_div,
    eq_div_iff (pow_ne_zero _ h1.ne')]
  field_simp
  ring

theorem coefficientLower (d e r b : ℝ) (hb : 0 < b) (h : d ≤ e+b*r) :
    (d-e)/b ≤ r := by
  rw [div_le_iff₀ hb]
  nlinarith

end Interpolation


section Torus

theorem subspaceHit (r : ℝ) (h : 1 < r) :
    (r-1)/(r^2-1) < 1/r := by
  have h2 : 0 < r^2-1 := by nlinarith
  rw [div_lt_div_iff₀ h2 (by linarith)]
  nlinarith

theorem ballEstimate (r : ℝ) (h : 8 < r) :
    5*(r/8+1/2) < r := by linarith

theorem frameEdge (x y : ℝ) :
    (x+y)^2-(x-y)^2=4*x*y := by ring

theorem diagonalLight (n t c : ℝ) (hn : 0 < n) (ht : 0 < t) :
    c*n^2/(n*(n/(2*t)))=2*t*c := by
  field_simp

theorem torusHeat (b c d : ℝ) (hb : 0 < b) :
    4*b^2*(2*c/(16*b))*(d/64) = b*c*d/128 := by
  field_simp
  ring

theorem shellDamping (r h j : ℝ) (h1 : 0 ≤ h) (h2 : 1 ≤ j)
    (h3 : 2*h ≤ r) : j^2*h-r*j^2 ≤ -r*j/2 := by
  nlinarith only [mul_le_mul_of_nonneg_right h3 (sq_nonneg j),
    mul_le_mul_of_nonneg_left (show j ≤ j^2 by nlinarith)
      (show 0 ≤ r by linarith)]

theorem flatKL (s : Finset ι) (p f : ι → ℝ) (e : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hf : ∀ i ∈ s, 0 < f i)
    (hb : ∀ i ∈ s, |f i-1| ≤ e)
    (hn : ∑ i ∈ s, p i=1) (h : ∑ i ∈ s, p i*f i=1) :
    (∑ i ∈ s, p i*(f i*Real.log (f i))) ≤ e^2 := by
  calc
    _ ≤ ∑ i ∈ s, p i*(e^2+(f i-1)) := by
      apply sum_le_sum
      intro i hi
      apply mul_le_mul_of_nonneg_left _ (hp i hi)
      have h1 : (f i-1)^2 ≤ e^2 := by
        rw [← sq_abs]
        exact pow_le_pow_left₀ (abs_nonneg _) (hb i hi) _
      nlinarith only [entropyUpper _ (hf i hi), h1]
    _ = _ := by
      simp only [mul_add, mul_sub, mul_one, sum_add_distrib, sum_sub_distrib,
        ← sum_mul, h, hn]
      ring

theorem sampleFloor (d n u : ℝ) (h1 : 0 < u) (h : d ≤ n*(2*u)^2) :
    d/(4*u^2) ≤ n := by
  rw [div_le_iff₀ (by positivity)]
  nlinarith

end Torus

section Thermal

theorem traceBudget (s t : Finset ι) (p w : ι → ℝ) (b : ℝ)
    (hb : 0 ≤ b) (hs : ∀ i ∈ s, b ≤ p i) (ht : ∀ i ∈ t, p i ≤ b)
    (hw : ∀ i ∈ s, w i ≤ 1) (hv : ∀ i ∈ t, 0 ≤ w i)
    (hk : (∑ i ∈ s, w i)+(∑ i ∈ t, w i) ≤ (s.card : ℝ)) :
    (∑ i ∈ s, p i*w i)+(∑ i ∈ t, p i*w i) ≤ ∑ i ∈ s, p i := by
  have h1 : (∑ i ∈ t, p i*w i) ≤ b*(∑ i ∈ t, w i) := by
    rw [mul_sum]
    exact sum_le_sum fun i hi => mul_le_mul_of_nonneg_right (ht i hi) (hv i hi)
  have h2 : b*(∑ i ∈ t, w i) ≤ b*(∑ i ∈ s, (1-w i)) := by
    apply mul_le_mul_of_nonneg_left _ hb
    simp only [sum_sub_distrib, sum_const, nsmul_eq_mul, mul_one]
    linarith
  have h3 : b*(∑ i ∈ s, (1-w i)) ≤
      (∑ i ∈ s, p i)-(∑ i ∈ s, p i*w i) := by
    rw [mul_sum, ← sum_sub_distrib]
    exact sum_le_sum fun i hi => by
      nlinarith only [mul_le_mul_of_nonneg_right (hs i hi) (sub_nonneg.mpr (hw i hi))]
  linarith only [h1, h2, h3]

theorem projectedLoss (a b z : ℝ) (ha : 0 ≤ a) (hb : b ≤ 1)
    (h : z^2 ≤ a*b) : z^2 ≤ a := h.trans (mul_le_of_le_one_right ha hb)

theorem captureGain (h a : ℝ) (hh : 0 ≤ h) (ha : 0 < a) (hu : a ≤ 1) :
    h ≤ h/a := by
  rw [le_div_iff₀ ha]
  exact mul_le_of_le_one_right hh hu

theorem traceSum (n : ℕ) (loss gain : ℕ → ℝ) (B : ℝ)
    (h0 : loss 0 = 0) (hb : loss (n+1) ≤ B)
    (hi : ∀ j ≤ n, gain j ≤ loss (j+1)-loss j)
    (hm : ∀ j ≤ n, gain n ≤ gain j) :
    gain n ≤ B/(n+1) := by
  rw [le_div_iff₀ (by positivity : (0:ℝ) < n+1)]
  have h1 := sum_le_sum (s := range (n+1)) (f := fun _ => gain n)
    (g := fun j => loss (j+1)-loss j) (fun j hj =>
      (hm j (Nat.le_of_lt_succ (mem_range.mp hj))).trans
         (hi j (Nat.le_of_lt_succ (mem_range.mp hj))))
  rw [sum_range_sub, h0, sub_zero, sum_const, card_range, nsmul_eq_mul] at h1
  push_cast at h1
  rw [mul_comm]
  exact h1.trans hb

theorem productSignBound (h a r : ℝ)
    (hl : |r|/2 ≤ |h|) (hu : |h| ≤ |r|) :
    (a*r)^2/4 ≤ a^2*h^2 ∧ a^2*h^2 ≤ (a*r)^2 := by
  have hlo := pow_le_pow_left₀ (by positivity) hl 2
  have hhi := pow_le_pow_left₀ (abs_nonneg _) hu 2
  rw [div_pow, sq_abs, sq_abs] at hlo
  rw [sq_abs, sq_abs] at hhi
  rw [mul_pow]
  constructor
  · rw [mul_div_assoc]
    exact mul_le_mul_of_nonneg_left (by norm_num at hlo; exact hlo) (sq_nonneg _)
  · exact mul_le_mul_of_nonneg_left hhi (sq_nonneg _)

theorem projectedLower (x y h : ℝ) (hl : y^2/4 ≤ h) :
    x^2/8-(x-y)^2/4 ≤ h := by nlinarith only [hl, sq_nonneg (x-2*y)]

theorem projectedShort (s a m n u v : ℝ) (h1 : s/8-a/4 ≤ m)
    (h2 : u ≤ n) (h3 : v ≤ n) :
    s/16-a/8-n ≤ (m-u-v)/2 := by linarith

theorem projectedSquare (h x : ℝ) (hh : 0 ≤ h) (hx : h/16 ≤ x) :
    h^2/256 ≤ x^2 := by nlinarith

theorem entropyCap (s : Finset ι) (p v : ι → ℝ) (a e : ℝ)
    (ha : 0 < a) (hp : ∀ i ∈ s, 0 ≤ p i) (hm : ∑ i ∈ s, p i = 1)
    (he : ∑ i ∈ s, p i*Real.exp (-a*v i)=Real.exp (-a*e)) :
    e ≤ ∑ i ∈ s, p i*v i := by
  have h : ∑ i ∈ s, p i*(-a*v i) = -a*(∑ i ∈ s, p i*v i) := by
    rw [mul_sum]
    exact sum_congr rfl fun i _ => by ring
  have hl := Real.exp_le_exp.mp ((expAverage s p (fun i => -a*v i)
    _ hp hm h).trans_eq he)
  nlinarith

theorem heatCap (s : Finset ι) (p v : ι → ℝ) (l r : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hm : ∑ i ∈ s, p i=1)
    (he : ∑ i ∈ s, p i*Real.exp ((v i-l)/2) = Real.exp r) :
    (∑ i ∈ s, p i*v i) ≤ l+2*r := by
  have h : ∑ i ∈ s, p i*((v i-l)/2) = ((∑ i ∈ s, p i*v i)-l)/2 := by
    simp only [← mul_div_assoc, mul_sub, ← quotientSum, sum_sub_distrib, ← sum_mul, hm]
    ring
  have hl := Real.exp_le_exp.mp ((expAverage s p (fun i => (v i-l)/2)
    _ hp hm h).trans_eq he)
  linarith

theorem headEntropy (s : Finset ι) (p : ι → ℝ) (u a e : ℝ)
    (hp : ∀ i ∈ s, 0 < p i) (hm : ∑ i ∈ s, p i = u)
    (hu : 0 < u) (ha : 0 < a)
    (he : ∑ i ∈ s, p i * Real.exp (a*Real.log (p i)) ≤ Real.exp (-a*e)) :
    Real.log u ≤ a/(1+a)*(Real.log s.card-e) := by
  let q i := p i/u
  have hq : ∀ i ∈ s, 0 ≤ q i := fun i hi => div_nonneg (hp i hi).le hu.le
  have hn : ∑ i ∈ s, q i = 1 := by
    simp only [q, ← quotientSum, hm, div_self hu.ne']
  have hk : ∑ i ∈ s, q i*(u/p i) = s.card := by
    calc
      _ = ∑ _ ∈ s, (1 : ℝ) := by
        apply sum_congr rfl
        intro i hi
        have h := hp i hi
        simp only [q]
        field_simp
      _ = _ := by simp
  have hl := logAverage s q (fun i => u/p i) _ hq hn
    (fun i hi => div_pos hu (hp i hi)) hk
  have hx : (∑ i ∈ s, q i*Real.log (u/p i)) =
      Real.log u - (∑ i ∈ s, q i*Real.log (p i)) := by
    conv_rhs => lhs; rw [← one_mul (Real.log u), ← hn, sum_mul]
    rw [← sum_sub_distrib]
    apply sum_congr rfl
    intro i hi
    rw [Real.log_div hu.ne' (hp i hi).ne', mul_sub]
  rw [hx] at hl
  have hy : ∑ i ∈ s, q i*(a*Real.log (p i)) =
      a*(∑ i ∈ s, q i*Real.log (p i)) := by
    rw [mul_sum]
    exact sum_congr rfl fun i _ => by ring
  have hv := expAverage s q (fun i => a*Real.log (p i)) _ hq hn hy
  have hw : (∑ i ∈ s, q i*Real.exp (a*Real.log (p i))) ≤
      Real.exp (-a*e-Real.log u) := by
    rw [Real.exp_sub, Real.exp_log hu]
    simp only [q, div_mul_eq_mul_div, ← quotientSum]
    exact div_le_div_of_nonneg_right he hu.le
  have hr := Real.exp_le_exp.mp (hv.trans hw)
  rw [div_mul_eq_mul_div, le_div_iff₀ (by positivity : 0 < 1+a)]
  nlinarith only [hr, mul_le_mul_of_nonneg_left hl ha.le]

theorem entropyLoss (t a y j e : ℝ) (ha : 0 < a)
    (h : y ≤ a/(1+a)*(j-t)) (hu : j ≤ t-e) : y ≤ -(a/(1+a))*e := by
  have h1 := mul_le_mul_of_nonneg_left (show j-t ≤ -e by linarith)
    (show 0 ≤ a/(1+a) by positivity)
  rw [mul_neg] at h1
  rw [neg_mul]
  exact h.trans h1

theorem projectedPrice (u r : ℝ) (h : r ≤ u/8) :
    (41:ℝ)*u/200+2*r ≤ 91*u/200 := by linarith

theorem projectRate (e u : ℝ) (hu : u ≤ e) : (e+u/2)-3*e ≤ -3*e/2 := by linarith

theorem projectedRead (h x e v : ℝ) (h1 : x^2/8-e/4 ≤ h)
    (h2 : v ≤ x^2) (h3 : e ≤ v/4) : 2*(v/32) ≤ h := by linarith

theorem traceSlope (a l k d : ℝ) (ha : 0 < a) (h : k ≤ l/(1+a)+d) :
    (2+a)*l/(1+a)-d/a ≤ ((1+a)*l-k)/a := by
  have hu : 0 < 1+a := by positivity
  field_simp at h ⊢
  nlinarith only [h]

theorem slopeGap (a l : ℝ) (ha : 0 < a) :
    2*l-(2+a)*l/(1+a)=a*l/(1+a) := by
  have hu : 0 < 1+a := by positivity
  field_simp
  ring

end Thermal


section Recursive

theorem flippedBitMean (b : ℝ) : 2*((2+b)/4)-2*(1-(2+b)/4)=b := by ring

theorem firstHitMass (g : ℝ) (n : ℕ) :
    g*(∑ j ∈ range n, (1-g)^j)=1-(1-g)^n := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [sum_range_succ, mul_add, ih, pow_succ]
    ring

theorem firstHitCap (g h : ℝ) (n : ℕ) (hg : 0 ≤ g)
    (hu : g ≤ 1) (hv : h ≤ 1) :
    h*(∑ j ∈ range n, (1-g)^j) ≤ (n : ℝ) := by
  calc
    _ ≤ ∑ j ∈ range n, (1-g)^j := by
      apply mul_le_of_le_one_left _ hv
      exact sum_nonneg fun j _ => pow_nonneg (sub_nonneg.mpr hu) j
    _ ≤ ∑ _ ∈ range n, (1 : ℝ) := by
      apply sum_le_sum
      intro j _
      exact pow_le_one₀ (sub_nonneg.mpr hu) (by linarith)
    _ = _ := by simp

theorem firstHitGain (g : ℝ) (n : ℕ) (hg : g ≤ 1)
    (hn : 1 ≤ n*g) : 1/2 ≤ 1-(1-g)^n := by
  have h1 : 1-g ≤ Real.exp (-g) := by linarith [Real.add_one_le_exp (-g)]
  have h2 := pow_le_pow_left₀ (sub_nonneg.mpr hg) h1 n
  rw [← Real.exp_nat_mul, mul_neg, Real.exp_neg] at h2
  have h3 : 2 ≤ Real.exp (n*g) := by linarith [Real.add_one_le_exp (n*g)]
  have h4 : (Real.exp (n*g))⁻¹ ≤ 1/2 := by
    rw [← one_div]
    exact one_div_le_one_div_of_le (by norm_num) h3
  linarith only [h2, h4]

theorem acceptedEnough (q M g : ℝ) (hM : 0 ≤ M)
    (hg : q/2 ≤ g) (hq : 2 ≤ M*q) : 1 ≤ M*g := by
  nlinarith only [hq, mul_le_mul_of_nonneg_left hg hM]

theorem rejectPrice (M e t : ℝ) (hM : 0 < M)
    (he : e ≤ t/(2*M)) : 2*M*e ≤ t := by
  rw [le_div_iff₀ (by positivity : 0 < 2*M)] at he
  linarith

theorem recursiveCross (mu u t : ℝ)
    (hu : u ≤ t/2) (hm : mu ≤ 3*t+2*u) : mu ≤ 4*t := by linarith

theorem sumSquareUpdate (s : Finset ι) (p a b : ι → ℝ) (r : ℝ) :
    (∑ i ∈ s, p i*(r*a i+b i)^2) = r^2*(∑ i ∈ s, p i*a i^2)
      +2*r*(∑ i ∈ s, p i*a i*b i)+(∑ i ∈ s, p i*b i^2) := by
  rw [mul_sum, mul_sum, ← sum_add_distrib, ← sum_add_distrib]
  exact sum_congr rfl fun i _ => by ring

theorem updateBound (s : Finset ι) (p a b : ι → ℝ) (r t : ℝ)
    (hr : 0 ≤ r) (hm : (∑ i ∈ s, p i*a i*b i) ≤ 4*t)
    (hn : (∑ i ∈ s, p i*b i^2) ≤ 1) :
    (∑ i ∈ s, p i*(r*a i+b i)^2) ≤
    r^2*(∑ i ∈ s, p i*a i^2)+8*r*t+1 := by
  rw [sumSquareUpdate]
  nlinarith only [hn, mul_le_mul_of_nonneg_left hm hr]

theorem updateIterate (z : ℕ → ℝ) (t : ℝ) (n : ℕ) (h0 : z 0 = 0)
    (h : ∀ j : ℕ, z (j+1) ≤ z j+8*j*t+1) :
    z n ≤ 4*n*(n-1)*t+n := by
  induction n with
  | zero => simp [h0]
  | succ n ih =>
    push_cast
    nlinarith only [ih, h n]

theorem outputPrice (v j t : ℝ) (hj : 0 < j) (ht : 1 ≤ t*j)
    (h : j^2*v ≤ 4*j*(j-1)*t+j) : v ≤ 5*t := by
  have h1 : j ≤ t*j^2 := by nlinarith only [mul_le_mul_of_nonneg_right ht hj.le]
  have h2 : j^2*v ≤ j^2*(5*t) := by nlinarith only [h, ht, h1]
  exact le_of_mul_le_mul_left h2 (sq_pos_of_pos hj)

theorem shrinkEnergy (p d v : ℝ) (hp : 0 < p) (hd : p ≤ d)
    (hv : 0 ≤ v) : (p/d)^2*v ≤ v := by
  have h := hp.trans_le hd
  exact mul_le_of_le_one_left hv
    (pow_le_one₀ (div_nonneg hp.le h.le) ((div_le_one h).mpr hd))

theorem averageTooLight (p d v t : ℝ) (hp : 0 < p)
    (hv : 0 ≤ v) (h : v ≤ 5*t)
    (h1 : p ≤ d → 5*t < (p/d)^2*v) : d < p := by
  by_contra! he
  exact (not_lt_of_ge ((shrinkEnergy p d v hp he hv).trans h)) (h1 he)

theorem averageFailure (s : Finset ι) (f d : ι → ℝ) (p : ℝ)
    (hs : 0 < (s.card : ℝ)) (h : ∀ i ∈ s, f i/2 ≤ d i)
    (hm : (∑ i ∈ s, d i)/s.card < p) :
    (∑ i ∈ s, f i)/s.card < 2*p := by
  have h1 := sum_le_sum h
  rw [← quotientSum] at h1
  rw [div_lt_iff₀ hs] at hm ⊢
  linarith

theorem thresholdSafety (p d : ℝ) (h : 0 < p*d) :
    5*(p*d/8) < p*d := by linarith

theorem recursionCall (A B C : ℝ) (h : 0 ≤ B)
    (hC : C ≤ A*(1+B)) : 1+C ≤ (1+A)*(1+B) := by nlinarith

end Recursive


section Posterior

theorem hashExponent (d a v : ℝ) (h : 8*a ≤ d*v^2) :
    -(d*v^2)/2 ≤ -4*a := by linarith

theorem hashPower : (41:ℝ)/1024+2/32 < 1/8 := by norm_num

theorem hashEnergy (a b c : ℝ) (h1 : a/16 ≤ 2*b)
    (h2 : b^2 ≤ c) (ha : 0 ≤ a) : a^2/1024 ≤ c := by
  nlinarith

theorem posteriorRow (s : Finset ι) (t : Finset κ)
    (p : ι → ℝ) (r h : κ → ℝ) (f : ι → κ → ℝ) :
    (∑ i ∈ s, p i*(∑ j ∈ t, r j*h j*f i j)) =
      ∑ j ∈ t, r j*h j*(∑ i ∈ s, p i*f i j) := by
  simp only [mul_sum]
  rw [sum_comm]
  apply sum_congr rfl
  intro j _
  exact sum_congr rfl fun i _ => by ring

theorem posteriorRowCap (s : Finset ι) (t : Finset κ)
    (p : ι → ℝ) (r h : κ → ℝ) (f : ι → κ → ℝ)
    (hr : ∀ j ∈ t, 0 ≤ r j) (hh : ∀ j ∈ t, 0 ≤ h j)
    (hu : ∀ j ∈ t, (∑ i ∈ s, p i*f i j) ≤ 1)
    (hm : (∑ j ∈ t, r j*h j) ≤ 1) :
    (∑ i ∈ s, p i*(∑ j ∈ t, r j*h j*f i j)) ≤ 1 := by
  rw [posteriorRow]
  apply le_trans _ hm
  exact sum_le_sum fun j hj =>
    mul_le_of_le_one_right (mul_nonneg (hr j hj) (hh j hj)) (hu j hj)

theorem posteriorEntry (t : Finset κ) (r h b : κ → ℝ) (M : ℝ)
    (hr : ∀ j ∈ t, 0 ≤ r j) (hb : ∀ j ∈ t, 0 ≤ b j)
    (hu : ∀ j ∈ t, h j ≤ M) (hm : (∑ j ∈ t, r j*b j) ≤ 1)
    (hM : 0 ≤ M) : (∑ j ∈ t, r j*h j*b j) ≤ M := by
  apply le_trans _ (mul_le_of_le_one_right hM hm)
  rw [mul_sum]
  apply sum_le_sum
  intro j hj
  rw [mul_right_comm]
  exact mul_le_mul_of_nonneg_left (hu j hj) (mul_nonneg (hr j hj) (hb j hj))
    |>.trans_eq (mul_comm _ _)

theorem posteriorMass (s : Finset ι) (t : Finset κ)
    (p : ι → ℝ) (r : κ → ℝ) (h : ι → κ → ℝ) :
    (∑ i ∈ s, p i*(∑ k ∈ s, p k*(∑ j ∈ t, r j*h i j*h k j))) =
      ∑ j ∈ t, r j*(∑ i ∈ s, p i*h i j)^2 := by
  simp_rw [posteriorRow s t p r _ h]
  simp only [mul_sum]
  rw [sum_comm]
  apply sum_congr rfl
  intro j _
  simp only [sq, sum_mul, mul_sum]
  rw [sum_comm]
  apply sum_congr rfl
  intro i _
  exact sum_congr rfl fun k _ => by ring

theorem posteriorMassLower (s : Finset ι) (t : Finset κ)
    (p : ι → ℝ) (r : κ → ℝ) (h : ι → κ → ℝ) (b : ℝ)
    (hr : ∀ j ∈ t, 0 ≤ r j) (hn : ∑ j ∈ t, r j = 1)
    (hb : ∑ j ∈ t, r j*(∑ i ∈ s, p i*h i j) = b) :
    b^2 ≤ (∑ i ∈ s, p i*(∑ k ∈ s, p k*(∑ j ∈ t, r j*h i j*h k j))) := by
  rw [posteriorMass]
  exact rowMeanLower t r (fun j => ∑ i ∈ s, p i*h i j) b hb hn hr

theorem symmetricPairing (s : Finset ι) (w : ι → ι → ℝ)
    (g f : ι → ℝ) (h : ∀ i ∈ s, ∀ j ∈ s, w i j = w j i) :
    (∑ i ∈ s, ∑ j ∈ s, w i j*(g i-g j)*f i/2) =
      ∑ i ∈ s, ∑ j ∈ s, w i j*(g i-g j)*(f i-f j)/4 := by
  have hswap : (∑ i ∈ s, ∑ j ∈ s, w i j*(g i-g j)*f i/2) =
      ∑ i ∈ s, ∑ j ∈ s, w i j*(g j-g i)*f j/2 := by
    rw [sum_comm]
    apply sum_congr rfl
    intro i hi
    exact sum_congr rfl fun j hj => by rw [h j hj i hi]
  rw [← add_halves (∑ i ∈ s, ∑ j ∈ s, w i j*(g i-g j)*f i/2)]
  conv_lhs => rhs; rw [hswap]
  simp only [quotientSum, ← sum_add_distrib]
  apply sum_congr rfl
  intro i _
  exact sum_congr rfl fun j _ => by ring

theorem commonPrediction (x y r : ℝ) :
    |x-y| ≤ |x-r|+|y-r| := by
  rw [← abs_neg (y-r), neg_sub]
  simpa only [sub_add_sub_cancel] using (abs_add_le (x-r) (r-y))

theorem posteriorRisk (u v e t : ℝ) (hu : 0 ≤ u)
    (h1 : u ≤ (v+t)/2) (h2 : v^2 ≤ e) (h3 : t^2 ≤ e) :
    u^2 ≤ e := by
  nlinarith only [hu, h1, h2, h3, sq_nonneg (v-t)]

theorem sharedSquaredError (s : Finset ι) (p f : ι → ℝ) (m e : ℝ)
    (hn : ∑ i ∈ s, p i = 1) (hm : ∑ i ∈ s, p i*f i=m) :
    (∑ i ∈ s, p i*(f i-e)^2) =
      (∑ i ∈ s, p i*(f i-m)^2)+(m-e)^2 := by
  have h : ∑ i ∈ s, p i*(f i-e)^2 =
      ∑ i ∈ s, (p i*(f i-m)^2+2*(m-e)*(p i*f i-m*p i)+p i*(m-e)^2) :=
    sum_congr rfl fun i _ => by ring
  rw [h, sum_add_distrib, sum_add_distrib, ← mul_sum, sum_sub_distrib,
    ← mul_sum, ← sum_mul, hm, hn]
  ring

theorem repeatedPrediction (s : Finset ι) (t : Finset κ)
    (f : ι → κ → ℝ) (p : ι → ℝ) (a : ℝ)
    (h : ∀ j ∈ t, ∀ k ∈ t, j ≠ k →
      (∑ i ∈ s, p i*(f i j*f i k)) = 0)
    (he : ∀ j ∈ t, (∑ i ∈ s, p i*(f i j)^2) ≤ a) :
    (∑ i ∈ s, p i*(∑ j ∈ t, f i j)^2) ≤ t.card*a := by
  have h0 : (∑ i ∈ s, p i*(∑ j ∈ t, f i j)^2) =
       ∑ j ∈ t, ∑ k ∈ t, ∑ i ∈ s, p i*(f i j*f i k) := by
    simp only [sq, sum_mul, mul_sum]
    rw [sum_comm]
    apply sum_congr rfl
    intro j _
    rw [sum_comm]
    apply sum_congr rfl
    intro k _
    exact sum_congr rfl fun i _ => by ring
  rw [h0]
  calc
    _ ≤ ∑ _ ∈ t, a := by
      apply sum_le_sum
      intro j hj
      rw [sum_eq_single_of_mem j hj (fun k hk he' => h j hj k hk he'.symm)]
      simpa only [sq] using he j hj
    _ = _ := by rw [sum_const, nsmul_eq_mul]

theorem firstCountTail (k : ℝ) (hk : 0 ≤ k)
    (h : Real.log 2 ≤ 3/4) :
    k*Real.log 2-k ≤ -k/4 := by
  nlinarith only [mul_le_mul_of_nonneg_left h hk]

theorem sortedDensity (x y p d b a : ℝ)
    (hp : 0 < p) (hy : 0 < y) (hd : 0 < d) (ha : 0 < a)
    (hb : 1/2 ≤ b) (hx : 0 ≤ x) (h : d ≤ a*y) :
    x/(p*y)/(2*a) ≤ b*x/(p*d) := by
  rw [div_le_iff₀ (by positivity : (0:ℝ) < 2*a), div_mul_eq_mul_div,
    div_le_div_iff₀ (by positivity) (by positivity)]
  have h1 := mul_le_mul_of_nonneg_left h (mul_nonneg hp.le hx)
  have h2 := mul_le_mul_of_nonneg_right hb (by positivity : 0 ≤ p*x*a*y)
  nlinarith only [h1, h2]

theorem sortedRareLabels (s : Finset ι) (p : ι → ℝ) (b k : ℝ)
    (hb : 0 ≤ b) (hk : 0 < k) (hs : (s.card : ℝ) ≤ k)
    (h : ∀ i ∈ s, p i ≤ b/k) : (∑ i ∈ s, p i) ≤ b := by
  apply (sum_le_sum h).trans
  rw [sum_const, nsmul_eq_mul]
  exact (mul_le_mul_of_nonneg_right hs (div_nonneg hb hk.le)).trans_eq
    (mul_div_cancel₀ _ hk.ne')

theorem maskLimit (x h y v : ℝ) (hx : 0 ≤ x)
    (hg : (x+h)/2 ≤ v) (hh : y/2 ≤ h) :
    (x+y)/2 ≤ 2*v := by linarith

theorem unclippedMean (x p : ℝ) (hp : 0 < p) : p*(x/p)+(1-p)*0=x := by
  field_simp
  ring

theorem unclippedRisk (x p : ℝ) (hp : 0 < p) (h : x^2 ≤ 2*p) :
    p*(x/p)^2 ≤ 2 := by
  rw [div_pow, ← mul_div_assoc, div_le_iff₀ (by positivity)]
  nlinarith only [mul_le_mul_of_nonneg_left h hp.le]

theorem branchBitGap (q d : ℝ) : (1/2+q/8)-(1/2+d/8)=(q-d)/8 := by ring

theorem branchAlternative (x y u t : ℝ) (hx : 0 ≤ x)
    (h : x ≤ y) (ht : t ≤ x^2/2) (hu : y^2 ≤ u+t) : x^2/2 ≤ u := by
  nlinarith

theorem eraseUpper (e v m : ℝ) (h0 : 0 ≤ e) (he : e ≤ 1) (hv : 0 < v)
    (hm : v ≤ e*m) : v ≤ m := by
  have h : 0 < m := by
    by_contra! h'
    linarith [mul_nonpos_of_nonneg_of_nonpos h0 h']
  exact hm.trans (mul_le_of_le_one_left h.le he)

end Posterior


section Dictionary

theorem signedSecondMoment (a b v d r : ℝ)
    (hr : 1 ≤ r) (hd : 0 ≤ d) (hu : a ≤ d) (he : b ≤ v*d) :
    (1-1/r)*a+b/r ≤ (1+v/r)*d := by
  have h : 0 < r := by linarith
  field_simp
  nlinarith only [he, hd, mul_le_mul_of_nonneg_left hu (sub_nonneg.mpr hr)]

theorem conditionalFloor (p t h : ℝ) (ht : 0 < t)
    (hm : 4*t*(1-p) ≤ h) (h2 : h < 2*t) : 1/2 < p := by
  by_contra! h'
  nlinarith

theorem gramThreshold (x e t h : ℝ) (hx : 64*t ≤ x^2)
    (he : e ≤ 16*t) (hl : x^2/8-e/4 ≤ h) : 4*t ≤ h := by linarith

theorem gramPosteriorLoss (e t : ℝ) (ht : t ≤ e) : (e+t)-3*e ≤ -e := by linarith

theorem smallShiftPrice : (125:ℝ)/1024 < 1/6 := by norm_num

theorem smallShiftClock : 2*(1:ℝ)/2^36 ≤ 1/(8192^2*512) := by norm_num

theorem interpolateSums (a b c d : ℝ) (hb : 0 ≤ b)
    (h0 : 0 ≤ d) (h1 : b^2 ≤ a*c) (h2 : c^2 ≤ b*d) :
    b^3 ≤ d*a^2 := by
  rcases eq_or_lt_of_le hb with h|h
  · rw [← h]
    simpa using mul_nonneg h0 (sq_nonneg a)
  have h3 := pow_le_pow_left₀ (sq_nonneg b) h1 2
  have h4 := mul_le_mul_of_nonneg_left h2 (sq_nonneg a)
  apply le_of_mul_le_mul_left _ h
  nlinarith only [h3, h4]

theorem dictionaryHolder (s : Finset ι) (x : ι → ℝ)
    (hx : ∀ i ∈ s, 0 ≤ x i) :
    (∑ i ∈ s, x i^2)^3 ≤ (∑ i ∈ s, x i^4)*(∑ i ∈ s, x i)^2 := by
  have h1 := sum_mul_sq_le_sq_mul_sq s
    (fun i => Real.sqrt (x i)) (fun i => Real.sqrt (x i)*x i)
  have h2 := sum_mul_sq_le_sq_mul_sq s x (fun i => x i^2)
  have ha : (∑ i ∈ s, Real.sqrt (x i)*(Real.sqrt (x i)*x i)) =
      ∑ i ∈ s, x i^2 := by
    apply sum_congr rfl
    intro i hi
    rw [← mul_assoc, ← sq, Real.sq_sqrt (hx i hi), sq]
  have hb : (∑ i ∈ s, (Real.sqrt (x i))^2) = ∑ i ∈ s, x i :=
    sum_congr rfl fun i hi => Real.sq_sqrt (hx i hi)
  have hc : (∑ i ∈ s, (Real.sqrt (x i)*x i)^2) = ∑ i ∈ s, x i*x i^2 :=
    sum_congr rfl fun i hi => by rw [mul_pow, Real.sq_sqrt (hx i hi)]
  have hd : (∑ i ∈ s, (x i^2)^2) = ∑ i ∈ s, x i^4 :=
    sum_congr rfl fun i _ => by ring
  rw [ha,hb,hc] at h1
  rw [hd] at h2
  exact interpolateSums _ _ _ _
    (sum_nonneg fun i _ => sq_nonneg _) (sum_nonneg fun i _ => by positivity) h1 h2

theorem finiteMenuBit (a x y : ℝ) (ha : 0 < a) (hu : a ≤ 1)
    (hx : 0 ≤ x) (hy : y ≤ x/(2*a)) :
    a^2*(y+y) ≤ x := by
  rw [le_div_iff₀ (by positivity : 0 < 2*a)] at hy
  nlinarith only [mul_le_mul_of_nonneg_left hy ha.le,
    mul_le_of_le_one_left hx hu]

theorem traceCancel (l r x : ℝ) (hl : 0 < l) (hr : 0 < r) :
    (l/r^2)*((x/r)/(l/r^2))^2=x^2/l := by
  field_simp

theorem finiteBudget (x y t : ℝ) (hx : 0 < x) (hy : x ≤ y)
    (ht : 0 < t) : x/(y*t^6) ≤ 1/t^6 := by
  have hp := hx.trans_le hy
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  nlinarith only [mul_le_mul_of_nonneg_right hy (by positivity : 0 ≤ t^6)]

theorem densityTVLower (p q b u e x : ℝ) (hx : 0 ≤ x)
    (hp : p ≤ b+e) (hq : q ≤ u+2*e) : p+x*q ≤ b+e+x*(u+2*e) :=
  add_le_add hp (mul_le_mul_of_nonneg_left hq hx)

theorem densityTVUpper (p q b e r z : ℝ) (hr : 0 ≤ r)
    (h : p ≤ b+r*q+e) (hh : q ≤ z+2*e) :
    p-r*z ≤ b+e+2*r*e := by nlinarith

end Dictionary

section HeatLimit

theorem commonShift (s x p a b : ℝ) :
    (a-(1-s)*x*p)-(1-s)*(b-x*p) = a-(1-s)*b := by ring

theorem flatSecant (s a b h : ℝ) :
    a-(1-s)*b-s*h=(a-h)-(1-s)*(b-h) := by ring

theorem symmetricExpense (x : ℝ) :
    0 ≤ (Real.exp x+Real.exp (-x))/2-1 := by
  linarith only [Real.add_one_le_exp x, Real.add_one_le_exp (-x)]

theorem thermalSandwich (s T y h b : ℝ) (hs : 0 < s) (hT : 0 < T)
    (hm : s*h ≤ T*y) (hu : y ≤ s*b) :
    h/T ≤ b := by
  rw [div_le_iff₀ hT]
  apply le_of_mul_le_mul_left _ hs
  nlinarith only [hm, mul_le_mul_of_nonneg_left hu hT.le]

theorem thermalLowerTail (s k L a : ℝ) (hs : 0 < s)
    (h1 : k ≤ L-a) (h2 : 0 < a) : s*k < s*L := by
  exact mul_lt_mul_of_pos_left (by linarith) hs

theorem fixedBoxThreshold (y l t : ℝ) (ht : 0 < t) :
    Real.exp (l-Real.log (2/t)-y)*(2/(Real.exp l*t)) = Real.exp (-y) := by
  rw [Real.exp_sub, Real.exp_sub, Real.exp_log (by positivity), Real.exp_neg]
  field_simp

theorem secantLeft (A B q x : ℝ) :
    -((B-q*(1+x))-(1+x)*(A-q))/x = ((1+x)*A-B)/x := by ring

theorem slopeOrder (d e x a : ℝ) (hx : 0 ≤ x) (h : d ≤ e)
    (hu : x*e ≤ -a) : 2*a ≤ a-x*e ∧ a-x*e ≤ a-x*d := by
  constructor <;> nlinarith

end HeatLimit

section Coupled

theorem jointReconstruction (s : Finset ι) (p : ι → ℝ)
    (g : ι → ℝ) (a b : ℝ) (hp : ∀ i ∈ s, 0 ≤ p i)
    (hn : ∑ i ∈ s, p i = 1) (hg : ∑ i ∈ s, p i*g i = b) :
    (a-b)^2 ≤ ∑ i ∈ s, p i*(a-g i)^2 := by
  refine rowMeanLower s p (fun i => a-g i) (a-b) ?_ hn hp
  simp only [mul_sub, sum_sub_distrib, ← sum_mul, hg, hn, one_mul]

theorem reconstructionError (v r d f : ℝ) (h : v ≤ 2*r+f)
    (he : f^2 ≤ v*d) (hv : 0 ≤ v) (hd : 0 ≤ d) :
    v ≤ 4*r+d := by
  have h1 : 2*f ≤ v+d := by
    by_contra! hf
    nlinarith only [sq_nonneg (v-d), he, hf, hd, hv]
  linarith

theorem localProjection (g x : ℝ) :
    g^2 ≤ 2*x^2+2*(x-g)^2 := by nlinarith only [sq_nonneg (g-2*x)]

theorem conditionalTruncation (p w u e r : ℝ)
    (hp : p*w ≤ 2*u+2*r) (hu : u ≤ e) :
    p*w ≤ 2*(e+r) := by linarith

theorem posteriorClamp (p w r b : ℝ) (hw : 0 < w)
    (hp : 0 ≤ p) (hb : p ≤ 1) (hr : w ≤ r) (h : p*r ≤ b) :
    p ≤ min 1 (b/w) := by
  exact le_min hb ((le_div_iff₀ hw).mpr
     ((mul_le_mul_of_nonneg_left hr hp).trans h))

def area (v w : ℝ) : ℝ := if w ≤ v then w else v*(1+Real.log (w/v))

theorem areaAbove (v u w : ℝ) (hv : 0 < v) (hu : v ≤ u) (hw : u ≤ w) :
    (w-u)*(v/w) ≤ v*(1+Real.log (w/v))-v*(1+Real.log (u/v)) := by
  have h1 := hv.trans_le hu
  have h2 := h1.trans_le hw
  have hl := Real.log_le_sub_one_of_pos (div_pos h1 h2)
  rw [Real.log_div h1.ne' h2.ne'] at hl
  rw [Real.log_div h2.ne' hv.ne', Real.log_div h1.ne' hv.ne']
  have hx : (w-u)*(v/w) = v*(1-u/w) := by field_simp
  rw [hx]
  nlinarith only [mul_le_mul_of_nonneg_left hl hv.le]

theorem areaIncrement (v u w : ℝ) (hv : 0 < v) (hw : u ≤ w) :
    (w-u)*min 1 (v/w) ≤ area v w-area v u := by
  by_cases h : w ≤ v
  · simp only [area, if_pos h, if_pos (hw.trans h)]
    exact mul_le_of_le_one_right (sub_nonneg.mpr hw) (min_le_left _ _)
  have h0 := lt_of_not_ge h
  have h1 := hv.trans h0
  rw [area, if_neg h, area, min_eq_right ((div_le_one h1).mpr h0.le)]
  by_cases h2 : u ≤ v
  · rw [if_pos h2]
    have hx := areaAbove v v w hv le_rfl h0.le
    rw [div_self hv.ne', Real.log_one] at hx
    have hy := mul_le_of_le_one_right (sub_nonneg.mpr h2) ((div_le_one h1).mpr h0.le)
    nlinarith only [hx, hy]
  · rw [if_neg h2]
    exact areaAbove v u w hv (lt_of_not_ge h2).le hw

theorem posteriorStaircase (n : ℕ) (v : ℝ) (w : ℕ → ℝ) (hv : 0 < v)
    (h : ∀ j < n, w (j+1) ≤ w j) :
    (∑ j ∈ range n, (w j-w (j+1))*min 1 (v/w j)) ≤
        area v (w 0)-area v (w n) := by
  have hg := sum_le_sum (s := range n)
    (f := fun j => (w j-w (j+1))*min 1 (v/w j))
    (g := fun j => area v (w j)-area v (w (j+1)))
    (fun j hj => areaIncrement v _ _ hv (h j (mem_range.mp hj)))
  have hs := sum_range_sub (fun j => area v (w j)) n
  simp only [sum_sub_distrib] at hg hs
  linarith only [hg, hs]

theorem lostArea (x y h g : ℝ) (hh : g ≤ h) :
    max 0 (x-y) ≤ max 0 (x-h)+max 0 (g-y)+min (h-g) (max 0 (x-y)) := by
  have a := le_max_right (0:ℝ) (x-h)
  have b := le_max_right (0:ℝ) (g-y)
  have c := le_max_left (0:ℝ) (x-h)
  have d := le_max_left (0:ℝ) (g-y)
  rcases le_total (h-g) (max 0 (x-y)) with h'|h'
  · rw [min_eq_left h']
    exact max_le (by linarith) (by linarith)
  · rw [min_eq_right h']
    linarith

theorem averageLoss (s : Finset ι) (p x y : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) :
    (∑ i ∈ s, p i*x i)-(∑ i ∈ s, p i*y i) ≤
       ∑ i ∈ s, p i*max 0 (x i-y i) := by
  rw [← sum_sub_distrib]
  apply sum_le_sum
  intro i hi
  rw [← mul_sub]
  exact mul_le_mul_of_nonneg_left (le_max_right _ _) (hp i hi)

theorem posteriorClock (c T d : ℝ)
    (ht : 0 < T) (hd : 0 < d) :
    c/(2*((1/(T*d))^2/2048)) = 1024*c*T^2*d^2 := by
  field_simp
  ring

theorem fullBudget (h t x : ℝ) (hh : 0 < h) (hx : 1 ≤ x)
    (h1 : 4*h ≤ t) : Real.exp (-(t*Real.log x)/(4*h)) ≤ 1/x := by
  have hx0 : 0 < x := by linarith
  rw [one_div, ← Real.exp_log hx0, ← Real.exp_neg, Real.log_exp]
  apply Real.exp_le_exp.mpr
  rw [div_le_iff₀ (by positivity : 0 < 4*h)]
  nlinarith only [mul_le_mul_of_nonneg_right h1 (Real.log_nonneg hx)]

end Coupled

#print axioms expLine
#print axioms expAverage
#print axioms logAverage
#print axioms subprobMass
#print axioms quotientSum
#print axioms weightedInverse
#print axioms costLog
#print axioms powerExtrapolation
#print axioms finiteCS
#print axioms signBound
#print axioms balancedCoin
#print axioms sameCoin
#print axioms fourPoint
#print axioms centerMean
#print axioms centerNorm
#print axioms conditionalSign
#print axioms shortPairBound
#print axioms centeredCap
#print axioms scalarCost
#print axioms longContrast
#print axioms nearestMass
#print axioms thermalCost
#print axioms thermalGap
#print axioms shiftThreshold
#print axioms rowSquare
#print axioms nearZero
#print axioms nearOne
#print axioms signLoss
#print axioms centeredCeiling
#print axioms entropyUpper
#print axioms symmetricEntropyUpper
#print axioms expBoundLog
#print axioms rankMass
#print axioms densityRestriction
#print axioms projectionSegment
#print axioms finiteQuad
#print axioms finiteFirstVariation
#print axioms approxProjection
#print axioms firstVariationMoment
#print axioms trimmedCell
#print axioms finiteTrim
#print axioms weightedStrict
#print axioms tvFromDifference
#print axioms tvTail
#print axioms tvKL
#print axioms tvIndicator
#print axioms conditionalCount
#print axioms bitDensity
#print axioms widthFour
#print axioms failurePrice
#print axioms scoreLoss
#print axioms packetLoss
#print axioms clockBound
#print axioms price23
#print axioms gap23
#print axioms coeff64
#print axioms profileShift
#print axioms uniformShift
#print axioms fixedClockPrice
#print axioms rankRate
#print axioms onOffMean
#print axioms onMass
#print axioms rowMeanLower
#print axioms plateauLower
#print axioms plateauUpper
#print axioms highAdjustment
#print axioms lowAdjustment
#print axioms lossToIndicator
#print axioms envelopeLoss
#print axioms planClock
#print axioms staggeredTime
#print axioms shiftSpacing
#print axioms positiveWindow
#print axioms expRemainder
#print axioms termEstimate
#print axioms smallMultiplier
#print axioms bigMultiplier
#print axioms geometricTail
#print axioms normalizedAtOne
#print axioms scalarSemigroup
#print axioms twoColumns
#print axioms signedBound
#print axioms twoErrors
#print axioms passFan
#print axioms missFan
#print axioms fanMarkov
#print axioms fanSquare
#print axioms fanExponent
#print axioms projectionCost
#print axioms logProjectionCost
#print axioms singlePole
#print axioms coefficientLower
#print axioms subspaceHit
#print axioms ballEstimate
#print axioms frameEdge
#print axioms diagonalLight
#print axioms torusHeat
#print axioms shellDamping
#print axioms flatKL
#print axioms sampleFloor
#print axioms traceBudget
#print axioms projectedLoss
#print axioms captureGain
#print axioms traceSum
#print axioms productSignBound
#print axioms projectedLower
#print axioms projectedShort
#print axioms projectedSquare
#print axioms entropyCap
#print axioms heatCap
#print axioms headEntropy
#print axioms entropyLoss
#print axioms projectedPrice
#print axioms projectRate
#print axioms projectedRead
#print axioms traceSlope
#print axioms slopeGap
#print axioms flippedBitMean
#print axioms firstHitMass
#print axioms firstHitCap
#print axioms firstHitGain
#print axioms acceptedEnough
#print axioms rejectPrice
#print axioms recursiveCross
#print axioms sumSquareUpdate
#print axioms updateBound
#print axioms updateIterate
#print axioms outputPrice
#print axioms shrinkEnergy
#print axioms averageTooLight
#print axioms averageFailure
#print axioms thresholdSafety
#print axioms recursionCall
#print axioms hashExponent
#print axioms hashPower
#print axioms hashEnergy
#print axioms posteriorRow
#print axioms posteriorRowCap
#print axioms posteriorEntry
#print axioms posteriorMass
#print axioms posteriorMassLower
#print axioms symmetricPairing
#print axioms commonPrediction
#print axioms posteriorRisk
#print axioms sharedSquaredError
#print axioms repeatedPrediction
#print axioms firstCountTail
#print axioms sortedDensity
#print axioms sortedRareLabels
#print axioms maskLimit
#print axioms unclippedMean
#print axioms unclippedRisk
#print axioms branchBitGap
#print axioms branchAlternative
#print axioms eraseUpper
#print axioms signedSecondMoment
#print axioms conditionalFloor
#print axioms gramThreshold
#print axioms gramPosteriorLoss
#print axioms smallShiftPrice
#print axioms smallShiftClock
#print axioms interpolateSums
#print axioms dictionaryHolder
#print axioms finiteMenuBit
#print axioms traceCancel
#print axioms finiteBudget
#print axioms densityTVLower
#print axioms densityTVUpper
#print axioms commonShift
#print axioms flatSecant
#print axioms symmetricExpense
#print axioms thermalSandwich
#print axioms thermalLowerTail
#print axioms fixedBoxThreshold
#print axioms secantLeft
#print axioms slopeOrder
#print axioms jointReconstruction
#print axioms reconstructionError
#print axioms localProjection
#print axioms conditionalTruncation
#print axioms posteriorClamp
#print axioms areaAbove
#print axioms areaIncrement
#print axioms posteriorStaircase
#print axioms lostArea
#print axioms averageLoss
#print axioms posteriorClock
#print axioms fullBudget

end Observer201
