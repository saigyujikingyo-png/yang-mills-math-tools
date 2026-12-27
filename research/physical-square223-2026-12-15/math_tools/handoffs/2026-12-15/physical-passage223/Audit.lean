import Mathlib.Analysis.MeanInequalities
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/- Finite parts of the ordinary-circle passage test. -/
noncomputable section
namespace Passage223
open Finset
variable {ι κ : Type*}

section Finite

theorem weightedSquare (s : Finset ι) (w f : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hs : ∑ i ∈ s, w i = 1) :
    (∑ i ∈ s, w i * f i)^2 ≤ ∑ i ∈ s, w i * (f i)^2 := by
  let a := ∑ i ∈ s, w i * f i
  have he : ∀ i, w i * (f i - a)^2 =
      w i * (f i)^2 - 2*a*(w i*f i) + a^2*w i := by
    intro i
    ring
  have h : 0 ≤ ∑ i ∈ s, w i * (f i - a)^2 :=
    sum_nonneg (fun i hi => mul_nonneg (hw i hi) (sq_nonneg _))
  simp_rw [he] at h
  rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, ← mul_sum, hs] at h
  change 0 ≤ _ - 2*a*a + a^2*1 at h
  change a^2 ≤ _
  linarith

theorem quadraticTest (a b c : ℝ) (ha : 0 ≤ a)
    (ht : ∀ x : ℝ, 2*x*b ≤ x^2*a+c) : b^2 ≤ a*c := by
  rcases ha.eq_or_lt with h|h
  · subst a
    by_cases hb : b = 0
    · simp [hb]
    have h0 := ht ((c+1)/(2*b))
    have h1 : 2*((c+1)/(2*b))*b = c+1 := by field_simp
    linarith
  · have h0 := ht (b/a)
    field_simp at h0
    linarith

theorem finiteCS (s : Finset ι) (w f g : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) :
    (∑ i ∈ s, w i * (f i * g i))^2 ≤
      (∑ i ∈ s, w i * (f i)^2) * ∑ i ∈ s, w i * (g i)^2 := by
  apply quadraticTest
  · exact sum_nonneg (fun i hi => mul_nonneg (hw i hi) (sq_nonneg _))
  intro x
  rw [mul_sum, mul_sum, ← sum_add_distrib]
  apply sum_le_sum
  intro i hi
  linarith [mul_nonneg (hw i hi) (sq_nonneg (x*f i - g i))]

theorem reflectedSquare (s : Finset ι) (p r f : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hr : ∀ i ∈ s, 0 ≤ r i) :
    (∑ i ∈ s, p i * (r i*f i))^2 ≤
    (∑ i ∈ s, p i * r i) * (∑ i ∈ s, p i * (r i*(f i)^2)) := by
  have h := finiteCS s (fun i => p i*r i) (fun _ => 1) f
    (fun i hi => mul_nonneg (hp i hi) (hr i hi))
  simpa only [one_mul, one_pow, mul_one, mul_assoc] using h

theorem simultaneousReturn (s : Finset ι) (p d f : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (x D : ℝ)
    (h : x^2 ≤ ∑ i ∈ s, p i * (d i * (f i)^2))
    (hd : (∑ i ∈ s, p i * (d i)^2) = D^2) :
    x^4 ≤ D^2 * ∑ i ∈ s, p i * (f i)^4 := by
  have hu := finiteCS s p d (fun i => (f i)^2) hp
  rw [hd] at hu
  have he : ∀ i, ((f i)^2)^2 = (f i)^4 := by intro i; ring
  simp_rw [he] at hu
  rw [show x^4 = (x^2)^2 by ring]
  exact le_trans (pow_le_pow_left₀ (sq_nonneg x) h 2) hu

theorem dualBound (m D : ℝ) (hm : 0 ≤ m) (h : m^4 ≤ D^2*m) : m^3 ≤ D^2 := by
  rcases hm.eq_or_lt with h0|h0
  · subst m; simpa using sq_nonneg D
  apply le_of_mul_le_mul_right _ h0
  linarith

theorem averageTilt (s : Finset ι) (p a b : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hs : ∑ i ∈ s, p i = 1) :
    (∑ i ∈ s, p i * (a i * b i))^4 ≤
      (∑ i ∈ s, p i * (a i)^2)^2 * ∑ i ∈ s, p i * (b i)^4 := by
  have h1 := finiteCS s p a b hp
  have h2 := weightedSquare s p (fun i => (b i)^2) hp hs
  have he : ∀ i, ((b i)^2)^2 = (b i)^4 := by intro i; ring
  simp_rw [he] at h2
  rw [show (∑ i ∈ s, p i * (a i * b i))^4 =
      ((∑ i ∈ s, p i * (a i * b i))^2)^2 by ring]
  have h3 := pow_le_pow_left₀ (sq_nonneg _) h1 2
  rw [mul_pow] at h3
  exact h3.trans (mul_le_mul_of_nonneg_left h2 (sq_nonneg _))

theorem fourthRectangle (s : Finset ι) (t : Finset κ)
    (p : ι → ℝ) (q : κ → ℝ) (f : ι → κ → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hq : ∀ j ∈ t, 0 ≤ q j)
    (hs : ∑ i ∈ s, p i = 1) (ht : ∑ j ∈ t, q j = 1) :
    (∑ i ∈ s, p i * ∑ j ∈ t, q j * f i j)^4 ≤
    ∑ i ∈ s, p i * ∑ u ∈ s, p u * (∑ j ∈ t, q j * (f i j * f u j))^2 := by
  let A (j : κ) := ∑ i ∈ s, p i * f i j
  let B (i u : ι) := ∑ j ∈ t, q j * (f i j * f u j)
  have he : ∑ i ∈ s, p i * ∑ j ∈ t, q j * f i j =
      ∑ j ∈ t, q j * A j := by
    simp_rw [A, mul_sum]
    rw [sum_comm]
    apply sum_congr rfl
    intro j _
    apply sum_congr rfl
    intro i _
    ring
  have hu : (∑ j ∈ t, q j * (A j)^2) =
      ∑ i ∈ s, p i * ∑ u ∈ s, p u * B i u := by
    simp_rw [A, B, pow_two, sum_mul, mul_sum]
    rw [sum_comm]
    apply sum_congr rfl
    intro i _
    rw [sum_comm]
    apply sum_congr rfl
    intro u _
    apply sum_congr rfl
    intro j _
    ring
  have h1 := weightedSquare t q A hq ht
  rw [hu] at h1
  rw [he, show (∑ j ∈ t, q j * A j)^4 = ((∑ j ∈ t, q j * A j)^2)^2 by ring]
  refine (pow_le_pow_left₀ (sq_nonneg _) h1 2).trans ?_
  refine (weightedSquare s p (fun i => ∑ u ∈ s, p u * B i u) hp hs).trans ?_
  apply sum_le_sum
  intro i hi
  exact mul_le_mul_of_nonneg_left (weightedSquare s p (B i) hp hs) (hp i hi)

theorem involutionHalf (s : Finset ι) (T : ι → ι) (u w : ι → ℝ)
    (ht : ∀ i ∈ s, T i ∈ s) (hi : ∀ i ∈ s, T (T i) = i)
    (hu : ∀ i ∈ s, 0 ≤ u i) (he : ∀ i ∈ s, u (T i) = u i)
    (hw : ∀ i ∈ s, 1 ≤ w i + w (T i)) :
    ∑ i ∈ s, u i ≤ 2 * ∑ i ∈ s, u i * w i := by
  have h : ∑ i ∈ s, u i * w (T i) = ∑ i ∈ s, u i * w i := by
    apply sum_bij (fun i _ => T i)
    · exact ht
    · intro i h1 j h2 h3
      exact (hi i h1).symm.trans ((congrArg T h3).trans (hi j h2))
    · intro i h1; exact ⟨T i, ht i h1, hi i h1⟩
    · intro i h1; rw [he i h1]
  rw [two_mul]
  nth_rw 2 [← h]
  rw [← sum_add_distrib]
  apply sum_le_sum
  intro i h1
  linarith [mul_le_mul_of_nonneg_left (hw i h1) (hu i h1)]

theorem lowTail (a b t : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) (ht : 0 ≤ t)
    (h : a^4 ≤ 2*b*(a*t)) : a^3 ≤ 2*b*t := by
  rcases ha.eq_or_lt with h0|h0
  · subst a; simpa using mul_nonneg (mul_nonneg (by norm_num : (0:ℝ) ≤ 2) hb) ht
  apply le_of_mul_le_mul_right _ h0
  linarith
end Finite

section Monitor

theorem orientation (a b : ℝ) :
    (1-a)*b + a*(1-b) = (1 - (1-2*a)*(1-2*b))/2 := by ring

theorem triangle (a b d : ℝ) :
    ((1-a)*b + a*(1-b))*(1-d) + (a*b + (1-a)*(1-b))*d =
        (1 - (1-2*a)*(1-2*b)*(1-2*d))/2 := by ring

theorem wrongLabel (p q r : ℝ)
    (hp : 0 ≤ p) (hq : 0 ≤ q) (hr : 0 ≤ r)
    (hq' : q ≤ 1) (hr' : r ≤ 1) :
    (1 - (1-2*p)*(1-2*q)*(1-2*r))/2 ≤ p+ (1-(1-q)*(1-r)) := by
  linarith [mul_nonneg hq hr, mul_nonneg hp (mul_nonneg hq (sub_nonneg.mpr hr')),
    mul_nonneg hp (mul_nonneg hr (sub_nonneg.mpr hq'))]

theorem conflict (a b d : ℝ) (h : a*b*d ≤ 0) :
    1/2 ≤ (1-a*b*d)/2 := by linarith

theorem detect (p q : ℝ) (hp : (1:ℝ)/2 ≤ p) (hq : (3:ℝ)/4 ≤ q) :
    3/8 ≤ p*q := by nlinarith

theorem falseAlarm (p q N : ℝ) (hp : 0 ≤ p) (hq : q ≤ 1/N) :
    p*q ≤ p/N := by
  simpa only [div_eq_mul_inv, one_mul] using mul_le_mul_of_nonneg_left hq hp

theorem largeSite (p q r : ℝ) (h : p ≤ q+r) (hp : 1/8 ≤ p) :
    1/16 ≤ q ∨ 1/16 ≤ r := by by_contra! h0; linarith [h0.1,h0.2]

theorem totalAlarm (a b d : ℝ) (ha : a ≤ 16*d) (hb : b ≤ 2*d) :
    a+b ≤ 18*d := by linarith

theorem firstHitCost (s : Finset ι) (u v w : ι → ℝ) (A M : ℝ)
    (h : ∀ i ∈ s, u i ≤ A*(v i+M*w i)) :
    ∑ i ∈ s, u i ≤ A*((∑ i ∈ s, v i)+M*∑ i ∈ s, w i) := by
  rw [mul_sum, ← sum_add_distrib, mul_sum]
  exact sum_le_sum h

theorem descent (p l r : ℝ) (h : 0 < p*l*r) (hl : 0 < l) (hr : 0 < r) :
    0 < p := by
  by_contra! h0
  exact (not_lt.mpr (mul_nonpos_of_nonpos_of_nonneg
    (mul_nonpos_of_nonpos_of_nonneg h0 hl.le) hr.le)) h

theorem relabelBase (a c : ℝ) (ha' : a ≤ 1)
    (hc : 2 ≤ c) : 1-c*(1-a) ≤ a^2 := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hc) (sub_nonneg.mpr ha'), sq_nonneg (1-a)]

theorem relabelSplit (x y c h : ℝ)
    (hx : 0 ≤ x) (hy : 0 ≤ y) (hc : 2 ≤ c) (hc' : 1 ≤ c*(c-2))
    (h1 : 0 ≤ 1-c*x) (h2 : 0 ≤ 1-c*y)
    (h3 : h ≤ (1-x)*(1-y)+x*y) (h5 : 0 ≤ 1-c*(1-h)) :
    h*(1-c*(1-h)) ≤ (1-x)*(1-y)*(1-c*x)*(1-c*y) := by
  have hx' : x ≤ 1/2 := by nlinarith
  have hy' : y ≤ 1/2 := by nlinarith
  have hab := mul_nonneg (show 0 ≤ 1-x by linarith) (show 0 ≤ 1-y by linarith)
  have hxy := mul_nonneg hx hy
  have hu : 1-c*(1-h) ≤ (1-x)*(1-y) := by
    have he : 1-h ≥ x*y := by nlinarith
    nlinarith
  have h6 : 1-c*(1-h)+x*y ≤ (1-c*x)*(1-c*y) := by
    linarith [mul_le_mul_of_nonneg_left h3 (show 0 ≤ c by linarith),
      mul_le_mul_of_nonneg_right hc' hxy]
  have h7 := mul_le_mul_of_nonneg_left h6 hab
  have h8 := mul_le_mul_of_nonneg_right h3 h5
  have h9 := mul_le_mul_of_nonneg_left hu hxy
  linarith
end Monitor

section Container

theorem weightedMass (s : Finset ι) (w f : ι → ℝ) (a : ℝ) :
    (∑ i ∈ s, w i * (1-a*f i)) = (∑ i ∈ s, w i)-a*(∑ i ∈ s, w i*f i) := by
  simp_rw [mul_sub, mul_one, sum_sub_distrib, mul_sum, mul_left_comm a]

theorem massDrop (m n a t f : ℝ) (ha : 0 ≤ a) (hf : t ≤ f)
    (h : n = m-a*f) : n ≤ m-a*t := by
  linarith [mul_le_mul_of_nonneg_left hf ha]

theorem selectionCount (m : ℕ → ℝ) (d : ℕ) (a t : ℝ)
    (h0 : m 0 ≤ 1) (hd : 0 ≤ m d)
    (h : ∀ j < d, m (j+1) ≤ m j - a*t) : (d:ℝ)*a*t ≤ 1 := by
  have hi : ∀ j ≤ d, m j ≤ 1 - (j:ℝ)*a*t := by
    intro j hj
    induction j with
    | zero => simpa using h0
    | succ j ih =>
      have h1 := h j hj
      have h2 := ih (Nat.le_of_succ_le hj)
      push_cast
      linarith
  linarith [hi d (le_refl _)]

theorem fingerprintProduct (s : Finset ι) (p : ι → ℝ) (x : ι)
    [DecidableEq ι] (hx : x ∉ s) :
    (∏ i ∈ insert x s, (1-p i)) = (1-p x)*(∏ i ∈ s, (1-p i)) := by
  exact prod_insert hx

theorem unmatched (n r v seen lost low : ℝ)
    (hu : v-lost ≤ r) (hl : r ≤ seen+low) (hn : 0 < n) :
    (v-lost)/n ≤ r/n ∧ r/n ≤ (seen+low)/n :=
  ⟨div_le_div_of_nonneg_right hu hn.le, div_le_div_of_nonneg_right hl hn.le⟩

theorem batchExponents (a : ℝ) (ha : a < 1/8) :
    2*(2*a)+3*a < 1-a := by linarith

theorem inverseProduct (s : Finset ι) (p a b : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) :
    2*∑ i ∈ s, p i*(a i*b i) ≤
    (∑ i ∈ s, p i*(a i)^2) + ∑ i ∈ s, p i*(b i)^2 := by
  rw [mul_sum, ← sum_add_distrib]
  apply sum_le_sum
  intro i hi
  linarith [mul_nonneg (hp i hi) (sq_nonneg (a i - b i))]

theorem mirroredDeletion (s : Finset ι) (p d : ι → ℝ) :
    (∑ i ∈ s, p i * d i)^2 =
      ∑ i ∈ s, ∑ j ∈ s, p i*p j*(d i*d j) := by
  simp_rw [pow_two, sum_mul, mul_sum]
  apply sum_congr rfl
  intro i _
  apply sum_congr rfl
  intro j _
  ring

theorem seamRace (a b : ℝ) (ha : 0 < a) (hb : 0 ≤ b) :
    1/((a+b)/2) ≤ 2/a := by
  have hab : 0 < a+b := by linarith
  field_simp
  linarith

theorem faceCancellation (m a b u v : ℝ)
    (hu : 0 < u) (hv : 0 < v) :
    (m/(u*v)) / ((m+a)/(u*v)) = m/(m+a) ∧
    (b/u) * (m/(v*b)) = (b*(m/u))/(v*b) := by
  constructor
  · rw [div_div_div_cancel_right₀ (mul_ne_zero hu.ne' hv.ne')]
  · ring
end Container
section Tag
variable [DecidableEq κ]

def outside (s : Finset ι) (tag : ι → κ) (p : ι → ℝ) (i : ι) : ℝ :=
  ∑ j ∈ s with tag j ≠ tag i, p j

def residual (s : Finset ι) (tag : ι → κ) (p : ι → ℝ) (i : ι) : ℝ :=
  min (p i) (outside s tag p i)

def advantage (s : Finset ι) (tag : ι → κ) (p : ι → ℝ) (i : ι) : ℝ :=
  max 0 (p i - outside s tag p i)

theorem residualPlus (s : Finset ι) (tag : ι → κ) (p : ι → ℝ) (i : ι) :
    residual s tag p i + advantage s tag p i = p i := by
  unfold residual advantage
  rcases le_total (p i) (outside s tag p i) with h | h
  · rw [min_eq_left h, max_eq_left (sub_nonpos.mpr h), add_zero]
  · rw [min_eq_right h, max_eq_right (sub_nonneg.mpr h)]
    ring

theorem residualNonneg (s : Finset ι) (tag : ι → κ) (p : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (i : ι) (hi : i ∈ s) :
    0 ≤ residual s tag p i := by
  apply le_min (hp i hi)
  exact sum_nonneg (fun j hj => hp j (mem_filter.mp hj).1)

theorem residualBalanced (s : Finset ι) (tag : ι → κ) (p : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (i : ι) (hi : i ∈ s) :
    residual s tag p i ≤ outside s tag (residual s tag p) i := by
  by_cases he : ∃ j ∈ s, tag j ≠ tag i ∧ outside s tag p j < p j
  · obtain ⟨j, hj, hne, ht⟩ := he
    have hm : p i ≤ outside s tag p j := by
      exact single_le_sum (f := p) (fun k hk => hp k (mem_filter.mp hk).1)
        (mem_filter.mpr ⟨hi, Ne.symm hne⟩)
    have hu : residual s tag p j ≤ outside s tag (residual s tag p) i := by
      exact single_le_sum (f := residual s tag p)
        (fun k hk => residualNonneg s tag p hp k (mem_filter.mp hk).1)
        (mem_filter.mpr ⟨hj,hne⟩)
    rw [residual, min_eq_right ht.le] at hu
    exact (min_le_left _ _).trans (hm.trans hu)
  · have hf : outside s tag (residual s tag p) i = outside s tag p i := by
      apply sum_congr rfl
      intro j hj
      obtain ⟨hm, hne⟩ := mem_filter.mp hj
      have h : p j ≤ outside s tag p j := by
        by_contra! ht
        exact he ⟨j, hm, hne, ht⟩
      exact min_eq_left h
    rw [hf]
    exact min_le_right _ _

theorem outsideAdjoint (s : Finset ι) (tag : ι → κ) (p q : ι → ℝ) :
    (∑ i ∈ s, outside s tag p i * q i) = ∑ i ∈ s, p i * outside s tag q i := by
  simp_rw [outside, sum_filter, sum_mul, mul_sum, ite_mul, mul_ite, zero_mul, mul_zero]
  rw [sum_comm]
  apply sum_congr rfl
  intro i _
  apply sum_congr rfl
  intro j _
  by_cases h : tag i = tag j
  · simp [h]
  · simp [h, Ne.symm h]

/-- After identifying the second list with the inverse permutation, the
    two labels agree precisely for the allowed composites. -/
theorem taggedIntegral (s : Finset ι) (tag : ι → κ) (p q : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hq : ∀ i ∈ s, 0 ≤ q i) :
    max 0 ((∑ i ∈ s, p i * q i) - (∑ i ∈ s, p i * outside s tag q i)) ≤
      ∑ i ∈ s, advantage s tag p i * advantage s tag q i := by
  apply max_le
  · exact sum_nonneg (fun i _ => mul_nonneg (le_max_left _ _) (le_max_left _ _))
  have hb : ∑ i ∈ s, residual s tag p i * q i ≤
      ∑ i ∈ s, residual s tag p i * outside s tag q i := by
    rw [← outsideAdjoint]
    apply sum_le_sum
    intro i hi
    exact mul_le_mul_of_nonneg_right (residualBalanced s tag p hp i hi) (hq i hi)
  have hl : (∑ i ∈ s, p i * q i) - (∑ i ∈ s, p i * outside s tag q i) ≤
      (∑ i ∈ s, residual s tag p i * q i) -
       (∑ i ∈ s, residual s tag p i * outside s tag q i) +
       ∑ i ∈ s, advantage s tag p i * advantage s tag q i := by
    rw [← sum_sub_distrib, ← sum_sub_distrib, ← sum_add_distrib]
    apply sum_le_sum
    intro i _
    have h0 := mul_le_mul_of_nonneg_left
      (show q i - outside s tag q i ≤ advantage s tag q i from le_max_right _ _)
      (show 0 ≤ advantage s tag p i from le_max_left _ _)
    have h1 := residualPlus s tag p i
    linarith [congrArg (fun t => t * q i) h1,
      congrArg (fun t => t * outside s tag q i) h1]
  linarith

end Tag

section Location

theorem fairSignTail (j : ℕ) :
    (1:ℝ)/(j+1) - 1/(j+2) = 1/((j+1)*(j+2)) := by
  field_simp
  ring

theorem oneCoinKL (t u : ℝ) : (1+t)/2 * u + (1-t)/2 * (-u) = t*u := by
  ring

theorem twoAnswers (a b : ℝ) (h : a+b ≤ 1/2) :
    (1:ℝ)/2 ≤ 2*((1-a)-b)^2 := by
  nlinarith [sq_nonneg (1/2-a-b)]

theorem sequentialCost (t n e : ℝ) (ht : 0 < t)
    (hl : 1/2 ≤ e) (hu : e ≤ 4*t^2*n) : 1/(8*t^2) ≤ n := by
  rw [div_le_iff₀ (by positivity)]
  linarith

theorem intervalMass (d e : ℝ) (hd : 0 < d) (he : 0 < e) :
    d*(2*e/d)*(1/(8*(4*e/d)^2)) = d^2/(64*e) := by
  field_simp
  ring

theorem sphericalSlope (x : ℝ) :
    (3/5*x + 4/5*(1/4-3/4*x))/4 = (1:ℝ)/20 := by ring

end Location

end Passage223
#print axioms Passage223.weightedSquare
#print axioms Passage223.quadraticTest
#print axioms Passage223.finiteCS
#print axioms Passage223.reflectedSquare
#print axioms Passage223.simultaneousReturn
#print axioms Passage223.dualBound
#print axioms Passage223.averageTilt
#print axioms Passage223.fourthRectangle
#print axioms Passage223.involutionHalf
#print axioms Passage223.lowTail
#print axioms Passage223.orientation
#print axioms Passage223.triangle
#print axioms Passage223.wrongLabel
#print axioms Passage223.conflict
#print axioms Passage223.detect
#print axioms Passage223.falseAlarm
#print axioms Passage223.largeSite
#print axioms Passage223.totalAlarm
#print axioms Passage223.firstHitCost
#print axioms Passage223.descent
#print axioms Passage223.relabelBase
#print axioms Passage223.relabelSplit
#print axioms Passage223.weightedMass
#print axioms Passage223.massDrop
#print axioms Passage223.selectionCount
#print axioms Passage223.fingerprintProduct
#print axioms Passage223.unmatched
#print axioms Passage223.batchExponents
#print axioms Passage223.inverseProduct
#print axioms Passage223.mirroredDeletion
#print axioms Passage223.seamRace
#print axioms Passage223.faceCancellation
#print axioms Passage223.residualPlus
#print axioms Passage223.residualNonneg
#print axioms Passage223.residualBalanced
#print axioms Passage223.outsideAdjoint
#print axioms Passage223.taggedIntegral
#print axioms Passage223.fairSignTail
#print axioms Passage223.oneCoinKL
#print axioms Passage223.twoAnswers
#print axioms Passage223.sequentialCost
#print axioms Passage223.intervalMass
#print axioms Passage223.sphericalSlope
