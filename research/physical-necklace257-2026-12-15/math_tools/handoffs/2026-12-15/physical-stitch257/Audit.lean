import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite kernels and estimates in SIH. No path-integral or limit axioms. -/
noncomputable section
namespace Stitch257
open Finset

variable {ι : Type*} {a b c d e h m p q r u v x y z : ℝ}

theorem bridge_swap (ha : a ≠ 0) (hb : b ≠ 0) (hc : c ≠ 0)
    (hd : d ≠ 0) :
    a*b * (c*d/(a*b)) * (x/c) * (y/d) = x*y := by
  field_simp

theorem relabel [Fintype ι] (S : ι ≃ ι) (P R G f : ι → ℝ)
    (rev : ∀ i, S (S i) = i)
    (law : ∀ i, P i * R i = P (S i) * G (S i)) :
    (∑ i, P i * R i * f i) = ∑ i, P i * G i * f (S i) := by
  rw [← Equiv.sum_comp S (fun i => P i * G i * f (S i))]
  exact sum_congr rfl fun i _ => by rw [law i, rev i]

theorem reflected_density (ha : a ≠ 0) (hb : b ≠ 0) :
    (a^2/b)*(b*x/a)^2 = b*x^2 := by
  field_simp

theorem weighted_cs (T : Finset ι) (w f g : ι → ℝ) (hw : ∀ i ∈ T, 0 ≤ w i) :
    (∑ i ∈ T, w i * (f i * g i))^2 ≤
      (∑ i ∈ T, w i * (f i)^2) * (∑ i ∈ T, w i * (g i)^2) := by
  refine sum_sq_le_sum_mul_sum_of_sq_le_mul T
    (fun i hi => mul_nonneg (hw i hi) (sq_nonneg _))
    (fun i hi => mul_nonneg (hw i hi) (sq_nonneg _)) ?_
  intro i _
  exact le_of_eq (by ring)

theorem weighted_square (T : Finset ι) (w f : ι → ℝ)
    (hw : ∀ i ∈ T, 0 ≤ w i) (hn : ∑ i ∈ T, w i = 1) :
    (∑ i ∈ T, w i * f i)^2 ≤ ∑ i ∈ T, w i * (f i)^2 := by
  simpa [hn] using weighted_cs T w f (fun _ => 1) hw

/- SIH6–7. G is tested against functions of the entire right half. -/
theorem two_halves (T : Finset ι) (w L f g : ι → ℝ)
    (hw : ∀ i ∈ T, 0 ≤ w i)
    (hL : ∑ i ∈ T, w i * (L i)^2 = a^2)
    (hf : ∑ i ∈ T, w i * (f i)^4 = m)
    (hg : ∑ i ∈ T, w i * (g i)^4 = m)
    (hb : b^2 ≤ h^2 * ∑ i ∈ T, w i * (L i * (f i * g i))) :
    b^4 ≤ h^4 * a^2 * m := by
  have ht := weighted_cs T w (fun i => f i ^ 2) (fun i => g i ^ 2) hw
  simp only [← pow_mul] at ht
  norm_num at ht
  rw [hf, hg] at ht
  have ht' : (∑ i ∈ T, w i * (f i * g i)^2) ≤ m := by
    simp_rw [mul_pow]
    have hm : 0 ≤ m := hf ▸ sum_nonneg (fun i hi => mul_nonneg (hw i hi) (by positivity))
    nlinarith [sq_nonneg ((∑ i ∈ T, w i * (f i ^ 2 * g i ^ 2)) - m)]
  have hl := weighted_cs T w L (fun i => f i * g i) hw
  rw [hL] at hl
  have hu := hl.trans (mul_le_mul_of_nonneg_left ht' (sq_nonneg _))
  have hx := pow_le_pow_left₀ (sq_nonneg b) hb 2
  rw [mul_pow] at hx
  calc
    b^4 = (b^2)^2 := by ring
    _ ≤ _ := hx
    _ ≤ (h^2)^2 * (a^2 * m) := mul_le_mul_of_nonneg_left hu (sq_nonneg _)
    _ = _ := by ring

theorem integrate_walls (T : Finset ι) (w B S F : ι → ℝ)
    (hw : ∀ i ∈ T, 0 ≤ w i) (hn : ∑ i ∈ T, w i = 1)
    (hs : ∀ i ∈ T, 0 < S i)
    (hb : ∀ i ∈ T, (B i)^4 ≤ h^4 * (S i)^2 * F i) :
    (∑ i ∈ T, w i * B i)^4 ≤
      (∑ i ∈ T, w i * S i)^2 * (h^4 * ∑ i ∈ T, w i * F i) := by
  let D : ι → ℝ := fun i => (B i)^2 / S i
  have hx : (∑ i ∈ T, w i * B i)^2 ≤
      (∑ i ∈ T, w i * S i) * ∑ i ∈ T, w i * D i := by
    refine sum_sq_le_sum_mul_sum_of_sq_le_mul T
      (fun i hi => mul_nonneg (hw i hi) (hs i hi).le)
      (fun i hi => mul_nonneg (hw i hi) (div_nonneg (sq_nonneg _) (hs i hi).le)) ?_
    intro i hi
    have hp := hs i hi
    dsimp [D]
    exact le_of_eq (by field_simp)
  have hz : (∑ i ∈ T, w i * D i)^2 ≤ h^4 * ∑ i ∈ T, w i * F i := by
    apply le_trans (weighted_square T w D hw hn)
    rw [mul_sum]
    refine sum_le_sum fun i hi => ?_
    rw [mul_left_comm (h^4)]
    apply mul_le_mul_of_nonneg_left _ (hw i hi)
    have hp := hs i hi
    dsimp [D]
    rw [div_pow, div_le_iff₀ (by positivity)]
    exact le_trans (by exact le_of_eq (by ring) : (B i ^ 2)^2 ≤ B i ^ 4)
      ((hb i hi).trans_eq (by ring))
  rw [show (4 : ℕ) = 2*2 by decide, pow_mul]
  refine (pow_le_pow_left₀ (sq_nonneg _) hx 2).trans ?_
  rw [mul_pow]
  exact mul_le_mul_of_nonneg_left hz (sq_nonneg _)

/- SIH8–10. The lower estimate uses the actual swapped reference. -/
theorem inverse_bag (hx : x ≠ 0) (hy : y ≠ 0) : (x/y)*(y/x) = 1 := by
  field_simp

theorem clipped_factor (hr : 0 < r) :
    min 1 r * max 1 (1/r) = 1 := by
  rcases le_total r 1 with hs | hs
  · rw [min_eq_right hs, max_eq_right ((le_div_iff₀ hr).mpr (by simpa))]
    field_simp
  · rw [min_eq_left hs, max_eq_left ((div_le_iff₀ hr).mpr (by simpa))]
    simp

theorem overlap_lower (T : Finset ι) (P Q R : ι → ℝ)
    (hp : ∀ i ∈ T, 0 ≤ P i) (hq : ∀ i ∈ T, 0 ≤ Q i) (hr : ∀ i ∈ T, 0 < R i)
    (hn : ∑ i ∈ T, Q i = 1) (hc : ∑ i ∈ T, Q i * (1/R i) ≤ h) :
    (∑ i ∈ T, min (P i) (Q i))^2 ≤
      (∑ i ∈ T, P i * min 1 (R i)) * (1+h) := by
  have hP : ∀ i ∈ T, 0 ≤ P i * min 1 (R i) :=
    fun i hi => mul_nonneg (hp i hi) (le_min zero_le_one (hr i hi).le)
  have hQ : ∀ i ∈ T, 0 ≤ Q i * max 1 (1/R i) :=
    fun i hi => mul_nonneg (hq i hi) (zero_le_one.trans (le_max_left _ _))
  have ht : ∀ i ∈ T, (min (P i) (Q i))^2 ≤
      (P i * min 1 (R i)) * (Q i * max 1 (1/R i)) := by
    intro i hi
    rw [mul_mul_mul_comm, clipped_factor (hr i hi), mul_one, sq]
    exact mul_le_mul (min_le_left _ _) (min_le_right _ _)
      (le_min (hp i hi) (hq i hi)) (hp i hi)
  refine (sum_sq_le_sum_mul_sum_of_sq_le_mul T hP hQ ht).trans ?_
  apply mul_le_mul_of_nonneg_left _ (sum_nonneg hP)
  calc
    _ ≤ ∑ i ∈ T, (Q i + Q i*(1/R i)) := by
      refine sum_le_sum fun i hi => ?_
      rw [show Q i + Q i * (1 / R i) = Q i * (1 + 1/R i) by ring]
      have hv := hr i hi
      exact mul_le_mul_of_nonneg_left (max_le (by linarith [show 0 < 1/R i by positivity])
        (by linarith)) (hq i hi)
    _ ≤ _ := by rw [sum_add_distrib, hn]; linarith

theorem four_cycle_floor (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c) (hd : 0 ≤ d)
    (hp : 0 ≤ p) (h₁ : a ≤ p) (h₂ : b ≤ p) (h₃ : c ≤ p) (h₄ : d ≤ p) :
    a*b*c*d ≤ p^2 * min (a*b) (c*d) := by
  rw [sq, show a*b*c*d=a*b*(c*d) by ring, mul_min_of_nonneg _ _ (mul_nonneg hp hp)]
  apply le_min
  · rw [mul_comm (a*b)]
    exact mul_le_mul_of_nonneg_right (mul_le_mul h₃ h₄ hd hp) (mul_nonneg ha hb)
  · exact mul_le_mul_of_nonneg_right (mul_le_mul h₁ h₂ hb hp) (mul_nonneg hc hd)

/- SIH10 and SIH11b. Keep both row marginals throughout. -/
theorem double_jensen {κ : Type*} (I : Finset ι) (J : Finset κ)
    (w : ι → ℝ) (v : κ → ℝ) (f : ι → κ → ℝ)
    (hw : ∀ i ∈ I, 0 ≤ w i) (hn : ∑ i ∈ I, w i = 1)
    (hv : ∀ j ∈ J, 0 ≤ v j) (hm : ∑ j ∈ J, v j = 1) :
    (∑ i ∈ I, w i * ∑ j ∈ J, v j * f i j)^2 ≤
      ∑ i ∈ I, w i * ∑ j ∈ J, v j * (f i j)^2 := by
  refine (weighted_square I w (fun i => ∑ j ∈ J, v j * f i j) hw hn).trans ?_
  exact sum_le_sum fun i hi =>
    mul_le_mul_of_nonneg_left (weighted_square J v (f i) hv hm) (hw i hi)

theorem pair_gram {κ : Type*} (I : Finset ι) (J : Finset κ)
    (w : ι → ℝ) (v : κ → ℝ) (f : ι → κ → ℝ) :
    (∑ i ∈ I, w i * ∑ k ∈ I, w k * ∑ j ∈ J, v j * (f i j * f k j)) =
      ∑ j ∈ J, v j * (∑ i ∈ I, w i * f i j)^2 := by
  simp only [sq, mul_sum, sum_mul]
  conv_rhs => rw [sum_comm]
  refine sum_congr rfl fun i _ => ?_
  rw [sum_comm]
  refine sum_congr rfl fun j _ => ?_
  exact sum_congr rfl fun k _ => by ring

theorem four_cycle_average {κ : Type*} (I : Finset ι) (J : Finset κ)
    (w : ι → ℝ) (v : κ → ℝ) (f : ι → κ → ℝ)
    (hw : ∀ i ∈ I, 0 ≤ w i) (hn : ∑ i ∈ I, w i = 1)
    (hv : ∀ j ∈ J, 0 ≤ v j) (hm : ∑ j ∈ J, v j = 1) :
    (∑ j ∈ J, v j * ∑ i ∈ I, w i * f i j)^4 ≤
      ∑ i ∈ I, w i * ∑ k ∈ I, w k * (∑ j ∈ J, v j * (f i j * f k j))^2 := by
  have H := weighted_square J v (fun j => ∑ i ∈ I, w i * f i j) hv hm
  rw [← pair_gram I J w v f] at H
  rw [show (4 : ℕ)=2*2 by decide, pow_mul]
  refine (pow_le_pow_left₀ (sq_nonneg _) H 2).trans ?_
  exact double_jensen I I w w (fun i k => ∑ j ∈ J, v j * (f i j * f k j))
    hw hn hw hn

theorem affinity_mass (I : Finset ι) (P Q : ι → ℝ)
    (hp : ∀ i ∈ I, 0 ≤ P i) (hq : ∀ i ∈ I, 0 ≤ Q i)
    (hn : ∑ i ∈ I, P i = 1) (hm : ∑ i ∈ I, Q i = 1) :
    (∑ i ∈ I, Real.sqrt (P i * Q i))^2 ≤ 2 * ∑ i ∈ I, min (P i) (Q i) := by
  have hlow : ∀ i ∈ I, 0 ≤ min (P i) (Q i) :=
    fun i hi => le_min (hp i hi) (hq i hi)
  have hhigh : ∀ i ∈ I, 0 ≤ P i + Q i :=
    fun i hi => add_nonneg (hp i hi) (hq i hi)
  have hu : ∀ i ∈ I, Real.sqrt (P i * Q i)^2 ≤ min (P i) (Q i) * (P i + Q i) := by
    intro i hi
    rw [Real.sq_sqrt (mul_nonneg (hp i hi) (hq i hi))]
    rcases le_total (P i) (Q i) with hc | hc
    · rw [min_eq_left hc]; nlinarith [sq_nonneg (P i)]
    · rw [min_eq_right hc]; nlinarith [sq_nonneg (Q i)]
  refine (sum_sq_le_sum_mul_sum_of_sq_le_mul I hlow hhigh hu).trans ?_
  rw [sum_add_distrib, hn, hm]
  exact le_of_eq (by ring)

/- SIH14–18. Sign transport and the number of exceptional faces. -/
theorem switch_score : (a-b)*(d-c) = -((a-b)*(c-d)) := by ring

theorem sign_path (n : ℕ) (s : ℕ → ℝ) (d : ℕ → ℝ)
    (hp : ∀ i < n, 0 < d i)
    (ht : ∀ i < n, 0 < s i * s (i+1) * d i)
    (h₀ : 0 < s 0) : 0 < s n := by
  induction n with
  | zero => exact h₀
  | succ n ih =>
    have h := ih (fun i hi => hp i (by omega)) (fun i hi => ht i (by omega))
    have hh := pos_of_mul_pos_left (ht n (by omega)) (hp n (by omega)).le
    exact pos_of_mul_pos_right hh h.le

theorem parity_transport (s : ℕ → ℝ) (hs : ∀ j, s j * s j = 1) (n : ℕ) :
    (∏ j ∈ range n, s j * s (j+1)) = s 0 * s n := by
  induction n with
  | zero => simp [hs]
  | succ n ih =>
    rw [prod_range_succ, ih]
    calc
      _ = s 0 * (s n * s n) * s (n+1) := by ring
      _ = _ := by rw [hs n]; ring

theorem bit_invariant (s d : ℕ → ℝ) (hs : ∀ j, s j * s j = 1) (n : ℕ) :
    (a*s 0)*(b*s n)*(∏ j ∈ range n, (s j * s (j+1))*d j) =
      a*b*(∏ j ∈ range n, d j) := by
  rw [prod_mul_distrib, parity_transport s hs]
  calc
    _ = a*b*(s 0*s 0)*(s n*s n)*(∏ j ∈ range n, d j) := by ring
    _ = _ := by rw [hs 0, hs n]; ring

theorem keep_or_flip (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c) (hd : 0 ≤ d) :
    min (a+b) (c+d) ≤ min a c + min b d + (min a d + min b c) := by
  have hsum (u v w : ℝ) (hv : 0 ≤ v) (hw : 0 ≤ w) (hu : 0 ≤ u) :
      min u (v+w) ≤ min u v + min u w := by
    rcases le_total u v with h₁|h₁
    · rw [min_eq_left h₁]
      exact (min_le_left _ _).trans (le_add_of_nonneg_right (le_min hu hw))
    · rw [min_eq_right h₁]
      rcases le_total u w with h₂|h₂
      · rw [min_eq_left h₂]
        exact (min_le_left _ _).trans (le_add_of_nonneg_left hv)
      · rw [min_eq_right h₂]
        exact min_le_right _ _
  rw [min_comm (a+b)]
  apply le_trans (hsum _ _ _ ha hb (add_nonneg hc hd))
  rw [min_comm _ a, min_comm _ b]
  linarith [hsum a c d hc hd ha, hsum b c d hc hd hb]

theorem relative_fiber (a b : ι → ℝ) (j : ι)
    (ha : a j * a j = 1) (hb : b j * b j = 1)
    (he : ∀ i, a j * a i = b j * b i) :
    (∀ i, a i = b i) ∨ (∀ i, a i = -b i) := by
  have h : (a j - b j)*(a j + b j) = 0 := by nlinarith
  rcases mul_eq_zero.mp h with h₁|h₂
  · left
    intro i
    have hx := he i
    rw [sub_eq_zero.mp h₁] at hx
    exact mul_left_cancel₀ (by intro h0; rw [h0] at hb; norm_num at hb : b j ≠ 0) hx
  · right
    intro i
    have hx := he i
    rw [show a j = -b j by linarith] at hx
    apply mul_left_cancel₀ (by intro h0; rw [h0] at hb; norm_num at hb : b j ≠ 0)
    linarith

theorem frustrated_triangle (hx : x*x = 1) (hy : y*y = 1) (hz : z*z = 1) :
    (a*x*y)*(b*x*z)*(c*y*z) = a*b*c := by
  calc
    _ = a*b*c*(x*x)*(y*y)*(z*z) := by ring
    _ = _ := by rw [hx,hy,hz]; ring

theorem crossed_path_charge (hu : 0 < u) (hn : u ≤ m) (he : e < u/8)
    (hbad : m ≤ a + b + 2*e) : m/3 ≤ a ∨ m/3 ≤ b := by
  by_contra! hno
  linarith

theorem bad_cover (I : Finset ι) (W : ι → ι → ℝ)
    (b : ι → ℝ) (hw : ∀ i ∈ I, ∀ j ∈ I, 0 ≤ W i j)
    (hb : ∀ i ∈ I, ∀ j ∈ I, 0 < W i j → 1 ≤ b i + b j) :
    (∑ i ∈ I, ∑ j ∈ I, W i j) ≤
      (∑ i ∈ I, b i * ∑ j ∈ I, W i j) + (∑ j ∈ I, b j * ∑ i ∈ I, W i j) := by
  have hp : (∑ i ∈ I, ∑ j ∈ I, W i j) ≤
      ∑ i ∈ I, ∑ j ∈ I, (b i * W i j + b j * W i j) := by
    refine sum_le_sum fun i hi => sum_le_sum fun j hj => ?_
    rcases (hw i hi j hj).eq_or_lt with h | h
    · rw [← h]; simp
    · rw [← add_mul]
      exact le_mul_of_one_le_left h.le (hb i hi j hj h)
  simp_rw [sum_add_distrib] at hp
  simp_rw [mul_sum]
  exact hp.trans_eq (by rw [sum_comm (f := fun i j => b j * W i j)])

/- SIH22–25. One inhomogeneous step, telescoping and clipped mass. -/
theorem heat_step (T : Finset ι) (J K f : ι → ℝ) (hj : ∀ i ∈ T, J i ≠ 0) :
    (∑ i ∈ T, J i * (K i/J i) * f i) = ∑ i ∈ T, K i * f i := by
  exact sum_congr rfl fun i hi => by rw [mul_div_cancel₀ _ (hj i hi)]

theorem moment_telescope (Z : ℕ → ℝ) (hp : ∀ i, 0 < Z i) (n : ℕ) :
    (∏ i ∈ range n, Z i * Z (i+2) / Z (i+1)^2) = Z 0 * Z (n+1)/(Z 1 * Z n) := by
  induction n with
  | zero => simp [ne_of_gt (hp 0), ne_of_gt (hp 1), mul_comm]
  | succ n ih =>
    rw [prod_range_succ, ih]
    have h₀ := hp 0
    have h₁ := hp 1
    have hn := hp n
    have hn' := hp (n+1)
    field_simp

theorem second_step (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) :
    a * ((b/a)/(c/a))^2 = (b^2/a) * (a/c)^2 := by
  field_simp

theorem clipped_moment (T : Finset ι) (w X : ι → ℝ)
    (hw : ∀ i ∈ T, 0 ≤ w i) (hx : ∀ i ∈ T, 0 ≤ X i)
    (hmean : ∑ i ∈ T, w i * X i = a)
    (h2 : ∑ i ∈ T, w i * (X i)^2 ≤ c*a^2)
    (ha : 0 < a) (hc : 0 ≤ c) :
    a/(1+c*a) ≤ ∑ i ∈ T, w i * min 1 (X i) := by
  have hf : ∀ i ∈ T, 0 ≤ w i * min 1 (X i) :=
    fun i hi => mul_nonneg (hw i hi) (le_min zero_le_one (hx i hi))
  have hg : ∀ i ∈ T, 0 ≤ w i * (X i + X i ^ 2) :=
    fun i hi => mul_nonneg (hw i hi) (add_nonneg (hx i hi) (sq_nonneg _))
  have hpt : ∀ i ∈ T, (w i * X i)^2 ≤ w i * min 1 (X i) * (w i * (X i + X i ^ 2)) := by
    intro i hi
    rw [mul_pow, mul_mul_mul_comm, ← sq]
    apply mul_le_mul_of_nonneg_left _ (sq_nonneg _)
    have hh := hx i hi
    rcases le_total 1 (X i) with ht | ht
    · rw [min_eq_left ht]; linarith
    · rw [min_eq_right ht]; nlinarith [mul_nonneg hh (sq_nonneg (X i))]
  have h := sum_sq_le_sum_mul_sum_of_sq_le_mul T hf hg hpt
  simp_rw [mul_add, sum_add_distrib, hmean] at h
  apply (div_le_iff₀ (by positivity : 0 < 1+c*a)).mpr
  apply le_of_mul_le_mul_right _ ha
  calc
    a*a = a^2 := by ring
    _ ≤ _ := h
    _ ≤ (∑ i ∈ T, w i * min 1 (X i)) * (a+c*a^2) :=
      mul_le_mul_of_nonneg_left (by linarith) (sum_nonneg hf)
    _ = _ := by ring


/- SIH25a. A submeasure whose projected margins have both bounds. -/
theorem unmarked_slice (T : Finset ι) (q p r : ι → ℝ)
    (hp : ∀ i ∈ T, 0 ≤ p i) (h₁ : ∀ i ∈ T, q i ≤ p i)
    (h₂ : ∀ i ∈ T, q i ≤ p i * r i) :
    (∑ i ∈ T, q i) ≤ ∑ i ∈ T, p i * min 1 (r i) := by
  refine sum_le_sum fun i hi => ?_
  rw [mul_min_of_nonneg _ _ (hp i hi), mul_one]
  exact le_min (h₁ i hi) (h₂ i hi)

#print axioms unmarked_slice
#print axioms bridge_swap
#print axioms relabel
#print axioms reflected_density
#print axioms weighted_cs
#print axioms weighted_square
#print axioms two_halves
#print axioms integrate_walls
#print axioms inverse_bag
#print axioms clipped_factor
#print axioms overlap_lower
#print axioms four_cycle_floor
#print axioms double_jensen
#print axioms pair_gram
#print axioms four_cycle_average
#print axioms affinity_mass
#print axioms bad_cover
#print axioms switch_score
#print axioms sign_path
#print axioms parity_transport
#print axioms bit_invariant
#print axioms keep_or_flip
#print axioms relative_fiber
#print axioms frustrated_triangle
#print axioms crossed_path_charge
#print axioms heat_step
#print axioms moment_telescope
#print axioms second_step
#print axioms clipped_moment

end Stitch257
