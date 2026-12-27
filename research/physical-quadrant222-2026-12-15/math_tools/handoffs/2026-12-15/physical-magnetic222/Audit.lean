import Mathlib.Algebra.BigOperators.Field
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite and scalar parts of NM1–63. No claim about continuum limits. -/
noncomputable section
namespace Magnetic222
open Finset

section Cells
variable {ι κ : Type*}

theorem level_sum (a : ℕ → ℝ) (N : ℕ) :
    (∑ i ∈ range N, (a (i+1) - a i)) = a N - a 0 := by
  induction N with
  | zero => simp
  | succ n ih => rw [sum_range_succ, ih]; ring

theorem positive_level (a : ℕ → ℝ) (h : Monotone a) (i : ℕ) :
    0 ≤ a (i+1) - a i := sub_nonneg.mpr (h (Nat.le_succ i))

theorem finite_cut (a : ℕ → ℝ) (N : ℕ) (w : ℝ)
    (h₀ : a 0 = 0) (hN : a N = w) (hw : 0 < w) :
    (∑ i ∈ range N, (a (i+1) - a i) / w) = 1 := by
  rw [← sum_div, level_sum, h₀, hN, sub_zero, div_self hw.ne']

theorem partial_tail (a : ℕ → ℝ) (N : ℕ) (w : ℝ)
    (h₀ : a 0 = 0) (hw : 0 < w) :
    1 - (∑ i ∈ range N, (a (i+1) - a i) / w) = (w-a N)/w := by
  rw [← sum_div, level_sum, h₀, sub_zero]
  field_simp

theorem tree_recovery {G : Type*} [Group G] (p q a : G) :
    (p*a*q⁻¹)⁻¹*p*a = q := by
  simp [mul_assoc]

theorem stabilizer {G : Type*} [Group G] (p q a : G)
    (h : p*a*p⁻¹ = q*a*q⁻¹) : (q⁻¹*p)*a = a*(q⁻¹*p) := by
  calc
    _ = q⁻¹ * (p*a*p⁻¹) * p := by simp [mul_assoc]
    _ = _ := by rw [h]; simp [mul_assoc]

theorem rank_one_cut (S : Finset ι) (p q : ι → ℝ) (u v : ℝ) :
    (∑ i ∈ S, u*p i)*(∑ i ∈ S, v*q i) =
    (∑ i ∈ S, u*q i)*(∑ i ∈ S, v*p i) := by
  simp only [← mul_sum]
  ring

theorem cut_expansion (S : Finset ι) (T : Finset κ)
    (x : ι → ℝ) (y : κ → ℝ) (p : ι → κ → ℝ) :
    (∑ j ∈ T, (∑ i ∈ S, x i * p i j) * y j) =
    ∑ i ∈ S, x i * (∑ j ∈ T, p i j * y j) := by
  simp only [sum_mul, mul_sum, mul_assoc]
  exact sum_comm

theorem cell_price (x δ : ℝ) :
    (x+δ)^2 - x^2 = 2*x*δ + δ^2 := by ring

theorem code_sqrt (x rho : ℝ) :
    rho * x ≤ x^2/4 + rho^2 := by nlinarith [sq_nonneg (x/2-rho)]

theorem singular_cell (h p : ℝ) (hp : p ≤ h) (hp0 : 0 ≤ p) :
    p^2 ≤ h*p := by rw [sq]; exact mul_le_mul_of_nonneg_right hp hp0

theorem mixed_ratio (n n' d d' K : ℝ)
    (hd : 0 < d) (hd' : 0 < d') (hn : 0 ≤ n)
    (hk : 0 ≤ K) (h1 : n' ≤ K*n) (h2 : d ≤ K*d') :
    n'/d' ≤ K^2 * (n/d) := by
  rw [← mul_div_assoc]
  apply (div_le_div_iff₀ hd' hd).mpr
  calc
    _ ≤ K*n*d := mul_le_mul_of_nonneg_right h1 hd.le
    _ ≤ K*n*(K*d') := mul_le_mul_of_nonneg_left h2 (mul_nonneg hk hn)
    _ = _ := by ring

theorem return_cover (p q u v a b : ℝ)
    (hp : p ≤ u) (hq : q ≤ v) (ha : -a ≤ u) (hb : -b ≤ v) :
    p+q-a-b ≤ 2*(u+v) := by linarith

theorem same_circle (i j a b c d J v : ℝ)
    (h : i-j = a+b-c-d) (ha : a ≤ J+2*v) (hb : b ≤ J+2*v)
    (hc : -v ≤ c) (hd : -v ≤ d) :
    i ≤ j+2*J+6*v := by linarith

theorem selectors (u a b c x y h k v : ℝ)
    (hu : u ≤ a+b+c) (ha : a ≤ h+x+y) (hb : b ≤ v)
    (hc : c ≤ v) (hx : x ≤ k+v) (hy : y ≤ k+v) :
    u ≤ h+2*k+4*v := by linarith

theorem parity_threshold (i j N m J u v : ℝ)
    (hN : m+2*J+8*u+14*v ≤ N)
    (hi : N-3*v < i) (h : i ≤ j+2*J+8*u+10*v) :
    m+v < j := by linarith

theorem error_constant (e : ℝ) (he : 0 ≤ e) :
    5*e+8*e+249*e/4 ≤ 76*e := by linarith

theorem cap_label (S : Finset ι) (p J : ι → ℝ) (a : ℝ)
    (h : ∀ i ∈ S, (p i)^2 ≤ J i * a) :
    (∑ i ∈ S, (p i)^2) ≤ (∑ i ∈ S, J i)*a := by
  rw [sum_mul]
  exact sum_le_sum h

theorem cap_mass (t x y : ℝ) (ht : 0 ≤ t) (ht' : t ≤ 1)
    (h : t ≤ x*y) : t^2 ≤ x*y :=
  le_trans (by nlinarith : t^2 ≤ t) h

theorem active_slot (S : Finset ι) (p : ι → ℝ) (K : ℝ)
    (h : ∀ i ∈ S, p i ≤ K) :
    (∑ i ∈ S, p i) ≤ (S.card : ℝ)*K := by
  calc
    _ ≤ ∑ _i ∈ S, K := sum_le_sum h
    _ = _ := by simp

end Cells

section Bands

theorem controlled_weight (D s w : ℝ) (hs : 0 ≤ s) (hD : 0 < D)
    (hw : w = min (s^2/D) s) :
    s ≤ Real.sqrt (D*w) + w := by
  rcases le_total (s^2/D) s with h | h
  · rw [hw, min_eq_left h]
    have e : D*(s^2/D) = s^2 := by field_simp
    rw [e, Real.sqrt_sq hs]
    exact le_add_of_nonneg_right (by positivity)
  · rw [hw, min_eq_right h]
    exact le_add_of_nonneg_left (by positivity)

theorem weight_lower (D A x : ℝ) (hD : 0 < D) (hx : 1 ≤ x)
    (hA : 1 ≤ A) (hr : D ≤ A^2) :
    x ≤ min ((x*A)^2/D) (x*A) := by
  apply le_min
  · apply (le_div_iff₀ hD).mpr
    calc
      x*D ≤ x*A^2 := mul_le_mul_of_nonneg_left hr (by linarith)
      _ ≤ x^2*A^2 := mul_le_mul_of_nonneg_right (by nlinarith) (sq_nonneg A)
      _ = _ := by ring
  · nlinarith

theorem derivative_budget (D r s u : ℝ)
    (hr : 0 ≤ r) (hD : 0 < D)
    (hu : 0 ≤ u) (hu' : u ≤ 1) (h : r ≤ u * min (s^2/D) s) :
    r*D + r^2 ≤ 2*u*s^2 := by
  have h₁ := h.trans (mul_le_mul_of_nonneg_left (min_le_left (s^2/D) s) hu)
  have h₂ := h.trans (mul_le_mul_of_nonneg_left (min_le_right (s^2/D) s) hu)
  rw [← mul_div_assoc] at h₁
  have h₃ := (le_div_iff₀ hD).mp h₁
  have h₄ := pow_le_pow_left₀ hr h₂ 2
  rw [mul_pow] at h₄
  have h₅ := mul_le_mul_of_nonneg_right (show u^2 ≤ u by nlinarith) (sq_nonneg s)
  linarith

theorem color_capture (w v : ℝ) (h : w ≤ 19*v) (c : ℝ) (hc : 0 ≤ c) :
    -(c*v) ≤ -(c/19)*w := by nlinarith

theorem retained_weight (w D T : ℝ) (hw : 0 ≤ w) (hD : 0 ≤ D)
    (hT : Real.sqrt D ≤ T) :
    Real.sqrt (D*w) ≤ T*(1+w)/2 := by
  rw [Real.sqrt_mul hD]
  have h := Real.sq_sqrt hw
  have r : Real.sqrt w ≤ (1+w)/2 := by
    nlinarith [sq_nonneg (Real.sqrt w - 1)]
  calc
    _ ≤ T*Real.sqrt w := mul_le_mul_of_nonneg_right hT (Real.sqrt_nonneg _)
    _ ≤ _ := by
      rw [mul_div_assoc]
      exact mul_le_mul_of_nonneg_left r ((Real.sqrt_nonneg _).trans hT)

theorem sum_cutoff {ι : Type*} (S : Finset ι) (w j : ι → ℝ)
    (a b K : ℝ) (hb : 0 ≤ b)
    (h : ∀ i ∈ S, j i ≤ a + b*w i)
    (hK : (∑ i ∈ S, w i) ≤ K*(S.card : ℝ)) :
    (∑ i ∈ S, j i) ≤ (S.card : ℝ)*(a+b*K) := by
  calc
    _ ≤ ∑ i ∈ S, (a + b*w i) := sum_le_sum h
    _ = (S.card : ℝ)*a + b*(∑ i ∈ S, w i) := by
      rw [sum_add_distrib, ← mul_sum]; simp
    _ ≤ (S.card : ℝ)*a + b*(K*(S.card : ℝ)) :=
      add_le_add le_rfl (mul_le_mul_of_nonneg_left hK hb)
    _ = _ := by ring

theorem tail_weight (S d K w c : ℝ) (hc : 0 ≤ c) (hw : K*d ≤ w) :
    S-c*w ≤ S-c*w/2-c*K*d/2 := by nlinarith

theorem exponential_cut (D b x : ℝ) (h : D ≥ b+x) :
    b-D ≤ -x := by linarith

end Bands

section Score

def payoff (a b z : ℝ) := 2*z*a-z^2*b

theorem payoff_exact (a b : ℝ) (hb : 0 < b) :
    payoff a b (a/b) = a^2/b := by
  unfold payoff
  field_simp
  ring

theorem payoff_max (a b z : ℝ) (hb : 0 < b) :
    payoff a b z ≤ a^2/b := by
  unfold payoff
  apply (le_div_iff₀ hb).mpr
  nlinarith [sq_nonneg (a-z*b)]

theorem payoff_zero (a b : ℝ) : payoff a b 0 = 0 := by
  simp [payoff]

theorem payoff_pos_end (a b z : ℝ) (ha : 0 ≤ a) (h : b ≤ a)
    (hz : |z| ≤ 1) : payoff a b z ≤ 2*a-b := by
  have h₁ := (abs_le.mp hz).2
  have h₂ := (abs_le.mp hz).1
  have hz2 : z^2 ≤ 1 := by nlinarith
  have hh := mul_le_mul_of_nonneg_right h (show 0 ≤ 1-z^2 by linarith)
  unfold payoff
  nlinarith [mul_nonneg ha (sq_nonneg (z-1))]

theorem payoff_neg_end (a b z : ℝ) (ha : a ≤ 0) (h : b ≤ -a)
    (hz : |z| ≤ 1) : payoff a b z ≤ -2*a-b := by
  have k := payoff_pos_end (-a) b (-z) (by linarith) h (by simpa using hz)
  unfold payoff at *
  linarith

theorem payoff_diff (a b A B z : ℝ) (hz : |z| ≤ 1) :
    |payoff a b z - payoff A B z| ≤ 2*|a-A| + |b-B| := by
  have h₁ : |z|^2 ≤ 1 := by nlinarith [abs_nonneg z]
  have id : payoff a b z - payoff A B z = 2*z*(a-A)-z^2*(b-B) := by
    unfold payoff; ring
  rw [id]
  refine (abs_sub _ _).trans ?_
  rw [abs_mul, abs_mul, abs_mul, abs_pow, abs_of_pos (by norm_num : (0:ℝ)<2)]
  exact add_le_add
    (mul_le_mul_of_nonneg_right (by linarith) (abs_nonneg _))
    (by simpa using mul_le_mul_of_nonneg_right h₁ (abs_nonneg (b-B)))

theorem optimum_diff (a b A B z w : ℝ) (hz : |z| ≤ 1) (hw : |w| ≤ 1)
    (h : payoff a b w ≤ payoff a b z)
    (k : payoff A B z ≤ payoff A B w) :
    |payoff a b z-payoff A B w| ≤ 2*|a-A|+|b-B| := by
  have x := abs_le.mp (payoff_diff a b A B z hz)
  have y := abs_le.mp (payoff_diff a b A B w hw)
  rw [abs_le]
  constructor <;> linarith

theorem score_sum {ι : Type*} (S : Finset ι) (x y a b : ι → ℝ)
    (h : ∀ i ∈ S, |x i-y i| ≤ 2*|a i|+|b i|) :
    |(∑ i ∈ S, x i)-(∑ i ∈ S, y i)| ≤
      2*(∑ i ∈ S, |a i|)+(∑ i ∈ S, |b i|) := by
  rw [← sum_sub_distrib, mul_sum, ← sum_add_distrib]
  exact (abs_sum_le_sum_abs _ _).trans (sum_le_sum h)

theorem cumulant_single (a d r : ℝ) (h : a = d + r) : d = a-r := by linarith

theorem empty_slot (a b c d : ℝ) (h : a = c) (k : b = d) :
    a*d - b*c = 0 := by rw [h, k]; ring

theorem two_staples (a b c d x y u v : ℝ) :
    a*d-b*c - x*(u*d-v*c) + y*(u*b-v*a) =
    (a-x*u)*(d-y*v) - (b-x*v)*(c-y*u) := by ring

theorem sign_pair (t : ℝ) :
    ((1+t)^2-(1-t)^2)^2 = 16*t^2 := by ring

theorem parity_counter (t : ℝ) :
    (1+t^2)/4 * (2*t/(1+t^2))^2 = t^2/(1+t^2) := by
  have h : (1+t^2) ≠ 0 := by positivity
  field_simp
  ring

theorem leverage (m e p : ℝ) (h : e ≤ m*p) (hm : 0 ≤ m)
    (hp : p ≤ 2) : e ≤ 2*m := h.trans (by nlinarith)

theorem concentration_lower (t p x m : ℝ)
    (h : t-p ≤ x) (hp : p ≤ 2*m) : t-2*m ≤ x := by linarith

theorem large_norm (x p : ℝ) (h : p-1 ≤ x) (hp : 2 ≤ p) : 1 ≤ x := by linarith

end Score

section Relative

theorem row_mask (N j r : ℕ) (d : ℝ) (hj : j ≤ r) (hd : 0 ≤ d) (hu : d ≤ 1) :
    (1+d)^j * d^(N-j) ≤ (1+d)^r * d^(N-r) := by
  have h₁ := pow_le_pow_right₀ (show (1 : ℝ) ≤ 1+d by linarith) hj
  have h₂ : d^(N-j) ≤ d^(N-r) :=
    pow_le_pow_of_le_one hd hu (Nat.sub_le_sub_left hj N)
  exact mul_le_mul h₁ h₂ (by positivity) (by positivity)

theorem mask_sum {ι : Type*} (S : Finset ι) (a : ι → ℝ) (B : ℝ)
    (h : ∀ i ∈ S, |a i| ≤ B) :
    |∑ i ∈ S, a i| ≤ (S.card : ℝ)*B :=
  (abs_sum_le_sum_abs _ _).trans (active_slot S (fun i => |a i|) B h)

theorem conditional_ratio (a b q : ℝ) (h : |a| ≤ b*q) (hb : 0 < b) :
    |a/b| ≤ q := by
  rw [abs_div, abs_of_pos hb, div_le_iff₀ hb, mul_comm]
  exact h

theorem saddle_scale (A t : ℝ) (ht : 0 < t) :
    A/t^3+t*(3*A/t^4) = 4*A/t^3 := by
  field_simp
  ring

theorem saddle_inverse (A t : ℝ) (ht : 0 < t) :
    256*A*(3*A/t^4)^3 = 27*(4*A/t^3)^4 := by
  field_simp
  ring

theorem saddle_optimal (s : ℝ) (hs : 0 ≤ s) :
    4*s^3 ≤ 1+3*s^4 := by
  have h : 0 ≤ (s-1)^2 * (3*s^2+2*s+1) := by positivity
  linarith

end Relative

section Letters
variable {ι κ : Type*}

theorem extrapolation (S : Finset ι) (a b : ι → ℝ) (e t : ℝ)
    (h : 1 = (∑ i ∈ S, a i * b i) + e)
    (hb : ∀ i ∈ S, |b i| ≤ t) (he : |e| ≤ 1/4) :
    3/4 ≤ (∑ i ∈ S, |a i|)*t := by
  have h₁ : |∑ i ∈ S, a i * b i| ≤ (∑ i ∈ S, |a i|)*t := by
    rw [sum_mul]
    apply (abs_sum_le_sum_abs _ _).trans
    refine sum_le_sum ?_
    intro i hi
    rw [abs_mul]
    exact mul_le_mul_of_nonneg_left (hb i hi) (abs_nonneg _)
  have h₂ := (le_abs_self _).trans h₁
  have h₃ := (le_abs_self _).trans he
  linarith

theorem circle_remainder (r : ℝ) (h : 0 ≤ r) (h' : r ≤ 1) :
    2*r/(4-2*r) ≤ r := by
  apply (div_le_iff₀ (by linarith : 0 < 4-2*r)).mpr
  nlinarith

theorem jacobian (s t x : ℝ) (ht : 0 ≤ t) (hx : 0 < x) (h : t*x ≤ s) :
    t^3 ≤ t*(s/x)^2 := by
  have ha := (le_div_iff₀ hx).mpr h
  rw [show t^3=t*t^2 by ring]
  exact mul_le_mul_of_nonneg_left (pow_le_pow_left₀ ht ha 2) ht

theorem twist_trace (S : Finset ι) (a : ι → ℝ) (j : ι) (hj : j ∈ S)
    (h : ∀ i ∈ S, 0 ≤ a i) :
    a j ≤ ∑ i ∈ S, a i :=
  single_le_sum h hj

theorem sector_lower (S : Finset ι) (a b : ι → ℝ) (t : ℝ)
    (h : ∀ i ∈ S, t ≤ a i) :
    t*(∑ i ∈ S, b i ^ 2) ≤ ∑ i ∈ S, a i * b i ^ 2 := by
  rw [mul_sum]
  exact sum_le_sum (fun i hi => mul_le_mul_of_nonneg_right (h i hi) (sq_nonneg _))

theorem centered_total (V : Finset ι) (S : Finset κ) (v : κ → ι → ℝ)
    (f : κ → ℝ) (g : ℝ) (h : ∀ j ∈ S, (∑ i ∈ V, v j i) = 0) :
    (∑ i ∈ V, (1+g*(∑ j ∈ S, v j i * f j))) = (V.card : ℝ) := by
  rw [sum_add_distrib, ← mul_sum, sum_comm]
  have e : (∑ j ∈ S, ∑ i ∈ V, v j i * f j) = 0 := by
    apply sum_eq_zero
    intro j hj
    rw [← sum_mul, h j hj, zero_mul]
  rw [e]
  simp

theorem centered_pull (V : Finset ι) (S : Finset κ) (v : κ → ι → ℝ)
    (u : ι → ℝ) (f : κ → ℝ) (g : ℝ) (hu : (∑ i ∈ V, u i) = 0) :
    (∑ i ∈ V, u i*(1+g*(∑ j ∈ S, v j i * f j))) =
      g*(∑ j ∈ S, (∑ i ∈ V, u i * v j i) * f j) := by
  simp only [mul_add, mul_one, sum_add_distrib, hu, zero_add]
  simp only [mul_sum, sum_mul]
  rw [sum_comm]
  apply sum_congr rfl
  intro j _
  apply sum_congr rfl
  intro i _
  ring

theorem letter_bounds (x n : ℝ) (hn : 0 < n) (h : |x| ≤ 1/2) :
    1/(2*n) ≤ (1+x)/n ∧ (1+x)/n ≤ 3/(2*n) := by
  obtain ⟨h₁,h₂⟩ := abs_le.mp h
  constructor <;> field_simp <;> linarith

theorem private_coin (a : ℝ) : (1+a)/2-(1-a)/2 = a := by ring

theorem joint_factor (a b c : ℝ) (h : a ≤ 3/2) (k : b ≤ 3/2)
    (ha : 0 ≤ a) (hc : 1/4 ≤ c) :
    a*b ≤ 9*c := by
  have l := mul_le_mul_of_nonneg_left k ha
  linarith

end Letters

theorem signed_moment {ι : Type*} (S : Finset ι) (a b f : ι → ℝ) (e : ℝ)
    (h : ∀ i ∈ S, |a i| ≤ e*b i) :
    |∑ i ∈ S, a i*f i| ≤ e*(∑ i ∈ S, b i*|f i|) := by
  rw [mul_sum]
  apply (abs_sum_le_sum_abs _ _).trans
  apply sum_le_sum
  intro i hi
  rw [abs_mul, ← mul_assoc]
  exact mul_le_mul_of_nonneg_right (h i hi) (abs_nonneg _)

theorem cumulant_budget (b e t r : ℝ) (he : 0 ≤ e) (ht : 1 ≤ t)
    (hr : r ≤ 1/3) (hb : b ≤ e+2*t*e*r) :
    b ≤ 2*t*e := by
  have h₁ := mul_le_mul_of_nonneg_left hr (show 0 ≤ 2*t*e by positivity)
  have h₂ : e ≤ t*e := by nlinarith
  linarith

theorem exterior_ratio (a b c d : ℝ) (h : |a| ≤ b) (k : d ≤ c) (hd : 0 < d) :
    |a/c| ≤ b/d := by
  have hc := hd.trans_le k
  rw [abs_div, abs_of_pos hc]
  apply (div_le_div_iff₀ hc hd).mpr
  exact mul_le_mul h k hd.le ((abs_nonneg _).trans h)

theorem balance_loss (V H x : ℝ) (hH : 0 < H) (h : x ≤ V*H^2) :
    V*H+x/H ≤ 2*V*H := by
  have ha : x/H ≤ V*H := (div_le_iff₀ hH).mpr (by nlinarith)
  linarith

#print axioms Magnetic222.level_sum
#print axioms Magnetic222.positive_level
#print axioms Magnetic222.finite_cut
#print axioms Magnetic222.partial_tail
#print axioms Magnetic222.tree_recovery
#print axioms Magnetic222.stabilizer
#print axioms Magnetic222.rank_one_cut
#print axioms Magnetic222.cut_expansion
#print axioms Magnetic222.cell_price
#print axioms Magnetic222.code_sqrt
#print axioms Magnetic222.singular_cell
#print axioms Magnetic222.mixed_ratio
#print axioms Magnetic222.return_cover
#print axioms Magnetic222.same_circle
#print axioms Magnetic222.selectors
#print axioms Magnetic222.parity_threshold
#print axioms Magnetic222.error_constant
#print axioms Magnetic222.cap_label
#print axioms Magnetic222.cap_mass
#print axioms Magnetic222.active_slot
#print axioms Magnetic222.controlled_weight
#print axioms Magnetic222.weight_lower
#print axioms Magnetic222.derivative_budget
#print axioms Magnetic222.color_capture
#print axioms Magnetic222.retained_weight
#print axioms Magnetic222.sum_cutoff
#print axioms Magnetic222.tail_weight
#print axioms Magnetic222.exponential_cut
#print axioms Magnetic222.payoff_exact
#print axioms Magnetic222.payoff_max
#print axioms Magnetic222.payoff_zero
#print axioms Magnetic222.payoff_pos_end
#print axioms Magnetic222.payoff_neg_end
#print axioms Magnetic222.payoff_diff
#print axioms Magnetic222.optimum_diff
#print axioms Magnetic222.score_sum
#print axioms Magnetic222.cumulant_single
#print axioms Magnetic222.empty_slot
#print axioms Magnetic222.two_staples
#print axioms Magnetic222.sign_pair
#print axioms Magnetic222.parity_counter
#print axioms Magnetic222.leverage
#print axioms Magnetic222.concentration_lower
#print axioms Magnetic222.large_norm
#print axioms Magnetic222.row_mask
#print axioms Magnetic222.mask_sum
#print axioms Magnetic222.conditional_ratio
#print axioms Magnetic222.saddle_scale
#print axioms Magnetic222.saddle_inverse
#print axioms Magnetic222.saddle_optimal
#print axioms Magnetic222.extrapolation
#print axioms Magnetic222.circle_remainder
#print axioms Magnetic222.jacobian
#print axioms Magnetic222.twist_trace
#print axioms Magnetic222.sector_lower
#print axioms Magnetic222.centered_total
#print axioms Magnetic222.centered_pull
#print axioms Magnetic222.letter_bounds
#print axioms Magnetic222.private_coin
#print axioms Magnetic222.joint_factor
#print axioms Magnetic222.signed_moment
#print axioms Magnetic222.cumulant_budget
#print axioms Magnetic222.exterior_ratio
#print axioms Magnetic222.balance_loss

end Magnetic222

