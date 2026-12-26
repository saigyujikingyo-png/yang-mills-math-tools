import Mathlib.LinearAlgebra.Matrix.Rank
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite parts of NT. No continuum or Wilson-limit statements. -/
noncomputable section
namespace Twins212

open Finset Matrix

section HalfCircle

theorem half_density (s t : ℝ) (hs : 0 < s) :
    s^2 * (t/s) = s*t ∧ s^2 * (t/s)^2 = t^2 := by
  constructor <;> field_simp

theorem reflected_second {ι : Type} (e : Equiv.Perm ι) [Fintype ι]
    (s : ι → ℝ) (hs : ∀ i, 0 < s i) :
    ∑ i, s i ^ 2 * (s (e i) / s i)^2 = ∑ i, s i ^ 2 := by
  calc
    _ = ∑ i, s (e i) ^ 2 := sum_congr rfl fun i _ => (half_density _ _ (hs i)).2
    _ = _ := Equiv.sum_comp e (fun i => s i ^ 2)

theorem reflected_insert {ι : Type} (u : Finset ι) (f s t : ι → ℝ)
    (hf : ∀ i ∈ u, 0 ≤ f i) (hs : ∀ i ∈ u, f i ≤ s i) :
    (∑ i ∈ u, f i * t i)^2 ≤
    (∑ i ∈ u, f i * s i) * (∑ i ∈ u, t i ^ 2) := by
  refine le_trans (sum_mul_sq_le_sq_mul_sq u f t) ?_
  apply mul_le_mul_of_nonneg_right _ (sum_nonneg fun i _ => sq_nonneg _)
  exact sum_le_sum fun i hi => by
    rw [sq]
    exact mul_le_mul_of_nonneg_left (hs i hi) (hf i hi)

theorem unnormalised_tail (p a z : ℝ) (hz : 0 < z)
    (h : a^2 ≤ (z*p)*z) : a/z ≤ Real.sqrt p := by
  apply Real.le_sqrt_of_sq_le
  rw [div_pow]
  exact (div_le_iff₀ (sq_pos_of_pos hz)).mpr (by linarith)

theorem coupling_budget (m d c : ℝ) (hd : 0 < d) (a : m ≤ d) (b : m ≤ c) :
    m/d ≤ min 1 (c/d) :=
  le_min ((div_le_one hd).mpr a) (div_le_div_of_nonneg_right b hd.le)

theorem positive_full (d c : ℝ) (hd : 0 < d) (hc : 0 < c) :
    0 < min 1 (c/d) := lt_min zero_lt_one (div_pos hc hd)

end HalfCircle

section Rods

variable {G : Type} [Group G]

theorem gauge_path (g x y z h : G) :
    (g*x*h⁻¹)*(h*y*z⁻¹) = g*(x*y)*z⁻¹ := by simp [mul_assoc]

theorem loop_based (g h p q : G) :
    (g*p*h⁻¹)*(g*q*h⁻¹)⁻¹ = g*(p*q⁻¹)*g⁻¹ := by simp [mul_assoc]

theorem left_ear (x y p : G) : (x*p)*(y*p)⁻¹ = x*y⁻¹ := by simp [mul_assoc]

theorem right_ear (x y p : G) :
    (p*x)*(p*y)⁻¹ = p*(x*y⁻¹)*p⁻¹ := by simp [mul_assoc]

theorem independent_slot (a b q : G) :
    a*(a⁻¹*q*b⁻¹)*b = q := by simp [mul_assoc]

end Rods

theorem gram_singular {n m : ℕ} (h : m < n) (Q : Matrix (Fin m) (Fin n) ℝ) :
    (Qᵀ * Q).det = 0 := by
  by_contra hdet
  have a := rank_of_isUnit (Qᵀ * Q) ((isUnit_iff_isUnit_det _).mpr (isUnit_iff_ne_zero.mpr hdet))
  have b := (rank_mul_le_left Qᵀ Q).trans (rank_le_width Qᵀ)
  rw [a, Fintype.card_fin] at b
  exact not_le_of_gt h b

theorem five_paths (Q : Matrix (Fin 4) (Fin 5) ℝ) : (Qᵀ * Q).det = 0 :=
  gram_singular (by decide) Q

theorem singular_test (Q : Matrix (Fin 4) (Fin 5) ℝ)
    (M : Matrix (Fin 5) (Fin 5) ℝ) (h : M.det ≠ 0) :
    Qᵀ * Q ≠ M := by
  intro e
  apply h
  rw [← e, five_paths]

theorem sign_distance (a b : ℝ) :
    min |a-b| |a+b| = abs (|a| - |b|) := by
  rcases le_total 0 a with ha | ha <;> rcases le_total 0 b with hb | hb
  · rw [abs_of_nonneg ha, abs_of_nonneg hb, min_eq_left]
    exact (abs_sub_le_iff.mpr ⟨by linarith [le_abs_self (a+b)],
      by linarith [le_abs_self (a+b)]⟩)
  · rw [abs_of_nonneg ha, abs_of_nonpos hb, sub_neg_eq_add, min_eq_right]
    exact (abs_le.mpr ⟨by linarith [le_abs_self (a-b)],
      by linarith [le_abs_self (a-b)]⟩)
  · rw [abs_of_nonpos ha, abs_of_nonneg hb, show -a-b = -(a+b) by ring, abs_neg,
      min_eq_right]
    exact (abs_le.mpr ⟨by linarith [neg_le_abs (a-b)],
      by linarith [neg_le_abs (a-b)]⟩)
  · rw [abs_of_nonpos ha, abs_of_nonpos hb, show -a - -b = -(a-b) by ring, abs_neg,
      min_eq_left]
    exact (abs_le.mpr ⟨by linarith [neg_le_abs (a+b)],
      by linarith [neg_le_abs (a+b)]⟩)

section Lift

variable {n : Type} [Fintype n]

theorem gram_add (V H : Matrix n n ℝ) :
    (V+H)ᵀ * (V+H) = Vᵀ*V + (Vᵀ*H + Hᵀ*V) + Hᵀ*H := by
  simp only [transpose_add, Matrix.add_mul, Matrix.mul_add]
  abel

variable [DecidableEq n]

theorem gram_corrector (V D : Matrix n n ℝ) (hV : IsUnit Vᵀ.det) (hD : Dᵀ = D) :
    let H := (Vᵀ)⁻¹ * ((1/2 : ℝ) • D)
    Vᵀ*H + Hᵀ*V = D := by
  let H := (Vᵀ)⁻¹ * ((1/2 : ℝ) • D)
  have e : Vᵀ * H = (1/2 : ℝ) • D := by
    dsimp [H]
    rw [← Matrix.mul_assoc, mul_nonsing_inv _ hV, Matrix.one_mul]
  have t := congrArg Matrix.transpose e
  rw [transpose_mul, transpose_transpose, transpose_smul, hD] at t
  change Vᵀ * H + Hᵀ * V = D
  rw [e, t, ← add_smul]
  norm_num

theorem difference_corrector (V H : Matrix n n ℝ) (d b : n → ℝ)
    (hV : IsUnit Vᵀ.det) :
    let u := (Vᵀ)⁻¹ *ᵥ (b - Hᵀ *ᵥ d)
    Vᵀ *ᵥ u + Hᵀ *ᵥ d = b := by
  dsimp
  rw [mulVec_mulVec, mul_nonsing_inv _ hV, one_mulVec, sub_add_cancel]

theorem difference_squared (x d h u : ℝ) :
    (x+h+d+u)^2 - (x+h)^2 =
    ((x+d)^2 - x^2) + 2*((x+d)*u+h*d) + 2*h*u + u^2 := by ring

theorem difference_dot (x d h u : ℝ) :
    (x+h)*(d+u) = x*d + (x*u+h*d) + h*u := by ring

theorem quadratic_ball (L d z q : ℝ) (hL : 0 ≤ L) (hd : 0 ≤ d)
    (hz : 0 ≤ z) (bz : z ≤ 2*L*d) (hq : q ≤ z^2)
    (small : 4*L^2*d ≤ 1) : L*(d+q) ≤ 2*L*d := by
  have bound : z^2 ≤ (2*L*d)^2 := by gcongr
  have qd : q ≤ d := by nlinarith [mul_le_mul_of_nonneg_right small hd]
  nlinarith [mul_le_mul_of_nonneg_left qd hL]

theorem quadratic_contract (L d x y a b : ℝ) (hL : 0 ≤ L) (ha : 0 ≤ a)
    (hx : x ≤ 2*L*d) (hy : y ≤ 2*L*d) (hb : b ≤ L*((x+y)*a))
    (small : 8*L^2*d ≤ 1) : b ≤ a/2 := by
  have e : L*((x+y)*a) ≤ L*((4*L*d)*a) := by
    exact mul_le_mul_of_nonneg_left
      (mul_le_mul_of_nonneg_right (by linarith) ha) hL
  nlinarith [mul_le_mul_of_nonneg_right small ha]

end Lift

theorem mean_scalar (k : ℕ) (m : ℝ) (lo : 0 ≤ m) (hi : m ≤ 1) :
    1-m^k ≤ (k:ℝ)*(1-m) := by
  induction k with
  | zero => simp
  | succ k h =>
    rw [pow_succ, Nat.cast_succ]
    have e := mul_le_mul_of_nonneg_right (pow_le_one₀ lo hi (n := k)) (sub_nonneg.mpr hi)
    nlinarith

theorem face_loss (m a x : ℝ) (hm : m ≤ 1) (ha : 1-m ≤ a) (hx : x ≤ 1) :
    -a ≤ m*x-x := by nlinarith [mul_nonneg (sub_nonneg.mpr hm) (sub_nonneg.mpr hx)]

theorem smoothing_fee (m n b : ℝ) (hm : m ≤ 6*n) (hb : 0 ≤ b) :
    -12*n*b ≤ -2*m*b := by nlinarith [mul_le_mul_of_nonneg_right hm hb]

theorem chart_norm (x : ℝ) (hx : 0 ≤ x) :
    ((1-x)/(1+x))^2 + (4*x)/(1+x)^2 = 1 := by
  have h : 1+x ≠ 0 := by positivity
  field_simp
  ring

theorem chart_slope (b a r u : ℝ) (hb : 1/2 ≤ b) (ha : |a| ≤ 1)
    (hr : r ≤ 1/8) (hr₀ : 0 ≤ r) (hu : |u| ≤ 1) :
    r/2 ≤ 2*r*b-2*a*r^2*u := by
  have e : a*u ≤ 1 := by
    exact (le_abs_self _).trans (by rw [abs_mul]; exact mul_le_one₀ ha (abs_nonneg u) hu)
  nlinarith [mul_le_mul_of_nonneg_left e (sq_nonneg r),
    mul_le_mul_of_nonneg_left hr hr₀, mul_le_mul_of_nonneg_left hb hr₀]

theorem quantized_gap (a b q h : ℝ) (ha : q ≤ a) (hb : q ≤ b)
    (ea : a ≤ q+h) (eb : b ≤ q+h) : |a-b| ≤ h := abs_le.mpr ⟨by linarith, by linarith⟩

theorem assigned_edge {ι : Type} [DecidableEq ι] (u : Finset ι)
    (f g : ι → Bool) (good : ∀ i ∈ u, f i = g i)
    (a b : ι) (ha : a ∈ u) (hb : b ∈ u) (eq : g a = g b) : f a = f b := by
  rw [good a ha, good b hb, eq]

theorem edge_chain {α : Type} (c : α → Bool) (x : ℕ → α) (n : ℕ)
    (h : ∀ k < n, c (x k) = c (x (k+1))) : c (x 0) = c (x n) := by
  induction n with
  | zero => rfl
  | succ n ih =>
    exact (ih fun k hk => h k (by omega)).trans (h n (by omega))

theorem path_cost (m j bad r : ℕ) (len : r ≤ m)
    (cover : m ≤ 4*j+bad) (small : 8*j < r) : m ≤ 2*bad := by omega

theorem thinning (m bad s : ℕ) (enough : m ≤ 2*bad)
    (select : bad ≤ 7*s) : m ≤ 14*s := by omega

theorem disjoint_rows (n r z : ℕ) (many : r ≤ 8*n) :
    z*r ≤ 8*(z*n) := by simpa [Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm] using
      Nat.mul_le_mul_left z many

theorem fee_sum {ι : Type} (u : Finset ι) (f : ι → ℝ) (a : ℝ)
    (h : ∀ i ∈ u, a ≤ f i) : (u.card:ℝ)*a ≤ ∑ i ∈ u, f i := by
  simpa using (sum_le_sum h)

theorem accepted_upper (p e c n w : ℝ) (hc : 0 < c) (hn : 0 < n)
    (bound : (p-e)*(c*n) ≤ w) : p ≤ e+w/(c*n) := by
  linarith [(le_div_iff₀ (mul_pos hc hn)).mpr bound]

theorem density_budget {ι : Type} (s : Finset ι) (p q f : ι → ℝ) (l : ℝ)
    (h : ∀ i ∈ s, l*q i ≤ p i) (hf : ∀ i ∈ s, 0 ≤ f i) :
    l * ∑ i ∈ s, q i*f i ≤ ∑ i ∈ s, p i*f i := by
  rw [mul_sum]
  apply sum_le_sum
  intro i hi
  rw [← mul_assoc]
  exact mul_le_mul_of_nonneg_right (h i hi) (hf i hi)

theorem accepted_common (u v l a b : ℝ) (hl : 0 ≤ l) (ha : l*a ≤ u) (hb : l*b ≤ v) :
    l * min a b ≤ min u v := by
  exact le_min ((mul_le_mul_of_nonneg_left (min_le_left a b) hl).trans ha)
    ((mul_le_mul_of_nonneg_left (min_le_right a b) hl).trans hb)

theorem frame_norm (t s x y z : ℝ) (h : t^2+s^2 = 1) (hx : x=1) (hy : y=1)
    (hz : z=0) : t^2*x + 2*t*s*z + s^2*y = 1 := by
  rw [hx, hy, hz]
  linarith

theorem right_rescale (x B b C c y : ℝ) (hc : 0 < c) :
    C*x+c*((b*y+(B-C)*x)/c) = B*x+b*y := by field_simp; ring

theorem amplitude_slope (B C m M : ℝ) (hb : B^2+m^2=1) (hc : C^2+M^2=1)
    (hB : 0 ≤ B) (hC : 0 ≤ C) (hm : 0 ≤ m) (hs : m ≤ M) :
    |B-C| ≤ M^2 := by
  have h : C ≤ B := by
    by_contra! he
    nlinarith [mul_pos (sub_pos.mpr he) (show 0 < C+B by linarith),
      mul_nonneg (sub_nonneg.mpr hs) (show 0 ≤ M+m by linarith)]
  have CB : C ≤ 1 := by nlinarith
  have BB : B ≤ 1 := by nlinarith
  rw [abs_of_nonneg (by linarith : 0 ≤ B-C)]
  nlinarith [mul_nonneg hC (sub_nonneg.mpr CB)]

theorem common_box (x B b C c y : ℝ) (hc : 0 < c) (hb : 0 ≤ b) (hs : b ≤ c)
    (hz : |B-C| ≤ c) (hx : |x| ≤ 1/16) (hy : |y| ≤ 1/16) :
    |(b*y+(B-C)*x)/c| ≤ 1/8 := by
  rw [abs_div, abs_of_pos hc]
  apply (div_le_iff₀ hc).mpr
  apply (abs_add_le _ _).trans
  rw [abs_mul, abs_mul, abs_of_nonneg hb]
  have e := mul_le_mul hz hx (abs_nonneg _) hc.le
  have f := mul_le_mul hs hy (abs_nonneg _) hc.le
  linarith

theorem jacobian_pair (u v b c : ℝ) (j : ℕ) :
    (u^2*b^j)*(v^2*c^j)=(u^2*c^j)*(v^2*b^j) := by ring

theorem volume_ratio (u v m M : ℝ) (hu : 0 < u) (hv : 0 < v)
    (hm : 0 < m) (hM : 0 < M) (j : ℕ) :
    ((u*v)^2*m^(2*j))/((u^2*m^j)*(v^2*M^j)) = (m/M)^j := by
  rw [show 2*j=j+j by omega, pow_add, div_pow]
  field_simp

theorem discard_tail (x y p t : ℝ) (ht : 0 ≤ t) (h : 0 ≤ x) (e : x ≤ 1)
    (hy : 0 ≤ y) (hp : y < t → 1 ≤ p) (h0 : 0 ≤ p) :
    t*(x-p) ≤ x*y := by
  rcases lt_or_ge y t with r | r
  · exact le_trans (mul_nonpos_of_nonneg_of_nonpos ht (by linarith [hp r]))
      (mul_nonneg h hy)
  · nlinarith [mul_nonneg ht h0, mul_le_mul_of_nonneg_left r h]

theorem translate_average {ι : Type} (s : Finset ι) (w : ι → ℝ)
    (p c : ℝ) (hp : 0 ≤ p) (h : (s.card:ℝ)*c ≤ ∑ i ∈ s, w i) :
    (s.card:ℝ)*(p*c) ≤ ∑ i ∈ s, p*w i := by
  rw [← mul_sum]
  calc
    _ = p*((s.card:ℝ)*c) := by ring
    _ ≤ _ := mul_le_mul_of_nonneg_left h hp

theorem last_linear (x y u v : ℝ) :
    y*v-y*u-x*v+x*u=(y-x)*(v-u) := by ring

theorem last_remainder {ι : Type} (s : Finset ι) (x y u v : ι → ℝ) :
    (∑ i ∈ s, (y i*v i-y i*u i-x i*v i+x i*u i))^2 ≤
      (∑ i ∈ s, (y i-x i)^2) * (∑ i ∈ s, (v i-u i)^2) := by
  simp_rw [last_linear]
  exact sum_mul_sq_le_sq_mul_sq s (fun i => y i-x i) (fun i => v i-u i)

theorem last_tolerance (w z d a b c : ℝ) (hw : |w-d| ≤ 2*a*b)
    (hz : |z-d| ≤ 2*a*c) : abs (|w|-|z|) ≤ 2*a*(b+c) := by
  apply (abs_abs_sub_abs_le_abs_sub w z).trans
  have h := abs_sub_le w d z
  rw [abs_sub_comm d z] at h
  linarith

theorem last_scale (a b c k : ℝ) (ha : 0 ≤ a) (u : a ≤ k) (v : b ≤ k)
    (w : c ≤ k) : 2*a*(b+c) ≤ 4*k^2 := by
  nlinarith [mul_le_mul_of_nonneg_left v ha, mul_le_mul_of_nonneg_left w ha,
    mul_le_mul_of_nonneg_right u (show 0 ≤ k by linarith)]

theorem centre_diameter (x y z k : ℝ) (hxy : x ≤ y+z) (hy : y ≤ k) (hz : z ≤ k) :
    x ≤ 2*k := by linarith

theorem six_faces {ι : Type} (s : Finset ι) (h : s.card = 6) (d : ι → ℝ)
    (k u : ℝ) (hd : ∀ i ∈ s, 0 ≤ d i) (e : ∀ i ∈ s, d i ≤ 2*k+u) :
    (∑ i ∈ s, d i^2)/2 ≤ 3*(2*k+u)^2 := by
  have a : (∑ i ∈ s, d i^2) ≤ ∑ _i ∈ s, (2*k+u)^2 := by
    exact sum_le_sum fun i hi => pow_le_pow_left₀ (hd i hi) (e i hi) 2
  rw [sum_const, nsmul_eq_mul, h] at a
  norm_num at a
  linarith

theorem two_small (p u : ℝ) (hu : 0 ≤ u) (h : u^3 ≤ p) : u^6 ≤ p^2 := by
  rw [show 6=3*2 by decide, pow_mul]
  exact pow_le_pow_left₀ (pow_nonneg hu _) h _

theorem conditional_tail (n p z : ℝ) (hn : 0 ≤ n) (hp : 0 ≤ p) (hz : z ≤ 1/2) :
    p*n/8-(1-z)*p*n/2 ≤ -p*n/8 := by
  nlinarith [mul_le_mul_of_nonneg_right hz (mul_nonneg hp hn)]

theorem coarse_boundary (d a k e f : ℝ) (hd : d ≤ a) (hk : k ≤ a/2)
    (he : a ≤ e) (hf : e-k ≤ f) : d/2 ≤ f := by linarith

#print axioms half_density
#print axioms reflected_second
#print axioms reflected_insert
#print axioms unnormalised_tail
#print axioms coupling_budget
#print axioms positive_full
#print axioms gauge_path
#print axioms loop_based
#print axioms left_ear
#print axioms right_ear
#print axioms independent_slot
#print axioms gram_singular
#print axioms five_paths
#print axioms singular_test
#print axioms sign_distance
#print axioms gram_add
#print axioms gram_corrector
#print axioms difference_corrector
#print axioms difference_squared
#print axioms difference_dot
#print axioms quadratic_ball
#print axioms quadratic_contract
#print axioms mean_scalar
#print axioms face_loss
#print axioms smoothing_fee
#print axioms chart_norm
#print axioms chart_slope
#print axioms quantized_gap
#print axioms assigned_edge
#print axioms edge_chain
#print axioms path_cost
#print axioms thinning
#print axioms disjoint_rows
#print axioms fee_sum
#print axioms accepted_upper
#print axioms density_budget
#print axioms accepted_common
#print axioms frame_norm
#print axioms right_rescale
#print axioms amplitude_slope
#print axioms common_box
#print axioms jacobian_pair
#print axioms volume_ratio
#print axioms discard_tail
#print axioms translate_average
#print axioms last_linear
#print axioms last_remainder
#print axioms last_tolerance
#print axioms last_scale
#print axioms centre_diameter
#print axioms six_faces
#print axioms two_small
#print axioms conditional_tail
#print axioms coarse_boundary

end Twins212
