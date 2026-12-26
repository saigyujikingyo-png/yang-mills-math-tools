import Mathlib.LinearAlgebra.Matrix.Rank
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Discrete and scalar audits for NO. No analytic or physical limit is postulated. -/
noncomputable section
namespace Holonomy213

open Finset Matrix

section Geometry

theorem width_one_excess (h a : ℕ) (hh : 1 ≤ h) :
    (3*h-2)*a = 3*((h-1)*a)+a := by
  rw [← Nat.mul_assoc 3 (h-1), ← Nat.succ_mul]
  congr 1
  omega

theorem exact_deletion (h a lost : ℕ) (hh : 1 ≤ h)
    (hcap : (3*h-2)*a ≤ 3*((h-1)*a)+lost) : a ≤ lost := by
  rw [width_one_excess h a hh] at hcap
  omega

theorem width_two_rows (h a : ℕ) (hh : 1 ≤ h) :
    2*((3*h-2)*a)+(3*h-1)*a = (9*h-5)*a := by
  rw [← Nat.mul_assoc 2, ← Nat.add_mul]
  congr 1
  omega

theorem width_two_slots (h a : ℕ) (hh : 1 ≤ h) :
    2*((h-1)*a)+(3*h-2)*a = (5*h-4)*a := by
  rw [← Nat.mul_assoc 2, ← Nat.add_mul]
  congr 1
  omega

theorem positive_grid_sizes (n : ℕ) (hn : 12 ≤ n) :
    ∃ i j : ℕ, n = 4*i + 5*j := by
  obtain ⟨j, hj⟩ : ∃ j : ℕ, n % 4 = j := ⟨_, rfl⟩
  refine ⟨(n-5*j)/4, j, ?_⟩
  omega

theorem temporal_sizes (n : ℕ) (hn : 2 ≤ n) :
    ∃ i j : ℕ, n = 2*i + 3*j := by
  refine ⟨(n-3*(n%2))/2, n%2, ?_⟩
  omega

theorem certificate_rank {m n : ℕ} (Q : Matrix (Fin m) (Fin n) ℝ)
    (hq : (Q*Qᵀ).det ≠ 0) : Q.rank = m := by
  have a := rank_of_isUnit (Q*Qᵀ) ((isUnit_iff_isUnit_det _).mpr (isUnit_iff_ne_zero.mpr hq))
  have b := rank_mul_le_left Q Qᵀ
  rw [a, Fintype.card_fin] at b
  have c := rank_le_height Q
  exact le_antisymm c b

theorem five_paths (Q : Matrix (Fin 4) (Fin 5) ℝ) :
    (Qᵀ * Q).det = 0 := by
  by_contra h
  have a := rank_of_isUnit (Qᵀ*Q) ((isUnit_iff_isUnit_det _).mpr (isUnit_iff_ne_zero.mpr h))
  have b := (rank_mul_le_left Qᵀ Q).trans (rank_le_width Qᵀ)
  rw [a, Fintype.card_fin] at b
  omega

theorem projected_four (Q : Matrix (Fin 3) (Fin 4) ℝ) :
    (Qᵀ * Q).det = 0 := by
  by_contra h
  have a := rank_of_isUnit (Qᵀ*Q) ((isUnit_iff_isUnit_det _).mpr (isUnit_iff_ne_zero.mpr h))
  have b := (rank_mul_le_left Qᵀ Q).trans (rank_le_width Qᵀ)
  rw [a, Fintype.card_fin] at b
  omega

section Gauge

variable {G : Type} [Group G]

theorem path_product (a b c x y : G) :
    (a*x*b⁻¹)*(b*y*c⁻¹) = a*(x*y)*c⁻¹ := by simp [mul_assoc]

theorem fixed_bridge (g h x : G) : g⁻¹*(g*x*h⁻¹)*h = x := by simp [mul_assoc]

theorem plaquette (a b c d x y z w : G) :
    (a*x*b⁻¹)*(b*y*c⁻¹)*(d*z*c⁻¹)⁻¹*(a*w*d⁻¹)⁻¹ =
    a*(x*y*z⁻¹*w⁻¹)*a⁻¹ := by simp [mul_assoc]

theorem single_slot (u v w p : G) :
    u*(u⁻¹*p*w*v)*v⁻¹*w⁻¹ = p := by simp [mul_assoc]

theorem change_end (u v a c p q : G) :
    (p*u)*c*(q*v)⁻¹*a⁻¹ = p*(u*c*v⁻¹*a⁻¹)*(a*q*a⁻¹)⁻¹ := by simp [mul_assoc]

theorem triangle_inverse (g e y : G) : g*(g⁻¹*e*y)*y⁻¹ = e := by simp [mul_assoc]

theorem electric_increment (a b u v g h : G) :
    (a*u*b⁻¹)*(a*g*v*(b*h)⁻¹)⁻¹ =
    a*(u*h*v⁻¹*g⁻¹)*a⁻¹ := by simp [mul_assoc]

theorem detour_shared (x y z g : G) : (x*g)*(y*g)⁻¹*z = x*y⁻¹*z := by simp [mul_assoc]

theorem cylinder_step (u v x y : G) : (x*v*y⁻¹*u⁻¹)*u = x*v*y⁻¹ := by simp [mul_assoc]

end Gauge

theorem local_left_row (p q u v : ℝ) : p*u-p*v+q*v = p*u+(q-p)*v := by ring

theorem remove_head (p q u v : ℝ) (eq : p = q) :
    (p*u-p*v)+q*v = p*u := by rw [eq]; ring

theorem conjugated_row (p q u v : ℝ) (eq : p*v = q) :
    (p*u-p*v)+q = p*u := by linarith

theorem stereo_unit (t : ℝ) (ht : 0 ≤ t) :
    ((1-t)/(1+t))^2 + 4*t/(1+t)^2 = 1 := by
  have h : 1+t ≠ 0 := by positivity
  field_simp
  ring

theorem stereo_difference (p q x : ℝ) (hp : 0 ≤ p) (hq : 0 ≤ q) :
    1 - ((1-p)*(1-q)+4*x)/((1+p)*(1+q)) = 2*(p+q-2*x)/((1+p)*(1+q)) := by
  have a : 0 < 1+p := by positivity
  have b : 0 < 1+q := by positivity
  field_simp
  ring

theorem projected_loss (g a b c e : ℝ)
    (hg : g = 1-e*c) : g-(1-e*a)*(1-e*b) = e*(a+b-c-e*a*b) := by rw [hg]; ring

theorem loss_error (x y h k : ℝ) (hk : 0 ≤ k) (e : |x-y| ≤ h) :
    |k*x-k*y| ≤ k*h := by
  rw [← mul_sub, abs_mul, abs_of_nonneg hk]
  exact mul_le_mul_of_nonneg_left e hk

end Geometry

section FourCorners

variable {ι κ : Type}

theorem square_average (s : Finset ι) (w f : ι → ℝ) (hw : ∀ i ∈ s, 0 ≤ w i)
    (hone : ∑ i ∈ s, w i = 1) :
    (∑ i ∈ s, w i*f i)^2 ≤ ∑ i ∈ s, w i*(f i)^2 := by
  let m := ∑ i ∈ s, w i*f i
  have aux : 0 ≤ ∑ i ∈ s, w i*(f i - m)^2 :=
    sum_nonneg fun i hi => mul_nonneg (hw i hi) (sq_nonneg _)
  have e : (∑ i ∈ s, w i*(f i-m)^2) =
      (∑ i ∈ s, w i*(f i)^2) - 2*(∑ i ∈ s, w i*f i)*m + (∑ i ∈ s, w i)*m^2 := by
    calc
      _ = ∑ i ∈ s, (w i*(f i)^2-2*((w i*f i)*m)+w i*m^2) :=
        sum_congr rfl fun i _ => by ring
      _ = _ := by
        rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, ← sum_mul, ← sum_mul]
        ring
  rw [e, hone] at aux
  dsimp [m] at aux
  linarith

theorem weighted_exchange (s : Finset ι) (t : Finset κ) (p : ι → ℝ) (q : κ → ℝ)
    (f : ι → κ → ℝ) :
    (∑ i ∈ s, p i*(∑ j ∈ t, q j*f i j)) =
    (∑ j ∈ t, q j*(∑ i ∈ s, p i*f i j)) := by
  simp_rw [mul_sum]
  rw [sum_comm]
  apply sum_congr rfl
  intro j _
  exact sum_congr rfl fun i _ => by ring

theorem common_column (s : Finset ι) (p : ι → ℝ) (f : ι → ℝ) :
    (∑ i ∈ s, p i*f i)^2 = ∑ i ∈ s, p i*(∑ k ∈ s, p k*(f i*f k)) := by
  rw [sq, sum_mul]
  apply sum_congr rfl
  intro i _
  rw [mul_sum, mul_sum]
  exact sum_congr rfl fun k _ => by ring

theorem four_corners (s : Finset ι) (t : Finset κ) (p : ι → ℝ) (q : κ → ℝ)
    (f : ι → κ → ℝ) (hp : ∀ i ∈ s, 0 ≤ p i) (hq : ∀ j ∈ t, 0 ≤ q j)
    (ps : ∑ i ∈ s, p i = 1) (qt : ∑ j ∈ t, q j = 1) :
    (∑ i ∈ s, p i*(∑ j ∈ t, q j*f i j))^4 ≤
    ∑ i ∈ s, p i*(∑ k ∈ s, p k*(∑ j ∈ t, q j*(f i j*f k j))^2) := by
  let c := fun i k => ∑ j ∈ t, q j*(f i j*f k j)
  have e : (∑ j ∈ t, q j*(∑ i ∈ s, p i*f i j)^2) =
      ∑ i ∈ s, p i*(∑ k ∈ s, p k*c i k) := by
    simp_rw [common_column s p]
    rw [weighted_exchange t s]
    apply sum_congr rfl
    intro i _
    exact congrArg (p i * ·) (weighted_exchange t s q p (fun j k => f i j*f k j))
  have lo := square_average t q (fun j => ∑ i ∈ s, p i*f i j) hq qt
  rw [e] at lo
  rw [weighted_exchange s t, show 4 = 2*2 by decide, pow_mul]
  refine (pow_le_pow_left₀ (sq_nonneg _) lo 2).trans ?_
  refine (square_average s p (fun i => ∑ k ∈ s, p k*c i k) hp ps).trans ?_
  exact sum_le_sum fun i hi =>
    mul_le_mul_of_nonneg_left (square_average s p (c i) hp ps) (hp i hi)

theorem bounded_integral (s : Finset ι) (w f : ι → ℝ) (b : ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hf : ∀ i ∈ s, f i ≤ b) :
    (∑ i ∈ s, w i*f i) ≤ (∑ i ∈ s, w i)*b := by
  rw [sum_mul]
  exact sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (hf i hi) (hw i hi)

theorem positive_stratum (a p b : ℝ) (hp : 1/2 ≤ p) (hb : 0 < b)
    (h : p ≤ 1/4+a*b) : 1/(4*b) ≤ a := by
  exact (div_le_iff₀ (by positivity : 0 < 4*b)).mpr (by linarith)

theorem many_bases (p m : ℝ) (hm : 3/4 ≤ m)
    (bound : m ≤ 1/2*(1-p)+p) : 1/2 ≤ p := by linarith

theorem stratum_product (d e f g l k : ℝ) (hl : 0 ≤ l)
    (hd : 0 < d) (he : 0 < e) (hk : 1 ≤ k)
    (h₁ : d ≤ k*l) (h₂ : e ≤ k*l) (h₃ : l ≤ f) (h₄ : l ≤ g) :
    1/k^2 ≤ min 1 ((f*g)/(d*e)) := by
  have kk : 0 < k := by linarith
  have pos : 0 < k^2 := by positivity
  refine le_min ((div_le_one pos).mpr (by nlinarith)) ?_
  rw [div_le_div_iff₀ pos (mul_pos hd he)]
  have a := mul_le_mul h₁ h₂ he.le (mul_nonneg kk.le hl)
  have b := mul_le_mul h₃ h₄ hl (hl.trans h₃)
  nlinarith [mul_le_mul_of_nonneg_right b (sq_nonneg k)]

theorem retained_mass (p q v k : ℝ) (hp : 1/4 ≤ p) (hq : 1/4 ≤ q)
    (hk : 0 < k) (hv : 1/k^2 ≤ v) : 1/(16*k^2) ≤ p*q*v := by
  rw [show 1/(16*k^2) = (1/4:ℝ)*(1/4)*(1/k^2) by field_simp; ring]
  exact mul_le_mul (mul_le_mul hp hq (by norm_num) (by linarith))
    hv (by positivity) (mul_nonneg (by linarith) (by linarith))

theorem common_part (a b m : ℝ) (hm : 0 < m) (ha : a ≤ m) (hb : a ≤ b) :
    a/m ≤ min 1 (b/m) := le_min ((div_le_one hm).mpr ha)
      (div_le_div_of_nonneg_right hb hm.le)

theorem ordered_glue (x y a b : ℝ) (hx : x ≤ a) (hy : x ≤ b) (hh : 0 ≤ y) :
    x*y ≤ min (a*y) (b*y) :=
  le_min (mul_le_mul_of_nonneg_right hx hh) (mul_le_mul_of_nonneg_right hy hh)

theorem wall_deficit (h n : ℕ) :
    (2*(h-1)+1)*n = 2*(h-1)*n+n := by rw [add_mul, one_mul]

end FourCorners

section Tubes

theorem four_term (p q r s a b c d : ℝ)
    (h : |p-q| ≤ a) (i : |q-r| ≤ b) (j : |r-s| ≤ c) (k : |s| ≤ d) :
    |p| ≤ a+b+c+d := by
  have t := abs_sub_le p q r
  have u := abs_sub_le p r s
  have v := abs_sub_le p s 0
  simp only [sub_zero] at v
  linarith

theorem tube_telescope (f : ℕ → ℝ) (n : ℕ) (a : ℝ)
    (h : ∀ i < n, abs (f i - f (i+1)) ≤ a) :
    abs (f 0 - f n) ≤ n*a := by
  induction n with
  | zero => simp
  | succ n ih =>
    have b := h n (by omega)
    have u := ih fun i hi => h i (by omega)
    rw [Nat.cast_succ]
    linarith [abs_sub_le (f 0) (f n) (f (n+1))]

theorem cap_gap (a b e : ℝ) (he : 0 < e) (h : |a-e| ≤ e/32) (k : |b| ≤ e/32) :
    e/2 < abs (a-b) := by
  have m := (abs_le.mp h).1
  linarith [le_abs_self (a-b), le_abs_self b]

theorem side_error (a b e : ℝ) (ha : 0 ≤ a) (he : 0 < e)
    (aa : a ≤ e/32) (bb : b^2 ≤ a^2+e^2/1024) : b ≤ e/16 := by
  nlinarith [pow_le_pow_left₀ ha aa 2]

theorem cylinder_conflict (a e d : ℝ) (hd : 0 < d) (he : 0 < e)
    (upper : a ≤ d*(4*(e/(16*d)))) (lower : e/2 < a) : False := by
  rw [show d*(4*(e/(16*d))) = e/4 by field_simp; ring] at upper
  linarith

theorem tube_slots (d : ℕ) : 4*(d+1)+3*d = 7*d+4 := by omega

theorem gauge_tree_fee (a b c : ℝ) : (a+b+c)^2 ≤ 3*(a^2+b^2+c^2) := by
  nlinarith [sq_nonneg (a-b), sq_nonneg (b-c), sq_nonneg (c-a)]

theorem perturbed_action (a b : ℝ) : (a+b)^2 ≤ 2*a^2+2*b^2 := by
  nlinarith [sq_nonneg (a-b)]

theorem conditional_tail (n p z : ℝ) (hn : 0 ≤ n) (hp : 0 ≤ p) (hz : z ≤ 1/2) :
    p*n/8-(1-z)*p*n/2 ≤ -p*n/8 := by
  nlinarith [mul_le_mul_of_nonneg_right hz (mul_nonneg hp hn)]

theorem tail_product (p n c : ℝ) (hp : 0 ≤ p) (hc : c ≤ 1/2) (hn : 0 ≤ n) :
    (1-c)*p*n/2 ≥ p*n/4 := by
  nlinarith [mul_le_mul_of_nonneg_right hc (mul_nonneg hp hn)]

end Tubes

section Covers

theorem path_charge (height m j bad : ℕ) (h : height ≤ m)
    (cover : m ≤ 4*(2*j+bad)) (small : 16*j < height) : m ≤ 8*bad := by omega

theorem site_thinning (m bad k : ℕ) (h : m ≤ 8*bad) (pack : bad ≤ 25*k) :
    m ≤ 200*k := by omega

theorem plane_count (m low r s : ℕ) (hl : low ≤ m)
    (h : (m-low)*r ≤ 16*s) (small : 32*s < m*r) : m < 2*low := by
  have a := Nat.sub_mul m low r
  have b := Nat.mul_le_mul_right r hl
  by_contra! q
  have c := Nat.mul_le_mul_right r q
  rw [Nat.mul_assoc] at c
  omega

theorem bin_width (a b l w : ℝ) (ha : l ≤ a) (hb : l ≤ b)
    (ea : a ≤ l+w) (eb : b ≤ l+w) : |a-b| ≤ w :=
  abs_le.mpr ⟨by linarith, by linarith⟩

theorem scaled_action (a b x y B u : ℝ) (hB : 0 < B)
    (hx : x = B*(1-|a|)) (hy : y = B*(1-|b|)) (gap : |x-y| ≤ u) :
    abs (|a|-|b|) ≤ u/B := by
  rw [le_div_iff₀ hB, mul_comm, ← abs_of_pos hB, ← abs_mul]
  rw [hx, hy, show B*(1-|a|)-B*(1-|b|) = -(B*(|a|-|b|)) by ring, abs_neg] at gap
  exact gap

theorem geometric_penalty (p bad c k cost : ℝ) (hc : 0 < c) (hk : 0 < k)
    (upper : (p-bad)*(c*k) ≤ cost) : p ≤ bad+cost/(c*k) := by
  linarith [(le_div_iff₀ (mul_pos hc hk)).mpr upper]

theorem shared_chart (a b x : ℝ) : (a-x)^2+(b-x)^2 ≤
    2*((a-b)^2+2*(b-x)^2) := by nlinarith [sq_nonneg (a-2*b+x), sq_nonneg (b-x)]

theorem two_sources (a b : ℝ) : 2*a*b ≤ a^2+b^2 := by nlinarith [sq_nonneg (a-b)]

theorem translated_mass (s : Finset ℕ) (f : ℕ → ℝ) (w c : ℝ)
    (hw : 0 ≤ w) (h : (s.card:ℝ)*c ≤ ∑ i ∈ s, f i) :
    (s.card:ℝ)*(w*c) ≤ ∑ i ∈ s, w*f i := by
  rw [← mul_sum]
  calc
    _ = w*((s.card:ℝ)*c) := by ring
    _ ≤ _ := mul_le_mul_of_nonneg_left h hw

theorem local_ratio (p e c x : ℝ) (hx : 0 ≤ x)
    (h : c*(p-e) ≤ x) : c*max (p-e) 0 ≤ x := by
  rcases le_total (p-e) 0 with k | k
  · simp [max_eq_right k, hx]
  · simpa [max_eq_left k] using h

end Covers

section Chairs

theorem oriented_cube (u v x y z : ℝ) :
    -u+v+x+y+z+(u-v-x-y-z) = 0 := by ring

theorem four_cycle (a b c : ℝ) :
    ∃ x y z : ℝ, 0-x = a ∧ x-y = b ∧ y-z = c ∧ z-0 = -(a+b+c) := by
  refine ⟨-a, -a-b, -a-b-c, ?_⟩
  constructor
  · ring
  constructor
  · ring
  constructor <;> ring

theorem chair_derivative (u du v dv t : ℝ) :
    ((u+t*du)+(v+t*dv))^2 / 2 =
    (u+v)^2/2+t*((u+v)*(du+dv))+t^2*(du+dv)^2/2 := by ring

theorem patch_capacity :
    (6 + 7*(1+3*3) + 1 : ℕ) = 7*11 ∧ (3*(6+7*3) : ℕ) = 81 := by decide

theorem mixed_patch_count (n k : ℕ) (h : n+k = 77) (hn : 0 < n) (hk : 0 < k) :
    n ≤ 76 ∧ k ≤ 76 := by omega

theorem wall_group_count (n : ℕ) (hn : 4 ≤ n) :
    2*3*n+3+3*3*n < 2*3*n+10*n := by omega

theorem patch_charge (height m j bad : ℕ) (h : height ≤ m)
    (cover : m ≤ 4*(25*j+bad)) (small : 200*j < height) : m ≤ 8*bad := by omega

theorem patch_thinning (m bad k : ℕ) (h : m ≤ 8*bad) (pack : bad ≤ 81*k) :
    m ≤ 648*k := by omega

theorem two_chairs (left right middle p q : ℝ)
    (h : abs (left-middle) ≤ p) (k : abs (right-middle) ≤ q) :
    abs (left-right) ≤ p+q := by
  rw [abs_sub_comm right middle] at k
  exact (abs_sub_le left middle right).trans (add_le_add h k)

theorem chair_pair_angle (t : ℝ) :
    t+t+(-t)+(-t)+0+0 = 0 ∧ t + (-t) = 0 := by constructor <;> ring

theorem squared_reports (a b e : ℝ) (ha : |a| ≤ 1) (hb : |b| ≤ 1)
    (h : abs (|a|-|b|) ≤ e) : abs ((1-a^2)-(1-b^2)) ≤ 2*e := by
  rw [show (1-a^2)-(1-b^2) = (|b|-|a|)*(|b|+|a|) by
        rw [mul_comm (|b|-|a|), ← sq_sub_sq, sq_abs, sq_abs]; ring,
      abs_mul, abs_sub_comm |b| |a|, abs_of_nonneg (add_nonneg (abs_nonneg b) (abs_nonneg a))]
  have he := (abs_nonneg _).trans h
  nlinarith [mul_le_mul h (show |b|+|a| ≤ (2:ℝ) by linarith) (by positivity) he]

theorem additive_residual (a b c d : ℝ) :
    (a+b+c+d)^2 ≤ 4*(a^2+b^2+c^2+d^2) := by
  nlinarith [sq_nonneg (a-b), sq_nonneg (a-c), sq_nonneg (a-d),
              sq_nonneg (b-c), sq_nonneg (b-d), sq_nonneg (c-d)]

end Chairs

section Precision

theorem interval_cost (j h e l x : ℝ) (a : e*j ≤ h) (b : x ≤ l+e*j) : x ≤ l+h :=
  b.trans (by linarith)

theorem weighted_letter {ι : Type} [DecidableEq ι] (s : Finset ι)
    (p f : ι → ℝ) (hp : ∀ i ∈ s, 0 ≤ p i) (hf : ∀ i ∈ s, 0 ≤ f i)
    (k : ι) (hk : k ∈ s) : p k*f k ≤ ∑ i ∈ s, p i*f i :=
  single_le_sum (fun i hi => mul_nonneg (hp i hi) (hf i hi)) hk

theorem tube_width (q x y d : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (hd : 0 ≤ d) (hsmall : d ≤ 1) (h : |x-y| ≤ 2*d)
    (hq : |q-x^2/2| ≤ d) :
    abs (q-y^2/2) ≤ 3*d+2*d*y := by
  have a : x+y ≤ 2*y+2*d := by linarith [(abs_le.mp h).2]
  have b : abs (x^2/2-y^2/2) ≤ 2*d*y+2*d^2 := by
    rw [show x^2/2-y^2/2 = (x-y)*(x+y)/2 by ring,
        abs_div, abs_mul, abs_of_nonneg (add_nonneg hx hy)]
    norm_num
    nlinarith [mul_le_mul h a (add_nonneg hx hy) (by positivity)]
  linarith [abs_sub_le q (x^2/2) (y^2/2), mul_le_mul_of_nonneg_left hsmall hd]

theorem tube_coercive (q y d : ℝ) (hy : 0 ≤ y) (hsmall : d ≤ 1)
    (h : abs (q-y^2/2) ≤ 3*d+2*d*y) : y^2/4-7 ≤ q := by
  nlinarith [(abs_le.mp h).1, mul_le_mul_of_nonneg_right hsmall hy, sq_nonneg (y-4)]

theorem tube_excess_power (m k a : ℕ) (h : m = 3*k+a) (d : ℝ) (hd : 0 < d) :
    d^m / (d^3)^k = d^a := by
  rw [h, pow_add, pow_mul]
  have hh : (d^3)^k ≠ 0 := by positivity
  field_simp

theorem cost_interpolation (x n a c D : ℝ) (hc : 0 < c) (hD : 0 ≤ D)
    (h : x ≤ -c*n) (k : x ≤ D*n-a/2) :
    (2*D+2*c)*x ≤ -(c^2*n + c*a/2) - c*D*n := by
  have t := mul_le_mul_of_nonneg_left h (show 0 ≤ 2*D+c by linarith)
  have u := mul_le_mul_of_nonneg_left k hc.le
  linarith

theorem conditional_cost (p bad delta : ℝ) (hp : 0 < p)
    (h : bad ≤ delta*p) : bad/p ≤ delta := (div_le_iff₀ hp).mpr h

end Precision

section Schedules

theorem first_change {α : Type} (f : ℕ → α) (n : ℕ) (h : f 0 ≠ f n) :
    ∃ i < n, f i ≠ f (i+1) ∧ ∀ j < i, f j = f (j+1) := by
  classical
  have a : ∃ i < n, f i ≠ f (i+1) := by
    by_contra! hs
    apply h
    clear h
    induction n with
    | zero => rfl
    | succ n ih =>
      exact (ih fun i hi => hs i (by omega)).trans (hs n (by omega))
  have b := Nat.find_spec a
  refine ⟨Nat.find a, b.1, b.2, ?_⟩
  intro j hj
  by_contra w
  have c := Nat.find_min' a (show j < n ∧ f j ≠ f (j+1) from ⟨hj.trans b.1, w⟩)
  omega

theorem distinct_schedule (a b e : ℝ) (he : 0 < e) (ha : 3*e/4 ≤ a)
    (hb : b ≤ e/8) : e/4 < abs (a-b) := by
  linarith [le_abs_self (a-b)]

theorem count_anchors {ι : Type} (s : Finset ι) (p : ι → ℝ) (a : ℝ)
    (h : ∀ i ∈ s, p i ≤ a) :
    (∑ i ∈ s, p i) ≤ (s.card:ℝ)*a := by
  simpa using sum_le_sum h

theorem schedule_probability (p q a : ℝ) (hp : 0 < p) (h : q ≤ a/p) :
    p*q ≤ a := by rw [mul_comm]; exact (le_div_iff₀ hp).mp h

theorem gate_rescaling (p q z e : ℝ) (hp : 0 < p) (hq : z ≤ p)
    (he : 0 ≤ e) (ha : q ≤ z*e) : q/p ≤ e := by
  rw [div_le_iff₀ hp, mul_comm]
  exact ha.trans (mul_le_mul_of_nonneg_right hq he)

theorem fixed_column (u v z : ℝ) (hu : 0 ≤ u) :
    u * min v z = min (u*v) (u*z) := by
  rcases le_total v z with h | h
  · rw [min_eq_left h, min_eq_left (mul_le_mul_of_nonneg_left h hu)]
  · rw [min_eq_right h, min_eq_right (mul_le_mul_of_nonneg_left h hu)]

end Schedules

#print axioms width_one_excess
#print axioms exact_deletion
#print axioms width_two_rows
#print axioms width_two_slots
#print axioms positive_grid_sizes
#print axioms temporal_sizes
#print axioms certificate_rank
#print axioms five_paths
#print axioms projected_four
#print axioms path_product
#print axioms fixed_bridge
#print axioms plaquette
#print axioms single_slot
#print axioms change_end
#print axioms triangle_inverse
#print axioms electric_increment
#print axioms detour_shared
#print axioms cylinder_step
#print axioms local_left_row
#print axioms remove_head
#print axioms conjugated_row
#print axioms stereo_unit
#print axioms stereo_difference
#print axioms projected_loss
#print axioms loss_error
#print axioms square_average
#print axioms weighted_exchange
#print axioms common_column
#print axioms four_corners
#print axioms bounded_integral
#print axioms positive_stratum
#print axioms many_bases
#print axioms stratum_product
#print axioms retained_mass
#print axioms common_part
#print axioms ordered_glue
#print axioms wall_deficit
#print axioms four_term
#print axioms tube_telescope
#print axioms cap_gap
#print axioms side_error
#print axioms cylinder_conflict
#print axioms tube_slots
#print axioms gauge_tree_fee
#print axioms perturbed_action
#print axioms conditional_tail
#print axioms tail_product
#print axioms path_charge
#print axioms site_thinning
#print axioms plane_count
#print axioms bin_width
#print axioms scaled_action
#print axioms geometric_penalty
#print axioms shared_chart
#print axioms two_sources
#print axioms translated_mass
#print axioms local_ratio
#print axioms oriented_cube
#print axioms four_cycle
#print axioms chair_derivative
#print axioms patch_capacity
#print axioms mixed_patch_count
#print axioms wall_group_count
#print axioms patch_charge
#print axioms patch_thinning
#print axioms two_chairs
#print axioms chair_pair_angle
#print axioms squared_reports
#print axioms additive_residual
#print axioms interval_cost
#print axioms weighted_letter
#print axioms tube_width
#print axioms tube_coercive
#print axioms tube_excess_power
#print axioms cost_interpolation
#print axioms conditional_cost
#print axioms first_change
#print axioms distinct_schedule
#print axioms count_anchors
#print axioms schedule_probability
#print axioms gate_rescaling
#print axioms fixed_column

end Holonomy213
