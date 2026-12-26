import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Group
import Mathlib.Tactic.Ring

noncomputable section
namespace Flats219
open Finset
variable {ι κ : Type*}

section Transport
variable {G : Type*} [Group G]

def edge (a b p q : G) : Prop := p * b = a * q

theorem edge_inv (a b p q : G) (h : edge a b p q) :
    edge a⁻¹ b⁻¹ q p := by
  unfold edge at *
  calc
    q * b⁻¹ = a⁻¹ * (a * q) * b⁻¹ := by group
    _ = a⁻¹ * p := by rw [← h]; group

theorem edge_join (a b c d p q r : G) (h : edge a b p q) (e : edge c d q r) :
    edge (a*c) (b*d) p r := by
  unfold edge at *
  rw [← mul_assoc, h, mul_assoc, e, mul_assoc]

theorem edge_layers (a b c p q r s : G) (h : edge a b p q) (e : edge b c r s) :
    edge a c (p*r) (q*s) := by
  unfold edge at *
  rw [mul_assoc, e, ← mul_assoc, h, mul_assoc]

theorem edge_reverse (a b p q : G) (h : edge a b p q) :
    edge b a p⁻¹ q⁻¹ := by
  unfold edge at *
  calc
    p⁻¹ * a = p⁻¹ * (a * q) * q⁻¹ := by group
    _ = b * q⁻¹ := by rw [← h]; group

theorem relative (a b p q r s : G) (h : edge a b p q) (e : edge a b r s) :
    edge a a (p*r⁻¹) (q*s⁻¹) :=
  edge_layers a b a p q r⁻¹ s⁻¹ h (edge_reverse a b r s e)

theorem tree_step (a b p q : G) : edge a b p q ↔ q = a⁻¹ * p * b := by
  unfold edge
  constructor
  · intro h
    rw [mul_assoc, h]
    group
  · intro h
    rw [h]
    group

theorem relative_iff (a b p q r s : G) (e : edge a b r s) :
    edge a b p q ↔ edge a a (p*r⁻¹) (q*s⁻¹) := by
  refine ⟨fun h => relative a b p q r s h e, fun h => ?_⟩
  simpa [mul_assoc] using edge_layers a a b _ _ _ _ h e

theorem gauge (a b p q u v x y : G) (h : edge a b p q) :
    edge (u*a*v⁻¹) (x*b*y⁻¹) (u*p*x⁻¹) (v*q*y⁻¹) := by
  unfold edge at *
  calc
    _ = u * (p*b) * y⁻¹ := by group
    _ = _ := by rw [h]; group

theorem sign (a b p q z : G) (h : edge a b p q) (hz : z*a = a*z) :
    edge a b (z*p) (z*q) := by
  unfold edge at *
  rw [mul_assoc, h, ← mul_assoc, hz, mul_assoc]

theorem parallel_eq (a b p q r s : G) (h : edge a b p q) (e : edge a b r s)
    (l : p = r) : q = s := by
  rw [(tree_step a b p q).mp h, (tree_step a b r s).mp e, l]

theorem loop_fix (a p : G) : edge a a p p ↔ Commute p a := Iff.rfl

theorem splice (a b p q : G) :
    p * b * q⁻¹ * a⁻¹ = 1 ↔ edge a b p q := by
  unfold edge
  rw [mul_inv_eq_one, mul_inv_eq_iff_eq_mul]

theorem conjugate_chart (a b p q : G) :
    a * (p*b*q⁻¹)⁻¹ = a*q*b⁻¹*p⁻¹ := by group

theorem point_frame (a b p q r s : G) :
    ((p*r⁻¹)*a) * (a*(q*s⁻¹))⁻¹ =
      p * (r⁻¹*a*s*b⁻¹) * p⁻¹ * (p*b*q⁻¹*a⁻¹) := by group

end Transport

section Energy

theorem sq_add (a b : ℝ) : (a+b)^2 ≤ 2*(a^2+b^2) := by nlinarith [sq_nonneg (a-b)]

theorem finite_cs (s : Finset ι) (f : ι → ℝ) :
    (∑ i ∈ s, f i)^2 ≤ (s.card:ℝ) * ∑ i ∈ s, (f i)^2 := by
  simpa using sum_mul_sq_le_sq_mul_sq s (fun _ => (1:ℝ)) f

theorem path_bound (s : Finset ι) (f v : ι → ℝ) (D : ℝ)
    (hd : 0 ≤ D) (h : D ≤ ∑ i ∈ s, f i)
    (e : ∀ i ∈ s, (f i)^2 = 2*v i) :
    D^2 ≤ 2 * s.card * ∑ i ∈ s, v i := by
  calc
    D^2 ≤ (∑ i ∈ s, f i)^2 := by gcongr
    _ ≤ _ := by
      have a := finite_cs s f
      rw [sum_congr rfl e, ← mul_sum] at a
      linarith

theorem sum_slab (s : Finset ι) (a b : ι → ℝ) (h : ℝ)
    (e : ∀ i ∈ s, a i ≤ 2*h*b i) :
    ∑ i ∈ s, a i ≤ 2*h*∑ i ∈ s, b i := by
  rw [mul_sum]
  exact sum_le_sum e

theorem chord_identity (x y z : ℝ) (h : x^2+y^2=1) (e : z^2=1-x^2) :
    (1-x)^2+z^2 = 2*(1-x) ∧ y^2=z^2 := by constructor <;> nlinarith

theorem half_smooth (c m : ℝ) (h : 0 ≤ c) (l : m ≤ 1) :
    2-2*c ≤ 2-2*c*m := by nlinarith

theorem smooth_variance (x y z : ℝ) :
    (x-z)^2+(y-z)^2-2*((x+y)/2-z)^2=(x-y)^2/2 := by ring

theorem pair_transport (d x y : ℝ) (hn : 0 ≤ d) (h : d ≤ x+y) :
    d^2 ≤ 2*(x^2+y^2) := by
  exact (show d^2 ≤ (x+y)^2 by gcongr).trans (sq_add x y)

theorem dct_mode (a b : ℝ) : (a-b)^2 = a^2+b^2-2*a*b := by ring

theorem weighted_osc (s : Finset ι) (f g : ι → ℝ) :
    (∑ i ∈ s, f i * g i)^2 ≤ (∑ i ∈ s, f i^2) * ∑ i ∈ s, g i^2 :=
  sum_mul_sq_le_sq_mul_sq s f g

theorem shell_max (i j : ℕ) : max i j ^ 2 ≤ i^2+j^2 := by
  rcases le_total i j with h | h
  · simp [max_eq_right h]
  · simp [max_eq_left h]

theorem shell_count (n : ℕ) : (n+1)^2 - n^2 = 2*n+1 := by
  have h : (n+1)^2 = n^2 + (2*n+1) := by ring
  rw [h, Nat.add_sub_cancel_left]

theorem local_sup (x m a b : ℝ) (h : (x-m)^2 ≤ a) (e : m^2 ≤ b) :
    x^2 ≤ 2*(a+b) := by
  nlinarith [sq_add (x-m) m]

theorem one_sign (x y : ℝ) (hx : x^2 > 1/4) (hy : y^2 > 1/4)
    (d : (x-y)^2 ≤ 1) : 0 < x*y := by
  by_contra! h
  nlinarith [mul_lt_mul_of_pos_left hy (by linarith : 0 < x^2),
    sq_nonneg (x*y+1/4), sq_nonneg (x+y)]

theorem to_center (x : ℝ) (h : 0 ≤ x) (e : x ≤ 1) :
    2*(1-x) ≤ 2*(1-x^2) := by nlinarith

theorem crossing_cost (p n d b : ℝ) (hn : 0 < n) (hd : n*d < p)
    (h : p ≤ n*b) : d < b := by
  nlinarith

theorem good_fraction (g n t a b : ℝ) (ht : 0 < t) (h : n*t = 2*a)
    (hg : (n-g)*t ≤ b) (hb : b ≤ a) : n ≤ 2*g := by
  nlinarith

theorem mass_count (s : Finset ι) (f : ι → ℝ) (m k : ℝ) (hm : 0 < m)
    (lo : ∀ i ∈ s, m ≤ 2*f i) (hi : ∑ i ∈ s, f i ≤ k*m) :
    (s.card:ℝ) ≤ 2*k := by
  have a := sum_le_sum lo
  rw [sum_const, nsmul_eq_mul, ← mul_sum] at a
  nlinarith

theorem split_count (s : Finset ι) (e : ι → ℝ) (t d : ℝ)
    (h : ∀ i ∈ s, t ≤ e i) (he : ∑ i ∈ s, e i ≤ d) :
    (s.card:ℝ)*t ≤ d := by
  simpa using (sum_le_sum h).trans he

theorem tree_size (s a b c : ℕ) (h : s+a=1+b+2*c) :
    s+a ≤ 1+3*(b+c) := by omega

theorem inverse_log_step (r : ℝ) (h : 0 < r) :
    Real.log ((r+1)/r) ≤ 1/r := by
  have a := Real.log_le_sub_one_of_pos (show 0 < (r+1)/r by positivity)
  have b : (r+1)/r-1 = 1/r := by field_simp; ring
  linarith

theorem shell_upper (r L : ℝ) (h : 0 < r) (l : 0 < L) :
    r*(1/(r*L))^2 = 1/(r*L^2) := by field_simp

theorem phase_increment (a b u v : ℝ) (h : (a-b)^2 ≤ u) (e : (b-v)^2 ≤ u) :
    (a-v)^2 ≤ 4*u := by
  nlinarith [sq_add (a-b) (b-v)]

theorem patch_budget (A R k B : ℝ) (h : A ≤ R^6 * k / B) (hb : 0 < B)
    (hk : 0 < k) : B*A/k ≤ R^6 := by
  rw [le_div_iff₀ hb] at h
  rw [div_le_iff₀ hk]
  linarith

theorem extra_cost (a b c d : ℝ) (h : a ≤ 2*b+2*c) (e : c ≤ d) :
    a ≤ 2*(b+d) := by linarith

end Energy

section Prob

theorem joint_flip (a b c d : ℝ) (h : 0 < a) (i : 0 < b) (j : 0 < c) (k : 0 < d) :
    Real.log ((a*b)/(c*d)) =
      Real.log a+Real.log b-Real.log c-Real.log d := by
  rw [Real.log_div (by positivity) (by positivity),
      Real.log_mul (by positivity) (by positivity), Real.log_mul (by positivity) (by positivity)]
  ring

theorem tail_sub (p a v : ℝ) (h : a ≤ 1) (l : 0 < v) (e : v*p ≤ a) :
    p ≤ 1/v := (le_div_iff₀ l).mpr (by linarith)

theorem wall_ratio (p x y z : ℝ) (hp : 0 < p) (hx : 0 < x) (hy : 0 < y) (hz : 0 < z)
    (a : ℝ) (h1 : |Real.log p| ≤ a) (h2 : |Real.log x| ≤ a)
    (h3 : |Real.log y| ≤ a) (h4 : |Real.log z| ≤ a) :
    |Real.log ((p*z)/(x*y))| ≤ 4*a := by
  rw [joint_flip p z x y hp hz hx hy, abs_le]
  rw [abs_le] at h1 h2 h3 h4
  constructor <;> linarith

theorem exp_branch (l h b q e r : ℝ) (h0 : q ≥ 0) (h1 : l*h ≤ b+q*e)
    (h2 : e ≤ r) : l*h ≤ b+q*r := by nlinarith

theorem branch_entropy (s : Finset ι) (h e : ι → ℝ) (a : ℝ)
    (hs : ∀ i ∈ s, a ≤ h i+e i) :
    ((s.card:ℝ)-1)*a ≤ (∑ i ∈ s, h i)-a+∑ i ∈ s, e i := by
  have b := sum_le_sum hs
  rw [sum_const, nsmul_eq_mul, sum_add_distrib] at b
  linarith

theorem relative_entropy (p q r : ℝ) (hp : 0 < p) (hq : 0 < q) (hr : 0 < r) :
    p * Real.log (p/r) = p*Real.log (p/q)+p*Real.log (q/r) := by
  rw [Real.log_div (by positivity) (by positivity),
      Real.log_div (by positivity) (by positivity),
      Real.log_div (by positivity) (by positivity)]
  ring

theorem point_projection (q x y : ℝ) :
    (x-y)^2*q = x^2*q - 2*x*y*q+y^2*q := by ring

theorem markov_ball (t a n : ℝ) (h : 0 ≤ t) (e : a ≤ n) :
    Real.exp (t*a) ≤ Real.exp (t*n) := by
  exact Real.exp_le_exp.mpr (by nlinarith)

theorem haf (v x : ℝ) (h : 0 ≤ x) (e : x ≤ 2) (l : v = x^2/2) :
    0 ≤ v ∧ v ≤ 2 := by constructor <;> nlinarith

theorem single_axis (x y : ℝ) (a : 1-x^2 = y^2) :
    (1-x)^2+y^2 = 2*(1-x) := by linarith

theorem collision_bound (p q : ℝ) (hp : 0 < p) (hq : 0 < q) :
    0 ≤ p * Real.log (p/q) - p + q := by
  have a := Real.log_le_sub_one_of_pos (show 0 < q/p by positivity)
  rw [Real.log_div (by positivity) (by positivity)] at a
  rw [Real.log_div (by positivity) (by positivity)]
  have b := mul_le_mul_of_nonneg_right a hp.le
  rw [sub_mul, sub_mul, div_mul_cancel₀ _ hp.ne'] at b
  linarith

end Prob

section Rank

variable {τ : Type*}

theorem schur_point (z x y : ℝ) :
    4*z*x*y ≤ |z| * (4*x^2+y^2) := by
  rcases le_total 0 z with h | h
  · rw [abs_of_nonneg h]
    nlinarith [mul_nonneg h (sq_nonneg (2*x-y))]
  · rw [abs_of_nonpos h]
    nlinarith [mul_nonpos_of_nonpos_of_nonneg h (sq_nonneg (2*x+y))]

theorem schur_column (s : Finset ι) (p z f : ι → ℝ) (y : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i)
    (hc : ∑ i ∈ s, p i*|z i| ≤ 2)
    (hy : ∑ i ∈ s, p i*z i*f i = y) :
    y^2 ≤ 2 * ∑ i ∈ s, p i*|z i| *(f i)^2 := by
  have a : ∑ i ∈ s, 4*(p i*z i*f i)*y ≤
           ∑ i ∈ s, (4*(p i*|z i| *(f i)^2)+p i*|z i| *y^2) := by
    refine sum_le_sum (fun i hi => ?_)
    nlinarith [mul_le_mul_of_nonneg_left (schur_point (z i) (f i) y) (hp i hi)]
  rw [← sum_mul, ← mul_sum, hy, sum_add_distrib, ← mul_sum, ← sum_mul] at a
  nlinarith [mul_le_mul_of_nonneg_right hc (sq_nonneg y)]

theorem schur_norm (s : Finset ι) (t : Finset κ)
    (p : ι → ℝ) (q : κ → ℝ) (z : ι → κ → ℝ) (f : ι → ℝ) (g : κ → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hq : ∀ j ∈ t, 0 ≤ q j)
    (hr : ∀ i ∈ s, ∑ j ∈ t, q j*|z i j| ≤ 2)
    (hc : ∀ j ∈ t, ∑ i ∈ s, p i*|z i j| ≤ 2)
    (hv : ∀ j ∈ t, ∑ i ∈ s, p i*z i j*f i = g j) :
    ∑ j ∈ t, q j*(g j)^2 ≤ 4 * ∑ i ∈ s, p i*(f i)^2 := by
  calc
    _ ≤ ∑ j ∈ t, ∑ i ∈ s, 2*(p i*(f i)^2)*(q j*|z i j|) := by
      refine sum_le_sum (fun j hj => ?_)
      have a := mul_le_mul_of_nonneg_left
        (schur_column s p (fun i => z i j) f (g j) hp (hc j hj) (hv j hj)) (hq j hj)
      rw [mul_sum, mul_sum] at a
      refine a.trans_eq (sum_congr rfl (fun i _ => ?_))
      ring
    _ ≤ _ := by
      rw [sum_comm, mul_sum]
      refine sum_le_sum (fun i hi => ?_)
      rw [← mul_sum]
      nlinarith [mul_le_mul_of_nonneg_left (hr i hi)
        (mul_nonneg (hp i hi) (sq_nonneg (f i)))]

theorem parseval_column (s : Finset ι) (u : Finset τ)
    (p z : ι → ℝ) (v : τ → ι → ℝ) (a : τ → ℝ)
    (he : ∀ i ∈ s, z i = ∑ k ∈ u, v k i*a k)
    (hv : ∀ k ∈ u, ∑ i ∈ s, p i*z i*v k i = a k) :
    ∑ i ∈ s, p i*(z i)^2 = ∑ k ∈ u, (a k)^2 := by
  calc
    _ = ∑ i ∈ s, ∑ k ∈ u, (p i*z i)*(v k i*a k) := by
      refine sum_congr rfl (fun i hi => ?_)
      rw [← mul_sum, ← he i hi]
      ring
    _ = _ := by
      rw [sum_comm]
      refine sum_congr rfl (fun k hk => ?_)
      simp only [← mul_assoc, ← sum_mul, hv k hk]
      ring

theorem finite_rank_cost (s : Finset ι) (t : Finset κ) (u : Finset τ)
    (p : ι → ℝ) (q : κ → ℝ) (z : ι → κ → ℝ)
    (v : τ → ι → ℝ) (a : τ → κ → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hq : ∀ j ∈ t, 0 ≤ q j)
    (hr : ∀ i ∈ s, ∑ j ∈ t, q j*|z i j| ≤ 2)
    (hc : ∀ j ∈ t, ∑ i ∈ s, p i*|z i j| ≤ 2)
    (he : ∀ i ∈ s, ∀ j ∈ t, z i j = ∑ k ∈ u, v k i*a k j)
    (hv : ∀ k ∈ u, ∀ j ∈ t, ∑ i ∈ s, p i*z i j*v k i = a k j)
    (hn : ∀ k ∈ u, ∑ i ∈ s, p i*(v k i)^2 = 1) :
    ∑ j ∈ t, q j*(∑ i ∈ s, p i*(z i j)^2) ≤ 4*(u.card:ℝ) := by
  calc
    _ = ∑ j ∈ t, ∑ k ∈ u, q j*(a k j)^2 := by
      refine sum_congr rfl (fun j hj => ?_)
      rw [← mul_sum, parseval_column s u p (fun i => z i j) v (fun k => a k j)
        (fun i hi => he i hi j hj) (fun k hk => hv k hk j hj)]
    _ ≤ ∑ _k ∈ u, (4:ℝ) := by
      rw [sum_comm]
      refine sum_le_sum (fun k hk => ?_)
      have b := schur_norm s t p q z (v k) (a k) hp hq hr hc (hv k hk)
      simpa [hn k hk] using b
    _ = _ := by simp [mul_comm]

theorem bad_margin (s : Finset ι) (p q : ι → ℝ) (m : ∀ i ∈ s, 0 ≤ p i) (h : 2*∑ i ∈ s, p i ≤ ∑ i ∈ s, |q i|) :
    ∑ i ∈ s, p i ≤ ∑ i ∈ s, |p i-q i| := by
  have e : ∑ i ∈ s, |q i| ≤ ∑ i ∈ s, (|p i|+|p i-q i|) := by
    refine sum_le_sum (fun i _ => ?_)
    have a := abs_sub (p i) (p i-q i)
    simpa using a
  rw [sum_add_distrib] at e
  have z : ∑ i ∈ s, |p i| = ∑ i ∈ s, p i := sum_congr rfl (fun i hi => abs_of_nonneg (m i hi))
  linarith

theorem bad_point (p q : ℝ) (h : 2*|q| ≤ p) :
    p ≤ 2*|p-q| := by linarith [le_abs_self q, le_abs_self (p-q)]

theorem good_point (p q b : ℝ) (hp : 0 ≤ p) (h : p ≤ 2*|q|) (hb : b ≤ p) :
    b*p ≤ 4*q^2 := by
  nlinarith [sq_abs q, mul_le_mul_of_nonneg_right hb hp]

theorem trim_sum (x a b c d r u : ℝ)
    (h : x ≤ a+b+c+d) (ha : a ≤ u) (hb : b ≤ u)
    (hc : c ≤ 2*u) (hd : d ≤ 16*r) : x ≤ 4*u+16*r := by linarith

theorem dependence_split (p b m : ℝ) (hp : 0 ≤ p) (h : b ≤ p) (e : p ≤ m) :
    b*p ≤ m^2 := by nlinarith

theorem sign_kernel (a b c d : ℝ) :
    a*b-c*d = (a-c)*b+c*(b-d) := by ring

theorem product_rank (s : Finset ι) (t : Finset κ) (x y : ι → ℝ) (u v : κ → ℝ) :
    (∑ i ∈ s, x i*y i)*(∑ j ∈ t, u j*v j) =
      ∑ i ∈ s, ∑ j ∈ t, (x i*u j)*(y i*v j) := by
  rw [sum_mul]
  refine sum_congr rfl (fun i _ => ?_)
  rw [mul_sum]
  exact sum_congr rfl (fun _ _ => by ring)

theorem normalized_coeff (u v w : ℝ) :
    u*(v-w)^2 = u*v^2+u*w^2-2*u*v*w := by ring

theorem radial_tile (a b c : ℝ) (h : a ≤ b+c) (h1 : 0 ≤ a) :
    a^2 ≤ 2*(b^2+c^2) := pair_transport _ _ _ h1 h

theorem probability_modulus (a b c : ℝ) (h : 0 < a) (e : a ≤ b) (l : b ≤ c) :
    Real.log a ≤ Real.log c := Real.log_le_log h (e.trans l)

theorem power_cut (s : Finset ι) (x : ι → ℝ) (v : ℝ)
    (h : ∀ i ∈ s, v ≤ x i) : (s.card:ℝ)*v ≤ ∑ i ∈ s, x i := by
  simpa using sum_le_sum h

theorem geometric_absorb (u t v e a : ℝ) (hv : 0 ≤ v)
    (ha : a ≤ t-e) (h : u ≤ a*v) :
    u+e*v ≤ t*v := by
  nlinarith

theorem exponent_gap (u a b : ℝ) (h : a < b) (hu : 0 < u) :
    0 < (b-a)*u := by exact mul_pos (by linarith) hu

theorem convolution_cut (a b c d : ℝ) (h : 0 ≤ a) (l : a ≤ b)
    (e : c ≤ d) (m : 0 ≤ d) : a*c ≤ b*d := by nlinarith

theorem cutoff_tail (v b k η : ℝ) (h : k+η*v ≤ b-v) :
    Real.exp (-v)+4*Real.exp (k+η*v-b) ≤ 5*Real.exp (-v) := by
  have a := Real.exp_le_exp.mpr (show k+η*v-b ≤ -v by linarith)
  linarith

theorem sharp_tail (t x y d : ℝ) (ht : 0 < t) (h : x ≤ y-d/t) :
    t*x+d ≤ t*y := by
  rw [le_sub_comm, div_le_iff₀ ht] at h
  linarith

end Rank

section Trim
variable {τ : Type*}

def cut (x : ℝ) : ℝ := if 2 < x then 1 else 0

def mask (x a b : ℝ) : ℝ := (1-cut a)*x*(1-cut b)

def high (x t : ℝ) : ℝ := if t ≤ x then x else 0

theorem cut_nn (r : ℝ) : 0 ≤ cut r := by unfold cut; split <;> norm_num

theorem mask_bound (z r c : ℝ) : |mask z r c| ≤ |z| := by
  simp only [mask, cut]
  split <;> split <;> simp

theorem cut_one (a : ℝ) (h : 2 < a) : cut a = 1 := if_pos h

theorem high_tail (p z t r c : ℝ) (hp : 0 ≤ p) (ht : 0 < t) :
    high p t ≤ cut r*p+cut c*p+2*|p-z|+4*(mask z r c)^2/t := by
  have a : 0 ≤ 4*(mask z r c)^2/t := by positivity
  have b := mul_nonneg (cut_nn r) hp
  have d := mul_nonneg (cut_nn c) hp
  unfold high
  split
  next h =>
    by_cases hr : 2 < r
    · rw [cut_one r hr] at *
      linarith [abs_nonneg (p-z)]
    by_cases hc : 2 < c
    · rw [cut_one c hc] at *
      linarith [abs_nonneg (p-z)]
    rcases le_total p (2*|z|) with hz|hz
    · have hh : mask z r c = z := by simp [mask, cut, hr, hc]
      have e : p ≤ 4*(mask z r c)^2/t := by
        rw [hh, le_div_iff₀ ht, mul_comm p t]
        exact good_point p z t hp hz h
      linarith [abs_nonneg (p-z)]
    · linarith [bad_point p z hz]
  next => linarith [abs_nonneg (p-z)]

theorem cut_cost (s : Finset ι) (p z q : ι → ℝ)
    (hq : ∀ i ∈ s, 0 ≤ q i) (hp : ∀ i ∈ s, 0 ≤ p i)
    (hm : ∑ i ∈ s, q i*p i = 1) :
    ∑ i ∈ s, q i*(cut (∑ j ∈ s, q j*|z j|)*p i) ≤ ∑ i ∈ s, q i*|p i-z i| := by
  simp only [cut]
  split
  next h =>
    simp only [one_mul]
    have e := bad_margin s (fun i => q i*p i) (fun i => q i*z i)
      (fun i hi => mul_nonneg (hq i hi) (hp i hi))
    have a : ∀ i ∈ s, |q i*z i| = q i*|z i| := fun i hi => by rw [abs_mul, abs_of_nonneg (hq i hi)]
    have b : ∀ i ∈ s, |q i*p i-q i*z i| = q i*|p i-z i| :=
      fun i hi => by rw [← mul_sub, abs_mul, abs_of_nonneg (hq i hi)]
    rw [sum_congr rfl a, sum_congr rfl b] at e
    exact e (by linarith)
  next =>
    simp only [zero_mul, mul_zero, sum_const_zero]
    exact sum_nonneg fun i hi => mul_nonneg (hq i hi) (abs_nonneg _)

theorem row_clipped (s : Finset ι) (z q c : ι → ℝ) (hq : ∀ i ∈ s, 0 ≤ q i) :
    ∑ i ∈ s, q i*|mask (z i) (∑ j ∈ s, q j*|z j|) (c i)| ≤ 2 := by
  by_cases h : 2 < ∑ j ∈ s, q j*|z j|
  · simp [mask, cut_one _ h]
  refine le_trans ?_ (le_of_not_gt h)
  exact sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (mask_bound _ _ _) (hq i hi)

theorem mask_symm (z a b : ℝ) : mask z a b = mask z b a := by unfold mask; ring

theorem weighted_tail (s : Finset ι) (t : Finset κ)
    (p : ι → ℝ) (q : κ → ℝ) (l z : ι → κ → ℝ) (R : ι → ℝ) (C : κ → ℝ)
    (b w : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hq : ∀ j ∈ t, 0 ≤ q j) (hb : 0 < b)
    (hn : ∀ i ∈ s, ∀ j ∈ t, 0 ≤ l i j)
    (hl : ∀ i ∈ s, ∑ j ∈ t, q j*l i j = 1)
    (hk : ∀ j ∈ t, ∑ i ∈ s, p i*l i j = 1)
    (hr : ∀ i ∈ s, R i = ∑ j ∈ t, q j*|z i j|)
    (hc : ∀ j ∈ t, C j = ∑ i ∈ s, p i*|z i j|)
    (he : ∑ j ∈ t, q j*(∑ i ∈ s, p i*(mask (z i j) (R i) (C j))^2) ≤ 4*w) :
    ∑ i ∈ s, p i*(∑ j ∈ t, q j*high (l i j) b) ≤
       4*(∑ i ∈ s, p i*(∑ j ∈ t, q j*|l i j-z i j|))+16*w/b := by
  let A := ∑ i ∈ s, p i*(∑ j ∈ t, q j*|l i j-z i j|)
  have row : ∑ i ∈ s, p i*(∑ j ∈ t, q j*(cut (R i)*l i j)) ≤ A := by
    refine sum_le_sum (fun i hi => mul_le_mul_of_nonneg_left ?_ (hp i hi))
    rw [hr i hi]
    exact cut_cost t (l i) (z i) q hq (hn i hi) (hl i hi)
  have swap (f : ι → κ → ℝ) :
      ∑ i ∈ s, p i*(∑ j ∈ t, q j*f i j) = ∑ j ∈ t, q j*(∑ i ∈ s, p i*f i j) := by
    simp only [mul_sum]
    rw [sum_comm]
    exact sum_congr rfl fun _ _ => sum_congr rfl fun _ _ => by ring
  have col : ∑ i ∈ s, p i*(∑ j ∈ t, q j*(cut (C j)*l i j)) ≤ A := by
    unfold A
    rw [swap (fun i j => cut (C j)*l i j), swap (fun i j => |l i j-z i j|)]
    refine sum_le_sum (fun j hj => mul_le_mul_of_nonneg_left ?_ (hq j hj))
    rw [hc j hj]
    exact cut_cost s (fun i => l i j) (fun i => z i j) p hp (fun i hi => hn i hi j hj) (hk j hj)
  rw [← swap (fun i j => (mask (z i j) (R i) (C j))^2)] at he
  have bd := mul_le_mul_of_nonneg_left he (show 0 ≤ 4/b by positivity)
  have h := sum_le_sum (s := s) (fun i hi => mul_le_mul_of_nonneg_left
    (sum_le_sum (s := t) (fun j hj => mul_le_mul_of_nonneg_left
      (high_tail _ (z i j) b (R i) (C j) (hn i hi j hj) hb) (hq j hj))) (hp i hi))
  simp only [mul_add, sum_add_distrib] at h
  have coef : ∑ i ∈ s, p i*(∑ j ∈ t, q j*(2*|l i j-z i j|)) = 2*A := by
    unfold A
    simp only [mul_sum]
    exact sum_congr rfl fun _ _ => sum_congr rfl fun _ _ => by ring
  have last : ∑ i ∈ s, p i*(∑ j ∈ t, q j*(4*(mask (z i j) (R i) (C j))^2/b)) ≤ 16*w/b := by
    calc
      _ = 4/b * (∑ i ∈ s, p i*(∑ j ∈ t, q j*(mask (z i j) (R i) (C j))^2)) := by
        simp only [mul_sum]
        exact sum_congr rfl fun _ _ => sum_congr rfl fun _ _ => by ring
      _ ≤ 4/b*(4*w) := bd
      _ = _ := by ring
  change _ ≤ 4*A + 16*w/b
  linarith only [h, row, col, coef, last]

theorem signed_tail_bound (s : Finset ι) (t : Finset κ) (u : Finset τ)
    (p : ι → ℝ) (q : κ → ℝ) (l z : ι → κ → ℝ) (R : ι → ℝ) (C : κ → ℝ)
    (f : τ → ι → ℝ) (a : τ → κ → ℝ) (b : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hq : ∀ j ∈ t, 0 ≤ q j) (hb : 0 < b)
    (hn : ∀ i ∈ s, ∀ j ∈ t, 0 ≤ l i j)
    (hl : ∀ i ∈ s, ∑ j ∈ t, q j*l i j = 1)
    (hk : ∀ j ∈ t, ∑ i ∈ s, p i*l i j = 1)
    (hr : ∀ i ∈ s, R i = ∑ j ∈ t, q j*|z i j|)
    (hc : ∀ j ∈ t, C j = ∑ i ∈ s, p i*|z i j|)
    (he : ∀ i ∈ s, ∀ j ∈ t, mask (z i j) (R i) (C j) = ∑ k ∈ u, f k i*a k j)
    (hv : ∀ k ∈ u, ∀ j ∈ t, ∑ i ∈ s, p i*mask (z i j) (R i) (C j)*f k i = a k j)
    (hv1 : ∀ k ∈ u, ∑ i ∈ s, p i*(f k i)^2 = 1) :
    ∑ i ∈ s, p i*(∑ j ∈ t, q j*high (l i j) b) ≤
       4*(∑ i ∈ s, p i*(∑ j ∈ t, q j*|l i j-z i j|))+16*(u.card:ℝ)/b := by
  refine weighted_tail s t p q l z R C b _ hp hq hb hn hl hk hr hc ?_
  refine finite_rank_cost s t u p q (fun i j => mask (z i j) (R i) (C j)) f a
    hp hq ?_ ?_ he hv hv1
  · intro i hi
    rw [hr i hi]
    exact row_clipped t (z i) q C hq
  · intro j hj
    rw [hc j hj]
    simp only [mask_symm (z _ j) (R _)]
    exact row_clipped s (fun i => z i j) p R hp

theorem branch_diagonal (d : ℝ) (hd : 0 < d) :
    (d^2-1)*((1-1/d)/d^2)^2*d^2+
      ((1-1/d)/d^2+1/d)^2*d^2 = 1+(d^2-1)/d^2 := by
  field_simp
  ring

theorem marked_fraction (d : ℝ) (h : 0 < d) : d^2/d^3 = 1/d := by field_simp

theorem rare_leg (s : Finset ι) (f g : ι → ℝ)
    (h : ∑ i ∈ s, f i^2 ≤ 1) (e : ∑ i ∈ s, g i^2 ≤ 1) :
    ∑ i ∈ s, f i*g i ≤ 1 := by
  have a : ∑ i ∈ s, 2*(f i*g i) ≤ ∑ i ∈ s, (f i^2+g i^2) := by
    exact sum_le_sum fun i _ => by nlinarith [sq_nonneg (f i-g i)]
  rw [← mul_sum, sum_add_distrib] at a
  linarith

theorem tube_price (E V r B t : ℝ) (h : r=E-V+1) :
    3*B*r/2 + 3*E*(t-B/2) - 3*V*(t-B/2) = 3*B/2+3*(r-1)*t := by
  rw [h]
  ring

theorem anchored_price (E V r B t : ℝ) (h : r=E-V+1) :
    3*B*r/2 + 3*E*(t-B/2) - 3*(V-1)*(t-B/2) = 3*r*t := by
  rw [h]
  ring

theorem enlarged_ball (e d : ℝ) :
    (e+2*d)^2 ≤ 2*e^2+8*d^2 := by nlinarith [sq_nonneg (e-2*d)]

theorem sum_tube (s : Finset ι) (f : ι → ℝ) (d : ℝ)
    (h : ∑ i ∈ s, f i^2 ≤ s.card*d^2) :
    ∑ i ∈ s, (f i+2*d)^2 ≤ 10*s.card*d^2 := by
  have t := sum_le_sum (s := s) (fun i _ => enlarged_ball (f i) d)
  rw [sum_add_distrib, ← mul_sum, sum_const, nsmul_eq_mul] at t
  linarith

end Trim
end Flats219

#print axioms Flats219.edge
#print axioms Flats219.edge_inv
#print axioms Flats219.edge_join
#print axioms Flats219.edge_layers
#print axioms Flats219.edge_reverse
#print axioms Flats219.relative
#print axioms Flats219.tree_step
#print axioms Flats219.relative_iff
#print axioms Flats219.gauge
#print axioms Flats219.sign
#print axioms Flats219.parallel_eq
#print axioms Flats219.loop_fix
#print axioms Flats219.splice
#print axioms Flats219.conjugate_chart
#print axioms Flats219.point_frame
#print axioms Flats219.sq_add
#print axioms Flats219.finite_cs
#print axioms Flats219.path_bound
#print axioms Flats219.sum_slab
#print axioms Flats219.chord_identity
#print axioms Flats219.half_smooth
#print axioms Flats219.smooth_variance
#print axioms Flats219.pair_transport
#print axioms Flats219.dct_mode
#print axioms Flats219.weighted_osc
#print axioms Flats219.shell_max
#print axioms Flats219.shell_count
#print axioms Flats219.local_sup
#print axioms Flats219.one_sign
#print axioms Flats219.to_center
#print axioms Flats219.crossing_cost
#print axioms Flats219.good_fraction
#print axioms Flats219.mass_count
#print axioms Flats219.split_count
#print axioms Flats219.tree_size
#print axioms Flats219.inverse_log_step
#print axioms Flats219.shell_upper
#print axioms Flats219.phase_increment
#print axioms Flats219.patch_budget
#print axioms Flats219.extra_cost
#print axioms Flats219.joint_flip
#print axioms Flats219.tail_sub
#print axioms Flats219.wall_ratio
#print axioms Flats219.exp_branch
#print axioms Flats219.branch_entropy
#print axioms Flats219.relative_entropy
#print axioms Flats219.point_projection
#print axioms Flats219.markov_ball
#print axioms Flats219.haf
#print axioms Flats219.single_axis
#print axioms Flats219.collision_bound
#print axioms Flats219.schur_point
#print axioms Flats219.schur_column
#print axioms Flats219.schur_norm
#print axioms Flats219.parseval_column
#print axioms Flats219.finite_rank_cost
#print axioms Flats219.bad_margin
#print axioms Flats219.bad_point
#print axioms Flats219.good_point
#print axioms Flats219.trim_sum
#print axioms Flats219.dependence_split
#print axioms Flats219.sign_kernel
#print axioms Flats219.product_rank
#print axioms Flats219.normalized_coeff
#print axioms Flats219.radial_tile
#print axioms Flats219.probability_modulus
#print axioms Flats219.power_cut
#print axioms Flats219.geometric_absorb
#print axioms Flats219.exponent_gap
#print axioms Flats219.convolution_cut
#print axioms Flats219.cutoff_tail
#print axioms Flats219.sharp_tail
#print axioms Flats219.cut
#print axioms Flats219.mask
#print axioms Flats219.high
#print axioms Flats219.cut_nn
#print axioms Flats219.mask_bound
#print axioms Flats219.cut_one
#print axioms Flats219.high_tail
#print axioms Flats219.cut_cost
#print axioms Flats219.row_clipped
#print axioms Flats219.mask_symm
#print axioms Flats219.weighted_tail
#print axioms Flats219.signed_tail_bound
#print axioms Flats219.branch_diagonal
#print axioms Flats219.marked_fraction
#print axioms Flats219.rare_leg
#print axioms Flats219.tube_price
#print axioms Flats219.anchored_price
#print axioms Flats219.enlarged_ball
#print axioms Flats219.sum_tube
