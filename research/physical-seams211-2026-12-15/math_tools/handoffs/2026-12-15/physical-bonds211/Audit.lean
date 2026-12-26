import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite identities and inequalities. The continuous disintegrations, geometry
   of planar cuts and estimates on the actual Wilson law are proved in the text. -/
noncomputable section
namespace Bonds211
open Finset

section
variable {G : Type} [Group G]

theorem join_edge (a b c u v : G) :
    (a*u*b⁻¹)*(b*v*c⁻¹) = a*(u*v)*c⁻¹ := by simp [mul_assoc]

theorem gauge_cancel (a b k l u : G) :
    (a*k⁻¹)*(k*u*l⁻¹)*(b*l⁻¹)⁻¹ = a*u*b⁻¹ := by simp [mul_assoc]

theorem recover_edge (a b u : G) : a⁻¹*(a*u*b⁻¹)*b = u := by simp [mul_assoc]

theorem recover_train (a b : G) : a*(a⁻¹*b) = b := by simp

theorem anchor_top (a h u b k : G) :
    h⁻¹*(a*u*b⁻¹)*k = (h⁻¹*a)*u*(k⁻¹*b)⁻¹ := by simp [mul_assoc]

theorem fuse_faces (u e v : G) : (u*e⁻¹)*(e*v) = u*v := by simp [mul_assoc]

theorem corner_switch (a x u v y b : G) :
    (a*x*u⁻¹)*(v*y*b⁻¹) = a*x*(u⁻¹*v)*y*b⁻¹ := by simp [mul_assoc]

end

theorem remove_share (c t : ℝ) (h : 0 < t) :
    t*(c/t)=c ∧ t*(1-c/t)=t-c := by constructor <;> field_simp

theorem residual_flip (x y c : ℝ) : x*y-c = y*x-c := by ring

theorem same_orbit (x y : ℝ) (hx : 0 < x) (hy : 0 < y) : (x*y)/(x*y) = 1 := by
  exact div_self (by positivity)

theorem dominated (d c s : ℝ) (hd : 0 < d) (h : s ≤ d) (k : s ≤ c) :
    s/d ≤ min 1 (c/d) :=
  le_min ((div_le_one hd).mpr h) (div_le_div_of_nonneg_right k hd.le)

theorem shadow_union {ι : Type} (u : Finset ι) (m b e : ι → ℝ)
    (hm : ∀ i ∈ u, m i ≤ b i + e i) (d c : ℝ)
    (hd : ∑ i ∈ u, b i ≤ d) (hc : ∑ i ∈ u, e i ≤ c) :
    ∑ i ∈ u, m i ≤ d + c := by
  have h := sum_le_sum hm
  rw [sum_add_distrib] at h
  exact h.trans (add_le_add hd hc)

theorem clipped (p a : ℝ) (hp : 0 ≤ p) (hu : p ≤ 1) (h : p ≤ a) :
    p ≤ Real.sqrt a := by
  apply Real.le_sqrt_of_sq_le
  nlinarith

theorem clipped_weight (q p a : ℝ) (hp : 0 ≤ p) (hu : p ≤ 1)
    (h : q^2*p ≤ a) : q*p ≤ Real.sqrt a := by
  apply Real.le_sqrt_of_sq_le
  rw [mul_pow]
  exact le_trans (mul_le_mul_of_nonneg_left (by nlinarith : p^2 ≤ p) (sq_nonneg q)) h

theorem suffix_swap (a b c d u v : ℝ) :
    (a*d)*(b*c)*(u*v) = (a*d*v)*(b*c*u) := by ring

theorem product_difference (x y X Y : ℝ) :
    x*y-X*Y = (x-X)*y+X*(y-Y) := by ring

theorem doubled_volume (t l h r : ℝ) :
    t*(4-h) + ((t-l)*(2*r)+l*(2*r)+(t-l)*(2*(h-r))+l*(2*(h-r)))/2 = 4*t := by
  ring

theorem slice_cs {ι : Type} (s : Finset ι) (x y f : ι → ℝ)
    (hf : ∀ i ∈ s, 0 ≤ f i) :
    (∑ i ∈ s, x i * f i * y i)^2 ≤
    (∑ i ∈ s, x i ^ 2 * f i) * (∑ i ∈ s, y i ^ 2 * f i) := by
  apply sum_sq_le_sum_mul_sum_of_sq_le_mul s
  · exact fun i hi => mul_nonneg (sq_nonneg _) (hf i hi)
  · exact fun i hi => mul_nonneg (sq_nonneg _) (hf i hi)
  · intro i _
    exact le_of_eq (by ring)

theorem double_root_cs {ι : Type} (s : Finset ι) (a b l : ι → ℝ)
    (ha : ∀ i, 0 ≤ a i) (hb : ∀ i, 0 ≤ b i) (hl : ∀ i, 0 ≤ l i) :
    ∑ i ∈ s, √(l i) * √(√(a i) * √(b i)) ≤
    √(∑ i ∈ s, l i) * √(√(∑ i ∈ s, a i) * √(∑ i ∈ s, b i)) := by
  refine le_trans (Real.sum_sqrt_mul_sqrt_le s hl
    (fun i => mul_nonneg (Real.sqrt_nonneg (a i)) (Real.sqrt_nonneg (b i)))) ?_
  exact mul_le_mul_of_nonneg_left
    (Real.sqrt_le_sqrt (Real.sum_sqrt_mul_sqrt_le s ha hb)) (Real.sqrt_nonneg _)

theorem kernel_cs {ι κ : Type} (s : Finset ι) (t : Finset κ)
    (f : ι → κ → ℝ) (x : ι → ℝ) (y : κ → ℝ) :
    (∑ i ∈ s, x i * ∑ j ∈ t, f i j * y j)^2 ≤
    (∑ i ∈ s, x i ^ 2) * ((∑ i ∈ s, ∑ j ∈ t, f i j ^ 2) * ∑ j ∈ t, y j ^ 2) := by
  refine le_trans (sum_mul_sq_le_sq_mul_sq s x (fun i => ∑ j ∈ t, f i j * y j)) ?_
  apply mul_le_mul_of_nonneg_left _ (sum_nonneg (fun i _ => sq_nonneg _))
  rw [sum_mul]
  exact sum_le_sum fun i _ => sum_mul_sq_le_sq_mul_sq t (f i) y

theorem folded_event (a b : ℝ) (ha : a ≤ 1) (hb : 0 ≤ b) : a*b ≤ b :=
  mul_le_of_le_one_left hb ha

theorem angle_local (x a b : ℝ) (hx : 0 ≤ x) (h : x ≤ a+b) :
    x^2 ≤ 2*(a^2+b^2) := by nlinarith [sq_nonneg (a-b)]

theorem variance_pair {ι : Type} (s : Finset ι) (p f : ι → ℝ) (h : ∑ i ∈ s, p i = 1) :
    (∑ i ∈ s, ∑ j ∈ s, p i * p j * (f i - f j)^2) =
      2*((∑ i ∈ s, p i * f i ^ 2) - (∑ i ∈ s, p i * f i)^2) := by
  have e (i j : ι) : p i * p j * (f i - f j)^2 =
      p i * f i ^ 2 * p j + p i * (p j * f j ^ 2) - 2 * (p i*f i) * (p j*f j) := by ring
  simp_rw [e, sum_sub_distrib, sum_add_distrib, ← mul_sum]
  rw [h, ← sum_mul, ← sum_mul, ← sum_mul, h, ← mul_sum]
  ring

theorem translation_steps (r n x y a : ℝ) (hx : 0 ≤ x)
    (h : x ≤ n*y) (hy : y^2 ≤ a) (hr : n^2*a ≤ r) :
    x^2 ≤ r := by
  have b : x^2 ≤ (n*y)^2 := by nlinarith
  rw [mul_pow] at b
  exact b.trans ((mul_le_mul_of_nonneg_left hy (sq_nonneg n)).trans hr)

theorem gap_step (v w c : ℝ) (h : 2*c*v ≤ 2*(v-w)) : w ≤ (1-c)*v := by linarith

theorem face_test (a b c d r z p : ℝ) (h₁ : a ≤ r) (h₂ : b ≤ r)
    (h₃ : c ≤ r) (h₄ : d ≤ r) (hz : z ≤ r) (hp : p ≤ a+b+c+d+z) : p ≤ 5*r := by linarith

theorem sign_path {α : Type} (f : ℕ → α) (n : ℕ)
    (h : ∀ i < n, f i = f (i+1)) : f 0 = f n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    exact (ih (fun i hi => h i (Nat.lt_succ_of_lt hi))).trans (h n (Nat.lt_succ_self _))

theorem path_count (n m h a b : ℕ) (hm : n ≤ m) (hh : 4*h < n)
    (hc : m ≤ 2*h + a + b) : m ≤ 4*a ∨ m ≤ 4*b := by omega

theorem path_incidence {ι : Type} (s : Finset ι) (f : ι → ℕ) (h : ∀ i ∈ s, f i ≤ 2) :
    ∑ i ∈ s, f i ≤ 2 * s.card := by
  calc
    _ ≤ ∑ _i ∈ s, 2 := sum_le_sum h
    _ = _ := by simp [mul_comm]

theorem sparse_selection (m a q : ℕ) (ha : m ≤ 4*a) (hq : a ≤ 80*q) :
    m ≤ 320*q := by omega

theorem rectangle_sq {ι : Type} (s : Finset ι) (f : ι → ℝ) :
    (∑ i ∈ s, f i)^2 ≤ (s.card : ℝ) * ∑ i ∈ s, f i^2 := by
  simpa using sum_mul_sq_le_sq_mul_sq s (fun _ => (1:ℝ)) f

theorem rectangle_action (d r a t : ℝ) (hr : 0 ≤ r) (h : r < d) (h' : d^2 ≤ 2*a*t) :
    r^2 < 2*a*t := by nlinarith

theorem action_tail (a c b r : ℝ) (ha : 0 < a) (h : 8*c*a^2 ≤ b*r^2) :
    c*a - b*r^2/(4*a) ≤ -(b*r^2)/(8*a) := by
  field_simp
  linarith

theorem action_sum {ι : Type} (s : Finset ι) (f : ι → ℝ) (a r : ℝ)
    (h : ∀ i ∈ s, r^2 ≤ 2*a*f i) :
    (s.card : ℝ)*r^2 ≤ 2*a*∑ i ∈ s, f i := by
  rw [mul_sum]
  simpa using sum_le_sum h

theorem fixed_report {ι : Type} (s : Finset ι) (d c h : ι → ℝ)
    (hd : ∀ i ∈ s, h i ≤ d i) (hc : ∀ i ∈ s, h i ≤ c i) :
    (∑ i ∈ s, h i) ≤ ∑ i ∈ s, min (d i) (c i) ∧
    (∑ i ∈ s, min (d i) (c i)) ≤ min (∑ i ∈ s, d i) (∑ i ∈ s, c i) := by
  exact ⟨sum_le_sum (fun i hi => le_min (hd i hi) (hc i hi)),
    le_min (sum_le_sum fun i _ => min_le_left _ _) (sum_le_sum fun i _ => min_le_right _ _)⟩

theorem geometric_term (r x : ℝ) (hr : r < 1) :
    x/(1-r) = x + (x*r)/(1-r) := by
  have h : 0 < 1-r := by linarith
  field_simp
  ring

theorem hole_budget {ι : Type} (s : Finset ι) (f : ι → ℝ) (r : ℝ)
    (h : ∀ i ∈ s, r ≤ 4*f i) :
    (s.card : ℝ)*r ≤ 4*∑ i ∈ s, f i := by
  rw [mul_sum]
  simpa using sum_le_sum h

theorem norm_budget {ι : Type} (s : Finset ι) (f : ι → ℝ) (r : ℝ) (hr : 0 ≤ r)
    (h : ∀ i ∈ s, r ≤ f i) : (s.card : ℝ)*r^2 ≤ ∑ i ∈ s, f i ^ 2 := by
  have g : ∀ i ∈ s, r^2 ≤ f i^2 := fun i hi => by nlinarith [h i hi]
  simpa using sum_le_sum g

theorem price_floor (a s e r u : ℝ)
    (h : r*(s-e) ≤ a) (k : a ≤ r*u) (hpos : 0 < r) : s ≤ e+u := by
  have g : s-e ≤ u := le_of_mul_le_mul_left (h.trans k) hpos
  linarith


theorem central_twice {G : Type} [Group G] (z x y : G)
    (h : z*z = 1) (hx : x*z = z*x) :
    z*x*z*y = x*y := by
  rw [mul_assoc z x z, hx, ← mul_assoc z z x, h, one_mul]

theorem permute_suffix {ι : Type} [Fintype ι] (σ : Equiv.Perm ι) (a b : ι → ℝ) :
    (∏ i, a i * b (σ i)) = (∏ i, a i) * ∏ i, b i := by
  rw [prod_mul_distrib, Equiv.prod_comp σ b]

theorem gap_envelope {ι : Type} [Fintype ι] (σ : Equiv.Perm ι)
    (u d e f : ι → ℝ)
    (hu : ∀ i, 0 ≤ u i) (h : ∀ i, u i ≤ f i * e i * d (σ i)) :
    (∏ i, u i) ≤ ∏ i, f i * e i * d i := by
  calc
    _ ≤ ∏ i, f i * e i * d (σ i) := prod_le_prod (fun i _ => hu i) (fun i _ => h i)
    _ = _ := by rw [permute_suffix σ (fun i => f i * e i) d, ← prod_mul_distrib]

theorem clip_replicas (n : ℕ) (p a q : ℝ) (hn : n ≠ 0)
    (hp : 0 ≤ p) (hu : p ≤ 1) (ha : p ≤ a) (hq : 0 ≤ q) :
    (q*p)^n ≤ q^n * a := by
  rw [mul_pow]
  exact mul_le_mul_of_nonneg_left ((pow_le_of_le_one hp hu hn).trans ha) (pow_nonneg hq n)

theorem holder_weights (n : ℝ) (hn : 0 < n) :
    1/(2*n)+(n-1)/(2*n)+1/2 = 1 ∧ (1/2)/(2*n) = 1/(4*n) := by
  constructor <;> field_simp <;> ring


theorem carried_plaquette {G : Type} [Group G] (a b u g k v : G) :
    ((a*g)*v*(b*k)⁻¹)*(a*u*b⁻¹)⁻¹ = a*(g*v*k⁻¹*u⁻¹)*a⁻¹ := by
  simp [mul_assoc]

theorem relative_frame {G : Type} [Group G] (r s a b u : G) :
    (r*a⁻¹)*(a*u*b⁻¹)*(s*b⁻¹)⁻¹ = r*u*s⁻¹ := by simp [mul_assoc]

theorem largest_class {ι : Type} [Fintype ι] [Nonempty ι] (f : ι → ℕ) :
    ∃ i, (∑ j, f j) ≤ Fintype.card ι * f i := by
  obtain ⟨i, _, hi⟩ := exists_max_image univ f univ_nonempty
  refine ⟨i, ?_⟩
  have h : (∑ j, f j) ≤ ∑ _j : ι, f i := sum_le_sum hi
  simpa using h

theorem cap_split (n a b : ℕ) (h : n ≤ a + b) : n ≤ 2*a ∨ n ≤ 2*b := by omega


theorem adjoint_controls_sign (u : ℝ) (hl : -1 ≤ u) (hh : u ≤ 1) :
    4*min (2-2*u) (2+2*u) ≤ 8*(1-u^2) := by
  rcases le_total 0 u with h | h
  · rw [min_eq_left (by linarith)]
    nlinarith
  · rw [min_eq_right (by linarith)]
    nlinarith

theorem normalized_axis (p x d a b : ℝ) (ha : 0 < a) (hb : 0 < b)
    (hx : 0 ≤ x) (h : a ≤ p*b) (ht : p*x ≤ 8*d) :
    x ≤ 8*b*d/a := by
  rw [le_div_iff₀ ha]
  nlinarith [mul_le_mul_of_nonneg_left h hx, mul_le_mul_of_nonneg_left ht hb.le]

theorem patch_overlap {ι : Type} (s : Finset ι) (d : ι → ℝ) (c b : ℝ)
    (hc : 0 ≤ c) (hb : 0 < b) (h : ∀ i ∈ s, c/b ≤ d i) :
    (s.card : ℝ)*c^2 ≤ b^2 * ∑ i ∈ s, d i^2 := by
  have e : ∀ i ∈ s, c ≤ b*d i := by
    intro i hi
    rw [mul_comm]
    exact (div_le_iff₀ hb).mp (h i hi)
  simpa only [mul_pow, ← mul_sum] using norm_budget s (fun i => b*d i) c hc e

theorem exceptional_price {ι : Type} (s : Finset ι) (p x e f : ι → ℝ) (c : ℝ)
    (hp : ∀ i, 0 ≤ p i) (h : ∀ i ∈ s, c*(x i-e i) ≤ f i) :
    c*((∑ i ∈ s, p i*x i)-(∑ i ∈ s, p i*e i)) ≤ ∑ i ∈ s, p i*f i := by
  rw [← sum_sub_distrib, mul_sum]
  apply sum_le_sum
  intro i hi
  rw [← mul_sub, mul_left_comm]
  exact mul_le_mul_of_nonneg_left (h i hi) (hp i)

#print axioms join_edge
#print axioms gauge_cancel
#print axioms recover_edge
#print axioms recover_train
#print axioms anchor_top
#print axioms fuse_faces
#print axioms corner_switch
#print axioms remove_share
#print axioms residual_flip
#print axioms same_orbit
#print axioms dominated
#print axioms shadow_union
#print axioms clipped
#print axioms clipped_weight
#print axioms suffix_swap
#print axioms product_difference
#print axioms doubled_volume
#print axioms slice_cs
#print axioms double_root_cs
#print axioms kernel_cs
#print axioms folded_event
#print axioms angle_local
#print axioms variance_pair
#print axioms translation_steps
#print axioms gap_step
#print axioms face_test
#print axioms sign_path
#print axioms path_count
#print axioms path_incidence
#print axioms sparse_selection
#print axioms rectangle_sq
#print axioms rectangle_action
#print axioms action_tail
#print axioms action_sum
#print axioms fixed_report
#print axioms geometric_term
#print axioms hole_budget
#print axioms norm_budget
#print axioms price_floor
#print axioms central_twice
#print axioms permute_suffix
#print axioms gap_envelope
#print axioms clip_replicas
#print axioms holder_weights
#print axioms carried_plaquette
#print axioms relative_frame
#print axioms largest_class
#print axioms cap_split
#print axioms adjoint_controls_sign
#print axioms normalized_axis
#print axioms patch_overlap
#print axioms exceptional_price

end Bonds211
