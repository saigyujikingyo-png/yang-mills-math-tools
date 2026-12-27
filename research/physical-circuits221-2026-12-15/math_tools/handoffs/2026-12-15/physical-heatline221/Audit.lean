import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Group

noncomputable section
namespace Heatline221
open Finset

/- The terminal gauge frame is retained. -/
section Frames
variable {G : Type*} [Group G]

def head (r u s : G) := r * u * s⁻¹

theorem next_frame (r u s a b v : G) :
    (head r u s)⁻¹ * head (r*a) v (s*b) = s * (u⁻¹ * a * v * b⁻¹) * s⁻¹ := by
  unfold head
  group

theorem electric (r u s a b v : G) :
    head r u s * (head (r*a) v (s*b))⁻¹ = r * (u * b * v⁻¹ * a⁻¹) * r⁻¹ := by
  unfold head
  group

theorem change_base (r u s a b d e : G) :
    head (a*r*d⁻¹) (d*u*e⁻¹) (b*s*e⁻¹) = a * head r u s * b⁻¹ := by
  unfold head
  group

theorem same_terminal (p q g h : G) :
    (p * g) * ((q * g)⁻¹ * h) = (p * q⁻¹) * h := by group

end Frames

variable {I J T : Type*} [Fintype I] [Fintype J] [Fintype T]

def avg (w f : I → ℝ) : ℝ := ∑ i, w i * f i

theorem avg_mono (w : I → ℝ) (hw : ∀ i, 0 ≤ w i)
    {f g : I → ℝ} (h : ∀ i, f i ≤ g i) : avg w f ≤ avg w g :=
  sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (h i) (hw i)

theorem avg_sq (w f : I → ℝ) (hw : ∀ i, 0 ≤ w i) :
    (avg w f)^2 ≤ (∑ i, w i) * avg w (fun i => (f i)^2) := by
  have h := sum_mul_sq_le_sq_mul_sq (univ : Finset I)
    (fun i => Real.sqrt (w i)) (fun i => Real.sqrt (w i) * f i)
  simpa only [avg, ← mul_assoc, ← sq, Real.sq_sqrt (hw _), mul_pow] using h

theorem avg_const (w : I → ℝ) (c : ℝ) :
    avg w (fun _ => c) = (∑ i, w i)*c := by rw [avg, Finset.sum_mul]

theorem sum_cols (x y : I → J → ℝ) (a : J → ℝ)
    (h : ∀ j, ∑ i, x i j = ∑ i, y i j) :
    ∑ i, ∑ j, a j * x i j = ∑ i, ∑ j, a j * y i j := by
  rw [sum_comm, sum_comm (f := fun i j => a j * y i j)]
  exact sum_congr rfl fun j _ => by rw [← mul_sum, ← mul_sum, h]

/- Pointwise scoring, the two exponential bounds and the total off-diagonal mass. -/
theorem scalar_switch (u v x y : ℝ) :
    (u-y)^2 + (v-x)^2 - (u-x)^2 - (v-y)^2 = 2*(u-v)*(x-y) := by ring

theorem square_switch (u v x y : I → ℝ) :
    ∑ i, ((u i-y i)^2+(v i-x i)^2-(u i-x i)^2-(v i-y i)^2) =
    2 * ∑ i, (u i-v i)*(x i-y i) := by
  rw [mul_sum]
  exact sum_congr rfl fun i _ => by ring

theorem upper_markov (w f a : I → ℝ) (hw : ∀ i, 0 ≤ w i)
    (ha : ∀ i, 0 ≤ a i) (hf : ∀ i, 0 ≤ f i)
    {s : ℝ} (h : ∀ i, a i ≠ 0 → s ≤ f i) (hle : ∀ i, a i ≤ 1) :
    avg w a * s ≤ avg w f := by
  unfold avg
  rw [sum_mul]
  apply sum_le_sum
  intro i _
  rw [mul_assoc]
  apply mul_le_mul_of_nonneg_left _ (hw i)
  by_cases e : a i = 0
  · simpa [e] using hf i
  · exact (mul_le_mul_of_nonneg_left (h i e) (ha i)).trans
      (mul_le_of_le_one_left (hf i) (hle i))

theorem markov_exp (w f a : I → ℝ) (hw : ∀ i, 0 ≤ w i)
    (ha : ∀ i, 0 ≤ a i) (hle : ∀ i, a i ≤ 1)
    {s : ℝ} (h : ∀ i, a i ≠ 0 → s ≤ f i) :
    avg w a ≤ Real.exp (-s) * avg w (fun i => Real.exp (f i)) := by
  have t := upper_markov w (fun i => Real.exp (f i)) a hw ha
    (fun i => (Real.exp_pos _).le) (s := Real.exp s)
    (fun i e => Real.exp_le_exp.mpr (h i e)) hle
  rw [Real.exp_neg, inv_mul_eq_div]
  exact (le_div_iff₀ (Real.exp_pos _)).mpr t

theorem score_bound (B L d : I → ℝ) {a g : ℝ}
    (hB : ∀ i, 0 ≤ B i) (h1 : ∑ i, B i = 1)
    (h : ∀ i, L i ≤ a - g * d i) :
    avg B L ≤ a - g * avg B d := by
  apply (avg_mono B hB h).trans
  unfold avg
  simp only [mul_sub, sum_sub_distrib, ← mul_assoc, ← sum_mul, h1, one_mul]
  rw [mul_sum]
  exact le_of_eq (congrArg (fun x => a-x) (sum_congr rfl fun i _ => by ring))

theorem entropy_tangent {x y : ℝ} (hx : 0 < x) (hy : 0 < y) :
    -(x*Real.log x) ≤ y - x - x*Real.log y := by
  have h := mul_le_mul_of_nonneg_left
    (Real.log_le_sub_one_of_pos (div_pos hy hx)) hx.le
  rw [Real.log_div hy.ne' hx.ne', mul_sub, mul_sub, mul_div_cancel₀ _ hx.ne'] at h
  linarith

theorem entropy_group (b : I → ℝ) {y : ℝ} (hb : ∀ i, 0 < b i) (hy : 0 < y) :
    ∑ i, -(b i*Real.log (b i)) ≤
       (∑ _i : I, y) - (∑ i, b i) - (∑ i, b i)*Real.log y := by
  rw [sum_mul, ← sum_sub_distrib, ← sum_sub_distrib]
  exact sum_le_sum fun i _ => entropy_tangent (hb i) hy

theorem sorting_loss {s z g : ℝ}
    (hs : 0 < s) (hz : 0 < z)
    (h : g*s ≤ s + s*Real.log (z/s)) :
    s ≤ Real.exp (1-g)*z := by
  rw [Real.log_div hz.ne' hs.ne'] at h
  have t : Real.log s ≤ 1-g+Real.log z := by
    apply le_of_mul_le_mul_left _ hs
    linarith
  simpa only [Real.exp_log hs, Real.exp_add, Real.exp_log hz] using
    (Real.exp_le_exp.mpr t)

theorem sorting_gap {d e x y : ℝ} (hd : d ≤ x) (he : 2*x ≤ e) (hy : 0 ≤ y) :
    Real.exp (y*x) * Real.exp (-y*e) ≤ Real.exp (-y*d) := by
  rw [← Real.exp_add, Real.exp_le_exp]
  nlinarith [mul_nonneg hy (show 0 ≤ e-d-x by linarith)]

theorem log_scale {r b t k : ℝ} (h : (2/3+t)*k ≤ r*b) :
    k - (3/2)*(r*b) ≤ -(3/2)*t*k := by linarith

theorem log_scale_small {r b t k : ℝ} (h : r*b ≤ (2/3-t)*k) :
    (3/2)*t*k ≤ k - (3/2)*(r*b) := by linarith

/- Survival after replacing all middle weights by smaller ones. -/
omit [Fintype I] in
theorem prod_deficit (w : I → ℝ) (h : ∀ i, 0 ≤ w i) (hu : ∀ i, w i ≤ 1)
    (s : Finset I) : 1 - ∏ i ∈ s, w i ≤ ∑ i ∈ s, (1 - w i) := by
  classical
  induction s using Finset.induction_on with
  | empty => simp
  | @insert i s hni ih =>
    rw [prod_insert hni, sum_insert hni]
    have t := prod_le_one (s := s) (fun j _ => h j) (fun j _ => hu j)
    nlinarith [mul_nonneg (sub_nonneg.mpr (hu i)) (sub_nonneg.mpr t)]

theorem max_mass {a b c : ℝ} (hp : 0 < a+b)
    (h : b ≤ c*(a+b)) : 1 - a/(a+b) ≤ c := by
  rw [← mul_div_cancel_left₀ (1 : ℝ) hp.ne', mul_one, ← sub_div, div_le_iff₀ hp]
  linarith

theorem abs_det_mass {a b c s : ℝ} (hp : 0 < a+b)
    (h : b ≤ c*(a+b)) (hm : a-b ≤ |s|) : 1 - |s|/(a+b) ≤ 2*c := by
  have t : 1 - |s|/(a+b) = (a+b-|s|)/(a+b) := by field_simp
  rw [t, div_le_iff₀ hp]
  linarith

theorem normalized_tv (w r : I → ℝ) (hw : ∀ i, 0 ≤ w i)
    (h1 : ∑ i, w i = 1) (hr : ∀ i, 0 ≤ r i) (hu : ∀ i, r i ≤ 1)
    {a : ℝ} (ha : 0 < a) (hm : ∑ i, w i * r i = a) :
    ∑ i, |w i - w i*r i/a| ≤ 2*(1-a) := by
  calc
    _ ≤ ∑ i, ((w i-w i*r i)+(w i*r i/a-w i*r i)) := by
        apply sum_le_sum
        intro i _
        have t : w i*r i ≤ w i := mul_le_of_le_one_right (hw i) (hu i)
        have h : a ≤ 1 := by
          rw [← hm, ← h1]
          exact sum_le_sum fun j _ => mul_le_of_le_one_right (hw j) (hu j)
        have u := le_div_self (mul_nonneg (hw i) (hr i)) ha h
        exact abs_le.mpr ⟨by linarith, by linarith⟩
    _ = _ := by
        simp only [div_eq_mul_inv]
        rw [sum_add_distrib, sum_sub_distrib, sum_sub_distrib, ← sum_mul,
            hm, h1, mul_inv_cancel₀ ha.ne']
        ring

/- The two signs with common terminal law and contraction through blocks. -/
theorem frame_cost {x a : ℝ} (ha : 0 ≤ a) (ha1 : a ≤ 1)
    (hx : -1 ≤ x) (hx1 : x ≤ 1) : 1-x ≤ 2*(1-a*x) := by
  by_cases h : 0 ≤ x
  · nlinarith [mul_nonneg h (sub_nonneg.mpr ha1)]
  · nlinarith [mul_nonpos_of_nonneg_of_nonpos ha (le_of_not_ge h)]

theorem near_cone {x y : ℝ} (h : 1-x ≤ 2*(1-y)) {b k : ℝ}
    (hx : x ≤ 1) (hb : 0 ≤ b) (hk : k ≤ 6*b) :
    k*(1-x) ≤ 12*b*(1-y) := by
  nlinarith [mul_le_mul_of_nonneg_right hk (sub_nonneg.mpr hx),
             mul_le_mul_of_nonneg_left h hb]

theorem sign_pair {s e : ℝ} (h : |e| < 1) (hs : s = 1 ∨ s = -1) :
    0 < s * (s+e) := by
  rcases hs with rfl | rfl <;> rcases abs_lt.mp h with ⟨h1,h2⟩ <;> linarith

theorem common_terminal (a b r f : I → ℝ) (ha : ∀ i, r i ≤ a i) (hb : ∀ i, r i ≤ b i)
    (hf : ∀ i, |f i| ≤ 1) :
    |∑ i, (a i-b i)*f i| ≤ ∑ i, (a i+b i-2*r i) := by
  apply (abs_sum_le_sum_abs _ _).trans
  apply sum_le_sum
  intro i _
  rw [abs_mul]
  exact (mul_le_of_le_one_right (abs_nonneg _) (hf i)).trans
    (abs_le.mpr ⟨by linarith [ha i], by linarith [hb i]⟩)

theorem sign_budget (a b r f : I → ℝ) (ha : ∀ i, r i ≤ a i) (hb : ∀ i, r i ≤ b i)
    (hf : ∀ i, |f i| ≤ 1) (pu : ∑ i, (a i+b i) = 1)
    {p : ℝ} (h : p ≤ ∑ i, r i) :
    |∑ i, (a i-b i)*f i| ≤ 1-2*p := by
  apply (common_terminal a b r f ha hb hf).trans
  rw [sum_sub_distrib, pu, ← mul_sum]
  linarith

theorem sign_iterate (w : ℕ → ℝ) {p : ℝ} (hp : 0 ≤ 1-2*p)
    (h0 : |w 0| ≤ 1) (h : ∀ i, |w (i+1)| ≤ (1-2*p)*|w i|) (n : ℕ) :
    |w n| ≤ (1-2*p)^n := by
  induction n with
  | zero => simpa using h0
  | succ n ih =>
    rw [pow_succ']
    exact (h n).trans (mul_le_mul_of_nonneg_left ih hp)

theorem max_second {a b e : ℝ} (he : 0 ≤ e) (hu : e ≤ 1)
    (h : e*a ≤ b) (hm : a+b ≤ 1) : a ≤ 1-e/2 := by
  by_cases t : a ≤ 1/2
  · linarith
  · nlinarith

theorem row_square (v : I → ℝ) {b : ℝ} (h : ∀ i, 0 ≤ v i)
    (hu : ∑ i, v i = 1) (hm : ∀ i, v i ≤ b) : ∑ i, v i^2 ≤ b := by
  calc
    _ ≤ ∑ i, v i*b := sum_le_sum fun i _ => by
      rw [sq]
      exact mul_le_mul_of_nonneg_left (hm i) (h i)
    _ = b := by rw [← sum_mul, hu, one_mul]

theorem hadamard_step {x b : ℝ} (h : x^2 ≤ 1-b) :
    x ≤ 1-b/2 := by nlinarith [sq_nonneg (x-1)]

theorem det_block {m p d : ℝ} (h : 2*p ≤ m) (hd : 0 ≤ d) :
    (1-m) + m*(1-d) ≤ 1-2*p*d := by nlinarith

theorem contraction_exp {p : ℝ} (hp : 0 ≤ 1-p) (n : ℕ) :
    (1-p)^n ≤ Real.exp (-(n:ℝ)*p) := by
  have h := Real.add_one_le_exp (-p)
  rw [show -(n:ℝ)*p = n*(-p) by ring, Real.exp_nat_mul]
  exact pow_le_pow_left₀ hp (by linarith) n

/- Erasing all but a random set of arrows. -/
omit [Fintype I] in
theorem disjoint_start (p : Equiv.Perm I) (a b : I) (h : p a = p b) :
    a = b := p.injective h

omit [Fintype I] in
theorem chain_return (p q : Equiv.Perm I) (i : I) (j : ℕ)
    (eq : ((q.symm ∘ p)^[j+1]) i = i) :
    p i = q (((p.symm ∘ q)^[j]) i) := by
  let f := q.symm ∘ p
  let g := p.symm ∘ q
  have h (x : I) : g (f x) = x := by simp [g, f]
  have v (x : I) (n : ℕ) : (g^[n]) ((f^[n]) x) = x := by
    induction n with
    | zero => rfl
    | succ n ih =>
      rw [Function.iterate_succ_apply, Function.iterate_succ_apply' f, h]
      exact ih
  have z : (f^[j]) (f i) = i := by rw [← Function.iterate_succ_apply]; exact eq
  have hh := v (f i) j
  rw [z] at hh
  change p i = q ((g^[j]) i)
  rw [hh]
  exact (q.apply_symm_apply _).symm

theorem thinning (w bad : I → ℝ)
    (h1 : ∑ i, w i = 1) {t : ℝ} (h : avg w bad ≤ t) (ht : t ≤ 1/2) :
    1/2 ≤ avg w (fun i => 1-bad i) := by
  unfold avg at *
  simp only [mul_sub, mul_one, sum_sub_distrib, h1]
  linarith

theorem thinning_budget {m N H : ℝ} (hn : 1 < N) (hm : 1 ≤ m)
    (h : 2*H*(m-1) ≤ N-1) :
    (H-1)*(m-1)/(N-1) ≤ 1/2 := by
  apply (div_le_iff₀ (by linarith : 0 < N-1)).mpr
  nlinarith

theorem short_tally {m N H b c s p : ℝ} (hm : 0 < m) (hn : 0 < N)
    (hb : 0 ≤ b) (hc : 0 ≤ c) (h : N ≤ 2*m*H)
    (h1 : p/2 ≤ s) (h2 : s ≤ c*Real.sqrt (b/m)) :
    p ≤ 2*c*Real.sqrt (2*H*b/N) := by
  have z : b/m ≤ 2*H*b/N := by
    rw [div_le_div_iff₀ hm hn]
    nlinarith [mul_le_mul_of_nonneg_left h hb]
  have j := mul_le_mul_of_nonneg_left (Real.sqrt_le_sqrt z) hc
  linarith

theorem low_change {u p b c t : ℝ} (hu : u ≤ 1)
    (hp : 0 ≤ p) (hl : p ≤ b) (hc : 0 ≤ c) (hz : 0 ≤ t) :
    u*p*c*t ≤ b*c*t := by
  exact mul_le_mul_of_nonneg_right
    (mul_le_mul_of_nonneg_right ((mul_le_of_le_one_left hp hu).trans hl) hc) hz

omit [Fintype I] in
theorem close_pair (p q : Equiv.Perm I) (a : I) (h : p a = q a) :
    q.symm (p a) = a := by rw [h, q.symm_apply_apply]

omit [Fintype I] in
theorem iterate_fixed (f : I → I) (i : I) (h : f i = i) (n : ℕ) :
    (f^[n]) i = i := by
  induction n with
  | zero => rfl
  | succ n ih => rw [Function.iterate_succ_apply', ih, h]

theorem fixed_window {x y m : ℝ} (hx : 0 ≤ x) (hy : y ≤ 1)
    (hm : x ≤ m) (ht : m ≤ y) (j : ℝ) (hj : j = 0 ∨ j = 1) :
    |m-j| ≤ j*(1-x)+(1-j)*y := by
  rcases hj with rfl | rfl
  · rw [sub_zero, abs_of_nonneg (hx.trans hm)]
    linarith
  · rw [abs_of_nonpos (by linarith : m-1 ≤ 0)]
    linarith

theorem posterior_diff (a b : I → ℝ) :
    (∑ i, (a i - b i)^2) = (∑ i, (a i)^2) + (∑ i, (b i)^2) -
      2 * ∑ i, a i*b i := by
  rw [mul_sum, ← sum_add_distrib, ← sum_sub_distrib]
  exact sum_congr rfl fun i _ => by ring

theorem posterior_miss (p q r : I → ℝ) (hp : ∀ i, 0 ≤ p i)
    (h : ∀ i, |r i| ≤ 1) :
    |avg p (fun i => r i*q i)| ≤ avg p (fun i => |q i|) := by
  apply (abs_sum_le_sum_abs _ _).trans
  apply sum_le_sum
  intro i _
  rw [abs_mul, abs_of_nonneg (hp i), abs_mul]
  exact mul_le_mul_of_nonneg_left
    (mul_le_of_le_one_left (abs_nonneg _) (h i)) (hp i)

theorem row_le_collision (a : I → ℝ) (i : I) :
    a i ≤ Real.sqrt (∑ j, (a j)^2) := by
  have e : (a i)^2 ≤ ∑ j, (a j)^2 :=
    single_le_sum (fun j _ => sq_nonneg _) (mem_univ i)
  exact (le_abs_self _).trans ((Real.sqrt_sq_eq_abs _).symm.le.trans (Real.sqrt_le_sqrt e))

theorem uniform_guess (a : I → J → ℝ) (f : I → J) :
    (∑ i, a i (f i))^2 ≤ (∑ _i : I, (1 : ℝ)) * ∑ i, ∑ j, (a i j)^2 := by
  have h := sum_mul_sq_le_sq_mul_sq (univ : Finset I)
    (fun _ => (1 : ℝ)) (fun i => a i (f i))
  simp only [one_mul, one_pow] at h
  apply h.trans
  apply mul_le_mul_of_nonneg_left _ (sum_nonneg (fun _ _ => by norm_num))
  apply sum_le_sum
  exact fun i _ => single_le_sum (fun j _ => sq_nonneg (a i j)) (mem_univ (f i))

/- Ordinary heat matrix. The following proof works with any nonnegative
   factorization into endpoint features bounded by one. -/
def kernel (w : T → ℝ) (h g : I → T → ℝ) (i j : I) : ℝ :=
  ∑ t, w t * (h i t * g j t)

def weight (a b : I → ℝ) (z : I → I → ℝ) (i : I) : ℝ :=
  a i * b i * (z i i)^2

theorem point_cs (a b f g z : I → ℝ)
    (ha : ∀ i, 0 ≤ a i) (hb : ∀ i, 0 ≤ b i)
    (hf : ∀ i, 0 ≤ f i) (hfu : ∀ i, f i ≤ 1)
    (hg : ∀ i, 0 ≤ g i) (hgu : ∀ i, g i ≤ 1) :
    (∑ i, a i*b i*z i*(f i*g i))^2 ≤
       (∑ i, (a i*b i*(z i)^2)*a i*f i) * (∑ i, b i*g i) := by
  have root (i : I) := Real.sq_sqrt (mul_nonneg (hb i) (hf i))
  let x := fun i => a i * z i * Real.sqrt (b i*f i)
  let y := fun i => g i * Real.sqrt (b i*f i)
  have x1 (i : I) : x i*y i = a i*b i*z i*(f i*g i) := by
    unfold x y
    rw [show a i*z i*Real.sqrt (b i*f i)*(g i*Real.sqrt (b i*f i)) =
      (a i*z i*g i)*(Real.sqrt (b i*f i))^2 by ring, root]
    ring
  have x2 (i : I) : (x i)^2 = (a i*b i*(z i)^2)*a i*f i := by
    unfold x
    rw [mul_pow, root]
    ring
  have y2 (i : I) : (y i)^2 ≤ b i*g i := by
    unfold y
    rw [mul_pow, root, show g i^2*(b i*f i) = b i*((g i*g i)*f i) by ring]
    exact mul_le_mul_of_nonneg_left
      ((mul_le_of_le_one_right (mul_nonneg (hg i) (hg i)) (hfu i)).trans
       (mul_le_of_le_one_right (hg i) (hgu i))) (hb i)
  have e := sum_mul_sq_le_sq_mul_sq (univ : Finset I) x y
  simp only [x1, x2] at e
  apply e.trans
  apply mul_le_mul_of_nonneg_left (sum_le_sum fun i _ => y2 i)
  exact sum_nonneg fun i _ => mul_nonneg (mul_nonneg
    (mul_nonneg (mul_nonneg (ha i) (hb i)) (sq_nonneg _)) (ha i)) (hf i)

theorem pair_expansion (a b z : I → ℝ) (w : T → ℝ) (h g : I → T → ℝ) :
    avg w (fun t => ∑ i, a i*b i*z i*(h i t*g i t)) =
      ∑ i, a i*b i*z i*kernel w h g i i := by
  unfold avg kernel
  simp only [mul_sum]
  rw [sum_comm]
  exact sum_congr rfl fun i _ => sum_congr rfl fun t _ => by ring

theorem row_expansion (a b z : I → ℝ) (w : T → ℝ) (h g : I → T → ℝ) :
    avg w (fun t => (∑ i, z i*a i*h i t)*(∑ j, b j*g j t)) =
      ∑ i, z i * ∑ j, a i*b j*kernel w h g i j := by
  unfold avg kernel
  simp only [sum_mul, mul_sum]
  conv_lhs =>
    arg 2
    ext t
    rw [sum_comm]
  rw [sum_comm]
  apply sum_congr rfl
  intro i _
  rw [sum_comm]
  exact sum_congr rfl fun j _ => sum_congr rfl fun t _ => by ring

theorem scalar_cs_end {x y : ℝ} (hy : 0 ≤ y) (h : x^2 ≤ y*x) : x ≤ y := by
  by_contra! hh
  nlinarith [mul_pos (sub_pos.mpr hh) (hy.trans_lt hh)]

theorem heat_diagonal (a b : I → ℝ) (w : T → ℝ) (h g : I → T → ℝ)
    (ha : ∀ i, 0 ≤ a i) (hb : ∀ i, 0 ≤ b i) (hw : ∀ t, 0 ≤ w t)
    (hf : ∀ i t, 0 ≤ h i t) (hfu : ∀ i t, h i t ≤ 1)
    (hg : ∀ i t, 0 ≤ g i t) (hgu : ∀ i t, g i t ≤ 1)
    (row : ∀ i, ∑ j, a i*b j*kernel w h g i j = 1) :
    ∑ i, weight a b (kernel w h g) i ≤ ∑ t, w t := by
  let z := fun i => kernel w h g i i
  let v := weight a b (kernel w h g)
  let P := fun t => ∑ i, a i*b i*z i*(h i t*g i t)
  let Q := fun t => (∑ i, v i*a i*h i t)*(∑ j, b j*g j t)
  have e : avg w P = ∑ i, v i := by
    rw [show avg w P = _ from pair_expansion a b z w h g]
    exact sum_congr rfl fun i _ => by unfold v weight z; ring
  have e2 : avg w Q = ∑ i, v i := by
    rw [show avg w Q = _ from row_expansion a b v w h g]
    simp only [row, mul_one]
  have e3 : avg w (fun t => (P t)^2) ≤ avg w Q :=
    avg_mono w hw fun t => point_cs a b (fun i => h i t) (fun i => g i t) z ha hb
      (fun i => hf i t) (fun i => hfu i t) (fun i => hg i t) (fun i => hgu i t)
  have s := sum_nonneg (s := univ) (fun t _ => hw t)
  have q := (avg_sq w P hw).trans (mul_le_mul_of_nonneg_left e3 s)
  rw [e,e2] at q
  exact scalar_cs_end s q



theorem heat_assignment (a b : I → ℝ) (w : T → ℝ) (h g : I → T → ℝ)
    (ha : ∀ i, 0 ≤ a i) (hb : ∀ i, 0 ≤ b i) (hw : ∀ t, 0 ≤ w t)
    (hf : ∀ i t, 0 ≤ h i t) (hfu : ∀ i t, h i t ≤ 1)
    (hg : ∀ i t, 0 ≤ g i t) (hgu : ∀ i t, g i t ≤ 1)
    (row : ∀ i, ∑ j, a i*b j*kernel w h g i j = 1) (p : Equiv.Perm I) :
    ∑ i, a i*b (p i)*(kernel w h g i (p i))^2 ≤ ∑ t, w t := by
  apply heat_diagonal a (b ∘ p) w h (g ∘ p) ha (fun i => hb (p i)) hw hf hfu
    (fun i => hg (p i)) (fun i => hgu (p i))
  intro i
  exact (Equiv.sum_comp p (fun j => a i * b j * kernel w h g i j)).trans (row i)

theorem heat_mixture (z : I → I → ℝ) (p : J → Equiv.Perm I) (m : J → ℝ)
    {C : ℝ} (bound : ∀ e : Equiv.Perm I, ∑ i, z i (e i) ≤ C)
    (hm : ∀ j, 0 ≤ m j) (hu : ∑ j, m j = 1) :
    ∑ i, ∑ j, m j * z i (p j i) ≤ C := by
  rw [sum_comm]
  simp_rw [← mul_sum]
  apply (avg_mono m hm (fun j => bound (p j))).trans
  rw [avg_const, hu, one_mul]

theorem scale_identity (F : I → I → ℝ) (a b : I → ℝ)
    (row : ∀ i, ∑ j, F i j = 1) (col : ∀ j, ∑ i, F i j = 1) :
    ∑ i, ∑ j, F i j * (a i + b j) = ∑ i, (a i + b i) := by
  simp only [mul_add, sum_add_distrib]
  congr 1
  · simp_rw [← sum_mul, row, one_mul]
  · rw [sum_comm]
    simp_rw [← sum_mul, col, one_mul]

theorem entropy_identity {N a b z F : ℝ} (hn : 0 < N) (ha : 0 < a)
    (hb : 0 < b) (hz : 0 < z) (h : F = a*b*z) :
    Real.log (N*F) + Real.log z⁻¹ =
      Real.log N + Real.log a + Real.log b := by
  subst F
  rw [Real.log_mul hn.ne' (by positivity), Real.log_mul (by positivity) hz.ne',
      Real.log_mul ha.ne' hb.ne', Real.log_inv]
  ring

theorem log_am (x : I → ℝ) (hx : ∀ i, 0 < x i) {y : ℝ} (hy : 0 < y)
    (h : ∑ i, x i ≤ ∑ _i : I, y) :
    ∑ i, Real.log (x i) ≤ ∑ _i : I, Real.log y := by
  have u (i : I) : y * (Real.log (x i) - Real.log y) ≤ x i - y := by
    rw [← Real.log_div (hx i).ne' hy.ne']
    apply (mul_le_mul_of_nonneg_left
      (Real.log_le_sub_one_of_pos (div_pos (hx i) hy)) hy.le).trans
    rw [mul_sub, mul_div_cancel₀ _ hy.ne', mul_one]
  have v := sum_le_sum (s := univ) (fun i _ => u i)
  rw [← mul_sum, sum_sub_distrib, sum_sub_distrib] at v
  exact sub_nonpos.mp (nonpos_of_mul_nonpos_right (v.trans (sub_nonpos.mpr h)) hy)

theorem scale_budget {a b z N : ℝ} (ha : 0 < a) (hb : 0 < b)
    (hz : 0 < z) (hn : 0 < N) :
    Real.log N + Real.log a + Real.log b =
      Real.log (N*(a*b*z^2)) + 2*Real.log z⁻¹ := by
  rw [Real.log_mul hn.ne' (by positivity), Real.log_mul (by positivity) (by positivity),
      Real.log_mul ha.ne' hb.ne', Real.log_pow, Real.log_inv]
  push_cast
  ring

theorem weighted_delta (a b : I → ℝ) (z u : I → I → ℝ)
    {d C : ℝ} (hd : 0 < d) (ha : ∀ i, 0 ≤ a i) (hb : ∀ i, 0 ≤ b i)
    (hu : ∀ i j, 0 ≤ u i j) (good : ∀ i j, u i j ≠ 0 → d ≤ z i j)
    (h : ∑ i, ∑ j, u i j * (a i * b j * z i j) * z i j ≤ C) :
    ∑ i, a i * ∑ j, u i j * b j ≤ C/d^2 := by
  rw [le_div_iff₀ (by positivity : 0 < d^2)]
  apply le_trans _ h
  simp only [sum_mul, mul_sum]
  apply sum_le_sum
  intro i _
  apply sum_le_sum
  intro j _
  by_cases e : u i j = 0
  · simp [e]
  · have t := pow_le_pow_left₀ hd.le (good i j e) 2
    apply (mul_le_mul_of_nonneg_left t
      (mul_nonneg (ha i) (mul_nonneg (hu i j) (hb j)))).trans
    exact le_of_eq (by ring)

theorem spread_vector (x : I → ℝ) (p : I → ℝ) (hp : ∀ i, 0 ≤ p i)
    (hu : ∑ i, p i = 1) : avg p x ^ 2 ≤ avg p (fun i => x i ^ 2) := by
  simpa only [hu, one_mul] using avg_sq p x hp

theorem spread_norm (x : I → J → ℝ) (p : I → ℝ) (hp : ∀ i, 0 ≤ p i)
    (hu : ∑ i, p i = 1) (hx : ∀ i, ∑ j, x i j ^ 2 ≤ 1) :
    ∑ j, avg p (fun i => x i j) ^ 2 ≤ 1 := by
  apply (sum_le_sum (s := univ)
    (fun j _ => spread_vector (fun i => x i j) p hp hu)).trans
  unfold avg
  rw [sum_comm]
  simp only [← mul_sum]
  exact (sum_le_sum fun i _ => mul_le_of_le_one_right (hp i) (hx i)).trans hu.le

theorem balance_left {a c : ℝ} (ha : 0 < a) (hc : 0 < c) :
    a / Real.sqrt (a/c) = Real.sqrt (a*c) := by
  rw [Real.sqrt_div ha.le, Real.sqrt_mul ha.le]
  have h := Real.sq_sqrt ha.le
  have u := Real.sqrt_pos.mpr ha
  have v := Real.sqrt_pos.mpr hc
  field_simp
  linarith

theorem balance_right {a c : ℝ} (ha : 0 < a) (hc : 0 < c) :
    c * Real.sqrt (a/c) = Real.sqrt (a*c) := by
  rw [Real.sqrt_div ha.le, Real.sqrt_mul ha.le]
  have h := Real.sq_sqrt hc.le
  have v := Real.sqrt_pos.mpr hc
  field_simp
  linarith

theorem balance_pair {a b c d z : ℝ} (ha : 0 < a) (hb : 0 < b)
    (hc : 0 < c) (hd : 0 < d) :
    (a*d*z)/Real.sqrt (a/c) * Real.sqrt (b/d) =
      Real.sqrt (a*c) * Real.sqrt (b*d) * z := by
  rw [← balance_left ha hc, ← balance_right hb hd]
  ring

theorem cut_edge {x z d : ℝ} (hx : 0 ≤ x) (hz : 0 < z) (hd : z ≤ d) :
    x ≤ d^2*(x/z^2) := by
  have h : x = z^2*(x/z^2) := (mul_div_cancel₀ _ (by positivity : z^2 ≠ 0)).symm
  exact h.le.trans (mul_le_mul_of_nonneg_right (pow_le_pow_left₀ hz.le hd 2)
    (div_nonneg hx (sq_nonneg _)))

theorem cut_cost {F z d : ℝ} (hf : 0 ≤ F) (hz : 0 < z) (hd : z ≤ d) :
    F * Real.log d⁻¹ ≤ F * Real.log z⁻¹ := by
  apply mul_le_mul_of_nonneg_left _ hf
  rw [Real.log_inv, Real.log_inv]
  exact neg_le_neg (Real.log_le_log hz hd)

theorem trace_telescope (f : ℕ → ℝ) {c : ℝ} (h : ∀ i, f (i+1) ≤ f i + c)
    (p : ℕ) : f p ≤ f 0 + p*c := by
  induction p with
  | zero => simp
  | succ p ih =>
    push_cast
    linarith [h p]

theorem weighted_trace {x y C q S l : ℝ} (hc : 0 ≤ C)
    (h1 : x ≤ C*q+y) (h2 : y ≤ S) (h3 : q ≤ l) : x ≤ C*l+S :=
  h1.trans (add_le_add (mul_le_mul_of_nonneg_left h3 hc) h2)

theorem tail_entropy {a b C : ℝ} (ha : 0 ≤ a) (h : a+b ≤ C) : b ≤ C := by
  linarith

theorem drop_bound {J u x y z : ℝ} (hx : 0 ≤ x) (hy : 0 ≤ y)
    (hz : 0 ≤ z) (h1 : x ≤ J/u) (h2 : y ≤ 1/u) (h3 : z ≤ 1/u) :
    x*y*z ≤ J/u^3 := by
  have h := mul_le_mul h1 h2 hy (hx.trans h1)
  exact (mul_le_mul h h3 hz ((mul_nonneg hx hy).trans h)).trans (le_of_eq (by ring))

theorem leak_scale (x : ℝ) : -((3/5)*x)/3 = ((3/5)*x-x)/2 := by ring


/- Gaussian shifts and multi-interval comparisons. -/
theorem complete_square {x y t b : ℝ} (hb : b ≠ 0) :
    -b*(x-y)^2+t*(x-y) = -b*(x-y-t/(2*b))^2 + t^2/(4*b) := by
  field_simp
  ring

theorem shift_sum (x y t : I → ℝ) {b : ℝ} (hb : b ≠ 0) :
    (∑ i, (-b*(x i-y i)^2+t i*(x i-y i))) =
     (∑ i, -b*(x i-y i-t i/(2*b))^2) + (∑ i, t i^2)/(4*b) := by
  simp_rw [complete_square hb]
  rw [sum_add_distrib]
  simp only [div_eq_mul_inv, sum_mul]

theorem split_kernel {x y z b : ℝ} :
    -b*(x-z)^2-b*(z-y)^2 =
      -(b/2)*(x-y)^2-2*b*(z-(x+y)/2)^2 := by ring

theorem conjugate_product {u v c : ℝ} (hu : 0 ≤ u)
    (h : u ≤ Real.exp (c/4)) (g : v ≤ Real.exp (c/4)) :
    u*v ≤ Real.exp (c/2) := by
  have e : Real.exp (c/4)*Real.exp (c/4) = Real.exp (c/2) := by
    rw [← Real.exp_add, show c/4+c/4 = c/2 by ring]
  apply le_trans _ e.le
  exact (mul_le_mul_of_nonneg_left g hu).trans
    (mul_le_mul_of_nonneg_right h (Real.exp_pos _).le)

theorem tilt_power {x t : ℝ} (hx : 0 ≤ x) (ht : x ≤ Real.exp (t/2)) (n : ℕ) :
    x^n ≤ Real.exp (n*t/2) := by
  rw [show (n:ℝ)*t/2 = (n:ℝ)*(t/2) by ring, Real.exp_nat_mul]
  exact pow_le_pow_left₀ hx ht n

theorem multi_tilt (x t : I → ℝ) (hx : ∀ i, 0 ≤ x i)
    (h : ∀ i, x i ≤ Real.exp (t i)) :
    ∏ i, x i ≤ Real.exp (∑ i, t i) := by
  rw [Real.exp_sum]
  exact prod_le_prod (fun i _ => hx i) (fun i _ => h i)

theorem gaussian_compare (q x y : I → ℝ) (hq : ∀ i, 0 ≤ q i)
    {C : ℝ} (h : ∀ i, x i ≤ C*y i) : avg q x ≤ C * avg q y := by
  apply (avg_mono q hq h).trans
  unfold avg
  rw [mul_sum]
  exact le_of_eq (sum_congr rfl fun i _ => by ring)

theorem exp_tangent {x y : ℝ} :
    Real.exp x * (1 + y-x) ≤ Real.exp y := by
  have z := mul_le_mul_of_nonneg_left (Real.add_one_le_exp (y-x)) (Real.exp_pos x).le
  rw [← Real.exp_add, show x+(y-x) = y by ring] at z
  linarith

theorem finite_jensen (q x : I → ℝ) (hq : ∀ i, 0 ≤ q i)
    (hu : ∑ i, q i = 1) : Real.exp (avg q x) ≤ avg q (fun i => Real.exp (x i)) := by
  apply le_trans _ (avg_mono q hq (fun i => exp_tangent (x := avg q x) (y := x i)))
  have h : ∑ i, q i*(Real.exp (avg q x)*(1+x i-avg q x)) =
      Real.exp (avg q x)*((∑ i, q i) + avg q x - (∑ i, q i)*avg q x) := by
    unfold avg
    rw [sum_mul (s := univ) (f := q), ← sum_add_distrib, ← sum_sub_distrib, mul_sum]
    exact sum_congr rfl fun i _ => by ring
  change Real.exp (avg q x) ≤ ∑ i, q i * _
  rw [h, hu]
  simp

omit [Fintype I] in
theorem drift_path {G : Type*} [Group G] (x : I → G) (i j k : I) (u v : G) :
    (x i)⁻¹ * u * x j * ((x j)⁻¹ * v * x k) = (x i)⁻¹ * (u*v) * x k := by group

theorem jet_cost {x y a d : ℝ} (h1 : x ≤ 1)
    (hy : 0 ≤ y) (ha : 0 ≤ a) (h2 : a ≤ d) :
    -(d*y) ≤ a*x*(-y) := by
  nlinarith [mul_le_mul_of_nonneg_right
    ((mul_le_of_le_one_right ha h1).trans h2) hy]

theorem centered_shift {a b c : ℝ} (ha : 0 ≤ a) (h : b ≤ c) :
    Real.exp (-(a*c)) ≤ Real.exp (-(a*b)) := by
  exact Real.exp_le_exp.mpr (neg_le_neg (mul_le_mul_of_nonneg_left h ha))

theorem frac_entropy {a x y : ℝ} (ha : a ≤ 1) (hx : 0 < x) (hu : x ≤ 1)
    (hy : 0 < y) :
    x * (Real.log y - a*Real.log x) ≤ x * Real.log (y/x) := by
  rw [Real.log_div hy.ne' hx.ne']
  have h := Real.log_nonpos hx.le hu
  exact mul_le_mul_of_nonneg_left (sub_le_sub_left
    (by nlinarith [mul_nonpos_of_nonneg_of_nonpos (sub_nonneg.mpr ha) h]) _) hx.le

theorem log_sum_step {x y c : ℝ} (hx : 0 < x) (hy : 0 < y) (hc : 0 < c) :
    x * Real.log (y/x) ≤ x * Real.log c + y/c - x := by
  have h := mul_le_mul_of_nonneg_left
    (Real.log_le_sub_one_of_pos (div_pos hy (mul_pos hx hc))) hx.le
  rw [Real.log_div hy.ne' (mul_pos hx hc).ne', Real.log_mul hx.ne' hc.ne',
      mul_sub x (y/(x*c)), mul_one, show x*(y/(x*c))=y/c by field_simp] at h
  rw [Real.log_div hy.ne' hx.ne']
  linarith

theorem log_sum_off (x y : I → ℝ) (hx : ∀ i, 0 < x i) (hy : ∀ i, 0 < y i)
    {c : ℝ} (hc : 0 < c) (h : ∑ i, y i = (∑ i, x i)*c) :
    (∑ i, x i * Real.log (y i/x i)) ≤ (∑ i, x i) * Real.log c := by
  apply (sum_le_sum (s := univ) (fun i _ => log_sum_step (hx i) (hy i) hc)).trans
  rw [sum_sub_distrib, sum_add_distrib, ← sum_mul]
  simp only [div_eq_mul_inv, ← sum_mul]
  rw [h, mul_inv_cancel_right₀ hc.ne']
  linarith

theorem scaled_entropy_loss {a s z : ℝ} (hs : 0 < s) (hz : 0 < z)
    (h : 0 ≤ a*s + s*Real.log (z/s)) : s ≤ Real.exp a*z := by
  have t : Real.log s ≤ a+Real.log z := by
    rw [Real.log_div hz.ne' hs.ne'] at h
    apply le_of_mul_le_mul_left _ hs
    linarith
  simpa only [Real.exp_log hs, Real.exp_add, Real.exp_log hz] using
    (Real.exp_le_exp.mpr t)

theorem cross_average (q r s : I → ℝ) (w : J → ℝ) (g : I → J → ℝ)
    (h : ∀ i, avg w (g i) = r i) :
    avg q (fun i => avg w (fun j => s i * g i j)) = avg q (fun i => s i*r i) := by
  have z (i : I) : avg w (fun j => s i * g i j) = s i * r i := by
    rw [← h i]
    unfold avg
    rw [mul_sum]
    exact sum_congr rfl fun j _ => by ring
  simp only [z]

theorem many_good {x y B r : ℝ} (hr : 0 < r) (hb : y*r ≤ x)
    (hu : x ≤ B*r/2) : y ≤ B/2 := by
  apply le_of_mul_le_mul_right _ hr
  nlinarith

theorem sign_square {x y : ℝ} (hx : |x| ≤ 1) (hy : |y| ≤ 1) :
    |x^2-y^2| ≤ 2*|x-y| := by
  rw [sq_sub_sq, abs_mul]
  exact mul_le_mul_of_nonneg_right ((abs_add_le _ _).trans (by linarith)) (abs_nonneg _)

theorem sign_control {x y z : ℝ} (hx : |x| ≤ 1) (hy : |y| ≤ 1)
    (h : |x-y| ≤ z) : |x^2-y^2| ≤ 2*z := by
  exact (sign_square hx hy).trans (by linarith)

end Heatline221

#print axioms Heatline221.head
#print axioms Heatline221.next_frame
#print axioms Heatline221.electric
#print axioms Heatline221.change_base
#print axioms Heatline221.same_terminal
#print axioms Heatline221.avg
#print axioms Heatline221.avg_mono
#print axioms Heatline221.avg_sq
#print axioms Heatline221.avg_const
#print axioms Heatline221.sum_cols
#print axioms Heatline221.scalar_switch
#print axioms Heatline221.square_switch
#print axioms Heatline221.upper_markov
#print axioms Heatline221.markov_exp
#print axioms Heatline221.score_bound
#print axioms Heatline221.entropy_tangent
#print axioms Heatline221.entropy_group
#print axioms Heatline221.sorting_loss
#print axioms Heatline221.sorting_gap
#print axioms Heatline221.log_scale
#print axioms Heatline221.log_scale_small
#print axioms Heatline221.prod_deficit
#print axioms Heatline221.max_mass
#print axioms Heatline221.abs_det_mass
#print axioms Heatline221.normalized_tv
#print axioms Heatline221.frame_cost
#print axioms Heatline221.near_cone
#print axioms Heatline221.sign_pair
#print axioms Heatline221.common_terminal
#print axioms Heatline221.sign_budget
#print axioms Heatline221.sign_iterate
#print axioms Heatline221.max_second
#print axioms Heatline221.row_square
#print axioms Heatline221.hadamard_step
#print axioms Heatline221.det_block
#print axioms Heatline221.contraction_exp
#print axioms Heatline221.disjoint_start
#print axioms Heatline221.chain_return
#print axioms Heatline221.thinning
#print axioms Heatline221.thinning_budget
#print axioms Heatline221.short_tally
#print axioms Heatline221.low_change
#print axioms Heatline221.close_pair
#print axioms Heatline221.iterate_fixed
#print axioms Heatline221.fixed_window
#print axioms Heatline221.posterior_diff
#print axioms Heatline221.posterior_miss
#print axioms Heatline221.row_le_collision
#print axioms Heatline221.uniform_guess
#print axioms Heatline221.kernel
#print axioms Heatline221.weight
#print axioms Heatline221.point_cs
#print axioms Heatline221.pair_expansion
#print axioms Heatline221.row_expansion
#print axioms Heatline221.scalar_cs_end
#print axioms Heatline221.heat_diagonal
#print axioms Heatline221.heat_assignment
#print axioms Heatline221.heat_mixture
#print axioms Heatline221.scale_identity
#print axioms Heatline221.entropy_identity
#print axioms Heatline221.log_am
#print axioms Heatline221.scale_budget
#print axioms Heatline221.weighted_delta
#print axioms Heatline221.spread_vector
#print axioms Heatline221.spread_norm
#print axioms Heatline221.balance_left
#print axioms Heatline221.balance_right
#print axioms Heatline221.balance_pair
#print axioms Heatline221.cut_edge
#print axioms Heatline221.cut_cost
#print axioms Heatline221.trace_telescope
#print axioms Heatline221.weighted_trace
#print axioms Heatline221.tail_entropy
#print axioms Heatline221.drop_bound
#print axioms Heatline221.leak_scale
#print axioms Heatline221.complete_square
#print axioms Heatline221.shift_sum
#print axioms Heatline221.split_kernel
#print axioms Heatline221.conjugate_product
#print axioms Heatline221.tilt_power
#print axioms Heatline221.multi_tilt
#print axioms Heatline221.gaussian_compare
#print axioms Heatline221.exp_tangent
#print axioms Heatline221.finite_jensen
#print axioms Heatline221.drift_path
#print axioms Heatline221.jet_cost
#print axioms Heatline221.centered_shift
#print axioms Heatline221.frac_entropy
#print axioms Heatline221.log_sum_step
#print axioms Heatline221.log_sum_off
#print axioms Heatline221.scaled_entropy_loss
#print axioms Heatline221.cross_average
#print axioms Heatline221.many_good
#print axioms Heatline221.sign_square
#print axioms Heatline221.sign_control
