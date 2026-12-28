import Mathlib.Analysis.MeanInequalities
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Algebra.BigOperators.Group.List.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite algebra for the two seams, the distinct choices of a seam in
   successive time strips, and the two inner cuts. -/
noncomputable section
namespace Shutter251
open Finset

variable {a b c d e f g h k m p q r s t u v w x y z : ℝ}

def trunc (m x : ℝ) := max (-m) (min m x)

theorem trunc_sums (hm : 0 ≤ m) :
    min 0 (x+y) ≤ trunc m x + trunc m y ∧
    trunc m x + trunc m y ≤ max 0 (x+y) := by
  simp only [trunc, min_def, max_def]
  split_ifs <;> constructor <;> linarith

theorem clip_product (hx : 0 ≤ x) (hy : 0 ≤ y) :
    min 1 x * min 1 y ≤ min 1 (x * y) := by
  have hn : 0 ≤ min 1 y := le_min zero_le_one hy
  apply le_min
  · exact (mul_le_of_le_one_left hn (min_le_left _ _)).trans (min_le_left _ _)
  exact mul_le_mul (min_le_right ..) (min_le_right ..) hn hx

theorem clip_split (hx : 0 ≤ x) (hy : 0 ≤ y) :
    min 1 (x*y) ≤ min 1 x + min 1 y := by
  rcases le_total 1 x with h | h
  · rw [min_eq_left h]
    exact (min_le_left _ _).trans (le_add_of_nonneg_right (le_min zero_le_one hy))
  rw [min_eq_right h]
  rcases le_total 1 y with h' | h'
  · rw [min_eq_left h']
    exact (min_le_left _ _).trans (le_add_of_nonneg_left hx)
  rw [min_eq_right h']
  exact (min_le_right _ _).trans
    ((mul_le_of_le_one_right hx h').trans (le_add_of_nonneg_right hy))

theorem row_rescale (hx : 0 ≤ x) :
    (x / max 1 x) ^ 2 = min 1 (x ^ 2) := by
  rcases le_total x 1 with h | h
  · rw [max_eq_left h, div_one, min_eq_right (by nlinarith : x^2 ≤ 1)]
  rw [max_eq_right h, div_self (by linarith : x ≠ 0), one_pow,
    min_eq_left (by nlinarith : 1 ≤ x^2)]

theorem same_row_swap (hx : 0 < x) (hy : 0 < y) :
    (a*x*b)*(c*y*d)*(s*t/(x*y)) = (a*s*d)*(c*t*b) := by
  field_simp

theorem scaled_arms (ha : 0 < a) (hb : 0 < b) (hc : 0 < c)
    (hd : 0 < d) (hx : 0 < x) (hy : 0 < y) :
    (s/(a*d))/(x/(a*b)) * ((t/(c*b))/(y/(c*d))) = s*t/(x*y) := by
  field_simp

theorem cut_ratio (ha : 0 < a) (hb : 0 ≤ b) :
    min 1 (b/x) ≤ (if x < a then (1:ℝ) else 0) + min 1 (b/a) := by
  split
  · exact (min_le_left ..).trans
      (le_add_of_nonneg_right (le_min zero_le_one (div_nonneg hb ha.le)))
  next h =>
    rw [zero_add]
    exact min_le_min le_rfl (div_le_div_of_nonneg_left hb ha (le_of_not_gt h))

section Finite
variable {ι κ : Type*} [Fintype ι] [Fintype κ]

theorem equal_marginals (P Q : ι → κ → ℝ) (f : ι → ℝ) (g : κ → ℝ)
    (hr : ∀ i, ∑ j, P i j = ∑ j, Q i j)
    (hc : ∀ j, ∑ i, P i j = ∑ i, Q i j) :
    ∑ i, ∑ j, P i j * (f i + g j) = ∑ i, ∑ j, Q i j * (f i + g j) := by
  simp_rw [mul_add, sum_add_distrib]
  congr 1
  · simp_rw [← sum_mul, hr]
  rw [sum_comm, sum_comm (f := fun i j => Q i j * g j)]
  simp_rw [← sum_mul, hc]

theorem transport_weak (P Q c : ι → κ → ℝ) (f : ι → ℝ) (g : κ → ℝ)
    (hr : ∀ i, ∑ j, P i j = ∑ j, Q i j)
    (hc : ∀ j, ∑ i, P i j = ∑ i, Q i j)
    (hq : ∀ i j, 0 ≤ Q i j) (h : ∀ i j, f i + g j ≤ c i j) :
    (∑ i, ∑ j, P i j * c i j) - (∑ i, ∑ j, Q i j * c i j) ≤
    ∑ i, ∑ j, P i j * (c i j - (f i + g j)) := by
  simp_rw [mul_sub, sum_sub_distrib, equal_marginals P Q f g hr hc]
  apply sub_le_sub_left
  exact sum_le_sum (fun i _ => sum_le_sum
    (fun j _ => mul_le_mul_of_nonneg_left (h i j) (hq i j)))

theorem finite_entropy (p q a : ι → ℝ) (hp : ∀ i, 0 < p i)
    (hq : ∀ i, 0 < q i) (ha : ∀ i, 0 < a i) (hz : 0 < z)
    (hz' : ∑ i, p i * a i = z) (hq' : ∑ i, q i = 1) :
    -Real.log z ≤ ∑ i, q i * (Real.log (q i / p i) - Real.log (a i)) := by
  have h (i : ι) :
      q i * (-Real.log z) + (q i - p i * a i / z) ≤
        q i * (Real.log (q i / p i) - Real.log (a i)) := by
    have h₁ := hp i
    have h₂ := hq i
    have h₃ := ha i
    have hh := Real.log_le_sub_one_of_pos
      (show 0 < p i * a i / z / q i by positivity)
    rw [Real.log_div (by positivity) h₂.ne', Real.log_div (by positivity) hz.ne',
        Real.log_mul h₁.ne' h₃.ne'] at hh
    have ht := mul_le_mul_of_nonneg_left hh h₂.le
    rw [mul_sub (q i) (_ / _), mul_div_cancel₀ _ h₂.ne'] at ht
    rw [Real.log_div h₂.ne' h₁.ne']
    linarith
  have ht := sum_le_sum (s := univ) (fun i _ => h i)
  rw [sum_add_distrib, ← sum_mul, sum_sub_distrib, ← sum_div, hz', hq',
      div_self hz.ne', one_mul, sub_self, add_zero] at ht
  exact ht

theorem finite_tilt (p a : ι → ℝ) (hp : ∀ i, 0 < p i)
    (ha : ∀ i, 0 < a i) (hz : 0 < z) (hz' : ∑ i, p i * a i = z) :
    ∑ i, p i * a i / z *
      (Real.log (p i * a i / z / p i) - Real.log (a i)) = -Real.log z := by
  have he (i : ι) :
      Real.log (p i * a i / z / p i) - Real.log (a i) = -Real.log z := by
    have h₁ := hp i
    have h₂ := ha i
    rw [Real.log_div (by positivity) h₁.ne', Real.log_div (by positivity) hz.ne',
        Real.log_mul h₁.ne' h₂.ne']
    ring
  simp_rw [he, ← sum_mul, ← sum_div, hz', div_self hz.ne', one_mul]

theorem swap_sum (A C : ι → ℝ) (B D : κ → ℝ) (K R : ι → κ → ℝ)
    (hK : ∀ i j, 0 < K i j) :
    (∑ i, ∑ j, ∑ i', ∑ j',
      (A i * K i j * B j) * (C i' * K i' j' * D j') *
        (R i j' * R i' j / (K i j * K i' j'))) =
    (∑ i, ∑ j', A i * R i j' * D j') * (∑ i', ∑ j, C i' * R i' j * B j) := by
  simp_rw [same_row_swap (hK _ _) (hK _ _)]
  rw [sum_mul]
  apply sum_congr rfl
  intro i _
  calc
    _ = ∑ j, ∑ j', ∑ i', A i * R i j' * D j' * (C i' * R i' j * B j) :=
      sum_congr rfl (fun j _ => sum_comm)
    _ = _ := by
      rw [sum_comm, sum_mul]
      apply sum_congr rfl
      intro j' _
      rw [sum_comm]
      simp_rw [mul_sum]

theorem cap_mean (w f : ι → ℝ) (hw : ∀ i, 0 ≤ w i) :
    ∑ i, w i * min 1 (f i) ≤ min (∑ i, w i) (∑ i, w i * f i) := by
  apply le_min
  · exact sum_le_sum (fun i _ => mul_le_of_le_one_right (hw i) (min_le_left ..))
  exact sum_le_sum (fun i _ => mul_le_mul_of_nonneg_left (min_le_right ..) (hw i))

theorem mean_square (w f : ι → ℝ) (hw : ∀ i, 0 ≤ w i) :
    (∑ i, w i * f i)^2 ≤ (∑ i, w i) * ∑ i, w i * (f i)^2 := by
  apply sum_sq_le_sum_mul_sum_of_sq_le_mul univ (fun i _ => hw i)
    (fun i _ => mul_nonneg (hw i) (sq_nonneg _))
  intro i _
  exact le_of_eq (by ring)

theorem masked_overlap (w D z g : ι → ℝ)
    (hw : ∀ i, 0 ≤ w i) (hd : ∀ i, 0 ≤ D i)
    (hz : ∀ i, 0 ≤ z i) (hz' : ∀ i, z i ≤ 1)
    (hg : ∀ i, 0 ≤ g i) (h : ∀ i, z i ≤ D i * g i) :
    (∑ i, w i * z i)^2 ≤ (∑ i, w i * D i) * ∑ i, w i * g i := by
  apply sum_sq_le_sum_mul_sum_of_sq_le_mul univ
    (fun i _ => mul_nonneg (hw i) (hd i))
    (fun i _ => mul_nonneg (hw i) (hg i))
  intro i _
  have h' : (z i)^2 ≤ D i * g i := by nlinarith [h i, hz i, hz' i]
  nlinarith [mul_le_mul_of_nonneg_left h' (sq_nonneg (w i))]

theorem atom_product (a s : ι → ℝ) (b t : κ → ℝ)
    (hs : ∀ i, 0 ≤ s i) (ht : ∀ j, 0 ≤ t j) :
    (∑ i, a i * min 1 (s i)) * (∑ j, b j * min 1 (t j)) =
      ∑ i, ∑ j, a i * b j * (min 1 (s i) * min 1 (t j)) ∧
      (∀ i j, min 1 (s i) * min 1 (t j) ≤ min 1 (s i * t j)) := by
  refine ⟨?_, fun i j => clip_product (hs i) (ht j)⟩
  rw [sum_mul]
  apply sum_congr rfl
  intro i _
  rw [mul_sum]
  exact sum_congr rfl (fun j _ => by ring)

theorem dropping_a_cell (w : ι → ℝ) (hw : ∀ i, 0 ≤ w i) (h : ∀ i, w i ≤ p) :
    ∑ i, (w i)^2 ≤ (∑ i, w i)*p := by
  rw [sum_mul]
  apply sum_le_sum
  intro i _
  rw [sq]
  exact mul_le_mul_of_nonneg_left (h i) (hw i)

theorem cell_mass (w h : ι → ℝ) (hw : ∀ i, 0 ≤ w i) (hh : ∀ i, w i ≤ h i) :
    (∑ i, w i)^2 ≤ (Fintype.card ι:ℝ) * ∑ i, w i * h i := by
  have ha := sum_mul_sq_le_sq_mul_sq univ (fun _ : ι => (1:ℝ)) w
  simp only [one_mul, one_pow, sum_const, card_univ, nsmul_eq_mul, mul_one] at ha
  apply ha.trans
  apply mul_le_mul_of_nonneg_left _ (by positivity)
  apply sum_le_sum
  intro i _
  rw [sq]
  exact mul_le_mul_of_nonneg_left (hh i) (hw i)

variable [DecidableEq ι]

def injectiveSum : List (ι → ℝ) → Finset ι → ℝ
  | [], _ => 1
  | f :: fs, u => ∑ i ∈ univ \ u, f i * injectiveSum fs (insert i u)

theorem available_sum (w : ι → ℝ) (u : Finset ι) (k : ℕ)
    (hk : u.card ≤ k) (hw : ∀ i, 0 ≤ w i) (hw' : ∀ i, w i ≤ 1) :
    max ((∑ i, w i) - (k:ℝ)) 0 ≤ ∑ i ∈ univ \ u, w i := by
  apply max_le _ (sum_nonneg (fun i _ => hw i))
  have hu : ∑ i ∈ u, w i ≤ (k:ℝ) := by
    calc
      _ ≤ ∑ _i ∈ u, (1:ℝ) := sum_le_sum (fun i _ => hw' i)
      _ = (u.card:ℝ) := by simp
      _ ≤ _ := by exact_mod_cast hk
  linarith [sum_sdiff (subset_univ u) (f := w)]

theorem distinct_lower (fs : List (ι → ℝ)) (u : Finset ι) (k : ℕ)
    (hk : u.card + fs.length ≤ k+1)
    (hw : ∀ f ∈ fs, ∀ i, 0 ≤ f i ∧ f i ≤ 1) :
    (fs.map fun w => max ((∑ i, w i) - (k:ℝ)) 0).prod ≤ injectiveSum fs u := by
  induction fs generalizing u with
  | nil => simp [injectiveSum]
  | cons w fs ih =>
    have he := available_sum w u k (by simp only [List.length_cons] at hk; omega)
      (fun i => (hw w (by simp) i).1) (fun i => (hw w (by simp) i).2)
    simp only [List.map_cons, List.prod_cons, injectiveSum]
    apply (mul_le_mul_of_nonneg_right he ?_).trans
    · rw [sum_mul]
      apply sum_le_sum
      intro i _
      apply mul_le_mul_of_nonneg_left _ (hw w (by simp) i).1
      apply ih
      · have hle := card_insert_le i u
        simp only [List.length_cons] at hk
        omega
      exact fun f hf => hw f (List.mem_cons_of_mem w hf)
    exact List.prod_nonneg (by
      intro x hx
      obtain ⟨v, _, rfl⟩ := List.mem_map.mp hx
      exact le_max_right _ _)

end Finite

theorem rank_threshold
    (hp' : p^2 ≤ d) (hd : d ≤ 2*s^2*u) (hu : u^2 ≤ e) :
    p^4 ≤ 4*s^4*e := by
  have hx := pow_le_pow_left₀ (sq_nonneg p) (hp'.trans hd) 2
  nlinarith [mul_le_mul_of_nonneg_left hu (show 0 ≤ 4*s^4 by positivity)]

theorem distinct_ceiling {n : ℕ} (hn : n ≠ 0) (hb : 0 ≤ b)
    (h : max (a - c) 0 ^ n ≤ b ^ n) : a ≤ c + b := by
  have he := (pow_le_pow_iff_left₀ (le_max_right (a-c) 0) hb hn).mp h
  linarith [le_max_left (a-c) (0:ℝ)]

theorem cross_loss (hu : 0 < u) (hu' : u^2 = a*c)
    (h : e ≤ 2*(u + a*(b+c/u)+d)) : e ≤ 4*u+2*a*b+2*d := by
  have h' : a*(c/u) = u := by rw [← mul_div_assoc, div_eq_iff hu.ne']; nlinarith
  linarith

theorem joint_tail (hp : 0 ≤ p) (ht : 0 ≤ t)
    (ha : p*t ≤ a) (hb : p*t ≤ b) : (p*t)^2 ≤ a*b := by
  have h := mul_nonneg hp ht
  rw [sq]
  exact mul_le_mul ha hb h (h.trans ha)

theorem three_labels (A B : Fin 3 → Prop) (h : ∀ i, A i ∨ B i) :
    ∃ i j, i ≠ j ∧ ((A i ∧ A j) ∨ (B i ∧ B j)) := by
  rcases h 0 with a | b <;> rcases h 1 with c | d
  · exact ⟨0,1,by decide,Or.inl ⟨a,c⟩⟩
  · rcases h 2 with e | f
    · exact ⟨0,2,by decide,Or.inl ⟨a,e⟩⟩
    · exact ⟨1,2,by decide,Or.inr ⟨d,f⟩⟩
  · rcases h 2 with e | f
    · exact ⟨1,2,by decide,Or.inl ⟨c,e⟩⟩
    · exact ⟨0,2,by decide,Or.inr ⟨b,f⟩⟩
  exact ⟨0,1,by decide,Or.inr ⟨b,d⟩⟩

theorem count_triples (n : ℕ) : n ≤ 2 + n.choose 3 := by
  induction n with
  | zero => omega
  | succ n ih =>
    by_cases h : n < 2
    · omega
    rw [Nat.choose_succ_succ]
    change n + 1 ≤ 2 + (n.choose 2 + n.choose 3)
    have hx : 0 < n.choose 2 := Nat.choose_pos (by omega)
    omega

theorem probability_window (h : a ≤ m + a/4 + a/4) : a/2 ≤ m := by linarith

theorem diagonal_order (hz : 0 < z) (hn : 0 < m) (hn' : 4 ≤ m*z)
    (hn'' : m*z ≤ 5) (hd : z^2 ≤ 2*m*d) (he : m^2*e ≤ z)
    (ha : d-e ≤ 2*a) : z^3/40 ≤ a := by
  have h' : 2*m*e ≤ z^2/2 := by
    apply (mul_le_mul_iff_right₀ hn).mp
    nlinarith [mul_le_mul_of_nonneg_right hn' hz.le]
  have hp : z^2 ≤ 8*m*a := by nlinarith [mul_le_mul_of_nonneg_left ha hn.le]
  have ha' : 0 ≤ a := nonneg_of_mul_nonneg_right (by nlinarith : 0 ≤ m*a) hn
  nlinarith [mul_le_mul_of_nonneg_right hp hz.le, mul_le_mul_of_nonneg_right hn'' ha']

theorem pivot_ratio (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (hk : 0 < k) (hv : 0 < v) :
    (a*m*b/k)/(c*m*d/v) = (a/c)*(b/d)*v/k ∨ m = 0 := by
  by_cases h : m = 0
  · exact Or.inr h
  left
  field_simp

theorem class_crossing (h : |x-y| ≤ a) (hy : 2*a ≤ y) : a ≤ x := by
  linarith [(abs_le.mp h).1]

theorem lower_piece (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c)
    (h : t ≤ d) (hd : a*b*c*d ≤ k) : a*b*c*t ≤ k :=
  (mul_le_mul_of_nonneg_left h (by positivity : 0 ≤ a*b*c)).trans hd

theorem captured_ratio (hx : 0 ≤ x) (hb : b ≤ c) (hc : 0 < c)
    (ht : 0 ≤ t) (h : a ≤ b*x) : t*a/c ≤ t*x := by
  rw [div_le_iff₀ hc]
  nlinarith [mul_le_mul_of_nonneg_left (show a ≤ c*x from
    h.trans (mul_le_mul_of_nonneg_right hb hx)) ht]

theorem clip_lower (h : |x-y| ≤ a) (hx : 0 ≤ x) :
    0 ≤ max 0 (y-a) ∧ max 0 (y-a) ≤ x ∧ x-max 0 (y-a) ≤ 2*a := by
  have ht := abs_le.mp h
  refine ⟨le_max_left _ _, max_le hx (by linarith [ht.1]), ?_⟩
  linarith [le_max_right 0 (y-a), ht.2]

theorem cube_weight :
    ((1+a*u)*(1+a*v)+(1-a*u)*(1-a*v))/2 = 1+a^2*u*v := by ring

theorem cube_second (hf : 0 ≤ f) (hf' : f ≤ 4) : f^2 ≤ 4*f := by nlinarith

theorem cube_relative (ha : 0 < a) (h : a ≤ x) :
    x*((1-1/x)^2) ≤ (x-1)^2/a := by
  have hx' : 0 < x := lt_of_lt_of_le ha h
  field_simp
  nlinarith [mul_le_mul_of_nonneg_left h (sq_nonneg (x-1))]

theorem cube_far (hm : 0 < m) (hh : 0 ≤ h) (hs : s ≤ 1)
    (hx : 1-s ≤ a/8) (hk : a/4 ≤ 1-s+2*s*h/m) : a*m/16 ≤ h := by
  have h' := (le_div_iff₀ hm).mp
    (show a/4 - (1-s) ≤ 2*s*h/m from by linarith)
  nlinarith [mul_le_mul_of_nonneg_right hx hm.le]

#print axioms trunc_sums
#print axioms equal_marginals
#print axioms transport_weak
#print axioms finite_entropy
#print axioms finite_tilt
#print axioms clip_product
#print axioms clip_split
#print axioms row_rescale
#print axioms same_row_swap
#print axioms scaled_arms
#print axioms cut_ratio
#print axioms swap_sum
#print axioms cap_mean
#print axioms mean_square
#print axioms masked_overlap
#print axioms atom_product
#print axioms dropping_a_cell
#print axioms cell_mass
#print axioms available_sum
#print axioms distinct_lower
#print axioms rank_threshold
#print axioms distinct_ceiling
#print axioms cross_loss
#print axioms joint_tail
#print axioms three_labels
#print axioms count_triples
#print axioms probability_window
#print axioms diagonal_order
#print axioms pivot_ratio
#print axioms class_crossing
#print axioms lower_piece
#print axioms captured_ratio
#print axioms clip_lower
#print axioms cube_weight
#print axioms cube_second
#print axioms cube_relative
#print axioms cube_far
end Shutter251
