import Mathlib.Analysis.MeanInequalities
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/- Scalar checks only. The positive-operator and conditioning arguments are in the text. -/
noncomputable section
namespace Rowcut243

/- No model of the Wilson integrals in this file. -/

open Finset
variable {ι κ : Type*}



theorem four_corner {u ll lr c l r s t : ℝ}
    (h : u = ll - lr) (g : ll = c + l + r + s + t + lr) :
    u = c + l + r + s + t := by linarith

theorem margin_identity (e f g h : ℝ) :
    e + f - (g + h) = (e - g) + (f - h) := by ring

theorem loss_pairs {u i d a b c e l r s t v ja jb : ℝ}
    (h : u = i+l+r+s+t) (p : u-d = a+b-c-e)
    (ha : a ≤ ja+2*v) (hb : b ≤ jb+2*v)
    (hc : -v ≤ c) (he : -v ≤ e) (hl : -v ≤ l) (hr : -v ≤ r)
    (hs : -v ≤ s) (ht : -v ≤ t) : i ≤ d+ja+jb+10*v := by linarith

theorem joint_expand {f g u f₁ f₂ f₃ g₁ g₂ g₃ : ℝ}
    (hf : f = f₁ + f₂ + f₃) (hg : g = g₁ + g₂ + g₃)
    (hu : u = f₂ + g₂) : f + g - u = f₁ + f₃ + g₁ + g₃ := by linarith

theorem joint_loss {f g u i a b c d v j : ℝ}
    (h : f + g - u = a+b+c+d) (w : i ≤ u+j+10*v)
    (ha : -v ≤ a) (hb : -v ≤ b) (hc : -v ≤ c) (hd : -v ≤ d) :
    i ≤ f + g + j + 14*v := by linarith

theorem joint_expect {f g u i a b c d j : ℝ}
    (h : f+g-u = a+b+c+d) (w : i ≤ u+j)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c) (hd : 0 ≤ d) :
    i ≤ f+g+j := by linarith

theorem reflection_square (s : Finset ι) (w f : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (ht : ∑ i ∈ s, w i = 1) :
    (∑ i ∈ s, w i * f i)^2 ≤ ∑ i ∈ s, w i * f i^2 := by
  let m := ∑ i ∈ s, w i * f i
  have h : 0 ≤ ∑ i ∈ s, (w i * f i^2 - 2*m*(w i*f i) + m^2*w i) := by
    apply sum_nonneg
    intro i hi
    calc
      0 ≤ w i * (f i - m)^2 := mul_nonneg (hw i hi) (sq_nonneg _)
      _ = _ := by ring
  rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, ← mul_sum, ht] at h
  dsimp [m] at *
  linarith

theorem reflection_cut {p s q f g x : ℝ} (hp : p^2 ≤ s)
    (hs : s ≤ q+f) (hf : f ≤ 8*x + g) (hg : g ≤ 4*x) :
    p^2 ≤ q + 12*x := by linarith

theorem reflect_limit {p q : ℝ} (hp : p^2 ≤ 1-q) :
    p ≤ Real.sqrt (1-q) := by
  have h := Real.sq_sqrt (show 0 ≤ 1-q by nlinarith)
  nlinarith [Real.sqrt_nonneg (1-q)]

theorem push_score {l r a b c d v : ℝ}
    (h : l-r = a+b-c-d)
    (ha : -v ≤ a) (hb : -v ≤ b) (hc : c ≤ v) (hd : d ≤ v) :
    r ≤ l + 4*v := by linarith

theorem push_cost {x eta u l C t : ℝ} (hC : 0 ≤ C) (h : x ≤ eta + u + C*l)
    (ha : u ≤ t+t+C*t+C*t) (hl : l ≤ Real.sqrt t) :
    x ≤ eta + 2*(1+C)*t + C*Real.sqrt t := by
  linarith [mul_le_mul_of_nonneg_left hl hC]

theorem move_cap {full short a b x : ℝ}
    (h : x = a+full) (k : x = b+short) : short-full = a-b := by linarith

theorem cap_tail {full short a b j v : ℝ}
    (h : short-full = a-b) (ha : -v ≤ a) (hb : b ≤ j+2*v) :
    full ≤ short+j+3*v := by linarith

theorem wall_expand {x y z a b c q r : ℝ} (ha : x = a+q+c)
    (hb : y = b+r) (hc : z = q+r) : x+y-z = a+b+c := by linarith

theorem wall_pair {x y z d e a b c q r v t : ℝ} (hx : x-d = q)
    (hy : y-e = r) (hz : d+e-z = a+b+c)
    (ha : -v ≤ a) (hb : -v ≤ b) (hc : -v ≤ c)
    (hq : -v ≤ q) (hr : -v ≤ r) (h : x ≤ t) (k : y ≤ t) :
    z ≤ 2*t + 5*v := by linarith

theorem low_count (n : ℕ) :
    2*(n:ℝ) ≤ 2 + n*((n:ℝ)-1) := by
  rcases n with _|n
  · norm_num
  rcases n with _|n
  · norm_num
  simp only [Nat.cast_succ]
  nlinarith [Nat.cast_nonneg (α := ℝ) n]

theorem uniform_low {s n p : ℝ} (hn : 0<n) (h : n*s ≤ p) : s ≤ p/n :=
  (le_div_iff₀ hn).2 (by linarith)


theorem dtc_end (m f q c h g : ℝ)
    (cond : c = f-q) (mass : h = g+q) :
    m*f + g - h = (m-1)*f + c := by rw [cond, mass]; ring

theorem dtc_cut (s : Finset ι) (d f k : ι → ℝ)
    (hd : ∀ i ∈ s, d i = f i + k i) :
    ∑ i ∈ s, d i = ∑ i ∈ s, f i + ∑ i ∈ s, k i := by
  rw [← sum_add_distrib]
  exact sum_congr rfl hd

theorem dtc_many (s : Finset ι) (d f : ι → ℝ) {b v : ℝ}
    (hd : ∀ i ∈ s, b ≤ d i) (hf : ∀ i ∈ s, -v ≤ f i) :
    (s.card : ℝ) * (b-v) ≤ ∑ i ∈ s, d i + ∑ i ∈ s, f i := by
  rw [← sum_add_distrib]
  calc
    _ = ∑ _i ∈ s, (b-v) := by simp [mul_sub]
    _ ≤ _ := by
      apply sum_le_sum
      intro i hi
      linarith [hd i hi, hf i hi]

theorem dtc_lost (s : Finset ι) (k : ι → ℝ) {a d u v : ℝ}
    (ha : a = d+∑ i ∈ s, k i) (hd : d ≤ u)
    (hk : ∀ i ∈ s, k i ≤ v) : a ≤ u+s.card*v := by
  have H : ∑ i ∈ s, k i ≤ ∑ _i ∈ s, v := sum_le_sum hk
  simpa using (show a ≤ u+∑ _i ∈ s, v by linarith)

theorem dtc_omit {a d u b v m : ℝ} (hm : 0<m) (ha : (m-1)*(b-v) < a)
    (h : a ≤ d + m*((m-1)*(b-v)-u)/m) : u < d := by
  rw [mul_div_cancel_left₀ _ hm.ne'] at h
  linarith

theorem tv_budget {p t v e r : ℝ} (bad : p ≤ t+v+e+r) :
    p-v-e-r ≤ t := by linarith

theorem loss_cap {h d u v a b : ℝ}
    (hh : d = h+a) (hx : u = h+b) (ha : u ≤ v) (hb : d ≤ v) :
    max a b ≤ v-h := by apply max_le <;> linarith

theorem many_rank {r e k t : ℝ} (h : e*k ≤ r) (he : 0 ≤ e) (ht : t ≤ k) :
    t*e ≤ r := by nlinarith

theorem weighted_change (s : Finset ι) (w f g : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (h : ∀ i ∈ s, f i ≤ g i) :
    ∑ i ∈ s, w i*f i ≤ ∑ i ∈ s, w i*g i := by
  exact sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (h i hi) (hw i hi)

theorem parity_shared (n : ℕ) (hn : 0<n) :
    (n:ℝ) * (1/(n:ℝ)) = 1 := by
  have h : 0 < (n:ℝ) := by exact_mod_cast hn
  field_simp

theorem key_bound {x : ℝ} (h : 0 ≤ x) (h' : x ≤ 1/2) :
    x/(1-x) ≤ 2*x := by
  rw [div_le_iff₀ (by linarith : 0 < 1-x)]
  nlinarith

theorem key_sum {x y z : ℝ} (h : y ≤ x) (h' : z ≤ 2*x) : y+3*z ≤ 7*x :=
  by linarith

theorem beta_factor {β : ℝ} (h : 0 < β) :
    0 < 4*β/(1+4*β) ∧ 4*β/(1+4*β) < 1 := by
  constructor
  · positivity
  · rw [div_lt_iff₀ (by positivity : 0 < 1+4*β)]
    linarith


theorem circle_pairs (s : Finset ι) (l r : ι → ℝ)
    (h : ∀ i ∈ s, l i + r i ≤ 1) :
    1 + ∑ i ∈ s, l i + ∑ i ∈ s, r i ≤ 1 + s.card := by
  rw [add_assoc, ← sum_add_distrib]
  have a : ∑ i ∈ s, (l i + r i) ≤ ∑ _i ∈ s, (1 : ℝ) := sum_le_sum h
  simpa using add_le_add_right a 1

theorem circle_average {p a x n l : ℝ} (hp : 0 ≤ p) (hn : 0 < n)
    (hl : l ≤ n*a/4) (hx : n*x ≤ p*(l+1)) : x ≤ p*a/4 + p/n := by
  have h := mul_le_mul_of_nonneg_left hl hp
  have k : n*(p/n) = p := by field_simp
  apply (mul_le_mul_iff_right₀ hn).mp
  nlinarith

theorem fix_whole {d h i : ℝ} (p : d = i+h) : d-h = i := by linarith

#print axioms four_corner
#print axioms margin_identity
#print axioms loss_pairs
#print axioms joint_expand
#print axioms joint_loss
#print axioms joint_expect
#print axioms reflection_square
#print axioms reflection_cut
#print axioms reflect_limit
#print axioms push_score
#print axioms push_cost
#print axioms move_cap
#print axioms cap_tail
#print axioms wall_expand
#print axioms wall_pair
#print axioms low_count
#print axioms uniform_low
#print axioms dtc_end
#print axioms dtc_cut
#print axioms dtc_many
#print axioms dtc_lost
#print axioms dtc_omit
#print axioms tv_budget
#print axioms loss_cap
#print axioms many_rank
#print axioms weighted_change
#print axioms parity_shared
#print axioms key_bound
#print axioms key_sum
#print axioms beta_factor
#print axioms circle_pairs
#print axioms circle_average
#print axioms fix_whole

end Rowcut243
