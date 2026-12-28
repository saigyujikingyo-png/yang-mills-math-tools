import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset

/- 仅核有限的数值比较和有限和，不形式化 Wilson 积分及紧性提取。 -/
noncomputable section
namespace Curve247

theorem return_low (q m bad ρ : ℝ) (hρ : 0 < ρ)
    (h : ρ * (q - bad) ≤ m) : q ≤ bad + m / ρ := by
  have h' : q - bad ≤ m / ρ := (le_div_iff₀ hρ).2 (by nlinarith)
  linarith

theorem return_high (m bad M q η : ℝ) (hM : 0 < M)
    (h : m ≤ bad + M*q) (hη : η ≤ m) (hb : bad ≤ η/2) :
    η/(2*M) ≤ q := by
  apply (div_le_iff₀ (by positivity : 0 < 2*M)).2
  nlinarith

theorem separated (H R J θ : ℝ) (hθ : 0 ≤ θ) (hR : R ≤ H)
    (h : J ≤ H^2 + θ * (R - H^2)) :
    (1-θ) * H * (1-H) ≤ H - J := by
  nlinarith [mul_le_mul_of_nonneg_left hR hθ]

theorem shift_sum (u : ℕ → ℝ) (n : ℕ) (d : ℝ)
    (h : ∀ i < n, u i - u (i+1) ≤ d) : u 0 - u n ≤ n * d := by
  induction n with
  | zero => simp
  | succ n ih =>
    have h₁ := ih (fun i hi => h i (Nat.lt_succ_of_lt hi))
    have h₂ := h n (Nat.lt_succ_self n)
    rw [Nat.cast_succ]
    linarith

theorem linear_drop (c d n ε b : ℝ) (hd : 0 ≤ d) (hε : 0 ≤ ε)
    (hb : 0 < b) (hn : n*ε ≤ b) (h : c ≤ n*d) : ε*c/b ≤ d := by
  apply (div_le_iff₀ hb).2
  nlinarith [mul_le_mul_of_nonneg_left h hε, mul_le_mul_of_nonneg_right hn hd]

theorem block_return (c e z n d ρ : ℝ) (hρ : 0 < ρ)
    (h : c ≤ e + z*n*d/ρ) : ρ*(c-e) ≤ z*n*d := by
  have h₁ : c - e ≤ z*n*d/ρ := by linarith
  nlinarith [(le_div_iff₀ hρ).1 h₁]

theorem interior (H c : ℝ) (hc : 0 ≤ c) (h₁ : c ≤ H) (h₂ : c ≤ 1-H) :
    c^2 ≤ H*(1-H) := by
  nlinarith [mul_le_mul h₁ h₂ hc (hc.trans h₁)]

theorem pointwise_form (x y : ℝ) : 2*x*y ≤ x^2+y^2 := by
  nlinarith [sq_nonneg (x-y)]

theorem packed_norm (θ H x y : ℝ) (ht : 0 ≤ θ) (hu : θ ≤ 1)
    (hx : x ≤ 1) (hy : y ≤ H) : θ*x+(1-θ)*y ≤ θ+(1-θ)*H := by
  nlinarith [mul_le_mul_of_nonneg_left hx ht,
             mul_le_mul_of_nonneg_left hy (sub_nonneg.mpr hu)]

theorem contraction (θ H : ℝ) (ht : θ < 1) (hH : H < 1) :
    θ+(1-θ)*H < 1 := by
  nlinarith [mul_pos (sub_pos.mpr ht) (sub_pos.mpr hH)]

theorem pre_factor (θ H R : ℝ) (ht : 0 ≤ θ) (h : R ≤ H) :
    H^2 + θ*(R-H^2) ≤ H*(θ+(1-θ)*H) := by
  nlinarith [mul_le_mul_of_nonneg_left h ht]

theorem multiplier (x : ℝ) (hx : 0 ≤ x) (hu : x ≤ 1) (h : x ≤ x^2) :
    x = 0 ∨ x = 1 := by
  have hz : x * (x - 1) = 0 := by
    nlinarith [mul_nonneg hx (sub_nonneg.mpr hu)]
  rcases mul_eq_zero.mp hz with h₀ | h₀
  · exact Or.inl h₀
  · exact Or.inr (by linarith)

theorem killed_factor (θ a : ℝ) :
    θ+(1-θ)*a = 1-(1-a)*(1-θ) := by ring

theorem reflection_square (j l x : ℝ) (h : 0 ≤ j-x-x+j) (hx : x = l^2) :
    l^2 ≤ j := by linarith

theorem height_loss (j l v c : ℝ) (h : l^2 ≤ j) (h' : j ≤ c+2*(l-v)) :
    l^2 - 2*(l-v) ≤ c := by linarith

theorem class_square (l H : ℝ) (hH : H ≤ 1) (h : 1-H ≤ l) :
    (1-H)^2 ≤ l^2 := by nlinarith

theorem label_pair (n m : ℝ) (hn : 1 < n) (hm : m ≤ n/2) :
    (m-1)/(n-1) < 1/2 := by
  apply (div_lt_iff₀ (by linarith : 0 < n-1)).2
  linarith

theorem survivor_factor (n m : ℝ) (hn : 1 < n) (hm : m ≤ n) :
    (m-1)/(n-1) ≤ m/n := by
  apply (div_le_div_iff₀ (by linarith : 0 < n-1) (by linarith : 0 < n)).2
  nlinarith

theorem positive_diag (a ε v : ℝ) (ha : 0 ≤ a) (he : 0 < ε) (hv : 0 < v) :
    0 < a+ε*v := add_pos_of_nonneg_of_pos ha (mul_pos he hv)

theorem bias_bound {ι : Type} (s : Finset ι) (p n : ι → ℝ) (b : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hn : ∀ i ∈ s, n i ≤ b) :
    ∑ i ∈ s, p i*n i ≤ (∑ i ∈ s, p i)*b := by
  rw [Finset.sum_mul]
  exact Finset.sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (hn i hi) (hp i hi)

#print axioms return_low
#print axioms return_high
#print axioms separated
#print axioms shift_sum
#print axioms linear_drop
#print axioms block_return
#print axioms interior
#print axioms pointwise_form
#print axioms packed_norm
#print axioms contraction
#print axioms pre_factor
#print axioms multiplier
#print axioms killed_factor
#print axioms reflection_square
#print axioms height_loss
#print axioms class_square
#print axioms label_pair
#print axioms survivor_factor
#print axioms positive_diag
#print axioms bias_bound

end Curve247
